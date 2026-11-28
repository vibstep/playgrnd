// Reference values of the bundle adjuster's own code (VI-BA, read-only sources under
// ~/VIBA/visual_inertial_bundle_adjustment/lib) for the tests of srif-models: every camera projection model
// (calibration::CameraProjection) and the IMU compensation model (preintegration/CompensateJac.cpp).
// Built and run by run.sh, which compiles VI-BA's CameraProjection.cpp and CompensateJac.cpp along with this file.
//
//   viba_ref <aria_cal.txt> <tumvi_kb.txt>
//
// Output, one record per line, numbers with 17 significant digits:
//   M <model name> <jac 0|1> <n> <n parameters>       model of the following P records (jac 0: VI-BA has no Jacobians)
//   P x y z  u v  dq(2x3 row-major)  dk(2xn row-major)  rx ry rz     project with Jacobians; unproject(u, v), not normalized
//   I c1(23) c2(23)  gs(3) as(3) Ng(9 row-major) Na(9) dtRefAccel dtRefGyro bg(3) ba(3)  m(23)  wraw(3) araw(3)  w(3) a(3)  J(6x23 row-major)
//        calibration = boxPlus(boxPlus(default, c1), c2); m = boxMinus(calibration, boxPlus(default, c1));
//        (w, a, J) = getCompensatedImuMeasurementAndJac(calibration, wraw, araw)
#include <calibration/CameraProjection.h>
#include <preintegration/CompensateJac.h>

#include <cstdint>
#include <cstdio>
#include <fstream>

using calibration::CameraProjection;
using MT = CameraProjection::ModelType;
namespace pre = visual_inertial_ba::preintegration;

static uint64_t gState = 0x243F6A8885A308D3ull;
static double rnd() { // splitmix64, uniform in [0, 1)
  uint64_t z = (gState += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  z ^= z >> 31;
  return (z >> 11) * (1.0 / 9007199254740992.0);
}
static void num(double v) { std::printf(" %.17g", v); }

int main(int argc, char **argv) {
  if (argc < 3) {
    std::fprintf(stderr, "viba_ref <aria_cal.txt> <tumvi_kb.txt>\n");
    return 1;
  }
  std::vector<double> aria(16), kb(8);
  {
    std::ifstream a(argv[1]), k(argv[2]);
    for (double &v : aria)
      a >> v;
    for (double &v : kb)
      k >> v;
  }
  aria.erase(aria.begin() + 1); // fx fy cx cy .. -> f cx cy ..
  struct Case {
    MT type;
    std::vector<double> p;
    double thMax; // largest angle from the axis of the test points (inside the domain of VI-BA's formulas)
  };
  const std::vector<Case> cases = {
      {MT::Linear, {500, 510, 320, 240}, 1.2},
      {MT::Spherical, {240, 241, 320, 240}, 1.5},
      {MT::KannalaBrandtK3, kb, 1.75},
      {MT::Fisheye624, aria, 1.45},
      {MT::Fisheye62, std::vector<double>(aria.begin(), aria.begin() + 11), 1.45},
      {MT::PinholeRadTan, {458.654, 457.296, 367.215, 248.375, -0.28340811, 0.07395907, 0.00019359, 1.76187114e-05}, 1.0},
      {MT::PinholeRadTanK3, {458.654, 457.296, 367.215, 248.375, -0.28340811, 0.07395907, 0.00019359, 1.76187114e-05, 0.002}, 1.0},
      {MT::DoubleSphere, {349.7, 349.8, 365.9, 249.3, -0.2706, 0.5899}, 1.4},
      {MT::ExtendedUnified, {460.76, 459.4, 365.8, 249.3, 0.5903, 1.127}, 1.4},
      {MT::Unified, {460, 459, 366, 249, 0.6}, 1.4},
  };
  for (const Case &c : cases) {
    const int n = c.p.size();
    const bool jac = c.type != MT::Spherical;
    const CameraProjection cam(c.type, Eigen::Map<const Eigen::VectorXd>(c.p.data(), n));
    std::printf("M %s %d %d", calibration::modelTypeToString(c.type).c_str(), jac ? 1 : 0, n);
    for (double v : c.p)
      num(v);
    std::printf("\n");
    for (int i = 0; i < 40; i++) {
      const double th = i % 8 == 7 ? c.thMax * (1 - 1e-6 * rnd()) : c.thMax * rnd(), ph = 2 * M_PI * rnd(), d = .3 + 10 * rnd();
      const Eigen::Vector3d q = d * Eigen::Vector3d(std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th));
      Eigen::Matrix<double, 2, 3> dq = Eigen::Matrix<double, 2, 3>::Zero();
      Eigen::Matrix<double, 2, Eigen::Dynamic> dk = Eigen::Matrix<double, 2, Eigen::Dynamic>::Zero(2, n);
      const Eigen::Vector2d px = jac ? cam.project(q, dq, dk) : cam.project(q);
      const Eigen::Vector3d ray = cam.unproject(px);
      std::printf("P");
      for (double v : {q.x(), q.y(), q.z(), px.x(), px.y()})
        num(v);
      for (int r = 0; r < 2; r++)
        for (int cc = 0; cc < 3; cc++)
          num(dq(r, cc));
      for (int r = 0; r < 2; r++)
        for (int cc = 0; cc < n; cc++)
          num(dk(r, cc));
      for (double v : {ray.x(), ray.y(), ray.z()})
        num(v);
      std::printf("\n");
    }
  }
  // IMU compensation model
  const imu_types::ImuCalibrationJacobianIndices ind{imu_types::ImuCalibrationOptions(true)};
  for (int i = 0; i < 30; i++) {
    // sizes of the corrections: biases, inverse scales (5 %), non-orthogonality (0.05), time offsets (5 ms)
    Eigen::VectorXd c1(23), c2(23);
    for (Eigen::VectorXd *c : {&c1, &c2})
      for (int j = 0; j < 23; j++)
        (*c)[j] = (2 * rnd() - 1) * (j < 3 ? .02 : j < 6 ? .3 : j < 12 ? .05 : j < 21 ? .05 : 5e-3);
    pre::ImuMeasurementModelParameters p, p1;
    pre::boxPlus(p, ind, c1);
    p1 = p;
    pre::boxPlus(p, ind, c2);
    Eigen::VectorXd m(23);
    pre::boxMinus(p, p1, ind, m);
    pre::SignalStatistics wr, ar;
    wr.rate.setZero(), ar.rate.setZero();
    for (int j = 0; j < 3; j++)
      wr.averageSignal[j] = 3 * (2 * rnd() - 1), ar.averageSignal[j] = 15 * (2 * rnd() - 1);
    Eigen::Vector3d w, a;
    Eigen::Matrix<double, 6, Eigen::Dynamic> J(6, 23);
    Eigen::Matrix<double, 6, 6> Jm;
    pre::getCompensatedImuMeasurementAndJac(p, wr, ar, w, a, ind, J, Jm);
    std::printf("I");
    for (int j = 0; j < 23; j++)
      num(c1[j]);
    for (int j = 0; j < 23; j++)
      num(c2[j]);
    for (int j = 0; j < 3; j++)
      num(p.gyroScaleVec[j]);
    for (int j = 0; j < 3; j++)
      num(p.accelScaleVec[j]);
    for (int r = 0; r < 3; r++)
      for (int cc = 0; cc < 3; cc++)
        num(p.gyroNonorth(r, cc));
    for (int r = 0; r < 3; r++)
      for (int cc = 0; cc < 3; cc++)
        num(p.accelNonorth(r, cc));
    num(p.dtReferenceAccelSec), num(p.dtReferenceGyroSec);
    for (int j = 0; j < 3; j++)
      num(p.gyroBiasRadSec[j]);
    for (int j = 0; j < 3; j++)
      num(p.accelBiasMSec2[j]);
    for (int j = 0; j < 23; j++)
      num(m[j]);
    for (int j = 0; j < 3; j++)
      num(wr.averageSignal[j]);
    for (int j = 0; j < 3; j++)
      num(ar.averageSignal[j]);
    for (int j = 0; j < 3; j++)
      num(w[j]);
    for (int j = 0; j < 3; j++)
      num(a[j]);
    for (int r = 0; r < 6; r++)
      for (int cc = 0; cc < 23; cc++)
        num(J(r, cc));
    std::printf("\n");
  }
  return 0;
}
