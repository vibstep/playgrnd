// Reference values of the C++ estimator's camera (photo::KB of real/photo.hpp: Kannala-Brandt and the Aria
// FisheyeRadTanThinPrism model) for the tests of srif-models (tests/camera.rs). Built and run by run.sh.
//
//   photo_ref <aria_cal.txt> <tumvi_kb.txt>      (two cameras per file)
//
// Output, one record per line, numbers printed with 17 significant digits:
//   C <aria|kb> <parameters as in the file>      the camera the following records belong to
//   P x y z  u v                                 KB::proj of the camera-frame point
//   J x y z  u v  dq(2x3, row-major)  dk(2x15, row-major)     KB::projAriaJac (Aria cameras only)
//   U u v  bx by bz                              KB::unproj of the pixel (unit ray)
#include <Eigen/Dense>
using namespace Eigen; // photo.hpp is written for the estimator's translation unit, which has this
#include "photo.hpp"
#include <cstdint>
#include <fstream>

static uint64_t gState = 0x9E3779B97F4A7C15ull;
static double rnd() { // splitmix64, uniform in [0, 1)
  uint64_t z = (gState += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  z ^= z >> 31;
  return (z >> 11) * (1.0 / 9007199254740992.0);
}
// a point at angle th from the optical axis, th uniform in [0, thMax] (every 8th point at the very edge)
static Eigen::Vector3d point(double thMax, int i) {
  const double th = i % 8 == 7 ? thMax * (1 - 1e-6 * rnd()) : thMax * rnd(), ph = 2 * M_PI * rnd(), d = .3 + 10 * rnd();
  return d * Eigen::Vector3d(std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th));
}
static void num(double v) { std::printf(" %.17g", v); }

int main(int argc, char **argv) {
  if (argc < 3) {
    std::fprintf(stderr, "photo_ref <aria_cal.txt> <tumvi_kb.txt>\n");
    return 1;
  }
  for (int f = 0; f < 2; f++) {
    const bool aria = f == 0;
    std::ifstream cal(argv[1 + f]);
    for (int c = 0; c < 2; c++) {
      photo::KB k;
      std::printf("C %s", aria ? "aria" : "kb");
      if (aria) { // as real/fast.cpp reads PHCAL with PHARIA=1
        k.aria = true;
        cal >> k.fx >> k.fy >> k.cx >> k.cy;
        for (double *v : {k.ak, k.ap, k.as})
          for (int i = 0; i < (v == k.ak ? 6 : v == k.ap ? 2 : 4); i++)
            cal >> v[i];
        k.k[0] = k.k[1] = k.k[2] = k.k[3] = 0;
        for (double v : {k.fx, k.fy, k.cx, k.cy})
          num(v);
        for (double *v : {k.ak, k.ap, k.as})
          for (int i = 0; i < (v == k.ak ? 6 : v == k.ap ? 2 : 4); i++)
            num(v[i]);
      } else {
        cal >> k.fx >> k.fy >> k.cx >> k.cy >> k.k[0] >> k.k[1] >> k.k[2] >> k.k[3];
        for (double v : {k.fx, k.fy, k.cx, k.cy, k.k[0], k.k[1], k.k[2], k.k[3]})
          num(v);
      }
      std::printf("\n");
      const double thMax = aria ? 1.45 : 1.75; // the limits of KB::proj
      for (int i = 0; i < 600; i++) {
        const Eigen::Vector3d q = point(thMax, i);
        Eigen::Vector2d px;
        k.proj(q, px);
        std::printf("P");
        for (double v : {q.x(), q.y(), q.z(), px.x(), px.y()})
          num(v);
        std::printf("\n");
      }
      for (int i = 0; aria && i < 60; i++) {
        const Eigen::Vector3d q = point(thMax, i);
        Eigen::Vector2d px;
        Eigen::Matrix<double, 2, 3> dq;
        Eigen::Matrix<double, 2, 15> dk;
        k.projAriaJac(q, px, &dq, &dk);
        std::printf("J");
        for (double v : {q.x(), q.y(), q.z(), px.x(), px.y()})
          num(v);
        for (int r = 0; r < 2; r++)
          for (int cc = 0; cc < 3; cc++)
            num(dq(r, cc));
        for (int r = 0; r < 2; r++)
          for (int cc = 0; cc < 15; cc++)
            num(dk(r, cc));
        std::printf("\n");
      }
      for (int i = 0; i < 200; i++) {
        const Eigen::Vector3d q = point(thMax, i);
        Eigen::Vector2d px;
        k.proj(q, px);
        const Eigen::Vector3d b = k.unproj(px);
        std::printf("U");
        for (double v : {px.x(), px.y(), b.x(), b.y(), b.z()})
          num(v);
        std::printf("\n");
      }
    }
  }
  return 0;
}
