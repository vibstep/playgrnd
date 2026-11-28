// Reference values of the C++ estimator's inertial propagation (predict() and boxminus() of sliding.cpp, the
// file itself is included) for the tests of srif-models (tests/imu.rs). Built and run by run.sh.
//
// Output, one record per line, numbers with 17 significant digits; a case is the records K X S.. Y Q D:
//   K sa sg baWalk bgWalk  baRate(3) bgRate(3)  gravity(3)     noise densities, bias walks, bias drifts, GRAV
//   X p(3) R(3x3 row-major) v(3) ba(3) bg(3)                   state before
//   S dt w(3) a(3)                                             one inertial segment (as in the tracks file)
//   Y p(3) R(3x3 row-major) v(3) ba(3) bg(3)                   predict(X, segments, sa, sg, &cov)
//   Q cov(15x15 row-major)
//   D boxminus(Y, X)(15)
#include "sliding.cpp" // defines main(): the reference is produced from a static initializer, before it would run

#include <cstdint>
#include <cstdlib>

namespace {
uint64_t gState = 0x13198A2E03707344ull;
double rnd() { // splitmix64, uniform in [0, 1)
  uint64_t z = (gState += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  z ^= z >> 31;
  return (z >> 11) * (1.0 / 9007199254740992.0);
}
V3 rv(double s) { return s * V3(2 * rnd() - 1, 2 * rnd() - 1, 2 * rnd() - 1); }
void num(double v) { std::printf(" %.17g", v); }
void state(const char *tag, const Nav &x) {
  std::printf("%s", tag);
  for (int i = 0; i < 3; i++)
    num(x.p[i]);
  for (int r = 0; r < 3; r++)
    for (int c = 0; c < 3; c++)
      num(x.R(r, c));
  for (const V3 *v : {&x.v, &x.ba, &x.bg})
    for (int i = 0; i < 3; i++)
      num((*v)[i]);
  std::printf("\n");
}
struct Run {
  Run() {
    for (int cs = 0; cs < 12; cs++) {
      const double sa = 2.57e-3 * (.5 + rnd()), sg = 1.66e-4 * (.5 + rnd());
      gBaWalk = cs % 2 ? 1e-4 : .002, gBgWalk = cs % 2 ? 1e-5 : .0002;
      gBaRate = cs >= 10 ? rv(1e-3) : V3(V3::Zero()), gBgRate = cs >= 10 ? rv(1e-4) : V3(V3::Zero());
      Nav x;
      x.p = rv(10), x.R = expR(rv(2)), x.v = rv(2), x.ba = rv(.05), x.bg = rv(.01);
      // a smooth motion sampled at about 1 kHz, the first and last segments cut by the frame times; case 0 is
      // one long interval (0.5 s), the others one frame (about 50 ms)
      const int n = cs == 0 ? 500 : 45 + int(12 * rnd());
      const V3 w0 = rv(2), w1 = rv(40), a0 = x.R.transpose() * V3(0, 0, 9.81) + rv(3), a1 = rv(60);
      std::vector<Imu> imu(n);
      double t = 0;
      for (int k = 0; k < n; k++) {
        Imu &im = imu[k];
        im.dt = (k == 0 || k == n - 1) ? 1e-3 * (.05 + .9 * rnd()) : 1e-3 * (1 + 2e-3 * (2 * rnd() - 1));
        t += im.dt;
        im.w = w0 + std::sin(7 * t) * w1 * t + rv(2e-3);
        im.a = a0 + std::sin(11 * t) * a1 * t + rv(2e-2);
      }
      std::printf("K");
      for (double v : {sa, sg, gBaWalk, gBgWalk})
        num(v);
      for (const V3 *v : {(const V3 *)&gBaRate, (const V3 *)&gBgRate, &GRAV})
        for (int i = 0; i < 3; i++)
          num((*v)[i]);
      std::printf("\n");
      state("X", x);
      for (const Imu &im : imu) {
        std::printf("S");
        num(im.dt);
        for (int i = 0; i < 3; i++)
          num(im.w[i]);
        for (int i = 0; i < 3; i++)
          num(im.a[i]);
        std::printf("\n");
      }
      M cov;
      const Nav y = predict(x, imu, sa, sg, &cov);
      state("Y", y);
      std::printf("Q");
      for (int r = 0; r < 15; r++)
        for (int c = 0; c < 15; c++)
          num(cov(r, c));
      std::printf("\n");
      const V d = boxminus(y, x);
      std::printf("D");
      for (int i = 0; i < 15; i++)
        num(d[i]);
      std::printf("\n");
    }
    std::fflush(stdout);
    std::_Exit(0);
  }
} gRun;
} // namespace
