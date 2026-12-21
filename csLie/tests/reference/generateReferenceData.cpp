// Generates the reference data of the csLie accuracy tests, one header per group of functions (data/<group>.hpp, the
// types in ReferenceTypes.hpp): inputs and their exact results, computed in quad precision (QuadReference.hpp).
//   generateReferenceData <output folder>
// Built where __float128 and libquadmath exist (GCC on x86-64 Linux), not installed. The test "csLie reference data
// up to date" fails when its output differs from the committed data/ folder; to regenerate it after changing this
// file or QuadReference.hpp:
//   cmake --build <build dir> --config <config> --target csLieRegenerateReferenceData
// Each input is rounded to the tested precision first; its reference is computed from that rounded value, so a
// test measures the error of the function alone. Values are written as hexadecimal floating literals (exact).
#include "QuadReference.hpp"

#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

namespace {

using ref::Q;

// the file being written
std::FILE *out = nullptr;

struct Angle {
  char const *label;
  Q theta;
};

std::vector<Angle> const &angles() {
  static std::vector<Angle> const a{
      {"0", 0},
      {"1e-12", Q(1e-12)},
      {"1e-10", Q(1e-10)},
      {"1e-8", Q(1e-8)},
      {"1e-6", Q(1e-6)},
      {"1e-4", Q(1e-4)},
      {"1e-3", Q(1e-3)},
      {"1deg", ref::PI / 180},
      {"0.1", Q(0.1)},
      {"0.5", Q(0.5)},
      {"1", Q(1)},
      {"2", Q(2)},
      {"2pi/3", 2 * ref::PI / 3},
      {"3", Q(3)},
      {"pi-1e-2", ref::PI - Q(1e-2)},
      {"pi-1e-4", ref::PI - Q(1e-4)},
      {"pi-1e-6", ref::PI - Q(1e-6)},
      {"pi-1e-8", ref::PI - Q(1e-8)},
  };
  return a;
}

struct Axis {
  char const *label;
  ref::V3 v;
};

std::vector<Axis> const &axes() {
  static std::vector<Axis> const a = [] {
    std::vector<Axis> o;
    auto add = [&](char const *label, Q x, Q y, Q z) {
      ref::V3 v;
      v(0, 0) = x, v(1, 0) = y, v(2, 0) = z;
      Q const n = ref::norm(v);
      for (auto &e : v.a)
        e /= n;
      o.push_back({label, v});
    };
    add("x", 1, 0, 0);
    add("y", 0, 1, 0);
    add("z", 0, 0, 1);
    add("-z", 0, 0, -1);
    add("xyz", 1, 1, 1);
    add("x-y", 1, -1, 0);
    add("r1", Q(0.3), Q(-0.8), Q(0.52));
    add("r2", Q(-0.91), Q(0.12), Q(-0.4));
    add("r3", Q(0.05), Q(0.6), Q(-0.79));
    return o;
  }();
  return a;
}

// the angles of the exp tests: those of the log, exactly pi and beyond pi (the exp takes any angle)
std::vector<Angle> const &expAngles() {
  static std::vector<Angle> const a = [] {
    std::vector<Angle> o = angles();
    o.push_back({"pi", ref::PI});
    o.push_back({"4", Q(4)});
    o.push_back({"2pi-1e-3", 2 * ref::PI - Q(1e-3)});
    o.push_back({"10", Q(10)});
    return o;
  }();
  return a;
}

// the angles of the coefficient tests: those of the exp, plus tiny ones and the decades between
std::vector<Angle> const &coeffAngles() {
  static std::vector<Angle> const a = [] {
    std::vector<Angle> o = expAngles();
    o.push_back({"1e-30", Q(1e-30)});
    o.push_back({"1e-20", Q(1e-20)});
    o.push_back({"1e-5", Q(1e-5)});
    o.push_back({"3e-4", Q(3e-4)});
    o.push_back({"1e-2", Q(1e-2)});
    o.push_back({"0.3", Q(0.3)});
    return o;
  }();
  return a;
}

// the translations of the SE2 tests
std::vector<std::pair<char const *, std::array<Q, 2>>> const &translations2() {
  static std::vector<std::pair<char const *, std::array<Q, 2>>> const t{
      {"x", {1, 0}}, {"y", {0, 1}}, {"r1", {Q(0.3), Q(-0.7)}}, {"r2", {Q(-2.5), Q(1.25)}}, {"far", {Q(100), Q(-40)}},
  };
  return t;
}

// rotations by exactly pi, exactly representable
std::vector<std::pair<char const *, std::array<int, 9>>> const &exactPi() {
  static std::vector<std::pair<char const *, std::array<int, 9>>> const m{
      {"pi x", {1, 0, 0, 0, -1, 0, 0, 0, -1}},  {"pi y", {-1, 0, 0, 0, 1, 0, 0, 0, -1}},
      {"pi z", {-1, 0, 0, 0, -1, 0, 0, 0, 1}},  {"pi x+y", {0, 1, 0, 1, 0, 0, 0, 0, -1}},
      {"pi x+z", {0, 0, 1, 0, -1, 0, 1, 0, 0}},
  };
  return m;
}

template <class T> Q roundTo(Q v) { return Q(static_cast<T>(v)); }

std::string hex(Q v) {
  char b[64];
  std::snprintf(b, sizeof b, "%a", static_cast<double>(v));
  return b;
}

template <int R, int C> std::string list(ref::M<R, C> const &m) {
  std::string s;
  for (std::size_t i = 0; i < m.a.size(); ++i)
    s += (i ? ", " : "") + hex(m.a[i]);
  return s;
}

template <class T> void so3LogCases(char const *name) {
  std::fprintf(out, "inline constexpr So3LogCase %s[] = {\n", name);
  auto emit = [](std::string const &label, ref::M3 const &R) {
    std::fprintf(out, "    {\"%s\", {%s}, {%s}},\n", label.c_str(), list(R).c_str(), list(ref::so3Log(R)).c_str());
  };
  for (auto const &an : angles())
    for (auto const &ax : axes()) {
      ref::V3 w;
      for (int i = 0; i < 3; ++i)
        w(i, 0) = an.theta * ax.v(i, 0);
      ref::M3 R = ref::so3Exp(w);
      for (auto &e : R.a)
        e = roundTo<T>(e);
      emit(std::string(an.label) + " " + ax.label, R);
      if (!(an.theta > 0))
        break; // one identity is enough
    }
  for (auto const &[label, m] : exactPi()) {
    ref::M3 R;
    for (std::size_t i = 0; i < m.size(); ++i)
      R.a[i] = m[i];
    emit(label, R);
  }
  std::fprintf(out, "};\n\n");
}

// a 3x3 function of the rotation vector (fn: ref::so3Exp, ref::so3Jl, ref::so3JlInv) at the angles of the exp
template <class T, class Fn> void so3MatrixCases(char const *name, Fn fn) {
  std::fprintf(out, "inline constexpr So3MatrixCase %s[] = {\n", name);
  for (auto const &an : expAngles())
    for (auto const &ax : axes()) {
      ref::V3 w;
      for (int i = 0; i < 3; ++i)
        w(i, 0) = roundTo<T>(an.theta * ax.v(i, 0));
      std::fprintf(out, "    {\"%s %s\", {%s}, {%s}},\n", an.label, ax.label, list(w).c_str(), list(fn(w)).c_str());
      if (!(an.theta > 0))
        break; // one zero is enough
    }
  std::fprintf(out, "};\n\n");
}

template <class T> void coeffCases(char const *name) {
  std::fprintf(out, "inline constexpr CoeffCase %s[] = {\n", name);
  for (auto const &an : coeffAngles()) {
    Q const t = roundTo<T>(an.theta);
    ref::Coeffs const c = ref::coeffs(t);
    std::fprintf(out, "    {\"%s\", %s, %s, %s, %s, %s, %s},\n", an.label, hex(t).c_str(), hex(c.A).c_str(),
                 hex(c.B).c_str(), hex(c.C).c_str(), hex(c.D).c_str(), hex(c.A / (2 * c.B)).c_str());
  }
  std::fprintf(out, "};\n\n");
}

// SE2 exp: every angle of the exp, both signs, every translation
template <class T> void se2ExpCases(char const *name) {
  std::fprintf(out, "inline constexpr Se2ExpCase %s[] = {\n", name);
  for (auto const &an : expAngles())
    for (Q const sign : {Q(1), Q(-1)}) {
      for (auto const &[tl, tv] : translations2()) {
        ref::V3 xi;
        xi(0, 0) = roundTo<T>(tv[0]), xi(1, 0) = roundTo<T>(tv[1]), xi(2, 0) = roundTo<T>(sign * an.theta);
        ref::SE2q const e = ref::se2Exp(xi);
        ref::M3 M;
        M(0, 0) = e.R(0, 0), M(0, 1) = e.R(0, 1), M(0, 2) = e.t(0, 0);
        M(1, 0) = e.R(1, 0), M(1, 1) = e.R(1, 1), M(1, 2) = e.t(1, 0);
        M(2, 2) = 1;
        std::fprintf(out, "    {\"%s%s %s\", {%s}, {%s}},\n", sign < 0 ? "-" : "", an.label, tl, list(xi).c_str(),
                     list(M).c_str());
      }
      if (!(an.theta > 0))
        break; // one zero is enough
    }
  std::fprintf(out, "};\n\n");
}

// SE2 log: the exp of the angles of the log (up to pi - 1e-8), both signs, every translation, rounded
template <class T> void se2LogCases(char const *name) {
  std::fprintf(out, "inline constexpr Se2LogCase %s[] = {\n", name);
  for (auto const &an : angles())
    for (Q const sign : {Q(1), Q(-1)}) {
      for (auto const &[tl, tv] : translations2()) {
        ref::V3 xi;
        xi(0, 0) = tv[0], xi(1, 0) = tv[1], xi(2, 0) = sign * an.theta;
        ref::SE2q e = ref::se2Exp(xi);
        for (auto &v : e.R.a)
          v = roundTo<T>(v);
        for (auto &v : e.t.a)
          v = roundTo<T>(v);
        ref::M3 M;
        M(0, 0) = e.R(0, 0), M(0, 1) = e.R(0, 1), M(0, 2) = e.t(0, 0);
        M(1, 0) = e.R(1, 0), M(1, 1) = e.R(1, 1), M(1, 2) = e.t(1, 0);
        M(2, 2) = 1;
        std::fprintf(out, "    {\"%s%s %s\", {%s}, {%s}},\n", sign < 0 ? "-" : "", an.label, tl, list(M).c_str(),
                     list(ref::se2Log(e)).c_str());
      }
      if (!(an.theta > 0))
        break; // one zero is enough
    }
  std::fprintf(out, "};\n\n");
}

// RPY: pitches from 0 to the gimbal lock (exactly +-pi / 2, rounded) and pairs of roll, yaw
template <class T> void rpyCases(char const *name) {
  std::fprintf(out, "inline constexpr RpyCase %s[] = {\n", name);
  std::vector<Angle> const pitches{
      {"0", 0},
      {"0.3", Q(0.3)},
      {"1.2", Q(1.2)},
      {"pi/2-1e-2", ref::PI / 2 - Q(1e-2)},
      {"pi/2-1e-4", ref::PI / 2 - Q(1e-4)},
      {"pi/2-1e-6", ref::PI / 2 - Q(1e-6)},
      {"pi/2-1e-8", ref::PI / 2 - Q(1e-8)},
      {"pi/2", ref::PI / 2},
  };
  std::vector<std::pair<char const *, std::array<Q, 2>>> const rollYaw{
      {"r0.2 y-0.7", {Q(0.2), Q(-0.7)}},
      {"r-2.9 y3", {Q(-2.9), Q(3)}},
      {"r1.1 y0", {Q(1.1), 0}},
      {"r0 y-1.9", {0, Q(-1.9)}},
  };
  for (auto const &p : pitches)
    for (Q const sign : {Q(1), Q(-1)}) {
      for (auto const &[label, ry] : rollYaw) {
        Q const roll = roundTo<T>(ry[0]), pitch = roundTo<T>(sign * p.theta), yaw = roundTo<T>(ry[1]);
        ref::V3 rpy;
        rpy(0, 0) = roll, rpy(1, 0) = pitch, rpy(2, 0) = yaw;
        std::fprintf(out, "    {\"p%s%s %s\", {%s}, {%s}},\n", sign < 0 ? "-" : "", p.label, label, list(rpy).c_str(),
                     list(ref::rollPitchYawToSo3(roll, pitch, yaw)).c_str());
      }
      if (!(p.theta > 0))
        break; // one zero is enough
    }
  std::fprintf(out, "};\n\n");
}

// ---- SE3 ----

std::vector<std::pair<char const *, std::array<Q, 3>>> const &translations3() {
  static std::vector<std::pair<char const *, std::array<Q, 3>>> const t{
      {"t1", {1, 0, 0}}, {"t2", {Q(0.3), Q(-0.7), Q(0.2)}}, {"far", {Q(100), Q(-40), Q(7)}}};
  return t;
}

// the axes of the SE3 tests: an axis-aligned one and the generic ones
bool se3Axis(char const *label) {
  std::string const l = label;
  return l == "x" || l == "xyz" || l == "r1" || l == "r3";
}

ref::M<4, 4> se3Matrix(ref::SE3q const &e) {
  ref::M<4, 4> M;
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c)
      M(r, c) = e.R(r, c);
    M(r, 3) = e.t(r, 0);
  }
  M(3, 3) = 1;
  return M;
}

ref::V6 xi6(std::array<Q, 3> const &rho, ref::V3 const &omega) {
  ref::V6 xi;
  for (int i = 0; i < 3; ++i)
    xi(i, 0) = rho[static_cast<std::size_t>(i)], xi(i + 3, 0) = omega(i, 0);
  return xi;
}

template <class T> void se3ExpCases(char const *name) {
  std::fprintf(out, "inline constexpr Se3ExpCase %s[] = {\n", name);
  for (auto const &an : expAngles())
    for (auto const &ax : axes()) {
      if (!se3Axis(ax.label))
        continue;
      for (auto const &[tl, tv] : translations3()) {
        ref::V3 w;
        for (int i = 0; i < 3; ++i)
          w(i, 0) = an.theta * ax.v(i, 0);
        ref::V6 xi = xi6(tv, w);
        for (auto &e : xi.a)
          e = roundTo<T>(e);
        std::fprintf(out, "    {\"%s %s %s\", {%s}, {%s}},\n", an.label, ax.label, tl, list(xi).c_str(),
                     list(se3Matrix(ref::se3Exp(xi))).c_str());
      }
      if (!(an.theta > 0))
        break;
    }
  std::fprintf(out, "};\n\n");
}

// the exp of the angles of the log, rounded; to pi - 1e-4 (closer to pi the log of the rounded rotation can be the
// other one of the pair omega, omega (1 - 2 pi / |omega|), with another rho: the SO3 log test covers pi)
template <class T> void se3LogCases(char const *name) {
  std::fprintf(out, "inline constexpr Se3LogCase %s[] = {\n", name);
  for (auto const &an : angles()) {
    if (an.theta > ref::PI - Q(1e-5))
      continue;
    for (auto const &ax : axes()) {
      if (!se3Axis(ax.label))
        continue;
      for (auto const &[tl, tv] : translations3()) {
        ref::V3 w;
        for (int i = 0; i < 3; ++i)
          w(i, 0) = an.theta * ax.v(i, 0);
        ref::SE3q e = ref::se3Exp(xi6(tv, w));
        for (auto &v : e.R.a)
          v = roundTo<T>(v);
        for (auto &v : e.t.a)
          v = roundTo<T>(v);
        std::fprintf(out, "    {\"%s %s %s\", {%s}, {%s}},\n", an.label, ax.label, tl, list(se3Matrix(e)).c_str(),
                     list(ref::se3Log(e)).c_str());
      }
      if (!(an.theta > 0))
        break;
    }
  }
  std::fprintf(out, "};\n\n");
}

// ---- S2 ----

// unit vectors: the axes, generic ones, near +-x (the second chart) and near the switch of the charts (x^2 = 1/2)
std::vector<Axis> const &s2Points() {
  static std::vector<Axis> const a = [] {
    std::vector<Axis> o;
    auto add = [&](char const *label, Q x, Q y, Q z) {
      ref::V3 v;
      v(0, 0) = x, v(1, 0) = y, v(2, 0) = z;
      Q const n = ref::norm(v);
      for (auto &e : v.a)
        e /= n;
      o.push_back({label, v});
    };
    add("x", 1, 0, 0);
    add("-x", -1, 0, 0);
    add("y", 0, 1, 0);
    add("-z", 0, 0, -1);
    add("xyz", 1, 1, 1);
    add("r1", Q(0.3), Q(-0.8), Q(0.52));
    add("r2", Q(-0.91), Q(0.12), Q(-0.4));
    add("near x", 1, Q(1e-8), Q(-2e-8));
    add("near -x", -1, Q(3e-5), Q(1e-5));
    add("switch-", Q(0.7), Q(0.5), Q(0.51));
    add("switch+", Q(0.72), Q(-0.5), Q(0.48));
    return o;
  }();
  return a;
}

std::vector<std::pair<char const *, std::array<Q, 2>>> const &s2Directions() {
  static std::vector<std::pair<char const *, std::array<Q, 2>>> const d{
      {"b1", {1, 0}}, {"b2", {0, 1}}, {"d1", {Q(0.6), Q(-0.8)}}, {"d2", {Q(-0.28), Q(0.96)}}};
  return d;
}

template <class T> ref::V3 roundV3(ref::V3 v) {
  for (auto &e : v.a)
    e = roundTo<T>(e);
  return v;
}

template <class T> ref::V2 delta2(Q theta, std::array<Q, 2> const &d) {
  ref::V2 o;
  o(0, 0) = roundTo<T>(theta * d[0]), o(1, 0) = roundTo<T>(theta * d[1]);
  return o;
}

template <class T> void s2ExpCases(char const *name) {
  std::fprintf(out, "inline constexpr S2ExpCase %s[] = {\n", name);
  for (auto const &an : expAngles())
    for (auto const &[dl, d] : s2Directions()) {
      ref::V2 const delta = delta2<T>(an.theta, d);
      std::fprintf(out, "    {\"%s %s\", {%s}, {%s}},\n", an.label, dl, list(delta).c_str(),
                   list(ref::s2Exp(delta)).c_str());
      if (!(an.theta > 0))
        break;
    }
  std::fprintf(out, "};\n\n");
}

template <class T> void s2FrameCases(char const *name) {
  std::fprintf(out, "inline constexpr S2FrameCase %s[] = {\n", name);
  for (auto const &p : s2Points()) {
    ref::V3 const v = roundV3<T>(p.v);
    std::fprintf(out, "    {\"%s\", {%s}, {%s}},\n", p.label, list(v).c_str(), list(ref::s2Frame(v)).c_str());
  }
  std::fprintf(out, "};\n\n");
}

std::vector<Angle> const &s2OplusAngles() {
  static std::vector<Angle> const a{{"0", 0},        {"1e-8", Q(1e-8)}, {"1e-3", Q(1e-3)},
                                    {"0.5", Q(0.5)}, {"2", Q(2)},       {"pi-1e-4", ref::PI - Q(1e-4)},
                                    {"pi", ref::PI}, {"4", Q(4)}};
  return a;
}

template <class T> void s2OplusCases(char const *name) {
  std::fprintf(out, "inline constexpr S2OplusCase %s[] = {\n", name);
  for (auto const &p : s2Points())
    for (auto const &an : s2OplusAngles())
      for (auto const &[dl, d] : s2Directions()) {
        if (dl[0] == 'b')
          continue; // the generic directions only
        ref::V3 const v = roundV3<T>(p.v);
        ref::V2 const delta = delta2<T>(an.theta, d);
        std::fprintf(out, "    {\"%s %s %s\", {%s}, {%s}, {%s}},\n", p.label, an.label, dl, list(v).c_str(),
                     list(delta).c_str(), list(ref::s2Oplus(v, delta)).c_str());
        if (!(an.theta > 0))
          break;
      }
  std::fprintf(out, "};\n\n");
}

// w = s2Oplus(v, theta d) rounded, for the angles of the log (to pi - 1e-8); and w = -v exactly
template <class T> void s2OplusInverseCases(char const *name) {
  std::fprintf(out, "inline constexpr S2OplusInverseCase %s[] = {\n", name);
  for (auto const &p : s2Points()) {
    ref::V3 const v = roundV3<T>(p.v);
    for (auto const &an : angles())
      for (auto const &[dl, d] : s2Directions()) {
        if (dl[0] == 'b')
          continue;
        ref::V2 dq;
        dq(0, 0) = an.theta * d[0], dq(1, 0) = an.theta * d[1];
        ref::V3 const w = roundV3<T>(ref::s2Oplus(v, dq));
        std::fprintf(out, "    {\"%s %s %s\", {%s}, {%s}, {%s}},\n", p.label, an.label, dl, list(v).c_str(),
                     list(w).c_str(), list(ref::s2OplusInverse(v, w)).c_str());
        if (!(an.theta > 0))
          break;
      }
    ref::V3 mv = v;
    for (auto &e : mv.a)
      e = -e;
    std::fprintf(out, "    {\"%s antipodal\", {%s}, {%s}, {%s}},\n", p.label, list(v).c_str(), list(mv).c_str(),
                 list(ref::s2OplusInverse(v, mv)).c_str());
  }
  std::fprintf(out, "};\n\n");
}

// writes <folder>/<group>.hpp: the header, the tables written by body, the footer
template <class Body> bool writeGroup(std::string const &folder, char const *group, Body body) {
  std::string const path = folder + "/" + group + ".hpp";
  out = std::fopen(path.c_str(), "w");
  if (out == nullptr) {
    std::fprintf(stderr, "generateReferenceData: cannot write %s\n", path.c_str());
    return false;
  }
  std::fprintf(out, "// Generated by generateReferenceData.cpp: do not edit, regenerate.\n"
                    "// clang-format off\n"
                    "#pragma once\n\n"
                    "#include \"../ReferenceTypes.hpp\"\n\n"
                    "namespace csLie::testReference {\n\n");
  body();
  std::fprintf(out, "} // namespace csLie::testReference\n"
                    "// clang-format on\n");
  bool const ok = std::fclose(out) == 0;
  out = nullptr;
  return ok;
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: generateReferenceData <output folder>\n");
    return 2;
  }
  std::string const folder = argv[1];
  bool const ok = writeGroup(folder, "SO3", [] {
    so3LogCases<float>("kSo3LogCasesF32");
    so3LogCases<double>("kSo3LogCasesF64");
    so3MatrixCases<float>("kSo3ExpCasesF32", ref::so3Exp);
    so3MatrixCases<double>("kSo3ExpCasesF64", ref::so3Exp);
    so3MatrixCases<float>("kSo3JlCasesF32", ref::so3Jl);
    so3MatrixCases<double>("kSo3JlCasesF64", ref::so3Jl);
    so3MatrixCases<float>("kSo3JlInvCasesF32", ref::so3JlInv);
    so3MatrixCases<double>("kSo3JlInvCasesF64", ref::so3JlInv);
    rpyCases<float>("kRpyCasesF32");
    rpyCases<double>("kRpyCasesF64");
    coeffCases<float>("kCoeffCasesF32");
    coeffCases<double>("kCoeffCasesF64");
  });
  bool const okSe2 = writeGroup(folder, "SE2", [] {
    se2ExpCases<float>("kSe2ExpCasesF32");
    se2ExpCases<double>("kSe2ExpCasesF64");
    se2LogCases<float>("kSe2LogCasesF32");
    se2LogCases<double>("kSe2LogCasesF64");
  });
  bool const okS2 = writeGroup(folder, "S2", [] {
    s2ExpCases<float>("kS2ExpCasesF32");
    s2ExpCases<double>("kS2ExpCasesF64");
    s2FrameCases<float>("kS2FrameCasesF32");
    s2FrameCases<double>("kS2FrameCasesF64");
    s2OplusCases<float>("kS2OplusCasesF32");
    s2OplusCases<double>("kS2OplusCasesF64");
    s2OplusInverseCases<float>("kS2OplusInverseCasesF32");
    s2OplusInverseCases<double>("kS2OplusInverseCasesF64");
  });
  bool const okSe3 = writeGroup(folder, "SE3", [] {
    se3ExpCases<float>("kSe3ExpCasesF32");
    se3ExpCases<double>("kSe3ExpCasesF64");
    se3LogCases<float>("kSe3LogCasesF32");
    se3LogCases<double>("kSe3LogCasesF64");
  });
  return ok && okSe2 && okS2 && okSe3 ? 0 : 1;
}
