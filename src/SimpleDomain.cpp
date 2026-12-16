#include "libcdgbs/SimpleDomain.hpp"

#include <algorithm>
#include <exception>
#include <fstream>
#include <limits>

#include <Eigen/Dense>

using Vec2 = Eigen::Vector2d;
using Vec3 = SimpleDomain::Vec3;
using Segment = SimpleDomain::Segment;
using Parabola = SimpleDomain::Parabola;
using EdgeCurve = SimpleDomain::EdgeCurve;

namespace {

// Selects the real root of smallest absolute value
double selectSmallestRoot(const Eigen::VectorXcd &roots, double tol = 1e-9) {
  double best = 0;
  double min_abs = std::numeric_limits<double>::max();
  for (int i = 0; i < roots.size(); ++i)
    if (std::abs(roots[i].imag()) < tol) {
      double r = roots[i].real();
      if (std::abs(r) < min_abs) {
        min_abs = std::abs(r);
        best = r;
      }
    }
  return best;
}

// Selects the (assumed to be only) real root in [0,1]
double select01Root(const Eigen::VectorXcd &roots, double imagtol = 1e-9, double tol = 1e-6) {
  for (int i = 0; i < roots.size(); ++i)
    if (std::abs(roots[i].imag()) < imagtol &&
        roots[i].real() > -tol && roots[i].real() < 1 + tol)
      return std::clamp(roots[i].real(), 0.0, 1.0);
  throw std::runtime_error("no root in [0,1] found");
}

// Solves cN x^N + ... + c1 x + c0 = 0
template<size_t N>
auto generalSolver(const std::array<double, N+1> &coeffs) {
  if (std::abs(coeffs[N]) < 1e-10) {
    if constexpr (N == 1)
      throw std::runtime_error("constant polynomial");
    else {
      std::array<double, N> smaller;
      std::copy(coeffs.begin(), coeffs.begin() + N, smaller.begin());
      return generalSolver<N-1>(smaller);
    }
  }
  Eigen::MatrixXd companion = Eigen::MatrixXd::Zero(N, N);
  for (size_t i = 0; i < N; ++i) {
    if (i > 0)
      companion(i, i - 1) = 1;
    companion(i, N - 1) = -coeffs[i] / coeffs[N];
  }
  Eigen::EigenSolver<Eigen::MatrixXd> es(companion);
  return es.eigenvalues();
}

template<size_t N, size_t M>
double det2d(const Eigen::Vector<double, N> &a, const Eigen::Vector<double, M>  &b) {
  return a[0] * b[1] - a[1] * b[0];
};

[[maybe_unused]]
std::pair<double, Parabola> parabolaThroughPoint(const Parabola &p, const Vec3 &q) {
  auto getNormal = [](const Vec3 &v) { return Vec2(-v[1], v[0]).normalized(); };
  auto n0 = getNormal(p[1] - p[0]);
  auto n2 = getNormal(p[2] - p[1]);

  // Solve system: n0.dot(m) = 1, n2.dot(m) = 1
  Eigen::Matrix2d mat;
  mat << n0.transpose(), n2.transpose();
  Vec2 b(1.0, 1.0);
  Vec2 m = mat.colPivHouseholderQr().solve(b);

  // 3. Define coefficients for Area Polynomials: L(d) = c2*d^2 + c1*d + c0
  auto getAreaPoly = [&](const Vec3 &Ps, const Vec2 &vs, const Vec3 &Pe, const Vec2 &ve) {
    Vec3 W = Pe - Ps, U = q - Ps; Vec2 V = ve - vs;
    double c0 = det2d<3,3>(W, U);
    double c1 = det2d<2,3>(V, U) - det2d<3,2>(W, vs);
    double c2 = -det2d<2,2>(V, vs);
    return Vec3(c0, c1, c2);
  };
  auto L1 = getAreaPoly(p[0], n0, p[1], m);
  auto L2 = getAreaPoly(p[1], m,  p[2], n2);
  auto L3 = getAreaPoly(p[0], n0, p[2], n2);

  // 4. Expand 4*L1*L2 - L3^2 to get Quartic Coefficients [a0, a1, a2, a3, a4]
  // (A+Bx+Cx^2)(D+Ex+Fx^2) expansion
  std::array<double, 5> coeffs;
  coeffs[0] = 4 * (L1[0] * L2[0]) - (L3[0] * L3[0]);
  coeffs[1] = 4 * (L1[0] * L2[1] + L1[1] * L2[0]) - (2 * L3[0] * L3[1]);
  coeffs[2] = 4 * (L1[0] * L2[2] + L1[1] * L2[1] + L1[2] * L2[0]) -
    (L3[1] * L3[1] + 2 * L3[0] * L3[2]);
  coeffs[3] = 4 * (L1[1] * L2[2] + L1[2] * L2[1]) - (2 * L3[1] * L3[2]);
  coeffs[4] = 4 * (L1[2] * L2[2]) - (L3[2] * L3[2]);

  auto best_d = selectSmallestRoot(generalSolver<4>(coeffs));

  return {best_d, { p[0] + best_d * Vec3(n0[0], n0[1], 0),
                    p[1] + best_d * Vec3(m[0],  m[1],  0),
                    p[2] + best_d * Vec3(n2[0], n2[1], 0) }};
}

[[maybe_unused]]
Parabola parabolize(const EdgeCurve &c) {
  if (std::holds_alternative<Parabola>(c))
    return std::get<Parabola>(c);
  const auto &s = std::get<Segment>(c);
  return { s[0], (s[0] + s[1]) / 2, s[1] };
}

struct ImplicitConic {
  double A, B, C, D, E, F;
  double eval(double x, double y) const {
    return A * x * x + B * x * y + C * y * y + D * x + E * y + F;
  }
  Vec2 grad(double x, double y) const {
    return { 2 * A * x + B * y + D, 2 * C * y + B * x + E };
  }
  double normeval(double x, double y) const {
    return eval(x, y) / grad(x, y).norm();
  }
  ImplicitConic operator+(const ImplicitConic &c) const {
    return { A + c.A, B + c.B, C + c.C, D + c.D, E + c.E, F + c.F };
  }
  ImplicitConic operator*(double s) const {
    return { A * s, B * s, C * s, D * s, E * s, F * s };
  }
};

// Based on Sederberg'84
auto implicitize(const Parabola &p) {
  Vec3 q0 = p[0], q1 = 2 * (p[1] - p[0]), q2 = p[0] - 2 * p[1] + p[2];
  double a0 = q0[0], a1 = q1[0], a2 = q2[0];
  double b0 = q0[1], b1 = q1[1], b2 = q2[1];
  // A x^2 + B xy + C y^2 + D x + E y + F = 0
  auto A = b2 * b2, B = -2 * a2 * b2, C = a2 * a2;
  auto D = -2 * a0 * b2 * b2 + a1 * b1 * b2 - a2 * b1 * b1 + 2 * a2 * b0 * b2;
  auto E = -2 * b0 * a2 * a2 + b1 * a1 * a2 - b2 * a1 * a1 + 2 * b2 * a0 * a2;
  Eigen::Matrix4d m;
  m << a2, a1, a0, 0,
        0, a2, a1, a0,
       b2, b1, b0, 0,
        0, b2, b1, b0;
  auto F = m.determinant();
  return ImplicitConic{A, B, C, D, E, F};
}

auto implicitize(const Segment &p) {
  Vec3 d = p[1] - p[0], n(-d[1], d[0], 0);
  return ImplicitConic{0, 0, 0, n[0], n[1], -n.dot(p[0])};
}

[[maybe_unused]]
auto implicitize(const EdgeCurve &c) {
  if (std::holds_alternative<Segment>(c))
    return implicitize(std::get<Segment>(c));
  return implicitize(std::get<Parabola>(c));
}

// Returns the (assumed to be only) real root in [0,1]
[[maybe_unused]]
double parabolaConicintersection(const Parabola &p, const ImplicitConic &c) {
  // Quadratic form: x(t) = ax t^2 + bx t + cx
  auto ax = p[0][0] - 2.0*p[1][0] + p[2][0];
  auto ay = p[0][1] - 2.0*p[1][1] + p[2][1];
  auto bx = -2.0*p[0][0] + 2.0*p[1][0];
  auto by = -2.0*p[0][1] + 2.0*p[1][1];
  auto cx = p[0][0];
  auto cy = p[0][1];

  // Precompute products for x^2, xy, y^2 expansions
  auto x2_4 = ax*ax, x2_3 = 2.0*ax*bx, x2_2 = 2.0*ax*cx + bx*bx, x2_1 = 2.0*bx*cx, x2_0 = cx*cx;
  auto y2_4 = ay*ay, y2_3 = 2.0*ay*by, y2_2 = 2.0*ay*cy + by*by, y2_1 = 2.0*by*cy, y2_0 = cy*cy;
  auto xy_4 = ax*ay, xy_3 = ax*by + bx*ay, xy_2 = ax*cy + bx*by + cx*ay, xy_1 = bx*cy + cx*by,
    xy_0 = cx*cy;
  auto x_2 = ax, x_1 = bx, x_0 = cx, y_2 = ay, y_1 = by, y_0 = cy;

  // Assemble coefficients
  std::array<double, 5> coeffs;
  coeffs[4] = c.A*x2_4 + c.B*xy_4 + c.C*y2_4;
  coeffs[3] = c.A*x2_3 + c.B*xy_3 + c.C*y2_3;
  coeffs[2] = c.A*x2_2 + c.B*xy_2 + c.C*y2_2 + c.D*x_2 + c.E*y_2;
  coeffs[1] = c.A*x2_1 + c.B*xy_1 + c.C*y2_1 + c.D*x_1 + c.E*y_1;
  coeffs[0] = c.A*x2_0 + c.B*xy_0 + c.C*y2_0 + c.D*x_0 + c.E*y_0 + c.F;

  return select01Root(generalSolver<4>(coeffs));
}

EdgeCurve fitParabola(const SimpleDomain::Edge &e) {
  // Do a LSQ fit on the central control point.
  // If it is close to the p0 p2 line,
  // or if it curves in the wrong direction, return a straight line.
  auto p0 = e.front(), p2 = e.back();
  // Centripetal parameterization
  std::vector<double> t;
  t.push_back(0);
  for (size_t i = 1; i < e.size(); ++i) {
    auto d = std::sqrt((e[i] - e[i-1]).norm());
    t.push_back(t.back() + d);
  }
  for (size_t i = 1; i < e.size(); ++i)
    t[i] /= t.back();
  double AtA = 0, Atx = 0, Aty = 0;
  for (size_t i = 0; i < e.size(); ++i) {
    auto t1 = (1 - t[i]) * (1 - t[i]), t2 = t[i] * t[i];
    double A = 2 * t[i] * (1 - t[i]);
    AtA += A * A;
    Atx += A * (e[i][0] - t1 * p0[0] - t2 * p2[0]);
    Aty += A * (e[i][1] - t1 * p0[1] - t2 * p2[1]);
  }
  Vec3 p1(Atx / AtA, Aty / AtA, 0);
  Vec3 d = (p2 - p0).normalized(), n(-d[1], d[0], 0);
  double signed_distance = (p1 - p0).dot(n);
  if (signed_distance < (p2 - p0).norm() * 0.1)
    return Segment{p0, p2};
  return Parabola{p0, p1, p2};
}

SimpleDomain::Circle fitCircle(const SimpleDomain::Loop &loop) {
  Vec3 center(0, 0, 0);
  size_t k = 0;
  for (const auto &edge : loop) {
    k += edge.size() - 1;
    for (size_t i = 1; i < edge.size(); ++i)
      center += edge[i];
  }
  center /= k;
  double r = 0;
  for (const auto &edge : loop)
    for (size_t i = 1; i < edge.size(); ++i)
      r += (edge[i] - center).norm();
  r /= k;
  Vec3 dev = (loop[0][0] - center).normalized();
  double offset = std::atan2(dev[1], dev[0]);
  return { center, r, offset, k };
}

Vec3 evalEdgeCurve(const EdgeCurve &c, double u) {
  if (std::holds_alternative<Segment>(c)) {
    const auto &p = std::get<Segment>(c);
    return p[0] * (1 - u) + p[1] * u;
  }
  const auto &p = std::get<Parabola>(c);
  return p[0] * (1 - u) * (1 - u) + p[1] * 2 * (1 - u) * u + p[2] * u * u;
}

double edgeLength(const EdgeCurve &curve) {
  if (std::holds_alternative<Segment>(curve)) {
    const auto &p = std::get<Segment>(curve);
    return (p[1] - p[0]).norm();
  }
  const auto &p = std::get<Parabola>(curve);
  Vec3 A = p[0] - p[1] * 2 + p[2], D = p[1] - p[0];
  auto a = A.dot(A), b = A.dot(D) * 2, c = D.dot(D);
  if (std::abs(a) < 1e-8)
    return 2 * std::sqrt(c);

  double disc = 4 * a * c - b * b;
  auto F = [&](double t) {
    double q = a * t * t + b * t + c;
    double s = std::sqrt(q);
    return (2 * a * t + b) * s / (4 * a)
      + disc / (8 * a * std::sqrt(a))
      * std::log(2 * std::sqrt(a) * s + 2 * a * t + b);
  };
  return 2 * (F(1) - F(0));
}

void writeDomain(const std::vector<EdgeCurve> &boundaries,
                 const std::vector<SimpleDomain::Circle> &holes,
                 std::string filename) {
  size_t n = boundaries.size(), m = holes.size() - 1;
  std::ofstream f(filename);
  f << n << ' ' << m << std::endl;
  for (const auto &b : boundaries) {
    if (std::holds_alternative<Segment>(b)) {
      auto s = std::get<Segment>(b);
      f << "1";
      for (size_t i = 0; i < 2; ++i)
        f << ' ' << s[i][0] << ' ' << s[i][1];
      f << std::endl;
    } else {
      auto p = std::get<Parabola>(b);
      f << "2";
      for (size_t i = 0; i < 3; ++i)
        f << ' ' << p[i][0] << ' ' << p[i][1];
      f << std::endl;
    }
  }
  for (size_t i = 1; i <= m; ++i) {
    auto &h = holes[i];
    auto c = h.center;
    f << "1 " << c[0] << ' ' << c[1] << ' ' << h.radius << std::endl;
  }
}

} // anonymous namespace

void SimpleDomain::init(std::vector<SimpleDomain::Loop> &loops, const toml::value &config) {
  this->config = config;
  auto num_loops = loops.size();
  num_sides.clear();
  num_points.clear();
  boundaries.clear();
  holes.resize(num_loops);
  num_sides.push_back(loops[0].size());
  for (auto &edge : loops[0]) {
    auto c = fitParabola(edge);
    size_t n = edge.size() - 1;
    for (size_t i = 1; i < n; i++) {
      double u = (double)i / n;
      edge[i] = evalEdgeCurve(c, u);
    }
    num_points.push_back(edge.size());
    boundaries.push_back(c);
  }
  for (size_t loop = 1; loop < num_loops; ++loop) {
    num_sides.push_back(loops[loop].size());
    auto c = fitCircle(loops[loop]);
    size_t index = 0;
    for (auto &edge : loops[loop]) {
      for (size_t i = 0; i < edge.size(); ++i) {
        double phi = c.start_angle - 2 * M_PI * index / c.n_pts;
        edge[i] = c.center + Vec3(std::cos(phi), std::sin(phi), 0) * c.radius;
        index++;
      }
      index--;
    }
    holes[loop] = c;
  }

  auto domfile = toml::find<std::optional<std::string>>(config, "domain_export");
  if (domfile)
    writeDomain(boundaries, holes, *domfile);
}

namespace {

[[maybe_unused]]
void computeDistances(const Vec3 &p,
                      const std::vector<EdgeCurve> &boundaries,
                      const std::vector<SimpleDomain::Circle> &circles,
                      const std::vector<double> &s,
                      std::vector<double> &d) {
  size_t n = boundaries.size();
  for (size_t i = 0; i < n; ++i) {
    // d.push_back(parabolaThroughPoint(parabolize(boundaries[i]), p).first);
    auto curve = implicitize(boundaries[i]);
    d.push_back(curve.normeval(p[0], p[1]));
    auto left = evalEdgeCurve(boundaries[(i+n-1)%n], 0);
    auto right = evalEdgeCurve(boundaries[(i+1)%n], 1);
    auto normalizer =
      curve.normeval(left[0], left[1]) * (1 - s[i]) +
      curve.normeval(right[0], right[1]) * s[i];
    d.back() /= normalizer;
  }
  for (size_t loop = 1; loop < circles.size(); ++loop) {
    const auto &c = circles[loop];
    auto min_dist = std::numeric_limits<double>::max();
    for (size_t i = 0; i < n; ++i) {
      auto dist = (evalEdgeCurve(boundaries[i], 0) - c.center).norm();
      if (dist < min_dist)
        min_dist = dist;
    }
    d.push_back(((c.center - p).norm() - c.radius) / (min_dist - c.radius));
  }
}

double eucLineDistance(const Vec3 &p, const SimpleDomain::Segment &edge, bool infinite) {
  auto t = (edge[1] - edge[0]).normalized();
  auto dev = p - edge[0];
  auto d = (dev - t * dev.dot(t)).norm();
  if (infinite)
    return d;
  if (t.dot(p - edge[0]) < 0)
    return dev.norm();
  if (t.dot(p - edge[1]) > 0)
    return (p - edge[1]).norm();
  return d;
}

double eucParabolaDistance(const Vec3 &p, const SimpleDomain::Parabola &edge, bool infinite) {
  auto A = edge[0] - 2 * edge[1] + edge[2];
  auto B = 2 * (edge[1] - edge[0]);
  auto C = edge[0];
  auto D = C - p;

  auto c0 = B.dot(D);
  auto c1 = B.dot(B) + 2 * A.dot(D);
  auto c2 = 3 * A.dot(B);
  auto c3 = 2 * A.dot(A);

  double t = selectSmallestRoot(generalSolver<3>({c0, c1, c2, c3}));
  if (infinite)
    return (p - evalEdgeCurve(edge, t)).norm();
  return (p - evalEdgeCurve(edge, std::clamp(t, 0.0, 1.0))).norm();
}

double computeCapDistance(const Vec3 &p, const std::function<double(double,double)> &C,
                          const Vec3 &v, const Vec3 &n) {
  // static auto w = [](double t) { return 3 * t * t - 2 * t * t * t; };
  static auto w = [](double t) {
    return 6 * std::pow(t, 5) - 15 * std::pow(t, 4) + 10 * std::pow(t, 3);
  };

  auto r = (p - v).norm();
  Vec3 p_r = v + n * r;
  auto phi = std::acos(std::clamp(n.dot((p - v) / r), -1.0, 1.0));
  auto d_r = std::abs(C(p_r[0], p_r[1]));
  auto d_alg = std::abs(C(p[0], p[1]));
  auto wt = w(phi / (M_PI / 2));
  auto d = d_alg * (1 - wt) + d_r * wt * (1 - wt) + r * wt * wt;
  return d;
}

double computeConnectingDistance(const Vec3 &p,
                                 const Vec3 &vl, const Vec3 &vr,
                                 const Vec3 &tl, const Vec3 &tr,
                                 const Vec3 &nl, const Vec3 &nr,
                                 const Vec3 &b, const Vec3 &bn) {
  // Segment ("hippodrome") distance
  auto t = b.dot(p - vl) / b.dot(b);
  auto c = std::abs(bn.dot(p - vl)), d = c;
  if (t < 0)
    d = (p - vl).norm();
  else if (t > 1)
    d = (p - vr).norm();

  if (tl.dot(b) < 0) {
    // Left side under base
    auto u = -tl.normalized().dot(p - vl);
    auto al = -nl.dot(p - vl), ar = -nl.dot(p - vr);
    auto w = 1.0 / (1 + al * al * (1 / (ar * ar) + 1 / (c * c)));
    return d * (1 - w) + u * w;
  }

  if (tr.dot(b) < 0) {
    // Right side under base
    auto u = tr.normalized().dot(p - vl);
    auto al = -nl.dot(p - vl), ar = -nl.dot(p - vr);
    auto w = 1.0 / (1 + ar * ar * (1 / (al * al) + 1 / (c * c)));
    return d * (1 - w) + u * w;
  }

  // Normal case
  return d;
}

namespace bezier_parabola {

  inline double cross2D(const Eigen::Vector2d& a, const Eigen::Vector2d& b) {
    return a.x() * b.y() - a.y() * b.x();
  }

  // Solves a * t^2 + b * t + c = 0 for real roots.
  inline std::vector<double> solveQuadratic(double a, double b, double c, double eps = 1e-12) {
    std::vector<double> roots;
    if (std::abs(a) <= eps) {
      if (std::abs(b) > eps) {
        roots.push_back(-c / b);
      }
      return roots;
    }
    double disc = b * b - 4.0 * a * c;
    if (disc < -eps) {
      return roots;
    }
    if (disc < 0.0) {
      disc = 0.0;
    }
    double sqrt_disc = std::sqrt(disc);
    roots.push_back((-b - sqrt_disc) / (2.0 * a));
    if (sqrt_disc > eps) {
      roots.push_back((-b + sqrt_disc) / (2.0 * a));
    }
    return roots;
  }

  inline Eigen::Vector2d computeFocus(const Eigen::Vector2d& p0,
                                      const Eigen::Vector2d& p1,
                                      const Eigen::Vector2d& p2) {
    Eigen::Vector2d d0 = p0 - p1;
    Eigen::Vector2d d2 = p2 - p1;
    Eigen::Vector2d w = p0 - 2.0 * p1 + p2;
    double denom = w.squaredNorm();
    return p1 + (d2.squaredNorm() * d0 + d0.squaredNorm() * d2) / denom;
  }

  // Finds parameter t where segment [segStart, segEnd] intersects B(t) = c0 + c1*t + c2*t^2.
  inline std::optional<double> intersectSegmentWithParabola(const Eigen::Vector2d& c0,
                                                            const Eigen::Vector2d& c1,
                                                            const Eigen::Vector2d& c2,
                                                            const Eigen::Vector2d& segStart,
                                                            const Eigen::Vector2d& segEnd) {
    Eigen::Vector2d dir = segEnd - segStart;
    double dir_len_sq = dir.squaredNorm();
    if (dir_len_sq <= 1e-24) {
      return std::nullopt;
    }

    // (c0 - segStart + c1*t + c2*t^2) x dir = 0
    double qa = cross2D(c2, dir);
    double qb = cross2D(c1, dir);
    double qc = cross2D(c0 - segStart, dir);

    auto roots = solveQuadratic(qa, qb, qc);

    double best_t = 0.0;
    double best_score = std::numeric_limits<double>::infinity();
    bool found = false;

    for (double t : roots) {
      Eigen::Vector2d pt = c0 + c1 * t + c2 * (t * t);
      double s = (pt - segStart).dot(dir) / dir_len_sq;
      if (s >= -1e-7 && s <= 1.0 + 1e-7) {
        // Prefer t inside [0, 1] if two roots happen to lie on the segment.
        double outside_t = (t < 0.0) ? -t : (t > 1.0 ? t - 1.0 : 0.0);
        double score = outside_t * 1e6 + std::abs(s - 0.5);
        if (!found || score < best_score) {
          found = true;
          best_score = score;
          best_t = t;
        }
      }
    }

    return found ? std::optional<double>(best_t) : std::nullopt;
  }

  inline Eigen::Vector2d osculatingCenter(const Eigen::Vector2d& c0,
                                          const Eigen::Vector2d& c1,
                                          const Eigen::Vector2d& c2,
                                          double t) {
    Eigen::Vector2d pos = c0 + c1 * t + c2 * (t * t);
    Eigen::Vector2d vel = c1 + 2.0 * c2 * t;
    Eigen::Vector2d acc = 2.0 * c2;

    double cross_va = cross2D(vel, acc);
    if (std::abs(cross_va) <= 1e-18) {
      return pos;
    }

    Eigen::Vector2d normal_dir(-vel.y(), vel.x());
    return pos + (vel.squaredNorm() / cross_va) * normal_dir;
  }

  // Computes distance from q to the closest intersection of segment [center, q]
  // with the quadratic Bezier parabola (assuming z == 0 for p and q).
  inline double distanceFromQToClosestIntersection(const std::array<Eigen::Vector3d, 3>& p,
                                                   const Eigen::Vector3d& q) {
    Eigen::Vector2d p0 = p[0].head<2>();
    Eigen::Vector2d p1 = p[1].head<2>();
    Eigen::Vector2d p2 = p[2].head<2>();
    Eigen::Vector2d q2 = q.head<2>();

    Eigen::Vector2d focus = computeFocus(p0, p1, p2);

    // Power-basis coefficients: B(t) = c0 + c1*t + c2*t^2
    Eigen::Vector2d c0 = p0;
    Eigen::Vector2d c1 = 2.0 * (p1 - p0);
    Eigen::Vector2d c2 = p0 - 2.0 * p1 + p2;

    auto t0_opt = intersectSegmentWithParabola(c0, c1, c2, focus, q2);
    if (!t0_opt.has_value()) {
      std::cerr << "radial distance - no focal intersection" << std::endl;
      return std::numeric_limits<double>::quiet_NaN();
    }

    Eigen::Vector2d osc_center = osculatingCenter(c0, c1, c2, *t0_opt);

    // Intersect segment [osc_center, q2] with the parabola
    Eigen::Vector2d dir = q2 - osc_center;
    double dir_len_sq = dir.squaredNorm();
    if (dir_len_sq <= 1e-24) {
      std::cerr << "radial distance - no osculating circle intersection" << std::endl;
      return std::numeric_limits<double>::quiet_NaN();
    }

    auto roots = solveQuadratic(cross2D(c2, dir),
                                cross2D(c1, dir),
                                cross2D(c0 - osc_center, dir));

    double min_dist = std::numeric_limits<double>::infinity();
    for (double t : roots) {
      Eigen::Vector2d pt = c0 + c1 * t + c2 * (t * t);
      double s = (pt - osc_center).dot(dir) / dir_len_sq;
      if (s >= -1e-7 && s <= 1.0 + 1e-7) {
        min_dist = std::min(min_dist, (q2 - pt).norm());
      }
    }

    if (!std::isfinite(min_dist)) {
      std::cerr << "radial distance - no finite root" << std::endl;
      return std::numeric_limits<double>::quiet_NaN();
    }
    return min_dist;
  }

} // namespace bezier_parabola

[[maybe_unused]]
double tomiParabolaDistance(const Vec3 &p, const SimpleDomain::Parabola &edge, bool radial) {
  // Compute important quantities
  auto vl = edge[0], vr = edge[2];
  auto tl = edge[1] - edge[0], tr = edge[2] - edge[1];
  Vec3 nl(-tl[1], tl[0], 0); nl.normalize();
  Vec3 nr(-tr[1], tr[0], 0); nr.normalize();
  Vec3 b = vr - vl, bn(-b[1], b[0], 0); bn.normalize();

  std::function<double(double,double)> F;
  if (radial)
    F = [&](double x, double y) {
      return bezier_parabola::distanceFromQToClosestIntersection(edge, {x, y, 0});
    };
  else {
    auto C = implicitize(edge);
    // Scale the algebraic distance so that the point 1 unit from the center gives 1
    Vec3 tm = edge[2] - edge[0];
    Vec3 nm(-tm[1], tm[0], 0); nm.normalize();
    auto pm = edge[0] / 4 + edge[1] / 2 + edge[2] / 4 + nm;
    auto pl = edge[0] + nl, pr = edge[2] + nr;
    C = C * (3.0 / (C.eval(pl[0], pl[1]) + C.eval(pm[0], pm[1]) + C.eval(pr[0], pr[1])));
    F = [=](double x, double y) { return C.eval(x, y); };
  }

  // Lower region
  if (bn.dot(edge[1] - vl) * bn.dot(p - vl) < 0 && // "below" the parabola base
      nl.dot(p - vl) < 0 && nr.dot(p - vr) < 0)
    return computeConnectingDistance(p, vl, vr, tl, tr, nl, nr, b, bn);

  // Left line
  if (tl.dot(p - vl) < 0 && nl.dot(p - vl) >= 0)
    return computeCapDistance(p, F, vl, nl);

  // Right line
  if (tr.dot(p - vr) > 0 && nr.dot(p - vr) >= 0)
    return computeCapDistance(p, F, vr, nr);

  // Inside normal region
  return std::abs(F(p[0], p[1]));
}

[[maybe_unused]]
void computeEuclideanDistances(const Vec3 &p,
                               const std::vector<EdgeCurve> &boundaries,
                               const std::vector<SimpleDomain::Circle> &circles,
                               std::vector<double> &d,
                               bool infinite_edges) {
  size_t n = boundaries.size();
  for (size_t i = 0; i < n; ++i) {
    if (std::holds_alternative<Segment>(boundaries[i]))
      d.push_back(eucLineDistance(p, std::get<Segment>(boundaries[i]), infinite_edges));
    else
      d.push_back(eucParabolaDistance(p, std::get<Parabola>(boundaries[i]), infinite_edges));
  }
  for (size_t loop = 1; loop < circles.size(); ++loop) {
    const auto &c = circles[loop];
    d.push_back((c.center - p).norm() - c.radius);
  }
}

[[maybe_unused]]
void computeTomiDistances(const Vec3 &p,
                          const std::vector<EdgeCurve> &boundaries,
                          const std::vector<SimpleDomain::Circle> &circles,
                          std::vector<double> &d, bool radial) {
  size_t n = boundaries.size();
  for (size_t i = 0; i < n; ++i) {
    if (std::holds_alternative<Segment>(boundaries[i]))
      d.push_back(eucLineDistance(p, std::get<Segment>(boundaries[i]), false));
    else
      d.push_back(tomiParabolaDistance(p, std::get<Parabola>(boundaries[i]), radial));
  }
  for (size_t loop = 1; loop < circles.size(); ++loop) {
    const auto &c = circles[loop];
    d.push_back((c.center - p).norm() - c.radius);
  }
}

[[maybe_unused]]
void computeBoundaryS(const Vec3 &p,
                      const std::vector<EdgeCurve> &boundaries,
                      std::vector<double> &s,
                      bool linearize_s) {
  auto x = p[0], y = p[1];
  auto n = boundaries.size();
  for (size_t i = 0; i < n; ++i) {
    auto p0 = evalEdgeCurve(boundaries[i], 0);
    auto p1 = evalEdgeCurve(boundaries[i], 1);
    size_t i1 = (i + 1) % n, i_1 = (i + n - 1) % n;
    auto left_i = implicitize(boundaries[i_1]), right_i = implicitize(boundaries[i1]);
    left_i = left_i * (1 / left_i.eval(p1[0], p1[1]));
    right_i = right_i * (1 / right_i.eval(p0[0], p0[1]));
    auto d1 = left_i.eval(x, y), d2 = right_i.eval(x, y);
    auto s0 = d1 / (d1 + d2);
    if (linearize_s) {
      auto initial_s = left_i + (left_i + right_i) * (-s0);
      auto final_s = parabolaConicintersection(parabolize(boundaries[i]), initial_s);
      s.push_back(final_s);
    } else
      s.push_back(s0);
  }
}

void computeHoleS(const Vec3 &p, const SimpleDomain::Circle &c, size_t num_sides,
                  std::vector<double> &s) {
  Vec3 dev = (p - c.center).normalized();
  double angle = std::atan2(dev[1], dev[0]);
  double pp = 2 * M_PI;
  for (size_t j = 0; j < num_sides; ++j)
    s.push_back(std::fmod(c.start_angle - angle + 10 * pp, pp) / pp);
}

[[maybe_unused]]
size_t pointOnSide(const Vec3 &p, const std::vector<double> &d, double tol) {
  size_t m = d.size();
  for (size_t i = 0; i < m; ++i)
    if (d[i] < tol)
      return i;
  return m;
}

[[maybe_unused]]
void computeSideH(size_t on_side, const std::vector<double> &d,
                  const std::vector<size_t> &num_sides,
                  std::vector<std::vector<double>> &h) {
  auto n = num_sides[0];
  if (on_side < n) {
    for (size_t i = 0; i < n; ++i)
      h[0].push_back(i == on_side ? 0 : 1);
    for (size_t i = 1; i < h.size(); ++i)
      for (size_t j = 0; j < num_sides[i]; ++j)
        h[i].push_back(1);
    size_t i_1 = (on_side + n - 1) % n, i1 = (on_side + 1) % n;
    auto s_i = d[i_1] / (d[i_1] + d[i1]);
    h[0][i_1] = s_i;
    h[0][i1] = 1 - s_i;
  } else {
    for (size_t i = 0; i < n; ++i)
      h[0].push_back(1);
    for (size_t i = 1; i < h.size(); ++i)
      for (size_t j = 0; j < num_sides[i]; ++j)
        h[i].push_back(i == on_side - n + 1 ? 0 : 1);
  }
}

[[maybe_unused]]
void fixS(size_t on_side, size_t n, size_t n_pts, std::vector<double> &s) {
  n_pts--;
  s[on_side] = std::round(s[on_side] * n_pts) / n_pts;
  if (s[on_side] == 0)
    s[(on_side+n-1)%n] = 1;
  else if (s[on_side] == 1)
    s[(on_side+1)%n] = 0;
}

std::pair<EdgeCurve, EdgeCurve> divideEdge(const EdgeCurve &e, double t) {
  if (std::holds_alternative<Segment>(e)) {
    auto s = std::get<Segment>(e);
    auto q = s[0] * (1 - t) + s[1] * t;
    return std::make_pair<EdgeCurve, EdgeCurve>(Segment{s[0], q}, Segment{q, s[1]});
  }
  auto p = std::get<Parabola>(e);
  auto q0 = p[0] * (1 - t) + p[1] * t;
  auto q2 = p[1] * (1 - t) + p[2] * t;
  auto q1 = q0 * (1 - t) + q2 * t;
  return std::make_pair<EdgeCurve, EdgeCurve>(Parabola{p[0], q0, q1}, Parabola{q1, q2, p[2]});
}

[[maybe_unused]]
std::vector<EdgeCurve> divideBoundaries(const std::vector<EdgeCurve> &boundaries,
                                        size_t i, double hl, double hr) {
  // creates the new boundaries s.t. side i will be the new side 0,
  // and divides the adjacent sides when hl/hr are not 1
  size_t n = boundaries.size(), j = i;
  std::vector<EdgeCurve> result;
  result.push_back(boundaries[j]);
  j = (j + 1) % n;
  if (hr < 1) {
    auto [l, r] = divideEdge(boundaries[j], hr);
    result.push_back(l);
    result.push_back(r);
  } else
    result.push_back(boundaries[j]);
  j = (j + 1) % n;
  while ((j + 1) % n != i) {
    result.push_back(boundaries[j]);
    j = (j + 1) % n;
  }
  if (hl < 1) {
    auto [l, r] = divideEdge(boundaries[j], 1 - hl);
    result.push_back(l);
    result.push_back(r);
  } else
    result.push_back(boundaries[j]);
  return result;
}

[[maybe_unused]]
double computeH_1side(size_t i, size_t n, const std::vector<double> &d) {
  size_t m = d.size();
  std::vector<double> prods(m); // prods[j] = 1/(dj-1 dj) or 1/dj^2
  double sum = 0;
  for (size_t j = 0; j < m; ++j) {
    if (j < n) {
      size_t j_1 = (j + n - 1) % n;
      prods[j] = 1 / (d[j_1] * d[j]);
    } else
      prods[j] = 1 / (d[j] * d[j]);
    sum += prods[j];
  }
  return 1 - (prods[i] + prods[(i+1)%n]) / sum;
}

[[maybe_unused]]
void computeInteriorH_holes(const std::vector<double> &d,
                            const std::vector<size_t> &num_sides,
                            std::vector<std::vector<double>> &h) {
  size_t m = d.size(), n = num_sides[0];
  std::vector<double> prods(m); // prods[i] = 1/(di-1 di) or 1/di^2
  double sum = 0;
  for (size_t i = 0; i < m; ++i) {
    if (i < n) {
      size_t i_1 = (i + n - 1) % n;
      prods[i] = 1 / (d[i_1] * d[i]);
    } else
      prods[i] = 1 / (d[i] * d[i]);
    sum += prods[i];
  }
  for (size_t i = n; i < m; ++i)
    for (size_t j = 0; j < num_sides[i-n+1]; ++j)
      h[i-n+1].push_back(std::sqrt(1 - prods[i] / sum));
}

[[maybe_unused]]
void computeInteriorH(const std::vector<double> &d,
                      const std::vector<size_t> &num_sides,
                      std::vector<std::vector<double>> &h) {
  size_t m = d.size(), n = num_sides[0];
  std::vector<double> prods(m); // prods[i] = 1/(di-1 di) or 1/di^2
  double sum = 0;
  for (size_t i = 0; i < m; ++i) {
    if (i < n) {
      size_t i_1 = (i + n - 1) % n;
      prods[i] = 1 / (d[i_1] * d[i]);
    } else
      prods[i] = 1 / (d[i] * d[i]);
    sum += prods[i];
  }
  for (size_t i = 0; i < n; ++i)
    h[0].push_back(1 - (prods[i] + prods[(i+1)%n]) / sum);
  for (size_t i = n; i < m; ++i)
    for (size_t j = 0; j < num_sides[i-n+1]; ++j)
      h[i-n+1].push_back(std::sqrt(1 - prods[i] / sum));
}

[[maybe_unused]]
void reparameterizeH(const std::vector<SimpleDomain::HWidth> &h_width,
                     const std::vector<double> &s,
                     std::vector<double> &h) {
  const double val = 0.9;
  const double ratio = 0.5;
  auto n = h.size();
  for (size_t i = 0; i < n; ++i) {
    auto hw = h_width[i][0] * (1 - s[i]) + h_width[i][1] * s[i];
    if (1 - hw < 1e-8)
      continue;

    // Use h / 3 up to the cutoff.  The cubic after it is fixed by matching
    // the value and derivative there, then passing through (hw, val) and
    // (1, 1).
    const double cutoff = hw * ratio;
    const double linear_slope = 1.0 / 3.0;
    if (h[i] <= cutoff) {
      h[i] = linear_slope * h[i];
      continue;
    }

    const double to_hw = hw - cutoff;
    const double to_one = 1.0 - cutoff;
    const double value_at_cutoff = linear_slope * cutoff;
    const double delta_at_hw = val - value_at_cutoff - linear_slope * to_hw;
    const double delta_at_one = 1.0 - value_at_cutoff - linear_slope * to_one;
    // A zero-width h interval cannot satisfy the distinct interpolation
    // conditions.  This mirrors the old mapping's no-op behavior at hw = 0.
    if (to_hw < 1e-12)
      continue;

    const double determinant = to_hw * to_hw * to_one * to_one * (to_one - to_hw);

    const double quadratic =
        (delta_at_hw * to_one * to_one * to_one -
         delta_at_one * to_hw * to_hw * to_hw) / determinant;
    const double cubic =
        (to_hw * to_hw * delta_at_one - to_one * to_one * delta_at_hw) / determinant;
    const double x = h[i] - cutoff;
    h[i] = std::clamp(value_at_cutoff + linear_slope * x + quadratic * x * x +
                          cubic * x * x * x,
                      0.0, 1.0);
  }
}

} // anonymous namespace

void SimpleDomain::computeParameters(const Vec3 &p, const std::vector<HWidth> &h_width,
                                     std::vector<std::vector<double>> &s,
                                     std::vector<std::vector<double>> &h) const {
  auto dist_str = toml::find<std::string>(config, "distance");
  enum class DistType { NONE, EUCLIDEAN, ALGEBRAIC, RADIAL } dist = DistType::NONE;
  if (dist_str == "euc")
    dist = DistType::EUCLIDEAN;
  else if (dist_str == "alg")
    dist = DistType::ALGEBRAIC;
  else if (dist_str == "rad")
    dist = DistType::RADIAL;
  if (dist == DistType::NONE) {
    std::cerr << "Invalid distance type! Possible values: euc, alg, rad" << std::endl;
    return;
  }

  auto pullback = toml::find<double>(config, "pullback");
  size_t n = num_sides[0];

  // Compute Euclidean distances
  auto num_loops = num_sides.size();
  std::vector<double> d;
  if (dist == DistType::EUCLIDEAN)
    computeEuclideanDistances(p, boundaries, holes, d, false);
  else
    computeTomiDistances(p, boundaries, holes, d, dist == DistType::RADIAL);

  for (size_t i = 0; i < n; ++i)
    if (h_width[i][0] == 1 && h_width[i][1] == 1)
      h[0].push_back(computeH_1side(i, n, d));
    else {
      auto b = divideBoundaries(boundaries, i, h_width[i][0], h_width[i][1]);
      std::vector<double> d1;
      if (dist == DistType::EUCLIDEAN)
        computeEuclideanDistances(p, b, holes, d1, false);
      else
        computeTomiDistances(p, b, holes, d1, dist == DistType::RADIAL);
      auto L = (edgeLength(b.back()) + edgeLength(b[1])) / 2;
      for (size_t k = 3; k < d1.size() - 2; ++k)
        d1[k] /= 1 + pullback * d1[0] / L;
      h[0].push_back(computeH_1side(0, b.size(), d1));
    }
  computeInteriorH_holes(d, num_sides, h);

  for (size_t i = 0; i < n; ++i) {
    size_t im = (i + n - 1) % n, ip = (i + 1) % n;
    s[0].push_back(d[im] / (d[im] + d[ip]));
  }
  for (size_t i = 1; i < num_loops; ++i)
    computeHoleS(p, holes[i], num_sides[i], s[i]);
}
