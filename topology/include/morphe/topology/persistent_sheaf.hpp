// Persistent cochain Laplacian on the image of a degreewise map.
// The target metric on that image is explicit even when the map is
// not a partial isometry. See persistent_sheaf.md for the convention.
#pragma once
#include <morphe/topology/sheaf_energy.hpp>

namespace morphe::topology::sheaf_persistence {
struct Decomposition {
  Matrix exact, harmonic, coexact; // orthogonal projectors in image coordinates
  Matrix basis;                    // harmonic columns in image coordinates
};
struct Laplacian {
  Matrix image, cycles; // bases in target coordinates for im f and f(ker d)
  Matrix metric;        // target metric restricted to image
  Shorting source, target;
  Matrix down; // lower energy pulled back from the space of mapped cycles
  Decomposition split;
  bool partial_isometry;
  Index betti() const { return split.basis.cols; }
  const Matrix& up() const { return source.form; }
  Matrix form() const { return down + up(); }
  Spectrum spectrum() const { return Spectrum(form(), metric); }
};

namespace detail {
inline Matrix up(const Complex& source, Index q) {
  if (q + 1 == source.metric.size()) return Matrix(source.dimension(q), source.dimension(q));
  return gram(source.differential[q], source.metric[q + 1]);
}
inline Matrix down(const Complex& target, Index q) {
  if (!q) return Matrix(target.dimension(0), target.dimension(0));
  auto adj = target.differential[q - 1].transpose() * target.metric[q];
  return gram(adj, target.metric[q - 1].inverse());
}
inline bool isometric(const Matrix& map, const Matrix& source, const Matrix& target, const Matrix& basis) {
  return map * source.inverse() * map.transpose() * target == projector(basis, target);
}
inline Decomposition split(const Matrix& up, const Matrix& down, const Matrix& metric) {
  auto inverse = metric.inverse();
  auto exact = projector(image(inverse * down), metric);
  auto coexact = projector(image(inverse * up), metric);
  auto h = kernel(down + up);
  auto harmonic = projector(h, metric);
  if (!(exact * coexact).is_zero() || exact + harmonic + coexact != identity(metric.rows))
    throw std::logic_error("sheaf persistence: Hodge decomposition failed");
  return {std::move(exact), std::move(harmonic), std::move(coexact), std::move(h)};
}
} // namespace detail

// Schur-restrict the source up energy through f. Short the target
// down energy onto *mapped cocycles*, then pull it back to im f by
// orthogonal projection. Using all of im f in both steps is incorrect
// for a general cochain map (Gülen et al. 2023, Thm 11, dual convention).
inline Laplacian laplacian(const Complex& source, const Complex& target, const Map& f, Index q) {
  validate(source, target, f);
  auto& map = f.at(q);
  auto& a = source.metric[q];
  auto& b = target.metric[q];
  auto j = detail::image(map);
  auto z = detail::image(map * detail::kernel(source.outgoing(q)));
  auto mass = detail::gram(j, b);
  auto to_cycles = detail::dual(z, b);
  auto r = detail::dual(j, b) * map;
  auto u = detail::minimize(detail::up(source, q), a, r);
  auto d = detail::minimize(detail::down(target, q), b, to_cycles);
  auto lower = detail::gram(to_cycles * j, d.form);
  auto split = detail::split(u.form, lower, mass);
  bool compatible = detail::isometric(map, a, b, j);
  return {std::move(j), std::move(z),     std::move(mass),  std::move(u),
          std::move(d), std::move(lower), std::move(split), compatible};
}

namespace detail {
inline bool span(const Matrix& basis, const Matrix& map, const Matrix& metric) {
  shape(basis, map.rows, basis.cols);
  return basis.cols == map.rank() && basis.rank() == basis.cols && projector(basis, metric) * map == map;
}
inline bool verify_split(const Laplacian& l) {
  auto& [x, h, y, b] = l.split;
  auto& g = l.metric;
  auto n = g.rows;
  shape(b, n, b.cols);
  for (auto a : {&x, &h, &y}) {
    shape(*a, n, n);
    if ((*a) * (*a) != *a || a->transpose() * g != g * (*a)) return false;
  }
  auto inv = g.inverse();
  return x + h + y == identity(n) && (x * y).is_zero() && (x * h).is_zero() && (h * y).is_zero() &&
         x * inv * l.down == inv * l.down && y * inv * l.up() == inv * l.up() && x.rank() == l.down.rank() &&
         y.rank() == l.up().rank() && b.rank() == b.cols && h == projector(b, g) && (l.form() * b).is_zero();
}
} // namespace detail

// Check basis spans, stationarity, ambiguity spaces, projector identities
// and the independent quotient rank dim(f Z + B_target) - dim B_target.
// Inputs must be a valid cochain map. A damaged witness returns false.
inline bool verify(const Complex& source, const Complex& target, const Map& f, Index q, const Laplacian& l) {
  validate(source, target, f);
  auto& map = f.at(q);
  auto& a = source.metric[q];
  auto& b = target.metric[q];
  try {
    auto& j = l.image;
    auto& z = l.cycles;
    if (!detail::span(j, map, b) || !detail::span(z, map * detail::kernel(source.outgoing(q)), b)) return false;
    if (l.metric != detail::gram(j, b) || l.partial_isometry != detail::isometric(map, a, b, j)) return false;
    auto to_cycles = detail::dual(z, b);
    if (!verify(detail::up(source, q), a, detail::dual(j, b) * map, l.source) ||
        !verify(detail::down(target, q), b, to_cycles, l.target) || l.down != detail::gram(to_cycles * j, l.target.form))
      return false;
    auto d = target.incoming(q);
    auto projected = z - d * detail::section(d, b) * z;
    return detail::verify_split(l) && l.betti() == projected.rank();
  } catch (const std::invalid_argument&) {
    return false;
  } catch (const std::length_error&) {
    return false;
  }
}

struct Extension {
  std::optional<Matrix> lift; // absent when the request lies outside im f
  Matrix separator;           // vanishes on f(ker d), pairs positively on failure
  Matrix flux;                // satisfies d_source^T flux = f^T separator
  std::optional<Q> energy;
  bool closed() const { return separator.is_zero(); }
};

// Extend a prescribed cochain literally. Unlike lift_class, a target
// coboundary correction is not permitted. The returned dual obstruction
// rules out a closed lift, including for requests outside the map image.
inline Extension extend(const Complex& source, const Complex& target, const Map& f, Index q, const Matrix& y) {
  validate(source, target, f);
  detail::shape(y, target.dimension(q), 1);
  const auto& map = f[q];
  const auto& b = target.metric[q];
  auto j = detail::image(map);
  auto dual = detail::dual(j, b);
  auto coord = dual * y;
  auto defect = y - j * coord;
  auto d = source.outgoing(q);
  if (!defect.is_zero()) return {{}, b * defect, Matrix(d.rows, 1), {}};
  auto s = detail::minimize(detail::up(source, q), source.metric[q], dual * map);
  auto x = s.extension * coord;
  auto w = dual.transpose() * s.form * coord;
  auto flux = d * x;
  if (q + 1 < source.metric.size()) flux = source.metric[q + 1] * flux;
  auto energy = detail::gram(coord, s.form)(0, 0);
  if (map * x != y || d.transpose() * flux != map.transpose() * w || (w.transpose() * y)(0, 0) != energy)
    throw std::logic_error("sheaf persistence: extension certificate failed");
  return {std::move(x), std::move(w), std::move(flux), energy};
}
} // namespace morphe::topology::sheaf_persistence
