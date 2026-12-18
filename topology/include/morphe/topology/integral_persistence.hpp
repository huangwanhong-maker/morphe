// Integral homology diagrams. Kernel and image presentations keep the
// original coordinates of the inclusions, even for nonprimitive images.
#pragma once
#include <morphe/topology/filtered_chains.hpp>

namespace morphe::topology::integral {

struct Arrow {
  Matrix matrix; // target cycle coordinates of source basis cycles
  Homomorphism map;
};

// A modulus zero row is an integral functional. Otherwise it takes
// values modulo its modulus. All rows act in cycle coordinates.
struct Character {
  Matrix row;
  Integer modulus;
};

struct Order {
  std::optional<Integer> value;  // absent means infinite, 1 means a boundary
  std::optional<Matrix> filling; // in original (k+1)-cell coordinates
  std::vector<Character> characters;
};

namespace detail {
inline bool annihilates(const Matrix& row, const Matrix& a, const Integer& m) {
  auto x = row * a;
  if (m.is_zero()) return x.is_zero();
  return std::all_of(x.a.begin(), x.a.end(), [&](const Integer& y) { return (y % m).is_zero(); });
}
inline Integer combine(const Integer& old, const Integer& m, const Integer& residue) {
  auto order = m / arithmetic::gcd(m, residue);
  return old / arithmetic::gcd(old, order) * order;
}
} // namespace detail

class Persistence {
  FilteredChains c_;
  Index degree_;
  std::vector<Presentation> levels_;

  void range(Index i, Index j) const {
    if (i > j || j > length()) throw std::out_of_range("require ordered prefixes of the filtered complex");
  }

public:
  Persistence(FilteredChains c, Index degree) : c_(std::move(c)), degree_(degree) {
    if (degree > c_.dimension()) throw std::out_of_range("homology degree exceeds complex");
    // Bound the dense matrices stored in the presentations, including
    // the Hermite transforms of the incoming differential.
    auto w = c_.width(degree) + c_.width(degree + 1);
    if (w * w * 3 * (length() + 1) > 12000000) throw std::length_error("integral diagram storage limit exceeded");
    levels_.reserve(length() + 1);
    for (Index p = 0; p <= length(); ++p)
      levels_.push_back(c_.homology(degree, p));
  }
  const FilteredChains& filtered() const { return c_; }
  Index degree() const { return degree_; }
  Index length() const { return c_.length(); }
  const Presentation& level(Index p) const { return levels_.at(p); }
  const Presentation& at_label(Index label) const { return level(c_.prefix(label)); }

  Arrow arrow(Index from, Index to) const {
    range(from, to);
    auto a = level(to).coordinates(level(from).cycles);
    auto map = Homomorphism(level(from).group, level(to).group, a);
    return {std::move(a), std::move(map)};
  }

  // C_target * A = C_source in original chain coordinates.
  // A*R_source = R_target*W shows that all source relations descend.
  bool verify_arrow(Index from, Index to, const Matrix& a, const Matrix& w) const {
    if (from > to || to > length()) return false;
    const auto& x = level(from);
    const auto& y = level(to);
    return detail::shape(a, y.cycles.cols, x.cycles.cols) &&
           detail::shape(w, y.group.relations().cols, x.group.relations().cols) && y.cycles * a == x.cycles &&
           a * x.group.relations() == y.group.relations() * w;
  }

  // Cycle x in original cell coordinates. The Smith rows detect the
  // order from below, the filling supplies the matching upper bound.
  Order order(Index p, const Matrix& x) const {
    const auto& h = level(p);
    if (!c_.contains(degree_, p, x)) throw std::invalid_argument("expected one chain in the requested prefix");
    auto z = h.coordinates(x);
    auto smith = algebra::smith(h.group.relations(), {.U = true});
    auto u = smith.U * z;
    auto row = [&](Index j) { return detail::columns(smith.U.transpose(), j, 1).transpose(); };
    for (Index i = smith.rank(); i < u.rows; ++i)
      if (!u(i, 0).is_zero()) return {{}, {}, {{row(i), 0}}};
    Order result{Integer(1), {}, {}};
    for (Index i = 0; i < smith.rank(); ++i) {
      const auto& d = smith.diagonal[i];
      if ((u(i, 0) % d).is_zero()) continue;
      *result.value = detail::combine(*result.value, d, u(i, 0));
      result.characters.push_back({row(i), d});
    }
    auto v = h.filling(detail::scaled(x, *result.value));
    if (!v) throw std::logic_error("order has no filling");
    result.filling = c_.basis(degree_ + 1, p) * *v;
    return result;
  }

  bool verify_order(Index p, const Matrix& x, const Order& test) const {
    if (!c_.contains(degree_, p, x)) return false;
    const auto& h = level(p);
    auto v = Submodule(h.cycles).reduce(x);
    if (!v.exact()) return false;
    if (!test.value && (test.filling || test.characters.size() != 1)) return false;
    Integer lower = 1;
    for (const auto& ch : test.characters) {
      if (!detail::shape(ch.row, 1, h.cycles.cols) || ch.modulus < 0 ||
          !detail::annihilates(ch.row, h.group.relations(), ch.modulus))
        return false;
      auto r = (ch.row * v.coefficients)(0, 0);
      if (!test.value) return ch.modulus.is_zero() && !r.is_zero();
      if (ch.modulus <= 1) return false;
      lower = detail::combine(lower, ch.modulus, r);
    }
    return test.value && lower == *test.value && test.filling && c_.contains(degree_ + 1, p, *test.filling) &&
           c_.boundary(degree_ + 1) * *test.filling == detail::scaled(x, lower);
  }

  // Birth i, death j, in *prefix numbers*. Let K_j be the preimage
  // of ker(H_i -> H_j) in cycle coordinates, J the older cycles.
  // Return K_j / (K_j intersect (K_{j-1} + J)). At infinity K_j
  // is the entire cycle lattice and K_{j-1} uses the last prefix.
  Presentation piece(Index i, std::optional<Index> j) const {
    if (!i || i > length() || (j && (*j <= i || *j > length()))) throw std::out_of_range("invalid birth/death pair");
    const auto& h = level(i);
    auto previous = arrow(i, j ? *j - 1 : length()).map.kernel().inclusion;
    auto older = h.coordinates(level(i - 1).cycles);
    auto killed = j ? arrow(i, *j).map.kernel().inclusion : Matrix::identity(h.cycles.cols);
    // Compute the relations by pulling back K_{j-1}+J along K_j.
    // The image presentation uses the original K_j basis.
    auto rel = detail::join(previous, older);
    Homomorphism projection(AbelianGroup(Matrix(killed.cols, 0)), AbelianGroup(std::move(rel)), killed);
    return {h.cycles * killed, projection.image()};
  }
};
} // namespace morphe::topology::integral
