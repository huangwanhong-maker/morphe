// Submodules of polynomial free modules over Q. All maps act on columns.
// Module Buchberger reduction carries witnesses in the original source.
// Critical pairs only apply to equal leading positions. Coprime leading
// monomials in the same position still require a pair in a free module.
#pragma once

#include <morphe/algebra/ideals.hpp>

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::algebra::ideals {

struct ModuleMap {
  Ring ring{0};
  std::size_t rows = 0;
  std::vector<Polys> columns; // Each vector has length rows, including zero images.
  bool operator==(const ModuleMap&) const = default;
};

enum class ModuleOrder { term_first, position_first };

struct ModuleOptions {
  ModuleOrder order = ModuleOrder::term_first;
  std::size_t max_basis = 2048;      // per completion, before interreduction
  std::size_t max_pairs = 100000;    // pairs sharing a leading position
  std::size_t max_relations = 10000; // nonzero candidate kernel generators
};

struct ModuleDivision {
  Polys coefficients, remainder;
};

struct ModuleBasis {
  ModuleMap elements;
  ModuleMap lifts; // input * lifts = elements
  ModuleOrder order = ModuleOrder::term_first;
  ModuleDivision reduce(const Polys& vector) const;
};

namespace module_detail {
inline void require(bool condition, const char* message) {
  if (!condition) throw std::invalid_argument(message);
}

inline void check(ModuleOrder order) {
  require(order == ModuleOrder::term_first || order == ModuleOrder::position_first,
          "polynomial module: invalid term order");
}

inline void check(const Polys& x, Ring ring, std::size_t n) {
  require(x.size() == n, "polynomial module: wrong vector length");
  for (const auto& p : x)
    require(p.ring() == ring, "polynomial module: incompatible rings");
}

inline void check(const ModuleMap& f) {
  require(f.ring.order == Order::lex || f.ring.order == Order::grevlex, "polynomial module: invalid ring order");
  for (const auto& column : f.columns)
    check(column, f.ring, f.rows);
}

inline bool zero(const Polys& x) {
  return std::all_of(x.begin(), x.end(), [](const auto& p) { return p.is_zero(); });
}

inline Polys unit(Ring ring, std::size_t n, std::size_t j) {
  Polys x(n, Polynomial(ring));
  x.at(j) = Polynomial(ring, 1);
  return x;
}

inline Polys linear_combination(const ModuleMap& f, const Polys& coefficients) {
  Polys result(f.rows, Polynomial(f.ring));
  for (std::size_t j = 0; j < f.columns.size(); ++j)
    if (!coefficients[j].is_zero())
      for (std::size_t i = 0; i < f.rows; ++i)
        if (!f.columns[j][i].is_zero()) result[i] = result[i] + coefficients[j] * f.columns[j][i];
  return result;
}

// Return x.size() for zero. In a position tie, lower indices lead.
inline std::size_t pivot(const Polys& x, ModuleOrder order) {
  auto best = x.size();
  for (std::size_t i = 0; i < x.size(); ++i)
    if (!x[i].is_zero()) {
      if (order == ModuleOrder::position_first) return i;
      if (best == x.size() || Compare{x[i].ring().order}(x[best].leading().first, x[i].leading().first)) best = i;
    }
  return best;
}

inline std::vector<std::size_t> pivots(const ModuleMap& f, ModuleOrder order) {
  std::vector<std::size_t> positions;
  for (const auto& v : f.columns) {
    const auto i = pivot(v, order);
    require(i != f.rows, "polynomial module: zero divisor");
    positions.push_back(i);
  }
  return positions;
}

inline ModuleDivision divide(Polys x, const ModuleMap& f, ModuleOrder order) {
  const auto leads = pivots(f, order);
  ModuleDivision d{Polys(f.columns.size(), Polynomial(f.ring)), Polys(f.rows, Polynomial(f.ring))};
  for (;;) {
    const auto i = pivot(x, order);
    if (i == f.rows) return d;
    const auto [m, c] = x[i].leading();
    std::size_t j = 0;
    while (j < f.columns.size() && (leads[j] != i || !divides(f.columns[j][i].leading().first, m)))
      ++j;
    if (j == f.columns.size()) {
      const auto t = Polynomial::term(f.ring, m, c);
      d.remainder[i] = d.remainder[i] + t;
      x[i] = x[i] - t;
    } else {
      const auto& [v, a] = f.columns[j][i].leading();
      const auto shift = difference(m, v);
      const Q factor = c / a;
      d.coefficients[j] = d.coefficients[j] + Polynomial::term(f.ring, shift, factor);
      for (std::size_t k = 0; k < f.rows; ++k)
        if (!f.columns[j][k].is_zero()) x[k] = x[k] - f.columns[j][k].shifted(shift, factor);
    }
  }
}

inline ModuleDivision reduce(const Polys& x, const ModuleBasis& b) {
  auto d = divide(x, b.elements, b.order);
  d.coefficients = linear_combination(b.lifts, d.coefficients);
  return d;
}

inline Polys subtract(Polys x, const Polys& y) {
  for (std::size_t k = 0; k < x.size(); ++k)
    x[k] = x[k] - y[k];
  return x;
}

inline Polys pair_vector(const ModuleMap& f, std::size_t i, std::size_t j, const Polynomial& u, const Polynomial& v) {
  Polys x;
  x.reserve(f.rows);
  for (std::size_t k = 0; k < f.rows; ++k)
    x.push_back(u * f.columns[i][k] - v * f.columns[j][k]);
  return x;
}

struct Builder {
  ModuleBasis basis;
  ModuleOptions options;
  std::size_t pairs = 0;

  Builder(Ring ring, std::size_t rows, std::size_t inputs, ModuleOptions limits)
      : basis{{ring, rows, {}}, {ring, inputs, {}}, limits.order}, options(limits) {
    check(limits.order);
  }

  bool insert(const Polys& x, Polys lift) {
    auto d = reduce(x, basis);
    const auto p = pivot(d.remainder, basis.order);
    if (p == x.size()) return false;
    if (basis.elements.columns.size() >= options.max_basis) throw std::length_error("polynomial module: basis limit");
    const auto scale = Q(1) / d.remainder[p].leading().second;
    for (auto& f : d.remainder)
      f = scale * f;
    for (std::size_t i = 0; i < lift.size(); ++i)
      lift[i] = scale * (lift[i] - d.coefficients[i]);
    basis.elements.columns.push_back(std::move(d.remainder));
    basis.lifts.columns.push_back(std::move(lift));
    return true;
  }

  // Appending a remainder schedules all of its pairs, including those with
  // earlier remainders. No column references survive an insertion.
  void complete(std::size_t first = 0) {
    const auto& f = basis.elements;
    for (std::size_t i = first; i < f.columns.size(); ++i) {
      const auto p = pivot(f.columns[i], basis.order);
      for (std::size_t j = 0; j < i; ++j)
        if (pivot(f.columns[j], basis.order) == p) {
          if (pairs >= options.max_pairs) throw std::length_error("polynomial module: pair limit");
          ++pairs;
          auto [u, v] = multipliers(f.columns[i][p], f.columns[j][p]);
          insert(pair_vector(f, i, j, u, v), pair_vector(basis.lifts, i, j, u, v));
        }
    }
  }
};

inline ModuleBasis interreduce(const ModuleBasis& b) {
  const auto& f = b.elements;
  const auto p = pivots(f, b.order);
  std::vector<std::size_t> keep;
  for (std::size_t i = 0; i < p.size(); ++i) {
    bool redundant = false;
    for (std::size_t j = 0; j < p.size(); ++j)
      if (j != i && p[i] == p[j] && divides(f.columns[j][p[j]].leading().first, f.columns[i][p[i]].leading().first)) {
        redundant = true;
        break;
      }
    if (!redundant) keep.push_back(i);
  }
  std::sort(keep.begin(), keep.end(), [&](auto i, auto j) {
    const auto& a = f.columns[i][p[i]].leading().first;
    const auto& d = f.columns[j][p[j]].leading().first;
    if (p[i] != p[j] && (b.order == ModuleOrder::position_first || a == d)) return p[i] < p[j];
    return Compare{f.ring.order}(d, a);
  });
  const auto empty = [&]() { return ModuleBasis{{f.ring, f.rows, {}}, {f.ring, b.lifts.rows, {}}, b.order}; };
  auto result = empty();
  for (auto i : keep) {
    auto others = empty();
    for (auto j : keep)
      if (i != j) {
        others.elements.columns.push_back(f.columns[j]);
        others.lifts.columns.push_back(b.lifts.columns[j]);
      }
    auto d = reduce(f.columns[i], others);
    result.elements.columns.push_back(std::move(d.remainder));
    result.lifts.columns.push_back(subtract(b.lifts.columns[i], d.coefficients));
  }
  return result;
}

inline void check(const ModuleBasis& b) {
  check(b.order);
  check(b.elements);
  check(b.lifts);
  require(b.elements.ring == b.lifts.ring && b.elements.columns.size() == b.lifts.columns.size(),
          "polynomial module: invalid lift matrix");
}
} // namespace module_detail

inline Polys module_image(const ModuleMap& f, const Polys& x) {
  module_detail::check(f);
  module_detail::check(x, f.ring, f.columns.size());
  return module_detail::linear_combination(f, x);
}

inline ModuleMap module_compose(const ModuleMap& after, const ModuleMap& before) {
  module_detail::check(after);
  module_detail::check(before);
  module_detail::require(after.ring == before.ring && after.columns.size() == before.rows,
                         "polynomial module: composition mismatch");
  ModuleMap result{after.ring, after.rows, {}};
  for (const auto& x : before.columns)
    result.columns.push_back(module_detail::linear_combination(after, x));
  return result;
}

inline ModuleDivision module_divide(const Polys& x, const ModuleMap& divisors,
                                    ModuleOrder order = ModuleOrder::term_first) {
  module_detail::check(order);
  module_detail::check(divisors);
  module_detail::check(x, divisors.ring, divisors.rows);
  return module_detail::divide(x, divisors, order);
}

inline ModuleDivision ModuleBasis::reduce(const Polys& vector) const {
  module_detail::check(*this);
  module_detail::check(vector, elements.ring, elements.rows);
  return module_detail::reduce(vector, *this);
}

inline ModuleBasis module_groebner(const ModuleMap& f, ModuleOptions options = {}) {
  module_detail::check(f);
  module_detail::Builder b(f.ring, f.rows, f.columns.size(), options);
  for (std::size_t i = 0; i < f.columns.size(); ++i)
    b.insert(f.columns[i], module_detail::unit(f.ring, f.columns.size(), i));
  b.complete();
  return module_detail::interreduce(b.basis);
}

// Both inclusions, monicity, reduced tails and Buchberger's criterion.
// A malformed certificate is false, without trusting the construction path.
inline bool verify_module_basis(const ModuleBasis& b, const ModuleMap& input) {
  using namespace module_detail;
  try {
    check(b);
    check(input);
    const auto& g = b.elements;
    if (g.rows != input.rows || g.ring != input.ring || module_compose(input, b.lifts) != g) return false;
    const auto p = pivots(g, b.order);
    for (std::size_t i = 0; i < p.size(); ++i) {
      if (g.columns[i][p[i]].leading().second != Q(1)) return false;
      for (std::size_t j = 0; j < p.size(); ++j)
        if (i != j)
          for (const auto& [m, c] : g.columns[i][p[j]].terms())
            if (divides(g.columns[j][p[j]].leading().first, m)) return false;
      for (std::size_t j = 0; j < i; ++j)
        if (p[i] == p[j]) {
          auto [u, v] = multipliers(g.columns[i][p[i]], g.columns[j][p[j]]);
          if (!zero(module_detail::divide(pair_vector(g, i, j, u, v), g, b.order).remainder)) return false;
        }
    }
    for (const auto& x : input.columns)
      if (!zero(module_detail::divide(x, g, b.order).remainder)) return false;
    return true;
  } catch (const std::invalid_argument&) {
    return false;
  }
}

namespace module_detail {
// If G=F U and F=G V, the kernel of F is generated by columns of I-U V
// and the images under U of the standard pair relations on G.
inline ModuleMap kernel(const ModuleMap& f, const ModuleBasis& b, ModuleOptions options) {
  ModuleMap result{f.ring, f.columns.size(), {}};
  const auto add = [&](Polys x) {
    if (zero(x)) return;
    if (result.columns.size() >= options.max_relations) throw std::length_error("polynomial module: relation limit");
    result.columns.push_back(std::move(x));
  };
  for (std::size_t i = 0; i < f.columns.size(); ++i)
    add(subtract(unit(f.ring, f.columns.size(), i), reduce(f.columns[i], b).coefficients));
  const auto& g = b.elements;
  const auto p = pivots(g, b.order);
  std::size_t pairs = 0;
  for (std::size_t i = 0; i < p.size(); ++i)
    for (std::size_t j = 0; j < i; ++j)
      if (p[i] == p[j]) {
        if (pairs >= options.max_pairs) throw std::length_error("polynomial module: pair limit");
        ++pairs;
        auto [u, v] = multipliers(g.columns[i][p[i]], g.columns[j][p[j]]);
        auto d = reduce(pair_vector(g, i, j, u, v), b);
        if (!zero(d.remainder)) throw std::logic_error("polynomial module: nonzero critical remainder");
        add(subtract(pair_vector(b.lifts, i, j, u, v), d.coefficients));
      }
  return result;
}
} // namespace module_detail

inline ModuleMap module_syzygies(const ModuleMap& f, ModuleOptions options = {}) {
  return module_detail::kernel(f, module_groebner(f, options), options);
}

struct ModulePullback {
  ModuleMap left, right;
};

// The kernel of [ A -B ] describes all pairs (u,v) with Au=Bv.
// The left projection generates the inverse image A^{-1}(im B).
inline ModulePullback module_pullback(const ModuleMap& a, const ModuleMap& b, ModuleOptions options = {}) {
  module_detail::check(a);
  module_detail::check(b);
  module_detail::require(a.ring == b.ring && a.rows == b.rows, "polynomial module: pullback needs a common target");
  auto joined = a;
  for (auto v : b.columns) {
    for (auto& p : v)
      p = Q(-1) * p;
    joined.columns.push_back(std::move(v));
  }
  auto kernel = module_syzygies(joined, options);
  ModulePullback result{{a.ring, a.columns.size(), {}}, {b.ring, b.columns.size(), {}}};
  for (const auto& x : kernel.columns) {
    const auto split = x.begin() + static_cast<std::ptrdiff_t>(a.columns.size());
    result.left.columns.emplace_back(x.begin(), split);
    result.right.columns.emplace_back(split, x.end());
  }
  return result;
}

struct ModuleIntersection {
  ModuleMap elements, left, right;
};

// The common image of the pullback generates im A intersect im B.
// Complete and interreduce once more, carrying witnesses in both sources.
inline ModuleIntersection module_intersection(const ModuleMap& a, const ModuleMap& b, ModuleOptions options = {}) {
  const auto pairs = module_pullback(a, b, options);
  auto basis = module_groebner(module_compose(a, pairs.left), options);
  return {std::move(basis.elements), module_compose(pairs.left, basis.lifts), module_compose(pairs.right, basis.lifts)};
}

} // namespace morphe::algebra::ideals
