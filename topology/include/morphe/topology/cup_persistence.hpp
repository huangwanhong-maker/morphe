// Persistent powers of the positive-degree cup ideal and Bockstein images, for finite forward
// diagrams of simplicial maps. Cohomology runs backwards. See topology/operations.md.
#pragma once

#include <morphe/topology/cohomology_operations.hpp>

#include <algorithm>
#include <cstddef>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology::operations {

using VertexMap = std::vector<std::size_t>;

// A simplicial map f:X->Y. The induced maps take cochains and cohomology classes on Y to X.
class Pullback {
  struct Image {
    Degree index;
    int sign;
  };
  Residue prime_;
  bool ordered_ = true;
  std::vector<Degree> target_counts_, source_betti_;
  std::vector<std::vector<Image>> simplices_;
  std::vector<Columns> matrices_;

public:
  Pullback(const Ring& x, const Ring& y, const VertexMap& f) : prime_(x.prime()), target_counts_(y.complex().counts()) {
    const auto& source = x.complex();
    const auto& target = y.complex();
    if (prime_ != y.prime()) throw std::invalid_argument("coefficient fields differ");
    if (f.size() != source.vertices) throw std::invalid_argument("one image required per source vertex");
    for (auto v : f)
      if (v >= target.vertices) throw std::invalid_argument("missing target vertex");
    for (const auto& level : source.simplices) {
      auto& images = simplices_.emplace_back();
      for (const auto& s : level) {
        Simplex image;
        for (auto v : s)
          image.push_back(f[v]);
        ordered_ &= std::is_sorted(image.begin(), image.end());
        const int sign = detail::orientation(image);
        image.erase(std::unique(image.begin(), image.end()), image.end());
        const auto index = target.find(image);
        if (index == detail::none) throw std::invalid_argument("vertex assignment is not simplicial");
        images.push_back({index, sign});
      }
    }
    const auto degrees = std::max(source.simplices.size(), target.simplices.size());
    for (Degree d = 0; d < degrees; ++d) {
      source_betti_.push_back(x.betti(d));
      auto& columns = matrices_.emplace_back();
      for (const auto& z : y.basis(d))
        columns.push_back(x.coordinates(d, cochain(d, z)));
    }
  }
  bool ordered() const { return ordered_; }
  Cochain cochain(Degree d, const Cochain& y) const {
    if (y.size() != (d < target_counts_.size() ? target_counts_[d] : 0))
      throw std::invalid_argument("invalid target cochain length");
    Cochain result;
    if (d < simplices_.size())
      for (const auto& image : simplices_[d])
        result.push_back(image.sign ? (image.sign > 0 ? y[image.index] : -y[image.index]) : Integer(0));
    return result;
  }
  Degree rows(Degree d) const { return d < source_betti_.size() ? source_betti_[d] : 0; }
  const Columns& columns(Degree d) const {
    static const Columns empty;
    return d < matrices_.size() ? matrices_[d] : empty;
  }
  Coordinates apply(Degree d, const Coordinates& y) const {
    const auto& m = columns(d);
    detail::check(y, m.size(), prime_);
    Coordinates result(rows(d));
    for (Degree j = 0; j < m.size(); ++j)
      detail::axpy(result, y[j], m[j], prime_);
    return result;
  }
};

struct Interval {
  Degree begin, end, multiplicity; // half-open stage indices
  bool operator==(const Interval&) const = default;
};

using Table = std::vector<std::vector<Degree>>;
struct Barcode {
  Table rank; // rank[i][j] for i<=j, zero in the unused lower triangle
  std::vector<Interval> intervals;
};

using Power = std::pair<Degree, Degree>; // number of positive-degree factors, total degree
using Partition = std::vector<Degree>;   // nondecreasing positive degrees of the factors
struct CupProfile {
  Table length;
  std::map<Power, Barcode> powers;
  std::map<Degree, Barcode> bockstein; // indexed by OUTPUT degree

  Degree product_rank(Degree factors, Degree degree, Degree i, Degree j) const {
    if (!factors || i > j || j >= length.size()) throw std::invalid_argument("invalid product rank query");
    const auto at = powers.find({factors, degree});
    return at == powers.end() ? 0 : at->second.rank[i][j];
  }
  Degree bockstein_rank(Degree output_degree, Degree i, Degree j) const {
    if (i > j || j >= length.size()) throw std::invalid_argument("invalid Bockstein rank query");
    const auto at = bockstein.find(output_degree);
    return at == bockstein.end() ? 0 : at->second.rank[i][j];
  }
};

namespace detail {
inline Columns units(Degree n) {
  Columns result(n, Coordinates(n));
  for (Degree i = 0; i < n; ++i)
    result[i][i] = 1;
  return result;
}

// Extend a partial product span by one factor. Multilinearity permits replacing every
// intermediate family by a basis. A vanishing span cannot revive on further multiplication.
inline void multiply(const Ring& ring, Degree d, Degree e, const Columns& prior, Span& products) {
  if (ring.basis(d).empty()) return;
  for (const auto& coefficients : prior) {
    const auto right = ring.representative(e, coefficients);
    for (const auto& left : ring.basis(d)) {
      products.insert(ring.coordinates(d + e, cup_product(ring.complex(), d, left, e, right)));
      if (products.rank() == products.dimension()) return;
    }
  }
}

// Internally length zero labels the image of the primary Bockstein. No degree-zero factors are used.
using Families = std::map<Power, Columns>;
inline Families families(const Ring& ring) {
  Families spaces;
  const auto top = ring.complex().dimension();
  for (Degree d = 1; d <= top; ++d)
    if (const auto n = ring.betti(d)) {
      spaces[{1, d}] = units(n);
      Span beta(n, ring.prime());
      for (const auto& b : ring.basis(d - 1))
        beta.insert(bockstein(ring, d - 1, b).value);
      if (beta.rank()) spaces.emplace(Power{0, d}, beta.basis());
    }
  for (Degree length = 2; length <= top; ++length) {
    bool any = false;
    for (Degree total = length; total <= top; ++total)
      if (ring.betti(total)) {
        Span products(ring.betti(total), ring.prime());
        for (Degree d = 1; d <= total - length + 1; ++d) {
          const auto at = spaces.find({length - 1, total - d});
          if (at == spaces.end()) continue;
          multiply(ring, d, total - d, at->second, products);
          if (products.rank() == products.dimension()) break;
        }
        if (products.rank()) {
          spaces.emplace(Power{length, total}, products.basis());
          any = true;
        }
      }
    if (!any) break;
  }
  return spaces;
}

inline std::vector<Pullback> arrows(const std::vector<Ring>& stages, const std::vector<VertexMap>& forward) {
  if (stages.empty() || forward.size() != stages.size() - 1)
    throw std::invalid_argument("expected a nonempty diagram with one arrow per gap");
  std::vector<Pullback> result;
  for (Degree i = 0; i < forward.size(); ++i)
    result.emplace_back(stages[i], stages[i + 1], forward[i]);
  return result;
}

inline void transport(Table& table, const std::vector<Ring>& stages, const std::vector<Pullback>& maps, Degree j, Degree d,
                      Columns basis) {
  for (Degree i = j; !basis.empty(); --i) {
    table[i][j] = basis.size();
    if (!i) break;
    Span image(stages[i - 1].betti(d), stages[i - 1].prime());
    for (const auto& v : basis)
      image.insert(maps[i - 1].apply(d, v));
    basis = image.basis();
  }
}

inline Barcode barcode(Table rank) {
  const auto n = rank.size();
  std::vector<Interval> bars;
  for (Degree i = 0; i < n; ++i) {
    const auto gain = [&](Degree j) {
      if (j == n) return Degree{0};
      const auto before = i ? rank[i - 1][j] : 0;
      if (before > rank[i][j]) throw std::logic_error("inconsistent image ranks");
      return rank[i][j] - before;
    };
    for (Degree j = i; j < n; ++j) {
      const auto now = gain(j), later = gain(j + 1);
      if (later > now) throw std::logic_error("negative interval multiplicity");
      if (later < now) bars.push_back({i, j + 1, now - later});
    }
  }
  return {std::move(rank), std::move(bars)};
}
} // namespace detail

// Exact all-pairs reference algorithm. Transport a basis, then discard linear dependences at every
// backward step. This is valid for any finite sequence of forward simplicial maps including collapses.
inline CupProfile cup_profile(const std::vector<Ring>& stages, const std::vector<VertexMap>& forward) {
  const auto n = stages.size();
  const auto maps = detail::arrows(stages, forward);
  CupProfile result{Table(n, std::vector<Degree>(n)), {}, {}};
  std::map<Power, Table> ranks;
  for (Degree j = 0; j < n; ++j) {
    auto spaces = detail::families(stages[j]);
    for (auto& [key, basis] : spaces) {
      auto& table = ranks[key];
      if (table.empty()) table.assign(n, std::vector<Degree>(n));
      detail::transport(table, stages, maps, j, key.second, std::move(basis));
    }
  }
  for (auto& [key, table] : ranks) {
    if (key.first)
      for (Degree i = 0; i < n; ++i)
        for (Degree j = i; j < n; ++j)
          if (table[i][j]) result.length[i][j] = std::max(result.length[i][j], key.first);
    auto barcode = detail::barcode(std::move(table));
    if (key.first)
      result.powers.emplace(key, std::move(barcode));
    else
      result.bockstein.emplace(key.second, std::move(barcode));
  }
  return result;
}

// One module for each requested degree partition. Intersections between such subspaces can
// be nontrivial, so summing these ranks need not give the unrestricted product rank.
inline std::map<Partition, Barcode> partition_profile(const std::vector<Ring>& stages,
                                                      const std::vector<VertexMap>& forward,
                                                      const std::vector<Partition>& requests) {
  const auto maps = detail::arrows(stages, forward);
  const auto n = stages.size();
  std::map<Partition, Barcode> result;
  for (const auto& parts : requests) {
    if (parts.empty() || !parts.front() || !std::is_sorted(parts.begin(), parts.end()))
      throw std::invalid_argument("partition requires nondecreasing positive factor degrees");
    if (result.contains(parts)) continue;
    Degree total = 0;
    for (auto d : parts)
      total = detail::plus(total, d);
    Table ranks(n, std::vector<Degree>(n));
    for (Degree j = 0; j < n; ++j) {
      const auto& ring = stages[j];
      if (!ring.betti(total)) continue;
      Degree e = parts.front();
      auto basis = detail::units(ring.betti(e));
      for (Degree k = 1; !basis.empty() && k < parts.size(); ++k) {
        const auto d = parts[k];
        Span products(ring.betti(d + e), ring.prime());
        if (!products.dimension()) {
          basis.clear();
          break;
        }
        detail::multiply(ring, d, e, basis, products);
        basis = products.basis();
        e += d;
      }
      detail::transport(ranks, stages, maps, j, total, std::move(basis));
    }
    result.emplace(parts, detail::barcode(std::move(ranks)));
  }
  return result;
}

// Convenience for a filtration where vertex labels are stable.
inline std::vector<VertexMap> inclusions(const std::vector<Ring>& stages) {
  std::vector<VertexMap> arrows;
  for (Degree i = 0; i + 1 < stages.size(); ++i) {
    auto& f = arrows.emplace_back(stages[i].complex().vertices);
    std::iota(f.begin(), f.end(), Degree{0});
  }
  return arrows;
}

inline CupProfile inclusion_profile(const std::vector<Ring>& stages) { return cup_profile(stages, inclusions(stages)); }

// Restrict one triple from the final stage along order-preserving maps. Its defining equations
// commute on normalized cochains. The quotient and distinguished-line barcodes cover exactly
// the prefix on which both consecutive products vanish. Undefined values are never filled by zero.
struct MasseyProfile {
  std::vector<std::optional<Massey>> values;
  Barcode quotient;      // H / indeterminacy
  Barcode distinguished; // the span of the tracked quotient class
  Degree defined_stages() const { return quotient.rank.size(); }
};

inline MasseyProfile massey_profile(const std::vector<Ring>& stages, const std::vector<VertexMap>& forward,
                                    Degree a_degree, Cochain a, Degree b_degree, Cochain b, Degree c_degree, Cochain c) {
  const auto n = stages.size();
  const auto maps = detail::arrows(stages, forward);
  for (const auto& map : maps)
    if (!map.ordered()) throw std::invalid_argument("Massey tracking requires nondecreasing images on each simplex");
  MasseyProfile result;
  auto& values = result.values;
  values.resize(n);
  Degree count = 0;
  for (Degree k = n; k > 0; --k) {
    const auto i = k - 1;
    values[i] = triple_massey(stages[i], a_degree, a, b_degree, b, c_degree, c);
    if (values[i] && !count) count = k;
    if (count && !values[i]) throw std::logic_error("Massey defining system failed to restrict");
    if (i) {
      const auto& map = maps[i - 1];
      a = map.cochain(a_degree, a);
      b = map.cochain(b_degree, b);
      c = map.cochain(c_degree, c);
    }
  }
  if (!count) return result;
  const Degree d = values[0]->degree;
  for (Degree i = 1; i < count; ++i) {
    const auto& map = maps[i - 1];
    const auto& previous = *values[i - 1];
    if (!previous.contains(map.apply(d, values[i]->value)))
      throw std::logic_error("Massey class does not descend to the earlier coset");
    for (const auto& direction : values[i]->indeterminacy.basis())
      if (!previous.indeterminacy.contains(map.apply(d, direction)))
        throw std::logic_error("Massey indeterminacy does not descend");
  }
  Table quotient(count, std::vector<Degree>(count)), line = quotient;
  for (Degree j = 0; j < count; ++j) {
    const auto dimension = stages[j].betti(d);
    Span basis(dimension, stages[j].prime());
    for (Degree k = 0; k < dimension; ++k) {
      Coordinates unit(dimension);
      unit[k] = 1;
      basis.insert(values[j]->indeterminacy.reduce(std::move(unit)));
    }
    for (Degree i = j;; --i) {
      quotient[i][j] = basis.rank();
      line[i][j] = values[i]->contains_zero() ? 0 : 1;
      if (!i) break;
      Span image(stages[i - 1].betti(d), stages[i - 1].prime());
      for (const auto& v : basis.basis())
        image.insert(values[i - 1]->indeterminacy.reduce(maps[i - 1].apply(d, v)));
      basis = std::move(image);
    }
  }
  result.quotient = detail::barcode(std::move(quotient));
  result.distinguished = detail::barcode(std::move(line));
  return result;
}

} // namespace morphe::topology::operations
