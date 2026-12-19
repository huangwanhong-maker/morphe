// A finite Krull-Schmidt decomposition over F2. Search for a fixed and a
// killed vector by linear equations on End(M), then take Fitting factors.
#pragma once

#include <morphe/topology/grid_intervals.hpp>
#include <optional>

namespace morphe::topology::grid {

struct Summand {
  GridModule module;
  Morphism inclusion;  // from this factor into the original input
  Morphism retraction; // from the input into this factor
};

struct Decomposition {
  std::vector<Summand> factors;
  Column class_of; // index of the first factor isomorphic to this one
  std::size_t probes = 0;

  bool interval_decomposable() const {
    return std::all_of(factors.begin(), factors.end(), [](const auto& x) { return is_interval(x.module); });
  }
};

namespace impl {
// Enumerate nonzero F2 vectors without relying on a machine-word mask.
// Stops as soon as visit returns true.
inline bool vectors(std::size_t n, auto visit) {
  Column v;
  for (;;) {
    std::size_t carry = 0;
    while (carry < v.size() && v[carry] == carry) ++carry;
    if (carry == n) return false;
    v.erase(v.begin(),v.begin()+carry);
    v.insert(v.begin(),carry);
    if (visit(v)) return true;
  }
}

// Search End(M) for F with F_i x = x and F_j y = 0. A nontrivial
// decomposition always supplies such a projection for any chosen nonzero
// anchor space. Conversely F need not be idempotent for Fitting to apply.
inline std::optional<Morphism> splitter(const GridModule& a, const Limits& limits, std::size_t& probes) {
  auto end = hom(a,a,limits);
  if (end.size() <= 1) return {};
  const auto& dims = a.dimensions;
  std::size_t i = 0;
  for (std::size_t j = 0; j < dims.size(); ++j)
    if (dims[j] && (!dims[i] || dims[j] < dims[i])) i = j;
  std::optional<Morphism> found;
  vectors(dims[i],[&](const Column& x) {
    Columns fixed;
    for (const auto& e : end) fixed.push_back(z::image(e.at[i],x));
    for (std::size_t j = 0; j < dims.size(); ++j) {
      if (!dims[j]) continue;
      bool hit = vectors(dims[j],[&](const Column& y) {
        if (i == j && x == y) return false;
        room(probes,1,limits.probes);
        ++probes;
        z::Echelon basis(dims[i]+dims[j]);
        for (std::size_t k = 0; k < end.size(); ++k) {
          auto column = concatenate(fixed[k],dims[i],z::image(end[k].at[j],y));
          Column label{k};
          basis.insert(std::move(column),label);
        }
        Column rhs = x, choice;
        basis.reduce(rhs,choice);
        if (!rhs.empty()) return false;
        found = combination(end,choice);
        return true;
      });
      if (hit) return true;
    }
    return false;
  });
  return found;
}

inline Summand factor(const Summand& parent, const Morphism& incl, const Morphism& retr) {
  const auto& a = parent.module;
  GridModule b{a.width,a.height,{},{},{}};
  for (const auto& f : incl.at) b.dimensions.push_back(f.columns.size());
  arrows(a,[&](auto i, auto j, Grade, bool horizontal, const Map& f) {
    auto x = z::compose(retr.at[j],z::compose(f,incl.at[i]));
    (horizontal ? b.horizontal : b.vertical).push_back(std::move(x));
  });
  return {std::move(b),compose(parent.inclusion,incl),compose(retr,parent.retraction)};
}

inline std::pair<Summand,Summand> fitting(const Summand& parent, Morphism f) {
  const auto& dims = parent.module.dimensions;
  const auto max = *std::max_element(dims.begin(),dims.end());
  // A common exponent preserves naturality. The stable image and kernel
  // are complementary once the exponent reaches every local dimension.
  for (std::size_t p = 1; p < max; p *= 2) f = compose(f,f);
  Morphism k, im, rk, rim;
  for (const auto& m : f.at) {
    auto [a,b] = kernel_image(m);
    auto d = a.columns.size();
    Map both = a;
    both.columns.insert(both.columns.end(),b.columns.begin(),b.columns.end());
    auto inv = inverse(both);
    Map u{d,{}}, v{b.columns.size(),{}};
    for (const auto& col : inv.columns) {
      Column left, right;
      for (auto t : col) {
        if (t < d) left.push_back(t);
        else right.push_back(t-d);
      }
      u.columns.push_back(std::move(left));
      v.columns.push_back(std::move(right));
    }
    k.at.push_back(std::move(a));
    im.at.push_back(std::move(b));
    rk.at.push_back(std::move(u));
    rim.at.push_back(std::move(v));
  }
  return {factor(parent,k,rk), factor(parent,im,rim)};
}

// Called only after both arguments have been shown indecomposable.
// If A and B are isomorphic, the nonisomorphisms in Hom(A,B) identify
// with the proper radical of the local ring End(A). A basis cannot lie
// entirely in it. This test is not valid on general decomposable modules.
inline bool equivalent(const GridModule& a, const GridModule& b, const Limits& limits) {
  if (a.dimensions != b.dimensions) return false;
  for (const auto& f : hom(a,b,limits)) {
    bool iso = true;
    for (const auto& component : f.at)
      if (zigzag::rank(component) != component.rows) {
        iso = false;
        break;
      }
    if (iso) return true;
  }
  return false;
}

inline Column labels(const std::vector<Summand>& factors, const Limits& limits) {
  Column out;
  for (std::size_t i = 0; i < factors.size(); ++i) {
    auto label = i;
    for (std::size_t j = 0; j < i; ++j) {
      if (out[j] == j && equivalent(factors[i].module,factors[j].module,limits)) {
        label = j;
        break;
      }
    }
    out.push_back(label);
  }
  return out;
}
} // namespace impl

// The zero module is an empty sum, not an indecomposable.
inline bool indecomposable(const GridModule& g, Limits limits = {}) {
  std::size_t probes = 0;
  return impl::size(g,limits) && !impl::splitter(g,limits,probes);
}

// Check direct sum and both directions of every arrow without computing
// End(M). A square block matrix with a right inverse is invertible.
inline bool verify_split(const GridModule& a, std::span<const Summand> factors, Limits limits = {}) {
  impl::size(a,limits);
  auto remaining = a.dimensions;
  auto total = impl::zero(a,a);
  try {
    for (const auto& term : factors) {
      const auto& b = term.module;
      impl::same_shape(a,b);
      if (!impl::size(b,limits) || !impl::natural(b,a,term.inclusion) || !impl::natural(a,b,term.retraction))
        return false;
      for (std::size_t j = 0; j < b.dimensions.size(); ++j) {
        if (b.dimensions[j] > remaining[j]) return false;
        remaining[j] -= b.dimensions[j];
      }
      impl::add(total,impl::compose(term.inclusion,term.retraction));
    }
  } catch (const std::invalid_argument&) {
    return false;
  }
  return total == impl::identity(a) && std::all_of(remaining.begin(),remaining.end(),[](auto x){ return !x; });
}

inline Decomposition decompose(const GridModule& a, Limits limits = {}) {
  Decomposition result;
  const auto size = impl::size(a,limits);
  if (!size) return result;
  std::vector<Summand> pending;
  pending.push_back({a,impl::identity(a),impl::identity(a)});
  while (!pending.empty()) {
    auto parent = std::move(pending.back());
    pending.pop_back();
    auto f = impl::splitter(parent.module,limits,result.probes);
    if (!f) {
      result.factors.push_back(std::move(parent));
      continue;
    }
    // Simultaneous pieces store full maps back to the original module.
    auto cost = size;
    impl::room(cost,a.dimensions.size(),limits.basis_storage);
    cost += a.dimensions.size();
    impl::product(result.factors.size()+pending.size()+2,cost,limits.basis_storage);
    auto [a1,a2] = impl::fitting(parent,std::move(*f));
    pending.push_back(std::move(a2));
    pending.push_back(std::move(a1));
  }
  if (!verify_split(a,result.factors,limits)) throw std::logic_error("grid: failed basis reconstruction");
  result.class_of = impl::labels(result.factors,limits);
  return result;
}

// Includes an exact indecomposability test and multiplicity grouping.
// Resource exhaustion propagates as an exception, never a proof.
inline bool verify(const GridModule& a, const Decomposition& result, Limits limits = {}) {
  if (!verify_split(a,result.factors,limits)) return false;
  std::size_t probes = 0;
  for (const auto& factor : result.factors)
    if (impl::splitter(factor.module,limits,probes)) return false;
  return result.class_of == impl::labels(result.factors,limits);
}
} // namespace morphe::topology::grid
