// Exact natural transformations of finite commutative grids over F2.
// The input module and sparse map conventions are those of bifiltration.hpp.
#pragma once

#include <morphe/topology/bifiltration.hpp>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology::grid {

using zigzag::Column;
using zigzag::Columns;
using zigzag::Grade;
using zigzag::GridModule;
using zigzag::Map;

struct Morphism {
  std::vector<Map> at; // one component per grade, x + width*y
  bool operator==(const Morphism&) const = default;
};

struct Limits {
  std::size_t linear_size = 32768;      // grades, scalar variables or equations in one solve
  std::size_t basis_storage = 2000000;  // conservative units per materialized Hom basis
  std::size_t probes = 200000;          // fixed/killed vector tests in one decomposition
  std::size_t intervals = 4096;         // candidate supports for a full signed diagram
};

namespace impl {
namespace z = zigzag::detail;
using z::require;

inline void room(std::size_t used, std::size_t extra, std::size_t limit) {
  if (used > limit || extra > limit-used) throw std::length_error("grid: resource limit exceeded");
}

inline std::size_t product(std::size_t a, std::size_t b, std::size_t limit) {
  if (a && b > limit/a) throw std::length_error("grid: product exceeds resource limit");
  return a*b;
}

inline std::size_t size(const GridModule& g, const Limits& limits) {
  zigzag::validate(g);
  room(0,g.dimensions.size(),limits.linear_size);
  std::size_t n = 0;
  for (auto d : g.dimensions) {
    room(n,d,limits.linear_size);
    n += d;
  }
  return n;
}

inline void same_shape(const GridModule& a, const GridModule& b) {
  require(a.width == b.width && a.height == b.height, "grid: grid shapes differ");
}

inline void arrows(const GridModule& g, auto visit) {
  for (std::size_t i = 0; i < g.dimensions.size(); ++i) {
    Grade p{i%g.width, i/g.width};
    if (p.x+1 < g.width) visit(i,i+1,p,true,g.right(p));
    if (p.y+1 < g.height) visit(i,i+g.width,p,false,g.up(p));
  }
}

inline Map zero_map(std::size_t source, std::size_t target) { return {target,Columns(source)}; }

inline Morphism zero(const GridModule& a, const GridModule& b) {
  Morphism f;
  for (std::size_t i = 0; i < a.dimensions.size(); ++i)
    f.at.push_back(zero_map(a.dimensions[i], b.dimensions[i]));
  return f;
}

inline Morphism identity(const GridModule& a) {
  Morphism f;
  for (auto d : a.dimensions) f.at.push_back(z::identity(d));
  return f;
}

inline Morphism compose(const Morphism& after, const Morphism& before) {
  Morphism f;
  for (std::size_t i = 0; i < before.at.size(); ++i)
    f.at.push_back(z::compose(after.at[i], before.at[i]));
  return f;
}

inline void add(Morphism& a, const Morphism& b) {
  for (std::size_t i = 0; i < a.at.size(); ++i)
    for (std::size_t j = 0; j < a.at[i].columns.size(); ++j)
      z::add(a.at[i].columns[j], b.at[i].columns[j]);
}

inline Morphism combination(const std::vector<Morphism>& family, const Column& indices) {
  require(!indices.empty(), "grid: empty witness combination");
  auto f = family[indices.front()];
  for (std::size_t i = 1; i < indices.size(); ++i) add(f,family[indices[i]]);
  return f;
}

inline bool natural(const GridModule& a, const GridModule& b, const Morphism& f) {
  if (f.at.size() != a.dimensions.size()) return false;
  for (std::size_t i = 0; i < f.at.size(); ++i) {
    const auto& m = f.at[i];
    if (m.rows != b.dimensions[i] || m.columns.size() != a.dimensions[i]) return false;
    for (const auto& v : m.columns)
      if (!z::valid(v,m.rows)) return false;
  }
  bool commutes = true;
  arrows(a,[&](auto i, auto j, Grade p, bool horizontal, const Map& x) {
    const auto& y = horizontal ? b.right(p) : b.up(p);
    if (z::compose(f.at[j],x) != z::compose(y,f.at[i])) commutes = false;
  });
  return commutes;
}

// Kernel and a basis of the image. Independent *original* columns suffice.
inline std::pair<Map,Map> kernel_image(const Map& f) {
  z::Echelon basis(f.rows);
  Map k{f.columns.size(),{}}, im{f.rows,{}};
  for (std::size_t j = 0; j < f.columns.size(); ++j) {
    Column label{j};
    if (!basis.insert(f.columns[j],label)) k.columns.push_back(std::move(label));
    else im.columns.push_back(f.columns[j]);
  }
  return {std::move(k), std::move(im)};
}

inline Map inverse(const Map& f) {
  require(f.rows == f.columns.size(), "grid: expected square map");
  z::Echelon basis(f.rows);
  for (std::size_t j = 0; j < f.rows; ++j) {
    Column label{j};
    require(basis.insert(f.columns[j],label), "grid: singular basis");
  }
  Map inverse{f.rows,{}};
  for (std::size_t j = 0; j < f.rows; ++j)
    inverse.columns.push_back(basis.coordinates({j}));
  return inverse;
}

inline Column concatenate(Column a, std::size_t offset, const Column& b) {
  for (auto x : b) a.push_back(offset+x);
  return a;
}

inline Map direct_sum(Map a, const Map& b) {
  for (const auto& x : b.columns) a.columns.push_back(concatenate({},a.rows,x));
  a.rows += b.rows;
  return a;
}
} // namespace impl

inline bool natural(const GridModule& source, const GridModule& target, const Morphism& f) {
  zigzag::validate(source);
  zigzag::validate(target);
  impl::same_shape(source,target);
  return impl::natural(source,target,f);
}

inline GridModule direct_sum(GridModule a, const GridModule& b, Limits limits = {}) {
  impl::same_shape(a,b);
  impl::room(impl::size(a,limits),impl::size(b,limits),limits.linear_size);
  for (std::size_t i = 0; i < a.dimensions.size(); ++i) a.dimensions[i] += b.dimensions[i];
  for (std::size_t i = 0; i < a.horizontal.size(); ++i)
    a.horizontal[i] = impl::direct_sum(std::move(a.horizontal[i]),b.horizontal[i]);
  for (std::size_t i = 0; i < a.vertical.size(); ++i)
    a.vertical[i] = impl::direct_sum(std::move(a.vertical[i]),b.vertical[i]);
  return a;
}

// For every arrow i -> j impose B_ij F_i = F_j A_ij. Unknowns at vertex i
// are laid out column first, so an increasing support decodes directly.
inline std::vector<Morphism> hom(const GridModule& a, const GridModule& b, Limits limits = {}) {
  impl::same_shape(a,b);
  const auto total = impl::size(a,limits);
  impl::size(b,limits);
  Column offsets{0};
  for (std::size_t i = 0; i < a.dimensions.size(); ++i) {
    auto n = impl::product(a.dimensions[i],b.dimensions[i],limits.linear_size);
    impl::room(offsets.back(),n,limits.linear_size);
    offsets.push_back(offsets.back()+n);
  }
  const auto vars = offsets.back();
  if (!vars) return {};
  Map system{0, Columns(vars)};
  std::size_t nonzeros = 0;
  auto coefficient = [&](std::size_t u, std::size_t eq) {
    impl::room(nonzeros,1,limits.basis_storage);
    ++nonzeros;
    system.columns[u].push_back(eq);
  };
  impl::arrows(a,[&](auto i, auto j, Grade p, bool horizontal, const Map& x) {
    const auto& y = horizontal ? b.right(p) : b.up(p);
    auto m = impl::product(a.dimensions[i],b.dimensions[j],limits.linear_size);
    impl::room(system.rows,m,limits.linear_size);
    for (std::size_t col = 0; col < a.dimensions[i]; ++col) {
      const auto base = system.rows + col*y.rows;
      for (std::size_t k = 0; k < y.columns.size(); ++k)
        for (auto row : y.columns[k]) coefficient(offsets[i] + col*y.columns.size() + k, base+row);
      for (auto k : x.columns[col])
        for (std::size_t row = 0; row < y.rows; ++row)
          coefficient(offsets[j] + k*y.rows + row, base+row);
    }
    system.rows += m;
  });

  std::vector<Morphism> result;
  impl::z::Echelon equations(system.rows);
  for (std::size_t u = 0; u < vars; ++u) {
    Column relation{u};
    if (equations.insert(std::move(system.columns[u]),relation)) continue;
    auto cost = a.dimensions.size();
    for (auto n : {total,vars}) {
      impl::room(cost,n,limits.basis_storage);
      cost += n;
    }
    impl::product(result.size()+1,cost,limits.basis_storage);
    auto f = impl::zero(a,b);
    for (auto k : relation) {
      auto i = std::size_t(std::upper_bound(offsets.begin(),offsets.end(),k)-offsets.begin()-1);
      auto d = b.dimensions[i], local = k-offsets[i];
      f.at[i].columns[local/d].push_back(local%d);
    }
    result.push_back(std::move(f));
  }
  return result;
}
} // namespace morphe::topology::grid
