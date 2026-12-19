// A local, inspectable obstruction to interval decomposability. Three
// images, or three kernels, at one grade must obey distributivity when
// they are all coordinate subspaces in a common interval basis.
#pragma once

#include <morphe/topology/grid_morphisms.hpp>
#include <array>
#include <optional>

namespace morphe::topology::grid {

enum class Spaces { incoming_images, outgoing_kernels };

struct Fan {
  Grade center;
  std::array<Grade,3> leaves;
  Spaces type = Spaces::incoming_images;
};

struct Obstruction {
  // a = b + c lies in A intersect (B+C). The functional separates it
  // from (A intersect B) + (A intersect C).
  Column a,b,c,functional;
};

namespace impl {
inline std::array<Map,3> spaces(const GridModule& g, const Fan& fan, Limits limits) {
  size(g,limits);
  g.index(fan.center);
  std::array<Map,3> result;
  for (std::size_t i = 0; i < 3; ++i) {
    auto p = fan.leaves[i], q = fan.center;
    g.index(p);
    if (fan.type == Spaces::incoming_images) {
      require(z::precedes(p,q), "grid: expected incoming source");
      result[i] = z::transport(g,p,q);
    } else {
      require(fan.type == Spaces::outgoing_kernels && z::precedes(q,p), "grid: expected outgoing target");
      result[i] = kernel_image(z::transport(g,q,p)).first;
    }
  }
  return result;
}

inline Map join(Map a, const Map& b) {
  a.columns.insert(a.columns.end(),b.columns.begin(),b.columns.end());
  return a;
}

inline Column slice(const Map& a, const Column& v, std::size_t offset) {
  Column x;
  for (auto j : v)
    if (j >= offset && j-offset < a.columns.size()) z::add(x,a.columns[j-offset]);
  return x;
}

inline Map intersection(const Map& a, const Map& b) {
  Map common{a.rows,{}};
  auto [relations,unused] = kernel_image(join(a,b));
  for (const auto& v : relations.columns)
    common.columns.push_back(slice(a,v,0));
  return common;
}

inline bool member(const Map& a, Column x) {
  z::Echelon e(a.rows);
  for (const auto& v : a.columns) e.span(v);
  Column label;
  e.reduce(x,label);
  return x.empty();
}

inline bool dot(const Column& a, const Column& b) {
  bool parity = false;
  for (auto x : a)
    if (std::binary_search(b.begin(),b.end(),x)) parity = !parity;
  return parity;
}
} // namespace impl

inline std::optional<Obstruction> obstruction(const GridModule& g, const Fan& fan, Limits limits = {}) {
  auto [a,b,c] = impl::spaces(g,fan,limits);
  impl::z::Echelon span(a.rows);
  auto subspace = impl::join(impl::intersection(a,b),impl::intersection(a,c));
  for (const auto& x : subspace.columns) span.span(x);
  auto relations = impl::kernel_image(impl::join(impl::join(a,b),c)).first;
  for (const auto& v : relations.columns) {
    auto x = impl::slice(a,v,0);
    Column one{0};
    if (!span.insert(x,one)) continue;
    // Extend the separating linear functional to a full basis, setting
    // it to zero on the extra generators.
    for (std::size_t i = 0; i < a.rows; ++i) span.span({i});
    Column functional;
    for (std::size_t i = 0; i < a.rows; ++i)
      if (!span.coordinates({i}).empty()) functional.push_back(i);
    return Obstruction{std::move(x),impl::slice(b,v,a.columns.size()),
                       impl::slice(c,v,a.columns.size()+b.columns.size()),std::move(functional)};
  }
  return {};
}

inline bool verify(const GridModule& g, const Fan& fan, const Obstruction& w, Limits limits = {}) {
  auto [a,b,c] = impl::spaces(g,fan,limits);
  for (const auto* v : {&w.a,&w.b,&w.c,&w.functional})
    if (!impl::z::valid(*v,a.rows)) return false;
  if (!impl::member(a,w.a) || !impl::member(b,w.b) || !impl::member(c,w.c)) return false;
  auto sum = w.b;
  impl::z::add(sum,w.c);
  if (w.a != sum || !impl::dot(w.functional,w.a)) return false;
  auto subspace = impl::join(impl::intersection(a,b),impl::intersection(a,c));
  for (const auto& v : subspace.columns)
    if (impl::dot(w.functional,v)) return false;
  return true;
}
} // namespace morphe::topology::grid
