// Homology with chosen cycle representatives and exact induced simplicial
// maps. Distinct vertices may map to the same vertex. A degenerate simplex
// maps to zero in its original degree over F2.
#pragma once

#include <morphe/topology/filtered_morse.hpp>
#include <morphe/topology/zigzag.hpp>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology::zigzag {

class Homology {
  SimplicialComplex complex_;
  std::size_t degree_;
  Columns cycles_;
  detail::Echelon decoder_;

  // Simplicial incidences are +/-1. The existing checked construction
  // validates every simplex and face before reduction.
  static Column support(const algebra::Vector& boundary) {
    Column result;
    for (const auto& e : boundary)
      result.push_back(e.index);
    return result;
  }

public:
  Homology(SimplicialComplex complex, std::size_t degree)
      : complex_(std::move(complex)), degree_(degree), decoder_(complex_.count(degree)) {
    const auto& k = complex_;
    detail::require(k.count(0) == k.vertices, "zigzag: inconsistent vertex table");
    const auto f = lower_star_filtration(k, Column(k.vertices));
    const auto chains = filtered_detail::checked_complex(k, f);
    if (degree >= chains.n.size()) return;
    // Boundaries have zero coordinates in the quotient.
    if (degree + 1 < chains.n.size())
      for (const auto& b : chains.boundary[degree + 1].columns)
        decoder_.span(support(b));
    detail::Echelon differential(degree ? chains.n[degree - 1] : 0);
    for (std::size_t j = 0; j < chains.n[degree]; ++j) {
      Column z{j};
      if (degree && differential.insert(support(chains.boundary[degree].columns[j]), z)) continue;
      Column label{cycles_.size()};
      if (decoder_.insert(z, label)) cycles_.push_back(std::move(z));
    }
  }

  const SimplicialComplex& complex() const { return complex_; }
  std::size_t degree() const { return degree_; }
  std::size_t dimension() const { return cycles_.size(); }
  const Columns& basis() const { return cycles_; }

  // The input is a sparse set of simplex indices of this degree. Reject
  // noncycles and identify cycles differing by a boundary.
  Column coordinates(const Column& chain) const {
    detail::require(detail::valid(chain, complex_.count(degree_)), "zigzag: invalid chain");
    return decoder_.coordinates(chain);
  }

  Column cycle(const Column& coefficients) const {
    detail::require(detail::valid(coefficients, dimension()), "zigzag: invalid homology coordinates");
    Column result;
    for (auto j : coefficients)
      detail::add(result, cycles_[j]);
    return result;
  }
};

using VertexMap = std::vector<std::size_t>; // ordered by source vertex, repetitions allowed

inline Map induced(const Homology& source, const Homology& target, std::span<const std::size_t> vertices) {
  const auto& k = source.complex();
  const auto& l = target.complex();
  detail::require(source.degree() == target.degree(), "zigzag: different homology degrees");
  detail::require(vertices.size() == k.vertices, "zigzag: one target per source vertex required");
  for (auto v : vertices)
    detail::require(v < l.vertices, "zigzag: missing target vertex");
  Map chain_map{l.count(target.degree()), {}};
  for (std::size_t d = 0; d < k.simplices.size(); ++d) {
    for (const auto& simplex : k.simplices[d]) {
      Simplex image;
      for (auto v : simplex)
        image.push_back(vertices[v]);
      std::sort(image.begin(), image.end());
      image.erase(std::unique(image.begin(), image.end()), image.end());
      const auto index = l.find(image);
      detail::require(index != std::numeric_limits<std::size_t>::max(), "zigzag: vertex assignment is not simplicial");
      if (d == source.degree()) chain_map.columns.push_back(image.size() == simplex.size() ? Column{index} : Column{});
    }
  }
  Map result{target.dimension(), {}};
  for (const auto& cycle : source.basis())
    result.columns.push_back(target.coordinates(detail::image(chain_map, cycle)));
  return result;
}

inline Map inclusion(const Homology& source, const Homology& target) {
  VertexMap identity(source.complex().vertices);
  std::iota(identity.begin(), identity.end(), std::size_t{0});
  return induced(source, target, identity);
}

struct SimplicialArrow {
  Direction direction = Direction::forward;
  std::optional<VertexMap> vertices; // absent means literal inclusion by local vertex index
};

struct HomologyPath {
  Path path;
  std::vector<Homology> spaces;

  Column cycle(const Interval& bar, std::size_t t) const { return spaces.at(t).cycle(bar.at(t)); }
};

inline HomologyPath homology_path(std::span<const SimplicialComplex> complexes, std::span<const SimplicialArrow> arrows,
                                  std::size_t degree) {
  detail::require(!complexes.empty() && arrows.size() == complexes.size() - 1,
                  "zigzag: one arrow per pair of complexes required");
  HomologyPath h;
  h.spaces.reserve(complexes.size());
  for (const auto& k : complexes) {
    h.spaces.emplace_back(k, degree);
    h.path.dimensions.push_back(h.spaces.back().dimension());
  }
  for (std::size_t i = 0; i < arrows.size(); ++i) {
    const auto& a = arrows[i];
    detail::require(a.direction == Direction::forward || a.direction == Direction::backward, "zigzag: invalid direction");
    const bool forward = a.direction == Direction::forward;
    const auto& source = h.spaces[forward ? i : i + 1];
    const auto& target = h.spaces[forward ? i + 1 : i];
    h.path.arrows.push_back({a.direction, a.vertices ? induced(source, target, *a.vertices) : inclusion(source, target)});
  }
  return h;
}

namespace detail {
using Faces = std::set<Simplex>; // all nonempty faces on persistent vertex IDs

struct Labelled {
  SimplicialComplex complex;
  Column labels; // local index -> persistent ID
};

// Compact an already face-closed family without re-expanding the facets.
// A gap in global labels never introduces an isolated vertex.
inline Labelled compress(const Faces& faces) {
  Labelled out;
  std::map<std::size_t, std::size_t> local;
  for (const auto& s : faces)
    if (s.size() == 1) {
      local.emplace(s.front(), out.labels.size());
      out.labels.push_back(s.front());
    }
  auto& k = out.complex;
  k.vertices = out.labels.size();
  k.simplices.resize(1);
  for (const auto& s : faces) {
    require(!s.empty(), "zigzag: empty face");
    Simplex q;
    for (auto v : s)
      q.push_back(local.at(v));
    if (k.simplices.size() < q.size()) k.simplices.resize(q.size());
    k.simplices[q.size() - 1].push_back(std::move(q));
  }
  return out;
}

inline VertexMap relabel(const Column& source, const Column& target) {
  VertexMap vertices;
  for (auto id : source) {
    const auto p = std::lower_bound(target.begin(), target.end(), id);
    require(p != target.end() && *p == id, "zigzag: vertex absent from target");
    vertices.push_back(static_cast<std::size_t>(p - target.begin()));
  }
  return vertices;
}

inline Faces closure(std::vector<Simplex> generators) {
  std::map<std::size_t, std::size_t> local;
  for (const auto& s : generators) {
    require(!s.empty(), "zigzag: use an empty generator list for an empty snapshot");
    for (auto v : s)
      local.try_emplace(v, 0);
  }
  Column labels;
  for (auto& [v, i] : local) {
    i = labels.size();
    labels.push_back(v);
  }
  for (auto& s : generators)
    for (auto& v : s)
      v = local.at(v);
  const auto k = SimplicialComplex::from_facets(std::move(generators));
  Faces faces;
  for (const auto& level : k.simplices)
    for (auto s : level) {
      for (auto& v : s)
        v = labels[v];
      faces.insert(std::move(s));
    }
  return faces;
}
} // namespace detail

enum class Bridge { unite, intersect };
using Snapshot = std::vector<Simplex>; // generators on arbitrary stable vertex IDs

struct Sequence {
  std::vector<SimplicialComplex> complexes;
  std::vector<SimplicialArrow> arrows;
  std::vector<Column> labels;

  HomologyPath homology(std::size_t degree) const { return homology_path(complexes, arrows, degree); }

  // Convert the local k-simplex support of a chain back to global vertex IDs.
  std::vector<Simplex> global(std::size_t t, std::size_t k, const Column& chain) const {
    detail::require(detail::valid(chain, complexes.at(t).count(k)), "zigzag: invalid local chain");
    std::vector<Simplex> result;
    for (auto i : chain) {
      auto s = complexes.at(t).simplices.at(k).at(i);
      for (auto& v : s)
        v = labels.at(t).at(v);
      result.push_back(std::move(s));
    }
    return result;
  }
};

// Even vertices are observations. The odd vertices contain their pairwise
// unions (-> <-) or intersections (<- ->), computed after face closure.
inline Sequence bridge(std::span<const Snapshot> snapshots, Bridge kind) {
  detail::require(!snapshots.empty(), "zigzag: missing snapshots");
  detail::require(kind == Bridge::unite || kind == Bridge::intersect, "zigzag: invalid bridge policy");
  Sequence sequence;
  const auto append = [&](const detail::Faces& faces, Direction direction) {
    auto node = detail::compress(faces);
    if (!sequence.labels.empty()) {
      const auto& previous = sequence.labels.back();
      sequence.arrows.push_back({direction, direction == Direction::forward ? detail::relabel(previous, node.labels)
                                                                            : detail::relabel(node.labels, previous)});
    }
    sequence.complexes.push_back(std::move(node.complex));
    sequence.labels.push_back(std::move(node.labels));
  };
  const bool unite = kind == Bridge::unite;
  auto previous = detail::closure(snapshots.front());
  append(previous, Direction::forward);
  for (std::size_t i = 1; i < snapshots.size(); ++i) {
    auto current = detail::closure(snapshots[i]);
    detail::Faces between;
    if (unite)
      std::set_union(previous.begin(), previous.end(), current.begin(), current.end(),
                     std::inserter(between, between.end()));
    else
      std::set_intersection(previous.begin(), previous.end(), current.begin(), current.end(),
                            std::inserter(between, between.end()));
    append(between, unite ? Direction::forward : Direction::backward);
    append(current, unite ? Direction::backward : Direction::forward);
    previous = std::move(current);
  }
  return sequence;
}

} // namespace morphe::topology::zigzag
