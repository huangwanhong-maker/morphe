// Filtration-preserving discrete Morse contractions over Z. The homotopy solves
// a triangular incidence system instead of enumerating individual gradient paths.
#pragma once

#include <morphe/arithmetic/modular.hpp>
#include <morphe/topology/discrete_morse.hpp>
#include <morphe/topology/persistence.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology {

struct MorseContraction {
  algebra::ChainComplex reduced;
  // Indexed by dimension, then by critical index in that dimension.
  std::vector<std::vector<std::size_t>> critical, stages;
  // I : M -> C, P : C -> M and H : C_d -> C_{d+1} satisfy
  // PI = 1, IP = 1 - dH - Hd. All three maps preserve every sublevel.
  std::vector<algebra::SparseMatrix> inclusion, projection, homotopy;
};

inline Filtration lower_star_filtration(const SimplicialComplex& k, std::span<const std::size_t> values) {
  if (values.size() != k.vertices) throw std::invalid_argument("expected one filtration value per vertex");
  Filtration f;
  if (k.dimension() >= 3) f.higher.resize(k.dimension() - 2);
  for (std::size_t d = 0; d < k.simplices.size(); ++d) {
    auto& level = d == 0 ? f.vertex : d == 1 ? f.edge : d == 2 ? f.face : f.higher[d-3];
    for (const auto& simplex : k.simplices[d]) {
      std::size_t t = 0;
      for (auto v : simplex) {
        if (v >= k.vertices) throw std::invalid_argument("invalid simplex vertex");
        t = std::max(t, values[v]);
      }
      level.push_back(t);
    }
  }
  return f;
}

namespace filtered_detail {
using algebra::Chain;
using algebra::ChainComplex;
using algebra::SparseMatrix;
using arithmetic::Integer;
using arithmetic::Residue;
inline constexpr auto none = DiscreteMorseField::kUnmatched;

// Validate the sorted face tables before constructing sparse incidences.
inline ChainComplex checked_complex(const SimplicialComplex& k, const Filtration& f) {
  if (k.vertices != k.count(0) || f.vertex.size() != k.vertices ||
      f.edge.size() != k.count(1) || f.face.size() != k.count(2) ||
      f.higher.size() != (k.dimension() >= 3 ? k.dimension()-2 : 0))
    throw std::invalid_argument("filtration does not fit the complex");
  for (std::size_t d = 0; d < k.simplices.size(); ++d) {
    if (d >= 3 && f.higher[d-3].size() != k.count(d))
      throw std::invalid_argument("filtration does not fit higher cells");
    const auto& level = k.simplices[d];
    for (std::size_t j = 0; j < level.size(); ++j) {
      const auto& s = level[j];
      if (s.size() != d+1 || s.back() >= k.vertices || (j && !(level[j-1] < s)) ||
          !std::is_sorted(s.begin(),s.end()) || std::adjacent_find(s.begin(),s.end()) != s.end())
        throw std::invalid_argument("invalid simplex table");
    }
  }
  auto c = k.chain_complex();
  for (std::size_t d = 1; d < c.n.size(); ++d)
    for (std::size_t j = 0; j < c.n[d]; ++j) {
      const auto& col = c.boundary[d].columns[j];
      if (col.size() != d+1) throw std::invalid_argument("missing simplex face");
      for (const auto& e : col)
        if (e.index >= c.n[d-1] || f.stage(d-1,e.index) > f.stage(d,j))
          throw std::invalid_argument("missing face or face born after its coface");
    }
  return c;
}

// In each adjacent pair of dimensions, maintain the number of still
// available facets of the same grade. Match a unique remaining facet when
// possible, otherwise freeze one facet as critical. Along any alternating
// path the grade drops, or the next matched facet was processed earlier.
inline DiscreteMorseField match(const ChainComplex& c, const Filtration& f) {
  DiscreteMorseField v;
  for (auto n : c.n) {
    v.pair_up.emplace_back(n,none);
    v.pair_down.emplace_back(n,none);
  }
  for (std::size_t d = 0; d+1 < c.n.size(); ++d) {
    std::vector<std::vector<std::size_t>> cofaces(c.n[d]);
    std::vector<bool> available(c.n[d]);
    std::vector<std::size_t> count(c.n[d+1]);
    std::deque<std::size_t> ready;
    for (std::size_t a = 0; a < c.n[d]; ++a) available[a] = v.pair_down[d][a] == none;
    const auto& columns = c.boundary[d+1].columns;
    for (std::size_t b = 0; b < columns.size(); ++b) {
      for (const auto& e : columns[b])
        if (available[e.index] && f.stage(d,e.index) == f.stage(d+1,b)) {
          cofaces[e.index].push_back(b);
          ++count[b];
        }
      if (count[b] == 1) ready.push_back(b);
    }
    const auto retire = [&](std::size_t a) {
      available[a] = false;
      for (auto b : cofaces[a]) if (--count[b] == 1) ready.push_back(b);
    };
    for (std::size_t next = 0;;) {
      while (!ready.empty()) {
        const auto b = ready.front();
        ready.pop_front();
        if (count[b] != 1) continue;
        for (const auto& e : columns[b])
          if (available[e.index] && f.stage(d,e.index) == f.stage(d+1,b)) {
            v.pair_up[d][e.index] = b;
            v.pair_down[d+1][b] = e.index;
            retire(e.index);
            break;
          }
      }
      while (next < available.size() && !available[next]) ++next;
      if (next == available.size()) break;
      retire(next++);
    }
  }
  return v;
}

// For a matched a -> b force H(db) = b. The other matched facets of b
// must have been solved first. Kahn's algorithm also detects every V-cycle.
inline SparseMatrix homotopy(const ChainComplex& c, const Filtration& f,
                             const DiscreteMorseField& v, std::size_t d) {
  SparseMatrix h(d+1 < c.n.size() ? c.n[d+1] : 0, c.n[d]);
  std::vector<std::size_t> waiting(c.n[d]);
  std::vector<std::vector<std::size_t>> uses(c.n[d]);
  std::deque<std::size_t> ready;
  std::size_t unsolved = 0;
  for (std::size_t a = 0; a < c.n[d]; ++a) {
    const auto b = v.pair_up[d][a], t = v.pair_down[d][a];
    if (t != none && (!d || t >= c.n[d-1] || v.pair_up[d-1][t] != a || b != none))
      throw std::invalid_argument("inconsistent downward Morse pair");
    if (b == none) continue;
    if (d+1 == c.n.size() || b >= c.n[d+1] || v.pair_down[d+1][b] != a ||
        f.stage(d,a) != f.stage(d+1,b))
      throw std::invalid_argument("inconsistent or cross-grade Morse pair");
    const auto& db = c.boundary[d+1].columns[b];
    if (algebra::coefficient(db,a).is_zero()) throw std::invalid_argument("nonincident Morse pair");
    for (const auto& e : db) if (e.index != a && v.pair_up[d][e.index] != none) {
      uses[e.index].push_back(a);
      ++waiting[a];
    }
    if (!waiting[a]) ready.push_back(a);
    ++unsolved;
  }
  while (!ready.empty()) {
    const auto a = ready.front();
    ready.pop_front();
    const auto b = v.pair_up[d][a];
    const auto& db = c.boundary[d+1].columns[b];
    const auto sign = algebra::coefficient(db,a); // simplicial incidence, always ±1
    auto& x = h.columns[a];
    x = {{b,sign}};
    for (const auto& e : db) if (e.index != a && !h.columns[e.index].empty())
      x = algebra::axpy(x,-sign*e.value,h.columns[e.index]);
    for (auto y : uses[a]) if (--waiting[y] == 0) ready.push_back(y);
    --unsolved;
  }
  if (unsolved) throw std::invalid_argument("cyclic Morse matching");
  return h;
}

inline MorseContraction contract(const ChainComplex& c, const Filtration& f, const DiscreteMorseField& v) {
  const auto nd = c.n.size();
  if (v.pair_up.size() != nd || v.pair_down.size() != nd)
    throw std::invalid_argument("Morse field dimension mismatch");
  for (std::size_t d = 0; d < nd; ++d)
    if (v.pair_up[d].size() != c.n[d] || v.pair_down[d].size() != c.n[d])
      throw std::invalid_argument("Morse field cell count mismatch");

  MorseContraction m;
  m.critical = v.critical_cells();
  m.stages.resize(nd);
  m.reduced.boundary.resize(nd);
  for (std::size_t d = 0; d < nd; ++d) {
    const auto n = c.n[d], r = m.critical[d].size();
    m.reduced.n.push_back(r);
    const auto& h = m.homotopy.emplace_back(homotopy(c,f,v,d));
    auto& p = m.projection.emplace_back(r,n);
    auto& i = m.inclusion.emplace_back(n,r);
    std::vector<std::size_t> index(n,none);
    for (std::size_t j = 0; j < r; ++j) {
      const auto a = m.critical[d][j];
      index[a] = j;
      m.stages[d].push_back(f.stage(d,a));
      // I = (1-Hd) restricted to critical cells.
      i.columns[j] = {{a,1}};
      if (d) i.columns[j] = algebra::axpy(i.columns[j], -1,
          m.homotopy[d-1].apply(c.boundary[d].columns[a]));
    }
    // P = critical coordinates of (1-dH).
    for (std::size_t a = 0; a < n; ++a) {
      if (index[a] != none) p.columns[a] = {{index[a],1}};
      else if (!h.columns[a].empty())
        for (const auto& e : c.boundary[d+1].apply(h.columns[a]))
          if (index[e.index] != none) p.columns[a].push_back({index[e.index],-e.value});
    }
    if (d) m.reduced.boundary[d] = m.projection[d-1] * (c.boundary[d] * i);
  }
  m.reduced.validate();
  return m;
}

}  // namespace filtered_detail

inline DiscreteMorseField filtered_matching(const SimplicialComplex& k, const Filtration& f) {
  return filtered_detail::match(filtered_detail::checked_complex(k,f),f);
}

inline MorseContraction filtered_morse(const SimplicialComplex& k, const Filtration& f,
                                       const DiscreteMorseField& field) {
  return filtered_detail::contract(filtered_detail::checked_complex(k,f),f,field);
}

inline MorseContraction filtered_morse(const SimplicialComplex& k, const Filtration& f) {
  const auto c = filtered_detail::checked_complex(k,f);
  return filtered_detail::contract(c,f,filtered_detail::match(c,f));
}

struct CertifiedInterval {
  PersistenceInterval interval;
  // In the original, dimension-local simplex bases, with residues in [0,p).
  // The cocycle is closed when restricted to any stage before death.
  algebra::Chain cycle, cocycle, filling;
};

struct MorsePersistence {
  std::uint64_t prime;
  std::vector<CertifiedInterval> classes;

  PersistenceDiagram diagram() const {
    PersistenceDiagram result;
    for (const auto& bar : classes) result.intervals.push_back(bar.interval);
    return result;
  }
};

namespace filtered_detail {
using Column = std::map<std::size_t,Residue>;
inline void accumulate(Column& x, Residue c, const Column& y, Residue p) {
  for (const auto& [i,b] : y) {
    auto& a = x[i];
    a = arithmetic::mod_add(a, arithmetic::mod_mul(c,b,p), p);
    if (!a) x.erase(i);
  }
}
inline Integer integer(Residue x) { return Integer(static_cast<unsigned long long>(x)); }

// Compute canonical residues after multiplication by an integer matrix.
inline Chain lift(const SparseMatrix& i, const Column& x, std::span<const CellId> cells, Residue p) {
  Column out;
  for (const auto& [j,c] : x)
    for (const auto& e : i.columns.at(cells[j].idx)) {
      auto& a = out[e.index];
      a = arithmetic::mod_add(a, arithmetic::mod_mul(c,arithmetic::residue(e.value,p),p),p);
    }
  Chain result;
  for (const auto& [j,a] : out) if (a) result.push_back({j,integer(a)});
  return result;
}
}  // namespace filtered_detail

// Global column reduction d V = R. Replace positive columns V_i killed by j
// with R_j, keeping a filtration-triangular basis U. The row i of U^{-1}
// is dual to that generator and annihilates boundaries before j.
inline MorsePersistence morse_persistence(const MorseContraction& m, std::uint64_t prime = 2) {
  using namespace filtered_detail;
  if (prime > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()) ||
      !arithmetic::is_prime(prime))
    throw std::invalid_argument("expected a prime below 2^63");
  m.reduced.validate();
  MorsePersistence result{prime,{}};
  auto position = m.critical;
  std::vector<CellId> cells;
  for (std::size_t d = 0; d < m.reduced.n.size(); ++d) {
    if (m.critical.at(d).size() != m.reduced.n[d] || m.stages.at(d).size() != m.reduced.n[d])
      throw std::invalid_argument("invalid critical cell metadata");
    for (std::size_t j = 0; j < m.reduced.n[d]; ++j) cells.push_back({d,j});
  }
  const auto stage = [&](CellId cell) { return m.stages[cell.dim][cell.idx]; };
  std::sort(cells.begin(),cells.end(),[&](CellId a, CellId b) {
    return stage(a) != stage(b) ? stage(a) < stage(b) : a < b;
  });
  const auto n = cells.size();
  for (std::size_t j = 0; j < n; ++j) position[cells[j].dim][cells[j].idx] = j;
  std::vector<Column> r(n), v(n);
  std::vector<std::size_t> owner(n,none);
  for (std::size_t j = 0; j < n; ++j) {
    const auto [d,k] = cells[j];
    v[j][j] = 1;
    if (!d) continue;
    for (const auto& e : m.reduced.boundary[d].columns[k]) {
      const auto i = position[d-1][e.index];
      if (i >= j) throw std::invalid_argument("unfiltered reduced boundary");
      if (auto a = arithmetic::residue(e.value,prime)) r[j][i] = a;
    }
    while (!r[j].empty()) {
      const auto [i,a] = *r[j].rbegin();
      if (owner[i] == none) {
        owner[i] = j;
        // Unit pivot. Scale the corresponding filling by the same amount.
        const auto inverse = arithmetic::mod_inverse(a,prime);
        for (auto* col : {&r[j],&v[j]})
          for (auto& entry : *col) entry.second = arithmetic::mod_mul(entry.second,inverse,prime);
        break;
      }
      accumulate(r[j],prime-a,r[owner[i]],prime);
      accumulate(v[j],prime-a,v[owner[i]],prime);
    }
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!r[i].empty()) continue;
    const auto death = owner[i];
    if (death != none && stage(cells[i]) == stage(cells[death])) continue;
    const auto [d,k] = cells[i];
    CertifiedInterval bar;
    bar.interval = {d,stage(cells[i]),m.critical[d][k],std::nullopt,std::nullopt};
    if (death != none) {
      bar.interval.death = stage(cells[death]);
      bar.interval.killer = m.critical[d+1][cells[death].idx];
      bar.filling = lift(m.inclusion.at(d+1),v[death],cells,prime);
    }
    const auto basis = [&](std::size_t j) -> const Column& {
      return owner[j] == none ? v[j] : r[owner[j]];
    };
    bar.cycle = lift(m.inclusion.at(d),basis(i),cells,prime);
    std::vector<Residue> dual(n);
    dual[i] = 1;
    // U is upper triangular. Its diagonal is one on all positive cells.
    for (std::size_t j = i+1; j < n; ++j) if (cells[j].dim == d) {
      Residue a = 0;
      for (const auto& [l,u] : basis(j)) if (l < j)
        a = arithmetic::mod_sub(a,arithmetic::mod_mul(dual[l],u,prime),prime);
      if (a) dual[j] = arithmetic::mod_mul(a,arithmetic::mod_inverse(basis(j).at(j),prime),prime);
    }
    const auto& projection = m.projection.at(d);
    for (std::size_t a = 0; a < projection.cols(); ++a) {
      Residue value = 0;
      for (const auto& e : projection.columns[a])
        value = arithmetic::mod_add(value,arithmetic::mod_mul(
          dual[position[d].at(e.index)],arithmetic::residue(e.value,prime),prime),prime);
      if (value) bar.cocycle.push_back({a,integer(value)});
    }
    result.classes.push_back(std::move(bar));
  }
  std::stable_sort(result.classes.begin(),result.classes.end(),[](const auto& a,const auto& b) {
    const auto& x = a.interval;
    const auto& y = b.interval;
    if (x.dimension != y.dimension) return x.dimension < y.dimension;
    if (x.birth != y.birth) return x.birth < y.birth;
    return x.death && (!y.death || *x.death < *y.death);
  });
  return result;
}
}  // namespace morphe::topology
