// Forman's Discrete Morse Theory on abstract simplicial complexes of arbitrary
// dimension (Forman 1998, "Morse theory for cell complexes", Adv. Math. 134, 90-145;
// Kozlov 2008, Combinatorial Algebraic Topology, ch. 11).
//
// A discrete gradient vector field V on a simplicial complex K partitions the
// simplices into three disjoint classes:
//   - critical simplices (unmatched),
//   - tail simplices alpha matched with a coface beta = V(alpha) of dim(alpha)+1,
//   - head simplices beta matched with a face alpha = V^{-1}(beta).
// V is a valid discrete gradient field iff the directed Hasse-diagram graph (with
// matched arrows reversed alpha -> beta and unmatched arrows beta' -> alpha') is
// acyclic (contains no non-trivial closed V-path).
//
// Main theorem (Forman 1998, Theorem 7.3 & 8.2):
//   The Morse chain complex C_k^Morse = Z^{critical k-cells} with boundary
//     <partial_k^Morse(sigma), tau> = sum_{gamma: sigma -> ... -> tau} m(gamma),
//   summing signed multiplicities over all alternating V-paths from facets of critical
//   k-simplex sigma to critical (k-1)-simplex tau, has exact integer homology
//   canonically isomorphic to H_*(K; Z) in EVERY dimension.
#pragma once

#include <morphe/algebra/chain_complex.hpp>
#include <morphe/arithmetic/integer.hpp>
#include <morphe/topology/simplicial.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology {

struct CellId {
  std::size_t dim = 0;
  std::size_t idx = 0;
  friend bool operator==(const CellId&, const CellId&) = default;
  friend bool operator<(const CellId& a, const CellId& b) {
    return a.dim != b.dim ? a.dim < b.dim : a.idx < b.idx;
  }
};

struct DiscreteMorseField {
  static constexpr std::size_t kUnmatched = std::numeric_limits<std::size_t>::max();
  // pair_up[d][i]   = index j in dim d+1 if (d,i) is matched UP to (d+1,j), else kUnmatched
  // pair_down[d][j] = index i in dim d-1 if (d,j) is matched DOWN to (d-1,i), else kUnmatched
  std::vector<std::vector<std::size_t>> pair_up;
  std::vector<std::vector<std::size_t>> pair_down;

  bool is_critical(std::size_t d, std::size_t i) const {
    return pair_up[d][i] == kUnmatched && pair_down[d][i] == kUnmatched;
  }

  std::vector<std::vector<std::size_t>> critical_cells() const {
    std::vector<std::vector<std::size_t>> crit(pair_up.size());
    for (std::size_t d = 0; d < pair_up.size(); ++d) {
      for (std::size_t i = 0; i < pair_up[d].size(); ++i) {
        if (is_critical(d, i)) crit[d].push_back(i);
      }
    }
    return crit;
  }

  std::vector<std::size_t> critical_counts() const {
    const auto crit = critical_cells();
    std::vector<std::size_t> out(crit.size(), 0);
    for (std::size_t d = 0; d < crit.size(); ++d) out[d] = crit[d].size();
    return out;
  }
};

namespace dm_detail {

// Boundary incidences of simplex (d, idx): list of (face_idx in dim d-1, sign +/-1).
inline std::vector<std::pair<std::size_t, int>> boundary_incidences(
    const SimplicialComplex& K, std::size_t d, std::size_t idx) {
  std::vector<std::pair<std::size_t, int>> out;
  if (d == 0 || d >= K.simplices.size() || idx >= K.simplices[d].size()) return out;
  const Simplex& s = K.simplices[d][idx];
  out.reserve(s.size());
  for (std::size_t drop = 0; drop < s.size(); ++drop) {
    Simplex face;
    face.reserve(s.size() - 1);
    for (std::size_t j = 0; j < s.size(); ++j) {
      if (j != drop) face.push_back(s[j]);
    }
    const std::size_t fi = K.find(face);
    if (fi != SIZE_MAX) out.emplace_back(fi, (drop % 2 == 0) ? 1 : -1);
  }
  return out;
}

}  // namespace dm_detail

// Validate matching consistency AND exact acyclicity of every alternating V-path in every dimension.
inline bool is_valid_discrete_morse(const SimplicialComplex& K, const DiscreteMorseField& V) {
  const std::size_t nd = K.simplices.size();
  if (V.pair_up.size() != nd || V.pair_down.size() != nd) return false;
  for (std::size_t d = 0; d < nd; ++d) {
    if (V.pair_up[d].size() != K.count(d) || V.pair_down[d].size() != K.count(d)) return false;
  }
  for (std::size_t d = 0; d < nd; ++d) {
    for (std::size_t i = 0; i < K.count(d); ++i) {
      const std::size_t up = V.pair_up[d][i];
      const std::size_t dn = V.pair_down[d][i];
      if (up != DiscreteMorseField::kUnmatched && dn != DiscreteMorseField::kUnmatched) return false;
      if (up != DiscreteMorseField::kUnmatched) {
        if (d + 1 >= nd || up >= K.count(d + 1) || V.pair_down[d + 1][up] != i) return false;
      }
      if (dn != DiscreteMorseField::kUnmatched) {
        if (d == 0 || dn >= K.count(d - 1) || V.pair_up[d - 1][dn] != i) return false;
      }
    }
  }
  // Acyclicity check per dimension d: matched d-cells form vertices of the V-path digraph;
  // an edge a -> a' exists if a' is a face of V(a) with a' != a and a' is matched up.
  for (std::size_t d = 0; d + 1 < nd; ++d) {
    const std::size_t n = K.count(d);
    std::vector<std::uint8_t> color(n, 0);  // 0=unvisited, 1=visiting, 2=done
    auto dfs = [&](auto& self, std::size_t a) -> bool {
      color[a] = 1;
      const std::size_t b = V.pair_up[d][a];
      if (b != DiscreteMorseField::kUnmatched) {
        for (const auto& [f, sgn] : dm_detail::boundary_incidences(K, d + 1, b)) {
          (void)sgn;
          if (f == a) continue;
          if (V.pair_up[d][f] == DiscreteMorseField::kUnmatched) continue;
          if (color[f] == 1) return false;  // cycle detected!
          if (color[f] == 0 && !self(self, f)) return false;
        }
      }
      color[a] = 2;
      return true;
    };
    for (std::size_t a = 0; a < n; ++a) {
      if (V.pair_up[d][a] != DiscreteMorseField::kUnmatched && color[a] == 0) {
        if (!dfs(dfs, a)) return false;
      }
    }
  }
  return true;
}

// Build a guaranteed-acyclic discrete Morse gradient field by Robins-Wood-Sheppard /
// King-Knudson-Mramor greedy lower-star / free-coface homotopic expansion from a vertex
// scalar function (or default vertex order when vertex_values is empty).
inline DiscreteMorseField build_discrete_morse(
    const SimplicialComplex& K,
    const std::vector<double>& vertex_values = {}) {
  const std::size_t nd = K.simplices.size();
  DiscreteMorseField V;
  V.pair_up.resize(nd);
  V.pair_down.resize(nd);
  for (std::size_t d = 0; d < nd; ++d) {
    V.pair_up[d].assign(K.count(d), DiscreteMorseField::kUnmatched);
    V.pair_down[d].assign(K.count(d), DiscreteMorseField::kUnmatched);
  }
  if (nd == 0) return V;

  auto v_val = [&](std::size_t v) -> double {
    return (v < vertex_values.size()) ? vertex_values[v] : static_cast<double>(v);
  };

  // Precompute cofaces and faces for fast coreduction / lower-star pairing.
  std::vector<std::vector<std::vector<std::size_t>>> faces(nd);
  std::vector<std::vector<std::vector<std::size_t>>> cofaces(nd);
  for (std::size_t d = 0; d < nd; ++d) {
    faces[d].resize(K.count(d));
    cofaces[d].resize(K.count(d));
  }
  for (std::size_t d = 1; d < nd; ++d) {
    for (std::size_t i = 0; i < K.count(d); ++i) {
      for (const auto& [f, sgn] : dm_detail::boundary_incidences(K, d, i)) {
        (void)sgn;
        faces[d][i].push_back(f);
        cofaces[d - 1][f].push_back(i);
      }
    }
  }

  // Order all simplices by (max vertex value, dimension, lexicographic index) and perform
  // standard Robins-Wood-Sheppard lower-star pairing inside each vertex's lower star.
  // Because pairing happens strictly inside disjoint lower stars St^-(v), global acyclicity
  // is guaranteed across the entire complex.
  std::vector<std::vector<CellId>> lower_star(K.vertices);
  for (std::size_t d = 0; d < nd; ++d) {
    for (std::size_t i = 0; i < K.count(d); ++i) {
      const Simplex& s = K.simplices[d][i];
      std::size_t max_v = s[0];
      double best_val = v_val(max_v);
      for (std::size_t v : s) {
        const double vv = v_val(v);
        if (vv > best_val || (vv == best_val && v > max_v)) {
          best_val = vv;
          max_v = v;
        }
      }
      if (max_v < K.vertices) lower_star[max_v].push_back(CellId{d, i});
    }
  }

  auto simplex_key = [&](const CellId& c) {
    const Simplex& s = K.simplices[c.dim][c.idx];
    std::vector<std::pair<double, std::size_t>> keys;
    keys.reserve(s.size());
    for (std::size_t v : s) keys.emplace_back(v_val(v), v);
    std::sort(keys.begin(), keys.end(), std::greater<>());
    return keys;
  };

  // Mark membership per cell in current lower star and run ProcessLowerStars.
  std::vector<std::vector<std::size_t>> star_owner(nd);
  for (std::size_t d = 0; d < nd; ++d) star_owner[d].assign(K.count(d), SIZE_MAX);
  for (std::size_t v = 0; v < K.vertices; ++v) {
    for (const auto& c : lower_star[v]) star_owner[c.dim][c.idx] = v;
  }

  for (std::size_t v = 0; v < K.vertices; ++v) {
    auto& star = lower_star[v];
    if (star.empty()) continue;
    // Map each cell in star to its local state: 0=unprocessed, 1=done.
    std::map<CellId, bool> processed;
    for (const auto& c : star) processed[c] = false;

    auto num_unpaired_faces_in_star = [&](const CellId& c, CellId& last_face) -> std::size_t {
      if (c.dim == 0) return 0;
      std::size_t cnt = 0;
      for (std::size_t fi : faces[c.dim][c.idx]) {
        if (star_owner[c.dim - 1][fi] == v) {
          CellId fc{c.dim - 1, fi};
          if (!processed[fc]) {
            ++cnt;
            last_face = fc;
          }
        }
      }
      return cnt;
    };

    // Find minimum-key edge in lower star to pair with vertex v.
    std::vector<CellId> edges;
    for (const auto& c : star) {
      if (c.dim == 1) edges.push_back(c);
    }
    const CellId vcell{0, K.find(Simplex{v})};
    if (vcell.idx == SIZE_MAX) continue;
    if (edges.empty()) {
      processed[vcell] = true;
      continue;
    }
    auto cell_lt = [&](const CellId& a, const CellId& b) {
      const auto ka = simplex_key(a), kb = simplex_key(b);
      if (ka != kb) return ka < kb;
      return a < b;
    };
    const CellId delta = *std::min_element(edges.begin(), edges.end(), cell_lt);
    V.pair_up[0][vcell.idx] = delta.idx;
    V.pair_down[1][delta.idx] = vcell.idx;
    processed[vcell] = true;
    processed[delta] = true;

    std::vector<CellId> pq_zero;  // candidates with 0 unprocessed faces
    std::vector<CellId> pq_one;   // candidates with 1 unprocessed face
    for (const auto& c : star) {
      if (processed[c]) continue;
      CellId lf{};
      const std::size_t cnt = num_unpaired_faces_in_star(c, lf);
      if (cnt == 0) pq_zero.push_back(c);
      else if (cnt == 1) pq_one.push_back(c);
    }

    auto push_cofaces = [&](const CellId& c) {
      if (c.dim + 1 >= nd) return;
      for (std::size_t ci : cofaces[c.dim][c.idx]) {
        if (star_owner[c.dim + 1][ci] != v) continue;
        CellId cc{c.dim + 1, ci};
        if (processed[cc]) continue;
        CellId lf{};
        const std::size_t cnt = num_unpaired_faces_in_star(cc, lf);
        if (cnt == 1) pq_one.push_back(cc);
      }
    };

    while (!pq_one.empty() || !pq_zero.empty()) {
      while (!pq_one.empty()) {
        auto it = std::min_element(pq_one.begin(), pq_one.end(), cell_lt);
        const CellId alpha = *it;
        pq_one.erase(it);
        if (processed[alpha]) continue;
        CellId pair_face{};
        const std::size_t cnt = num_unpaired_faces_in_star(alpha, pair_face);
        if (cnt == 0) {
          pq_zero.push_back(alpha);
        } else if (cnt == 1 && !processed[pair_face]) {
          V.pair_up[pair_face.dim][pair_face.idx] = alpha.idx;
          V.pair_down[alpha.dim][alpha.idx] = pair_face.idx;
          processed[pair_face] = true;
          processed[alpha] = true;
          push_cofaces(pair_face);
          push_cofaces(alpha);
        }
      }
      if (!pq_zero.empty()) {
        auto it = std::min_element(pq_zero.begin(), pq_zero.end(), cell_lt);
        const CellId gamma = *it;
        pq_zero.erase(it);
        if (processed[gamma]) continue;
        // Mark gamma as critical in this lower star.
        processed[gamma] = true;
        push_cofaces(gamma);
      }
    }
  }
  return V;
}

// Alternating gradient V-path from a critical d-cell down to a critical (d-1)-cell.
struct GradientVPath {
  std::size_t source_critical_idx = 0;  // index in K.simplices[d]
  std::size_t target_critical_idx = 0;  // index in K.simplices[d-1]
  int sign = 1;                         // +/-1 contribution to Morse boundary
  std::vector<CellId> cells;            // alternating sequence of d and (d-1) cells
};

// Enumerate all alternating V-paths starting from critical simplex (d, sigma_idx)
// and terminating at critical (d-1)-simplices.
inline std::vector<GradientVPath> trace_morse_vpaths(
    const SimplicialComplex& K, const DiscreteMorseField& V,
    std::size_t d, std::size_t sigma_idx) {
  std::vector<GradientVPath> paths;
  if (d == 0 || d >= K.simplices.size() || !V.is_critical(d, sigma_idx)) return paths;

  std::vector<CellId> stack;
  stack.push_back(CellId{d, sigma_idx});

  auto dfs = [&](auto& self, std::size_t cur_d_cell, int acc_sign) -> void {
    for (const auto& [f_idx, inc_sgn] : dm_detail::boundary_incidences(K, d, cur_d_cell)) {
      if (V.is_critical(d - 1, f_idx)) {
        GradientVPath gp;
        gp.source_critical_idx = sigma_idx;
        gp.target_critical_idx = f_idx;
        gp.sign = acc_sign * inc_sgn;
        gp.cells = stack;
        gp.cells.push_back(CellId{d - 1, f_idx});
        paths.push_back(std::move(gp));
      } else if (V.pair_up[d - 1][f_idx] != DiscreteMorseField::kUnmatched) {
        const std::size_t next_d_cell = V.pair_up[d - 1][f_idx];
        if (next_d_cell == cur_d_cell) continue;
        // Find orientation sign of f_idx inside boundary of next_d_cell.
        int match_sgn = 1;
        for (const auto& [nf, ns] : dm_detail::boundary_incidences(K, d, next_d_cell)) {
          if (nf == f_idx) {
            match_sgn = ns;
            break;
          }
        }
        // Forman's sign rule: multiply by -<partial(cur), f> / <partial(next), f>.
        const int next_sign = acc_sign * (-inc_sgn * match_sgn);
        stack.push_back(CellId{d - 1, f_idx});
        stack.push_back(CellId{d, next_d_cell});
        self(self, next_d_cell, next_sign);
        stack.pop_back();
        stack.pop_back();
      }
    }
  };
  dfs(dfs, sigma_idx, 1);
  return paths;
}

// Construct Forman's reduced Discrete Morse ChainComplex C_*^Morse(K) whose exact
// integer homology is canonically isomorphic to H_*(K; Z).
inline algebra::ChainComplex morse_chain_complex(
    const SimplicialComplex& K, const DiscreteMorseField& V) {
  if (!is_valid_discrete_morse(K, V)) {
    throw std::invalid_argument("morphe::topology::morse_chain_complex: invalid or cyclic discrete vector field");
  }
  const auto crit = V.critical_cells();
  const std::size_t nd = crit.size();

  // Map simplex index -> critical index per dimension.
  std::vector<std::map<std::size_t, std::size_t>> crit_pos(nd);
  for (std::size_t d = 0; d < nd; ++d) {
    for (std::size_t pos = 0; pos < crit[d].size(); ++pos) {
      crit_pos[d][crit[d][pos]] = pos;
    }
  }

  algebra::ChainComplex C;
  C.n.resize(nd, 0);
  C.boundary.resize(nd);
  for (std::size_t d = 0; d < nd; ++d) C.n[d] = crit[d].size();

  for (std::size_t d = 1; d < nd; ++d) {
    algebra::SparseMatrix B(C.n[d - 1], C.n[d]);
    for (std::size_t col = 0; col < C.n[d]; ++col) {
      const auto paths = trace_morse_vpaths(K, V, d, crit[d][col]);
      std::map<std::size_t, long long> coeff;
      for (const auto& p : paths) {
        const auto it = crit_pos[d - 1].find(p.target_critical_idx);
        if (it != crit_pos[d - 1].end()) coeff[it->second] += p.sign;
      }
      for (const auto& [row, val] : coeff) {
        if (val != 0) B.columns[col].push_back({row, arithmetic::Integer(val)});
      }
    }
    C.boundary[d] = std::move(B);
  }
  C.validate();
  return C;
}

}  // namespace morphe::topology
