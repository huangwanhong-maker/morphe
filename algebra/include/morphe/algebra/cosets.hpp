// Finite-index subgroups of presented groups, with replayable deductions.
// Letters use the signed one-based convention of presentation.hpp.
#pragma once
#include "presentation.hpp"
#include <limits>
#include <stdexcept>

namespace morphe::algebra::cosets {
using Table = std::vector<std::vector<size_t>>;
struct Limits {
  size_t rows = 4096;     // includes temporary names later identified
  size_t work = 50000000; // search or replay
};
struct Step {
  enum Kind : unsigned char { fresh, relation, subgroup } kind;
  size_t row, index; // signed-letter column (fresh), otherwise index of word
};
struct Certificate {
  std::vector<Step> steps;
  Table action;
};

namespace detail {
constexpr size_t empty = std::numeric_limits<size_t>::max();
constexpr size_t max_entries = 1u << 22;
inline size_t product(size_t n, size_t k) {
  if (k && n > max_entries / k) throw std::length_error("coset construction exceeds size limit");
  return n * k;
}
inline void validate(const Word& w, size_t generators) {
  for (int a : w)
    if (a == 0 || a == std::numeric_limits<int>::min() || static_cast<size_t>(std::abs(a)) > generators)
      throw std::invalid_argument("letter outside presentation");
}
inline size_t column(int letter) { return 2 * static_cast<size_t>(std::abs(letter) - 1) + (letter < 0); }
inline int letter(size_t col) {
  const int i = static_cast<int>(col / 2) + 1;
  return (col & 1) ? -i : i;
}

class Machine {
  const Presentation& p;
  const std::vector<Word>& h;
  Limits budget;
  Table edges;
  std::vector<size_t> parent;
  void spend(size_t n = 1) {
    if (n > budget.work) throw std::length_error("coset work limit exceeded");
    budget.work -= n;
  }
  size_t create() {
    const auto id = edges.size();
    if (id >= budget.rows) throw std::length_error("coset row limit exceeded");
    product(id + 1, 2 * p.generators);
    spend(2 * p.generators + 1);
    parent.push_back(id);
    edges.emplace_back(2 * p.generators, empty);
    return id;
  }
  size_t root(size_t r) {
    if (r == empty) return r;
    while (parent[r] != r) {
      parent[r] = parent[parent[r]];
      r = parent[r];
    }
    return r;
  }
  size_t read(size_t r, size_t c) { return root(edges[r][c]); }

  // A coincidence forces equality of the targets of every pair of
  // matching edges. Both orientations live in the table. Incoming
  // edges still pointing to an old name are interpreted through root().
  void merge(size_t a, size_t b) {
    std::vector<std::pair<size_t, size_t>> pending{{a, b}};
    while (!pending.empty()) {
      auto [x, y] = pending.back();
      pending.pop_back();
      x = root(x);
      y = root(y);
      if (x == y) continue;
      if (x > y) std::swap(x, y);
      parent[y] = x;
      spend(2 * p.generators);
      for (size_t j = 0; j < 2 * p.generators; ++j) {
        auto u = read(x, j), v = read(y, j);
        if (u == empty)
          edges[x][j] = v;
        else if (v != empty && u != v)
          pending.emplace_back(u, v);
      }
    }
  }
  void link(size_t a, size_t j, size_t b) {
    edges[a][j] = b;
    edges[b][j ^ 1] = a;
  }
  // Both a relator at any row and a subgroup word at row zero must
  // close. A trace from both ends fixes a single gap, or forces a merge.
  bool close(size_t id, const Word& w) {
    spend(w.size() + 1);
    auto a = id, b = id;
    size_t left = 0, right = w.size();
    while (left < right) {
      const auto r = read(a, column(w[left]));
      if (r == empty) break;
      a = r;
      ++left;
    }
    while (right > left) {
      const auto r = read(b, column(w[right - 1]) ^ 1);
      if (r == empty) break;
      b = r;
      --right;
    }
    if (left == right && a != b) {
      merge(a, b);
      return true;
    }
    if (right - left == 1) {
      link(a, column(w[left]), b);
      return true;
    }
    return false;
  }

public:
  Machine(const Presentation& group, const std::vector<Word>& subgroup, Limits limits)
      : p(group), h(subgroup), budget(limits) {
    if (p.generators > max_entries / 2) throw std::length_error("too many generators");
    for (const auto& w : p.relators)
      validate(w, p.generators);
    for (const auto& w : h)
      validate(w, p.generators);
    create();
  }
  bool apply(Step s) {
    if (s.row >= parent.size() || root(s.row) != s.row) return false;
    switch (s.kind) {
    case Step::fresh:
      if (s.index >= 2 * p.generators || read(s.row, s.index) != empty) return false;
      link(s.row, s.index, create());
      return true;
    case Step::relation:
      return s.index < p.relators.size() && close(s.row, p.relators[s.index]);
    case Step::subgroup:
      return s.row == 0 && s.index < h.size() && close(0, h[s.index]);
    default:
      return false;
    }
  }
  std::vector<Step> generate() {
    std::vector<Step> log;
    auto record = [&](Step s) {
      if (!apply(s)) return false;
      log.push_back(s);
      return true;
    };
    // Felsch-style definitions after saturation under direct deductions.
    for (;;) {
      auto before = log.size();
      for (size_t i = 0; i < h.size(); ++i)
        record({Step::subgroup, 0, i});
      for (size_t r = 0; r < edges.size(); ++r) {
        spend();
        if (root(r) != r) continue;
        for (size_t i = 0; i < p.relators.size() && root(r) == r; ++i)
          record({Step::relation, r, i});
      }
      if (log.size() != before) continue;
      bool fresh = false;
      for (size_t r = 0; r < edges.size() && !fresh; ++r) {
        if (root(r) != r) continue;
        spend(2 * p.generators);
        for (size_t j = 0; j < 2 * p.generators; ++j)
          if (read(r, j) == empty) {
            fresh = record({Step::fresh, r, j});
            break;
          }
      }
      if (!fresh) return log;
    }
  }

  // Independently read every full relation in the resulting action.
  // Number cosets by breadth first discovery, with the base coset first.
  Table finish() {
    std::vector<size_t> label(parent.size(), empty), queue{0};
    label[0] = 0;
    Table out;
    for (size_t r = 0; r < queue.size(); ++r) {
      const auto v = queue[r];
      auto& row = out.emplace_back();
      for (size_t j = 0; j < 2 * p.generators; ++j) {
        auto u = read(v, j);
        if (u == empty || read(u, j ^ 1) != v) return {};
        if (label[u] == empty) {
          label[u] = queue.size();
          queue.push_back(u);
        }
        row.push_back(label[u]);
      }
    }
    for (size_t i = 0; i < parent.size(); ++i)
      if (label[root(i)] == empty) return {};
    auto closes = [&](size_t r, const Word& w) {
      spend(w.size() + 1);
      size_t v = r;
      for (auto a : w)
        v = out[v][column(a)];
      return v == r;
    };
    for (size_t r = 0; r < out.size(); ++r)
      for (const auto& w : p.relators)
        if (!closes(r, w)) return {};
    for (const auto& w : h)
      if (!closes(0, w)) return {};
    return out;
  }
};
} // namespace detail

// Merely checking a transitive permutation action would allow a larger
// stabilizer. Replay each forced identification to exclude that error.
inline bool verify(const Presentation& p, const std::vector<Word>& h, const Certificate& cert, Limits limits = {}) {
  detail::Machine proof(p, h, limits);
  for (const auto& step : cert.steps)
    if (!proof.apply(step)) return false;
  return !cert.action.empty() && proof.finish() == cert.action;
}

class Action {
  Presentation p_;
  std::vector<Word> h_;
  Certificate cert_;

public:
  explicit Action(Presentation p, std::vector<Word> h = {}, Limits limits = {}) : p_(std::move(p)), h_(std::move(h)) {
    detail::Machine search(p_, h_, limits);
    cert_.steps = search.generate();
    cert_.action = search.finish();
    if (cert_.action.empty()) throw std::logic_error("incomplete coset enumeration");
  }
  const Presentation& group() const { return p_; }
  const Certificate& certificate() const { return cert_; }
  size_t index() const { return cert_.action.size(); }
  size_t walk(const Word& w, size_t r = 0) const {
    if (r >= index()) throw std::out_of_range("unknown coset");
    detail::validate(w, p_.generators);
    for (auto a : w)
      r = cert_.action[r][detail::column(a)];
    return r;
  }
  bool contains(const Word& w) const { return walk(w) == 0; }
  bool normal() const {
    for (const auto& w : h_)
      for (size_t r = 1; r < index(); ++r)
        if (walk(w, r) != r) return false;
    return true;
  }
  std::vector<Word> representatives() const {
    std::vector<Word> words(index());
    size_t next = 1, used = 0;
    for (size_t r = 0; r < index(); ++r)
      for (size_t j = 0; j < 2 * p_.generators; ++j) {
        if (cert_.action[r][j] != next) continue;
        used += words[r].size() + 1;
        if (used > detail::max_entries) throw std::length_error("transversal too large");
        words[next] = words[r];
        words[next++].push_back(detail::letter(j));
      }
    return words;
  }
};

// Reidemeister-Schreier rewriting. Each positively oriented edge gives
// t_r x t_{r*x}^{-1}. Spanning-tree edges disappear by free reduction.
struct Factor {
  Word subgroup;
  size_t coset;
};
class Schreier {
  Table table;
  std::vector<Word> reps, lifts;
  std::vector<std::vector<int>> labels;
  Presentation sub;

public:
  explicit Schreier(const Action& action)
      : table(action.certificate().action), reps(action.representatives()),
        labels(action.index(), std::vector<int>(2 * action.group().generators)) {
    size_t used = 0;
    auto spend = [&](size_t n) {
      if (n > detail::max_entries - used) throw std::length_error("subgroup words exceed size limit");
      used += n;
    };
    const auto& p = action.group();
    for (size_t r = 0; r < table.size(); ++r)
      for (size_t j = 0; j < 2 * p.generators; j += 2) {
        auto u = table[r][j];
        spend(reps[r].size() + 1 + reps[u].size());
        auto w = reps[r];
        w.push_back(detail::letter(j));
        auto tail = inverse(reps[u]);
        w.insert(w.end(), tail.begin(), tail.end());
        w = reduce(w);
        if (w.empty()) continue;
        lifts.push_back(std::move(w));
        const auto label = static_cast<int>(lifts.size());
        labels[r][j] = label;
        labels[u][j ^ 1] = -label;
      }
    sub.generators = lifts.size();
    for (size_t r = 0; r < table.size(); ++r)
      for (const auto& w : p.relators) {
        spend(w.size() + 1);
        auto f = rewrite(w, r);
        if (f.coset != r) throw std::logic_error("lifted relator did not close");
        if (!f.subgroup.empty()) sub.relators.push_back(std::move(f.subgroup));
      }
  }
  const Presentation& presentation() const { return sub; }
  const std::vector<Word>& generators() const { return lifts; }
  const Word& representative(size_t r) const { return reps.at(r); }
  // t_start * w = expand(subgroup) * t_coset in the ambient free group.
  Factor rewrite(const Word& w, size_t start = 0) const {
    detail::validate(w, table.front().size() / 2);
    if (start >= table.size()) throw std::out_of_range("unknown start");
    Word out;
    for (int a : w) {
      auto j = detail::column(a);
      int g = labels[start][j];
      if (g) {
        if (!out.empty() && out.back() == -g)
          out.pop_back();
        else
          out.push_back(g);
      }
      start = table[start][j];
    }
    return {std::move(out), start};
  }
  Word expand(const Word& w) const {
    detail::validate(w, lifts.size());
    Word result;
    for (int a : w) {
      const auto& g = lifts[static_cast<size_t>(std::abs(a) - 1)];
      if (g.size() > detail::max_entries - result.size()) throw std::length_error("expanded word too long");
      if (a > 0)
        result.insert(result.end(), g.begin(), g.end());
      else
        for (auto it = g.rbegin(); it != g.rend(); ++it)
          result.push_back(-*it);
    }
    return reduce(result);
  }
};

// Integral cellular chains of the connected cover of the presentation
// 2-complex. Retain every 2-cell, including those with zero boundary.
inline ChainComplex cover(const Action& action) {
  const size_t n = action.index();
  const auto& table = action.certificate().action;
  const auto& p = action.group();
  const auto edges = detail::product(n, p.generators);
  const auto faces = detail::product(n, p.relators.size());
  size_t budget = detail::max_entries;
  for (const auto& w : p.relators) {
    const auto total = detail::product(n, w.size());
    if (total > budget) throw std::length_error("cellular lift exceeds size limit");
    budget -= total;
  }
  ChainComplex out{{n, edges, faces}, {SparseMatrix(), SparseMatrix(n, edges), SparseMatrix(edges, faces)}};
  for (size_t r = 0; r < n; ++r) {
    for (size_t j = 0; j < p.generators; ++j) {
      const auto e = r * p.generators + j;
      out.boundary[1].add(r, e, -1);
      out.boundary[1].add(table[r][2 * j], e, 1);
    }
    for (size_t i = 0; i < p.relators.size(); ++i) {
      const auto face = r * p.relators.size() + i;
      std::map<size_t, Integer> boundary;
      size_t v = r;
      for (int a : p.relators[i]) {
        auto j = detail::column(a), u = table[v][j];
        auto e = (a > 0 ? v : u) * p.generators + j / 2;
        boundary[e] += a > 0 ? 1 : -1;
        v = u;
      }
      for (const auto& [e, m] : boundary)
        if (!m.is_zero()) out.boundary[2].columns[face].push_back({e, m});
    }
  }
  out.validate();
  return out;
}

} // namespace morphe::algebra::cosets
