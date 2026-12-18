// Shortlex string completion and exact growth of presented monoids or groups.
#pragma once
#include "presentation.hpp"
#include <limits>
#include <optional>
#include <stdexcept>

namespace morphe::algebra::rewriting {
struct Equation {
  Word left, right;
  friend bool operator==(const Equation&, const Equation&) = default;
};
struct Input {
  Word alphabet; // distinct, nonzero letters, in increasing order
  std::vector<Equation> equations;
};
inline Input group(const Presentation& p) {
  if (p.generators > 128) throw std::length_error("rewriting: too many generators");
  Input out;
  for (int i = 1; i <= static_cast<int>(p.generators); ++i) {
    out.alphabet.push_back(i);
    out.alphabet.push_back(-i);
    out.equations.push_back({{i, -i}, {}});
    out.equations.push_back({{-i, i}, {}});
  }
  for (const auto& r : p.relators)
    out.equations.push_back({r, {}});
  return out;
}
struct Origin {
  enum Kind : unsigned char { input, overlap } kind;
  size_t first, second = 0, offset = 0;
};
struct Rule {
  Equation oriented;
  Origin reason;
};
struct Move {
  size_t rule, position;
};
struct Reduction {
  Word normal;
  std::vector<Move> moves;
};
struct Limits {
  size_t rules = 512;
  size_t work = 50000000;
  size_t length = 16384;
};

namespace detail {
struct Budget {
  size_t remaining;
  void spend(size_t n = 1) {
    if (n > remaining) throw std::length_error("rewriting: work limit exceeded");
    remaining -= n;
  }
};
inline bool matches(const Word& w, size_t pos, const Word& a) {
  return pos <= w.size() && a.size() <= w.size() - pos &&
         std::equal(a.begin(), a.end(), w.begin() + static_cast<std::ptrdiff_t>(pos));
}
inline void replace(Word& w, size_t pos, const Equation& e) {
  auto a = w.begin() + static_cast<std::ptrdiff_t>(pos);
  std::copy(e.right.begin(), e.right.end(), a);
  w.erase(a + static_cast<std::ptrdiff_t>(e.right.size()), a + static_cast<std::ptrdiff_t>(e.left.size()));
}
inline Word normal(Word w, const std::vector<Rule>& rules, Budget& work, std::vector<Move>* proof = nullptr) {
  size_t pos = 0;
  while (pos < w.size()) {
    work.spend();
    bool changed = false;
    for (size_t r = 0; r < rules.size(); ++r) {
      const auto& e = rules[r].oriented;
      work.spend(e.left.size());
      if (!matches(w, pos, e.left)) continue;
      if (proof) proof->push_back({r, pos});
      work.spend(w.size());
      replace(w, pos, e);
      changed = true;
      break;
    }
    if (changed)
      pos = 0;
    else
      ++pos;
  }
  return w;
}

// Put the second left-hand side at offset k inside the first.
// This includes inclusions, proper overlaps and self-overlaps.
inline std::optional<Equation> critical(const Equation& a, const Equation& b, size_t k, Budget& work) {
  if (k >= a.left.size()) return {};
  const auto common = std::min(a.left.size() - k, b.left.size());
  work.spend(common);
  if (!std::equal(b.left.begin(), b.left.begin() + static_cast<std::ptrdiff_t>(common),
                  a.left.begin() + static_cast<std::ptrdiff_t>(k)))
    return {};
  Word x = a.left;
  x.insert(x.end(), b.left.begin() + static_cast<std::ptrdiff_t>(common), b.left.end());
  work.spend(x.size());
  Word y = x;
  replace(x, 0, a);
  replace(y, k, b);
  return Equation{std::move(x), std::move(y)};
}

class Engine {
  const Input& input;
  Limits limits;
  std::map<int, size_t> order;
  std::vector<Rule> rules;
  Budget work;
  bool less(const Word& a, const Word& b) const {
    if (a.size() != b.size()) return a.size() < b.size();
    for (size_t i = 0; i < a.size(); ++i)
      if (a[i] != b[i]) return order.at(a[i]) < order.at(b[i]);
    return false;
  }
  void validate(const Word& w) {
    if (w.size() > limits.length) throw std::length_error("rewriting: input too long");
    work.spend(w.size());
    for (int a : w)
      if (!order.count(a)) throw std::invalid_argument("rewriting: letter outside alphabet");
  }
  std::optional<Equation> orient(Equation e) {
    if (e.left.size() > limits.length || e.right.size() > limits.length)
      throw std::length_error("rewriting: intermediate word too long");
    e.left = normal(std::move(e.left), rules, work);
    e.right = normal(std::move(e.right), rules, work);
    if (e.left == e.right) return {};
    if (less(e.left, e.right)) std::swap(e.left, e.right);
    return e;
  }
  void add(Equation e, Origin reason) {
    if (rules.size() >= limits.rules) throw std::length_error("rewriting: rule limit exceeded");
    rules.push_back({std::move(e), reason});
  }
  template <class F> bool visit_pairs(F visit) {
    // New rules are appended only. A joined pair stays joinable as
    // rules are added. Copy or re-index after every visitor call.
    for (size_t i = 0; i < rules.size(); ++i)
      for (size_t j = 0; j <= i; ++j)
        for (unsigned direction = 0; direction < (i == j ? 1u : 2u); ++direction) {
          const auto r = direction ? j : i, s = direction ? i : j;
          for (size_t k = 0; k < rules[r].oriented.left.size(); ++k) {
            if (k == 0 && r == s) continue;
            auto e = critical(rules[r].oriented, rules[s].oriented, k, work);
            if (e && !visit(std::move(*e), Origin{Origin::overlap, r, s, k})) return false;
          }
        }
    return true;
  }

public:
  Engine(const Input& in, Limits bound) : input(in), limits(bound), work{bound.work} {
    if (in.alphabet.size() > 256) throw std::length_error("rewriting: too many letters");
    for (int a : in.alphabet)
      if (!a || a == std::numeric_limits<int>::min() || !order.emplace(a, order.size()).second)
        throw std::invalid_argument("rewriting: invalid alphabet");
    for (const auto& e : in.equations) {
      work.spend();
      validate(e.left);
      validate(e.right);
    }
  }
  std::vector<Rule> complete() {
    for (size_t i = 0; i < input.equations.size(); ++i)
      if (auto e = orient(input.equations[i])) add(std::move(*e), {Origin::input, i});
    visit_pairs([&](Equation e, Origin reason) {
      if (auto oriented = orient(std::move(e))) add(std::move(*oriented), reason);
      return true;
    });
    return std::move(rules);
  }
  bool verify(const std::vector<Rule>& certificate) {
    for (const auto& rule : certificate) {
      const auto s = rule.reason;
      std::optional<Equation> e;
      if (s.kind == Origin::input) {
        if (s.first >= input.equations.size() || s.second || s.offset) return false;
        e = input.equations[s.first];
      } else if (s.kind == Origin::overlap && s.first < rules.size() && s.second < rules.size()) {
        e = critical(rules[s.first].oriented, rules[s.second].oriented, s.offset, work);
      }
      if (!e) return false;
      auto needed = orient(std::move(*e));
      if (!needed || *needed != rule.oriented) return false;
      add(std::move(*needed), s);
    }
    // Check converse inclusion of congruences and local confluence.
    for (const auto& e : input.equations)
      if (orient(e)) return false;
    return visit_pairs([&](Equation e, Origin) { return !orient(std::move(e)); });
  }
};
} // namespace detail

inline bool verify(const Input& in, const std::vector<Rule>& proof, Limits limits = {}) {
  return detail::Engine(in, limits).verify(proof);
}

// Aho-Corasick failure links on the forbidden left sides. Transitions
// ending in a forbidden factor are removed from the accepted language.
class System {
  static constexpr auto nil = std::numeric_limits<size_t>::max();
  struct State {
    std::vector<size_t> next;
    size_t fail = 0;
    bool forbidden = false;
    explicit State(size_t n) : next(n, nil) {}
  };
  std::map<int, size_t> labels;
  std::vector<Rule> rules_;
  std::vector<State> trie;
  Limits limits_;
  void validate(const Word& w) const {
    if (w.size() > limits_.length) throw std::length_error("rewriting: word too long");
    for (auto a : w)
      if (!labels.count(a)) throw std::invalid_argument("rewriting: unknown letter");
  }
  size_t create() {
    if (trie.size() >= (1u << 22) / std::max<size_t>(labels.size(), 1))
      throw std::length_error("rewriting: prefix automaton too large");
    trie.emplace_back(labels.size());
    return trie.size() - 1;
  }
  void build() {
    create();
    for (const auto& r : rules_) {
      size_t v = 0;
      for (int a : r.oriented.left) {
        const auto j = labels.at(a);
        if (trie[v].next[j] == nil) {
          const auto child = create();
          trie[v].next[j] = child;
        }
        v = trie[v].next[j];
      }
      trie[v].forbidden = true;
    }
    std::vector<size_t> queue;
    for (auto& v : trie.front().next)
      if (v == nil)
        v = 0;
      else
        queue.push_back(v);
    for (size_t k = 0; k < queue.size(); ++k) {
      const auto v = queue[k];
      const auto f = trie[v].fail;
      trie[v].forbidden = trie[v].forbidden || trie[f].forbidden;
      for (size_t j = 0; j < labels.size(); ++j) {
        auto& u = trie[v].next[j];
        const auto x = trie[f].next[j];
        if (u == nil)
          u = x;
        else {
          trie[u].fail = x;
          queue.push_back(u);
        }
      }
    }
    for (auto& node : trie)
      for (auto& v : node.next)
        if (trie[v].forbidden) v = nil;
  }

public:
  explicit System(const Input& in, Limits limits = {}) : rules_(detail::Engine(in, limits).complete()), limits_(limits) {
    for (int a : in.alphabet)
      labels.emplace(a, labels.size());
    build();
  }
  const auto& certificate() const { return rules_; }
  bool irreducible(const Word& w) const {
    validate(w);
    size_t v = 0;
    for (int a : w) {
      v = trie[v].next[labels.at(a)];
      if (v == nil) return false;
    }
    return true;
  }
  Word normal(const Word& w) const {
    validate(w);
    detail::Budget budget{limits_.work};
    return detail::normal(w, rules_, budget);
  }
  Reduction reduce_with_trace(const Word& w) const {
    validate(w);
    detail::Budget budget{limits_.work};
    Reduction out;
    out.normal = detail::normal(w, rules_, budget, &out.moves);
    return out;
  }
  bool replay(Word w, const Reduction& trace) const {
    validate(w);
    detail::Budget budget{limits_.work};
    for (auto m : trace.moves) {
      if (m.rule >= rules_.size()) return false;
      const auto& e = rules_[m.rule].oriented;
      budget.spend(w.size());
      if (!detail::matches(w, m.position, e.left)) return false;
      detail::replace(w, m.position, e);
    }
    return w == trace.normal && irreducible(w);
  }

  // Number of distinct elements with shortest length exactly 0,...,n.
  std::vector<Integer> growth(size_t n) const {
    if (n > 4096 || (labels.size() && n > limits_.work / labels.size() / trie.size()))
      throw std::length_error("rewriting: growth table too large");
    std::vector<Integer> count(trie.size()), next(trie.size()), spheres{Integer(1)};
    count[0] = 1;
    for (size_t k = 0; k < n; ++k) {
      std::fill(next.begin(), next.end(), Integer{});
      Integer total;
      for (size_t v = 0; v < trie.size(); ++v)
        if (!count[v].is_zero())
          for (auto u : trie[v].next)
            if (u != nil) {
              next[u] += count[v];
              total += count[v];
            }
      spheres.push_back(std::move(total));
      count.swap(next);
    }
    return spheres;
  }
  // A cycle in the accessible accepting automaton gives infinitely
  // many distinct normal forms. Otherwise count all paths in the DAG.
  std::optional<Integer> cardinality() const {
    std::vector<size_t> incoming(trie.size()), reachable{0};
    std::vector<bool> seen(trie.size());
    seen[0] = true;
    for (size_t i = 0; i < reachable.size(); ++i)
      for (auto v : trie[reachable[i]].next)
        if (v != nil) {
          ++incoming[v];
          if (!seen[v]) {
            seen[v] = true;
            reachable.push_back(v);
          }
        }
    std::vector<size_t> order;
    for (auto i : reachable)
      if (!incoming[i]) order.push_back(i);
    for (size_t i = 0; i < order.size(); ++i)
      for (auto v : trie[order[i]].next)
        if (v != nil && !--incoming[v]) order.push_back(v);
    if (reachable.size() != order.size()) return {};
    std::vector<Integer> paths(trie.size());
    paths[0] = 1;
    Integer result;
    for (auto i : order) {
      result += paths[i];
      for (auto v : trie[i].next)
        if (v != nil) paths[v] += paths[i];
    }
    return result;
  }
};
} // namespace morphe::algebra::rewriting
