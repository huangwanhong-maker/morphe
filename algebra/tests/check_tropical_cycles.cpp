#include "matroid_cases.hpp"
#include <tuple>

static void balancing(Suite& s) {
  for (auto& m : models()) {
    auto top = fundamental(m);
    s.require("balanced unit weights", balanced(m, top));
    bool valid = true;
    for (auto& w : walls(m, top)) {
      if (w.conflict) {
        valid = false;
        break;
      }
      for (Index i = 0; i < m.labels(); ++i) {
        auto b = Mask(1) << i;
        Q lhs = 0, rhs = w.coefficients.back();
        for (auto& [f, c] : w.neighbors)
          if (f & b) lhs += c;
        for (Index j = 0; j < w.face.size(); ++j)
          if (w.face[j] & b) rhs += w.coefficients[j];
        valid = valid && lhs == rhs;
      }
    }
    s.require("every linear relation", valid);
    auto linear = sum(alpha(m, 0), alpha(m, m.labels() - 1), -1);
    if (m.dimension()) {
      s.require("global linear vanishes", intersect(m, top, linear).cones.empty());
      auto middle = intersect(m, top, test_divisor(m));
      s.require("signed divisor balances", balanced(m, middle));
      if (m.dimension() >= 2) {
        auto u = intersect(m, middle, ample(m));
        auto v = intersect(m, intersect(m, top, ample(m)), test_divisor(m));
        s.require("order independent as cycles", u == v && balanced(m, u));
      }
    }
    auto c = top;
    for (Index i = 0; i < m.dimension(); ++i) {
      auto ray = top.cones.begin()->first[i];
      c = intersect(m, c, {{ray, 1}});
    }
    s.require("maximal flag degree", c.cones == Cycle{0, {{{}, 1}}}.cones);
    auto numbers = m.reduced_numbers();
    bool mixed = true;
    std::vector<Heights> h(m.dimension(), alpha(m));
    for (Index j = 0; j <= m.dimension(); ++j) {
      mixed = mixed && integral(m, h) == Q(numbers[j]);
      if (j < m.dimension()) h[j] = beta(m);
    }
    s.require("fan recovers reduced coefficients", mixed);
  }
}

static void heights(Suite& s) {
  for (auto& m : models()) {
    Vector table(m.all() + 1), v;
    for (Mask s = 1; s < m.all(); ++s) {
      auto n = static_cast<Index>(std::popcount(s));
      table[s] = Q(static_cast<int>(n * (m.labels() - n)));
    }
    auto test = submodular(m, table);
    s.require("strict elementary inequalities", test.convex && test.strict && (m.labels() == 1 || test.minimum == 2));
    s.require("ample restriction", test.restriction == ample(m));
    for (Index j = 0; j < m.labels(); ++j)
      v.push_back(Q(static_cast<int>(2 * j) + 5));
    s.require("translated permutahedron", permutahedral(m, v) == ample(m));
    std::reverse(v.begin(), v.end());
    s.require("unordered permutahedron", permutahedral(m, v) == ample(m));
  }
  auto m = Matroid::uniform(3, 2);
  Vector table(8);
  s.require("constant function", submodular(m, table).convex && !submodular(m, table).strict);
  table[1] = -1;
  auto w = submodular(m, table);
  s.require("negative square", !w.convex && w.minimum == Q(-1));
  auto [b, i, j] = std::tuple(w.base, w.first, w.second);
  s.require("square witness", table[b | i] + table[b | j] - table[b] - table[b | i | j] == *w.minimum);
}

static void guards(Suite& s) {
  auto m = braid(4);
  auto c = fundamental(m);
  c.cones.begin()->second += 1;
  s.require("local defect", !balanced(m, c));
  bool two = false;
  for (auto& w : walls(m, c))
    if (w.conflict) two = two || std::popcount(w.conflict) == 2;
  s.require("witnessed by two coordinates", two);
  rejects(s, "unbalanced cycle", [&] { intersect(m, c, ample(m)); });
  rejects(s, "not a cone", [&] { walls(m, {2, {{{1, 2}, 1}}}); });
  rejects(s, "zero weight entry", [&] { walls(m, {1, {{{1}, 0}}}); });
  rejects(s, "zero cycle divisor", [&] { intersect(m, {0, {}}, {}); });
  rejects(s, "improper divisor", [&] { validate(m, Heights{{m.all(), 1}}); });
  rejects(s, "nonflat divisor", [&] { validate(m, Heights{{3, 1}}); });
  rejects(s, "wrong codimension", [&] { integral(m, {}); });
  rejects(s, "nonzero endpoints", [&] { submodular(m, Vector(m.all() + 1, 1)); });
  rejects<std::length_error>(s, "flag budget", [&] { fundamental(m, {1}); });
  rejects<std::length_error>(s, "incidence budget", [&] { walls(m, c, {100, 1}); });
}

int main() {
  Suite s;
  balancing(s);
  heights(s);
  guards(s);
  return s.done();
}
