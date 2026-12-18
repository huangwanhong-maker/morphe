#include "matroid_cases.hpp"

static void triangles(Suite& s) {
  auto m = Matroid::uniform(3, 2);
  Vector x{1, 4, 10};
  auto bad = violation(m, x);
  s.require("unique maximum", bad == Peak{7, 2} && !locate(m, x));
  auto sub = subdominant(m, x);
  s.require("single linkage", sub == Vector({1, 4, 4}));
  auto p = locate(m, sub);
  s.require("cone coordinates", p && p->translation == Q(4) && p->flats == Flag{1} && p->lengths == Vector{3});
  s.require("reconstruction", coordinates(m, *p) == sub);
  auto all = initial(m, sub);
  s.require("both minimizing trees", all.bases() == Flag({3, 5}));
  auto u = nearest(m, x);
  s.require("uniform optimum", u.radius == Q(3) && u.point == Vector({4, 7, 7}) && u.obstruction == bad);
  auto w = nearest(m, x, {1, 2, 1});
  s.require("unequal rates", w.radius == Q(2) && w.point == Vector({3, 8, 8}) && verify(m, x, {1, 2, 1}, w));
  auto frozen = nearest(m, x, {1, 0, 0});
  s.require("raise slower third label", frozen.radius == Q(9) && frozen.point == Vector({10, 4, 10}));
  auto conflict = nearest(m, x, {0, 0, 0});
  s.require("frozen conflict", !conflict.radius && verify(m, x, {0, 0, 0}, conflict));
  auto inside = intersect_box(m, {0, 2, 4}, {2, 5, 8});
  s.require("greatest in box", inside.feasible() && inside.greatest == Vector({2, 5, 5}));
  auto outside = intersect_box(m, {0, 1, 7}, {4, 6, 7});
  s.require("disjoint box", outside.obstruction == Peak{7, 2} && !outside.feasible());
  auto f = Matroid::uniform(3, 1);
  auto z = nearest(f, {-7, 0, 3});
  s.require("parallel class", z.radius == Q(5) && z.point == Vector({-2, -2, -2}));
  auto free = Matroid::uniform(3, 3);
  s.require("no circuits", nearest(free, x).point == x && initial(free, x).bases() == Flag{7});
}

static void stress(Suite& s) {
  std::mt19937 random(7654);
  for (auto& m : models()) {
    bool valid = true, optimal = true, spanning = true;
    for (int test = 0; test < 20; ++test) {
      Vector data(m.labels()), rates(m.labels());
      for (auto& w : data)
        w = Q(static_cast<int>(random() % 11) - 5, 1 + int(random() % 3));
      for (auto& w : rates)
        w = Q(1 + int(random() % 4), 2);
      auto point = subdominant(m, data);
      valid = valid && !violation(m, point) && coordinates(m, locate(m, point).value()) == point &&
              bool(violation(m, data)) != bool(locate(m, data)) && subdominant(m, point) == point;
      auto fit = nearest(m, data, rates);
      optimal = optimal && verify(m, data, rates, fit);
      Vector lower = data, upper = data;
      for (Index i = 0; i < data.size(); ++i) {
        lower[i] -= *fit.radius * rates[i];
        upper[i] += *fit.radius * rates[i];
      }
      optimal = optimal && intersect_box(m, lower, upper).greatest == fit.point;
      if (fit.radius->sign() > 0) {
        for (Index i = 0; i < data.size(); ++i) {
          lower[i] = (data[i] + lower[i]) / 2;
          upper[i] = (data[i] + upper[i]) / 2;
        }
        optimal = optimal && !intersect_box(m, lower, upper).feasible();
      }
      // Compare the layer rule with sorting by actual basis cost.
      std::map<Q, Flag> costs;
      for (auto b : m.bases()) {
        Q cost = 0;
        for (auto t = b; t; t &= t - 1)
          cost += fit.point[std::countr_zero(t)];
        costs[cost].push_back(b);
      }
      spanning = spanning && initial(m, fit.point).bases() == costs.begin()->second;
    }
    s.require("levels, circuits and retraction", valid);
    s.require("independent box threshold and peak proof", optimal);
    s.require("minimum-basis enumeration", spanning);
  }
}

static void guards(Suite& s) {
  auto m = Matroid::uniform(3, 2);
  Vector x{1, 4, 10}, speed{1, 1, 1};
  auto f = nearest(m, x);
  auto broken = f;
  broken.radius = 4;
  s.require("weak lower witness", !verify(m, x, speed, broken));
  broken = f;
  broken.point[2] = 8;
  s.require("non-ultrametric", !verify(m, x, speed, broken));
  broken = f;
  broken.point[0] = -9;
  s.require("outside asserted radius", !verify(m, x, speed, broken));
  broken = f;
  broken.obstruction->circuit = 6;
  s.require("not a circuit", !verify(m, x, speed, broken));
  broken.obstruction->element = 64;
  s.require("unknown peak", !verify(m, x, speed, broken));
  broken = f;
  broken.radius.reset();
  broken.point.clear();
  s.require("not frozen", !verify(m, x, speed, broken));
  rejects(s, "negative scale", [&] { nearest(m, x, {1, -1, 0}); });
  rejects(s, "bad width", [&] { nearest(m, {1, 2}); });
  rejects(s, "outside the fan", [&] { initial(m, x); });
  rejects(s, "empty box", [&] { intersect_box(m, x, {1, 4, 8}); });
  rejects(s, "negative lengths", [&] { coordinates(m, {2, {1}, {-1}}); });
  rejects(s, "wrong chain", [&] { coordinates(m, {0, {1, 2}, {1, 1}}); });
}
int main() {
  Suite s;
  triangles(s);
  stress(s);
  guards(s);
  return s.done();
}
