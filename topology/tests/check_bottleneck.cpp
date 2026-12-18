#include <morphe/check.hpp>
#include <morphe/topology/bottleneck.hpp>

#include <algorithm>
#include <limits>
#include <random>

namespace {
using namespace morphe::topology;
using Diagram = PersistenceDiagram;
using Bar = PersistenceInterval;
using Radius = BottleneckRadius;
using Optional = std::optional<std::size_t>;
Bar bar(std::size_t dim, std::size_t birth, Optional death = {}) { return {dim, birth, 0, death, {}}; }

// Independent minimum over partial injections. Only used on small
// endpoints where doubling and the doubled endpoint differences fit.
constexpr std::size_t inf = std::numeric_limits<std::size_t>::max();
std::size_t discard(const Bar& a) { return a.death ? *a.death - a.birth : inf; }

std::size_t brute(const Diagram& a, const Diagram& b, std::size_t i = 0, unsigned used = 0) {
  if (i == a.intervals.size()) {
    std::size_t worst = 0;
    for (std::size_t j = 0; j < b.intervals.size(); ++j)
      if (!(used & (1u << j))) worst = std::max(worst, discard(b.intervals[j]));
    return worst;
  }
  const auto& x = a.intervals[i];
  auto best = std::max(discard(x), brute(a, b, i + 1, used));
  auto delta = [](auto u, auto v) { return std::max(u, v) - std::min(u, v); };
  for (std::size_t j = 0; j < b.intervals.size(); ++j) {
    const auto& y = b.intervals[j];
    if (used & (1u << j) || x.dimension != y.dimension || x.essential() != y.essential()) continue;
    auto d = 2 * delta(x.birth, y.birth);
    if (x.death) d = std::max(d, 2 * delta(*x.death, *y.death));
    best = std::min(best, std::max(d, brute(a, b, i + 1, used | (1u << j))));
  }
  return best;
}

void enumerations(morphe::Suite& s) {
  std::mt19937 random(2214);
  auto sample = [&](unsigned n, bool essentials) {
    Diagram result;
    while (n--) {
      std::size_t birth = random() % 13;
      auto death = essentials && random() % 3 == 0 ? Optional{} : Optional{birth + random() % 17};
      result.intervals.push_back(bar(random() % 3, birth, death));
    }
    return result;
  };
  bool cost = true, symmetric = true, certified = true, triangle = true;
  for (unsigned k = 0; k < 1200; ++k) {
    auto a = sample(random() % 7, k % 2), b = sample(random() % 7, k % 2), c = sample(random() % 7, k % 2);
    auto ab = bottleneck(a, b), ba = bottleneck(b, a);
    auto twice = [](const BottleneckCertificate& x) {
      return x.distance ? 2 * x.distance->whole + x.distance->half : inf;
    };
    cost &= twice(ab) == brute(a, b);
    symmetric &= ab.distance == ba.distance;
    certified &= verify_bottleneck(a, b, ab) && verify_bottleneck(b, a, ba);
    auto bc = twice(bottleneck(b, c));
    triangle &= twice(ab) == inf || bc == inf || twice(bottleneck(a, c)) <= twice(ab) + bc;
  }
  s.require("1,200 exhaustive partial injections agree with matching", cost);
  s.require("symmetry with essential classes and multiplicity", symmetric);
  s.require("finite and infinite certificates verify in both directions", certified);
  s.require("triangle inequality when the right side is finite", triangle);
  const auto a = sample(130, false), b = sample(200, false);
  auto answer = bottleneck(a, b);
  s.require("dense graph independently certified", verify_bottleneck(a, b, answer));
}

void basic(morphe::Suite& s) {
  const Diagram empty{}, a{{bar(0, 2, 11), bar(0, 3, 12)}}, b{{bar(0, 2, 11)}};
  const Diagram separated{{bar(0, 3, 6), bar(0, 4, 5), bar(0, 4, 6)}}, twins{{bar(0, 0, 1), bar(0, 0, 3), bar(0, 0, 3)}};
  auto all_diagonal = bottleneck(separated, twins);
  s.require("separated diagrams with duplicate bars can discard every point",
            all_diagonal.distance == Radius{1, true} && verify_bottleneck(separated, twins, all_diagonal) &&
                brute(separated, twins) == 3);
  auto z = bottleneck(empty, empty);
  s.require("empty diagrams", z.distance == Radius{} && verify_bottleneck(empty, empty, z));
  auto ab = bottleneck(a, b);
  s.require("partial matching can discard one point on a half step",
            ab.distance == Radius{4, true} && verify_bottleneck(a, b, ab));
  s.require("diagonal endpoints have zero cost", bottleneck({{bar(2, inf, inf)}}, {}).distance == Radius{});
  s.require("different homological dimensions require discard",
            bottleneck({{bar(1, 2, 11)}}, b).distance == Radius{4, true});
  auto copy = ab;
  copy.distance = Radius{4};
  s.require("matching fails if the cost was understated", !verify_bottleneck(a, b, copy));
  copy.distance = Radius{5};
  s.require("deficiency fails if the cost was overstated", !verify_bottleneck(a, b, copy));
  copy = ab;
  copy.matching[1] = copy.matching[0];
  s.require("duplicate right column rejected", !verify_bottleneck(a, b, copy));
  copy.matching[1] = inf;
  s.require("invalid right column rejected", !verify_bottleneck(a, b, copy));
  copy = ab;
  copy.deficient.push_back(copy.deficient.front());
  s.require("one vertex cannot be counted twice", !verify_bottleneck(a, b, copy));
  copy.deficient = {inf};
  s.require("invalid deficient vertex rejected", !verify_bottleneck(a, b, copy));
  copy.deficient.clear();
  s.require("missing lower bound rejected", !verify_bottleneck(a, b, copy));

  const Diagram born{{bar(1, inf)}}, first{{bar(1, 0)}}, wrong{{bar(0, inf)}};
  auto far = bottleneck(born, first);
  s.require("largest exact stage difference", far.distance == Radius{inf} && verify_bottleneck(born, first, far));
  s.require("longest finite lifespan", bottleneck({{bar(4, 0, inf)}}, {}).distance == Radius{inf / 2, true});
  auto unequal = bottleneck(born, wrong);
  s.require("essential degree mismatch certifies infinity", !unequal.distance && verify_bottleneck(born, wrong, unequal));
  s.require("essential multiplicity mismatch", !bottleneck(first, {{bar(1, 0), bar(1, 0)}}).distance);
  s.require("a finite maximum death cannot play infinity", !bottleneck(first, {{bar(1, 0, inf)}}).distance);
  s.require("empty certificate does not prove infinity", !verify_bottleneck(born, wrong, {}));
  bool invalid = false;
  try {
    (void)bottleneck({{bar(0, 2, 1)}}, {});
  } catch (const std::invalid_argument&) {
    invalid = true;
  }
  s.require("negative lifetime rejected", invalid);
}
} // namespace

int main() {
  morphe::Suite s;
  basic(s);
  enumerations(s);
  return s.done();
}
