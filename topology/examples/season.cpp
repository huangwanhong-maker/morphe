// Read N, then N planar integer points. Transfer to any subsequent query pairs.
// The Python reference in tests/season_reference.py prepares the observations.
#include <morphe/topology/circle_coordinates.hpp>
#include <morphe/topology/flag_filtration.hpp>

#include <iostream>
#include <utility>

namespace {
using namespace morphe::topology;
using namespace morphe::topology::circular;
using Point = std::pair<long long, long long>;
Point read_point() {
  constexpr long long bound = 10000000;
  long long x, y;
  if (!(std::cin >> x >> y) || x < -bound || y < -bound || x > bound || y > bound)
    throw std::invalid_argument("expected a pair of integers in [-10^7,10^7]");
  return {x, y};
}

Index distance2(Point x, Point y) {
  auto a = x.first - y.first, b = x.second - y.second;
  auto d = static_cast<unsigned long long>(a * a + b * b);
  if (d > std::numeric_limits<Index>::max()) throw std::overflow_error("grade outside size_t");
  return static_cast<Index>(d);
}

std::optional<Rational> transfer(const SimplicialComplex& k, const Circle& c, Index scale, Point query,
                                 std::span<const Point> training) {
  std::vector<std::pair<Index, Index>> candidates;
  for (Index i = 0; i < training.size(); ++i) {
    auto d = distance2(training[i], query);
    if (d < scale) candidates.emplace_back(d, i);
  }
  std::sort(candidates.begin(), candidates.end());
  Simplex vertices;
  Values weights;
  for (auto [d, v] : candidates) {
    Simplex test = vertices;
    test.push_back(v);
    std::sort(test.begin(), test.end());
    if (!k.contains(test)) continue;
    vertices.push_back(v);
    weights.emplace_back(Integer(scale - d));
    if (vertices.size() == 3) break;
  }
  if (vertices.empty()) return {};
  return interpolate(k, c, vertices, weights);
}
} // namespace

int main() try {
  Index train;
  if (!(std::cin >> train) || train < 4 || train > 128)
    throw std::invalid_argument("use 4 to 128 landmarks in this dense example");
  std::vector<Point> points(train);
  for (auto& x : points)
    x = read_point();
  std::vector<FlagEdge> edges;
  for (Index i = 0; i < train; ++i)
    for (Index j = i + 1; j < train; ++j)
      edges.push_back({i, j, distance2(points[i], points[j])});
  auto [k, f] = flag_filtration(train, edges, 2);
  auto bars = persistence(k, f, 47);
  Index best = 0, widest = 0;
  for (Index i = 0; i < bars.bars.size(); ++i) {
    const auto& r = bars.bars[i];
    if (!r.death) throw std::logic_error("complete 2-skeleton has trivial H1");
    if (*r.death > r.birth) std::cout << "bar " << r.birth << " " << *r.death << "\n";
    if (*r.death - r.birth > widest) {
      best = i;
      widest = *r.death - r.birth;
    }
  }
  if (!widest) throw std::domain_error("no positive lifetime");
  auto stage = std::midpoint(bars.bars[best].birth, *bars.bars[best].death);
  auto slice = at(k, f, bars, best, stage);
  auto& s = slice.complex;
  auto z = integer_lift(slice);
  if (!verify_lift(s, slice.cocycle, slice.prime, z) || !std::holds_alternative<Cochain>(z))
    throw std::domain_error("no verified integer lift");
  auto c = smooth(s, std::get<Cochain>(z));
  if (!verify_circle(s, c)) throw std::logic_error("invalid minimizer");
  std::cout << "stage " << stage << " " << s.count(1) << " " << s.count(2) << " " << c.multiplicity.str() << " "
            << c.energy.str() << "\n";
  for (Index i = 0; i < s.vertices; ++i)
    std::cout << "vertex " << i << " " << c.phase[i].str() << "\n";
  for (Index i = 0; i < s.count(1); ++i) {
    const auto& e = s.simplices[1][i];
    std::cout << "edge " << e[0] << " " << e[1] << " " << c.cocycle[i].str() << "\n";
  }
  for (Index j = 0; std::cin >> std::ws && !std::cin.eof(); ++j) {
    auto phase = transfer(s, c, stage, read_point(), points);
    std::cout << "sample " << j << " " << (phase ? phase->str() : "missing") << "\n";
  }
  return 0;
} catch (const std::exception& error) {
  std::cerr << error.what() << "\n";
  return 1;
}
