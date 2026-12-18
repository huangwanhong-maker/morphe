#include <morphe/check.hpp>
#include <morphe/topology/cubical.hpp>
#include <morphe/topology/bottleneck.hpp>

#include <algorithm>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string_view>

namespace {
using namespace morphe::topology;
using Grid = CubicalFiltration;
using Values = std::vector<Grid::Stage>;
using Shape = std::vector<std::size_t>;
using Flags = std::vector<bool>;
constexpr auto V = CubicalSamples::vertices;
constexpr auto T = CubicalSamples::top_cells;
constexpr auto gap = std::nullopt;
constexpr auto limit = std::numeric_limits<std::size_t>::max();

void examples(morphe::Suite& s) {
  Grid pixels({2, 2}, T, {0, gap, gap, 1});
  Grid points({2, 2}, V, {0, gap, gap, 1});
  s.require("closed pixels meet at one corner", pixels.diagram().betti(0, 1) == 1);
  s.require("vertex samples have no diagonal edge", points.diagram().betti(0, 1) == 2);
  s.require("top cells have an extra vertex along each open axis", pixels.lattice_shape() == Shape{3, 3});
  s.require("index to coordinates", pixels.coordinates(5) == Shape{1, 2});
  s.require("a valid maximum stage survives", Grid({1}, T, {limit}).diagram().betti(0, limit) == 1);
  s.require("all masked pixels leave no cells", Grid({2}, T, {gap, gap}).diagram().intervals.empty());
  s.require("a vertex-only singleton", Grid({1}, V, {4}).complex().counts() == Shape{1});
  for (auto p : {V, T}) {
    Grid circle({1}, p, {1}, {true});
    s.require("a single periodic sample has an edge loop", circle.diagram().betti(1, 1) == 1);
    Grid cylinder({3, 4}, p, Values(12, 3), {false, true});
    auto d = cylinder.diagram();
    s.require("mixed boundary is a cylinder", d.betti(0, 3) == 1 && d.betti(1, 3) == 1 && d.betti(2, 3) == 0);
    for (unsigned k = 1; k <= 6; ++k) {
      auto torus = Grid(Shape(k, 1), p, {1}, Flags(k, true));
      torus.complex().validate();
      auto bars = torus.diagram();
      bool ranks = true;
      std::size_t expected = 1;
      for (unsigned j = 0; j <= k; ++j) {
        ranks &= bars.betti(j, 1) == expected;
        expected = expected * (k - j) / (j + 1);
      }
      s.require("periodic product has binomial ranks", ranks);
    }

    for (unsigned k = 2, count = 9; k <= 4; ++k, count *= 3) {
      Values samples(count, 2);
      samples[count / 2] = 9;
      auto hollow = Grid(Shape(k, 3), p, samples);
      hollow.complex().validate();
      auto bars = hollow.diagram();
      s.require("one cavity from removing the centre", bars.betti(k - 1, 2) == 1 && bars.betti(k - 1, 8) == 1);
      s.require("filled box is contractible",
                bars.betti(k - 1, 9) == 0 && bars.betti(0, 9) == 1 && bars.intervals.size() == 2);
      auto bar = bars.intervals.back();
      s.require("creator and killer track stages", bar.killer && hollow.filtration().stage(k, *bar.killer) == 9 &&
                                                       hollow.filtration().stage(k - 1, bar.creator) == 2);
      if (p == T) {
        auto cell = hollow.cube(k, *bar.killer);
        s.require("killer identifies the central voxel", hollow.coordinates(cell.origin) == Shape(k, 1));
      }
      samples[count / 2] = gap;
      Grid open(Shape(k, 3), p, samples);
      s.require("absence leaves a permanent cavity", open.diagram().betti(k - 1, limit) == 1);
      auto inclusion = open.inclusion_into(hollow);
      s.require("closing the cavity is an inclusion", inclusion && inclusion->shift == 0 && !hollow.inclusion_into(open));
    }
  }
}

bool commutes(const Grid& a, const Grid& b, const CubicalInclusion& inclusion) {
  auto x = a.complex().chain_complex(), y = b.complex().chain_complex();
  const auto& f = inclusion.image;
  for (std::size_t k = 0; k < x.n.size(); ++k)
    for (std::size_t i = 0; i < x.n[k]; ++i) {
      auto j = f[k][i];
      if (a.cube(k, i) != b.cube(k, j)) return false;
      if (k == 0) continue;
      auto v = x.boundary[k].columns[i];
      for (auto& e : v)
        e.index = f[k - 1][e.index];
      const auto& w = y.boundary[k].columns[j];
      if (v.size() != w.size()) return false;
      for (std::size_t t = 0; t < v.size(); ++t)
        if (v[t].index != w[t].index || v[t].value != w[t].value) return false;
    }
  return true;
}

void write_diagram(const Values& values, const PersistenceDiagram& d) {
  for (auto v : values)
    std::cout << (v ? int(*v) : -1) << " ";
  std::cout << d.intervals.size();
  for (const auto& bar : d.intervals)
    std::cout << " " << bar.dimension << " " << bar.birth << " " << (bar.death ? int(*bar.death) : -1);
  std::cout << "\n";
}

void sweeps(morphe::Suite& s, bool dump) {
  std::mt19937 rng(191);
  for (unsigned d = 1; d <= 4; ++d) {
    for (auto p : {V, T}) {
      bool euler = true, stable = true, natural = true, full = true, witnesses = true;
      for (unsigned run = 0; run < 24; ++run) {
        Shape shape(d);
        Flags flags(d);
        std::size_t n = 1;
        for (unsigned a = 0; a < d; ++a) {
          shape[a] = 2 + rng() % (d >= 3 ? 2 : 4);
          flags[a] = ((run >> a) & 1) != 0;
          n *= shape[a];
        }
        Values x(n), y(n), z(n);
        std::size_t shift = 0, reverse = 0;
        for (std::size_t i = 0; i < n; ++i) {
          z[i] = rng() % 7;
          if (run % 3 != 0 && rng() % 5 == 0) continue;
          x[i] = rng() % 8 + 2;
          y[i] = *x[i] + rng() % 5 - 2;
          if (*x[i] < *y[i])
            shift = std::max(shift, *y[i] - *x[i]);
          else
            reverse = std::max(reverse, *x[i] - *y[i]);
        }
        Grid a(shape, p, x, flags), b(shape, p, y, flags), c(shape, p, z, flags);
        a.complex().validate();
        const auto ab = *a.inclusion_into(b), ba = *b.inclusion_into(a), ac = *a.inclusion_into(c),
                   bc = *b.inclusion_into(c);
        natural &= ab.shift == shift && ba.shift == reverse && commutes(a, c, ac) && ac.shift <= ab.shift + bc.shift;
        for (std::size_t k = 0; k < ac.image.size(); ++k)
          for (std::size_t i = 0; i < ac.image[k].size(); ++i)
            natural &= ac.image[k][i] == bc.image[k][ab.image[k][i]];
        auto da = a.diagram(), db = b.diagram(), dc = c.diagram();
        auto cert = bottleneck(da, db);
        stable &= cert.distance && *cert.distance <= BottleneckRadius{std::max(shift, reverse)};
        witnesses &= verify_bottleneck(da, db, cert);
        auto dz = a.diagram(true);
        std::size_t accounted = 0;
        for (const auto& bar : dz.intervals)
          accounted += bar.essential() ? 1 : 2;
        auto counts = a.complex().counts();
        full &= accounted == std::accumulate(counts.begin(), counts.end(), std::size_t(0));
        for (std::size_t t = 0; t <= 11; ++t) {
          int total = 0;
          for (std::size_t k = 0; k <= d; ++k) {
            int contribution = -int(da.betti(k, t));
            for (std::size_t i = 0; i < a.complex().cells(k); ++i)
              contribution += a.filtration().stage(k, i) <= t;
            total += k % 2 ? -contribution : contribution;
          }
          euler &= total == 0;
        }
        if (dump) {
          std::cout << d << " " << (p == T);
          for (auto size : shape)
            std::cout << " " << size;
          for (auto flag : flags)
            std::cout << " " << flag;
          std::cout << "\n";
          write_diagram(x, da);
          write_diagram(y, db);
          write_diagram(z, dc);
          auto distance = [](const auto& r) { return r ? int(2 * r->whole + r->half) : -1; };
          std::cout << distance(cert.distance) << " " << distance(bottleneck(da, dc).distance) << "\n";
        }
      }
      if (dump) continue;
      s.require("signed cell counts agree with every sublevel Euler characteristic", euler);
      s.require("including tied pairs accounts for every cell", full);
      s.require("least shifts, naturality and composition of inclusions", natural);
      s.require("bottleneck stability for a fixed mask", stable);
      s.require("optimality witnesses verify", witnesses);
    }
  }
}

void invalid(morphe::Suite& s) {
  auto refused = [&](auto f) {
    bool threw = false;
    try {
      f();
    } catch (const std::invalid_argument&) {
      threw = true;
    } catch (const std::out_of_range&) {
      threw = true;
    } catch (const std::overflow_error&) {
      threw = true;
    }
    s.require("invalid lattice, size or inclusion rejected", threw);
  };
  refused([] { Grid({}, T, {1}); });
  refused([] { Grid(Shape(7, 1), V, {1}); });
  refused([] { Grid({0}, V, {}); });
  refused([] { Grid({2}, V, {5}); });
  refused([] { Grid({1}, T, {1}, {true, true}); });
  refused([] { Grid({limit}, T, {}); });
  refused([] { Grid({limit, 3}, V, {}); });
  refused([] { Grid({1}, static_cast<CubicalSamples>(3), {1}); });
  refused([] { Grid({1}, V, {1}).coordinates(1); });
  refused([] { Grid({1}, V, {1}).inclusion_into(Grid({1}, V, {1}, {true})); });
  refused([] { Grid({1}, V, {1}).inclusion_into(Grid({1}, T, {1})); });
}
} // namespace

int main(int argc, char** argv) {
  morphe::Suite s;
  if (argc == 2 && std::string_view(argv[1]) == "--export") {
    sweeps(s, true);
    return 0;
  }
  examples(s);
  sweeps(s, false);
  invalid(s);
  return s.done();
}
