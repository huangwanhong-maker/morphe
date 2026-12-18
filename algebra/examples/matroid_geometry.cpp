#include "matroid_models.hpp"
#include <iostream>
#include <string_view>

using namespace matroid_examples;

static void print(const Vector& x) {
  for (auto& a : x)
    std::cout << ' ' << a.str();
}

static void case_report(std::string_view name, const Matroid& m) {
  Chow ring(m);
  auto top = fundamental(m);
  if (!balanced(m, top)) throw std::logic_error("unbalanced fundamental cycle");
  std::cout << "model " << name << ' ' << m.rank() << ' ' << m.flats().size() << ' ' << m.bases().size() << ' '
            << top.cones.size() << "\nhilbert";
  for (auto n : ring.hilbert())
    std::cout << ' ' << n;
  std::cout << "\nmu";
  auto numbers = m.reduced_numbers();
  auto mu = reduced_degrees(ring);
  for (Index j = 0; j < mu.size(); ++j)
    if (mu[j] != Q(numbers[j])) throw std::logic_error("reduced coefficients");
  print(mu);
  auto ell = ring.divisor(ample(m)), test = ring.divisor(test_divisor(m));
  auto polynomial = mixed(ring, ell, test);
  std::cout << "\nvolume";
  print(polynomial.volume);
  std::cout << '\n';
  std::vector<Heights> heights(m.dimension(), ample(m));
  for (Index i = 0; i <= m.dimension(); ++i) {
    if (integral(m, heights) != polynomial.degrees[i]) throw std::logic_error("independent divisor calculation");
    if (i < m.dimension()) heights[i] = test_divisor(m);
  }
  for (Index q = 0; q <= m.dimension() / 2; ++q) {
    auto h = hodge(ring, q, ell);
    if (!h.relations() || !verify(ring, ell, h)) throw std::logic_error("Hodge check failed");
    std::cout << "form " << q << ' ' << h.inertia.positive << ' ' << h.inertia.negative << ' ' << h.inertia.zero << ' '
              << h.primitive_inertia.positive << ' ' << h.primitive_inertia.negative << ' ' << h.primitive_inertia.zero
              << '\n';
  }
}

static void cities() {
  const auto m = Matroid::graphic(5, complete(5));
  Vector distances;
  for (Index i = 0; i < m.labels(); ++i) {
    long long x;
    if (!(std::cin >> x) || x <= 0) throw std::invalid_argument("supply ten positive integer distances");
    distances.push_back(Q(x));
  }
  for (auto speed : {Vector(m.labels(), 1), distances}) {
    auto fit = nearest(m, distances, speed);
    if (!verify(m, distances, speed, fit) || !fit.radius) throw std::logic_error("fit failed");
    std::cout << "cities " << fit.radius->str() << ' ' << initial(m, fit.point).bases().size() << ' '
              << (fit.obstruction ? fit.obstruction->circuit : 0) << ' '
              << (fit.obstruction ? fit.obstruction->element : 0);
    print(fit.point);
    std::cout << '\n';
  }
}

int main(int argc, char** argv) {
  if (argc == 2 && std::string_view(argv[1]) == "--cities") {
    cities();
    return 0;
  }
  if (argc != 1) return 2;
  case_report("K4", braid(4));
  case_report("Fano", fano());
  case_report("Vamos", vamos());
  case_report("Boolean5", Matroid::uniform(5, 5));
  case_report("U45", Matroid::uniform(5, 4));
}
