#include <morphe/algebra/integer_modules.hpp>
#include <morphe/check.hpp>
#include <numeric>

using morphe::algebra::Integer;
using morphe::algebra::Matrix;
using namespace morphe::algebra::modules;

namespace {
Matrix mat(std::size_t m, std::size_t n, std::initializer_list<Integer> a) {
  Matrix result(m, n);
  if (result.a.size() != a.size()) throw std::logic_error("test matrix shape");
  result.a = a;
  return result;
}
template <class F> bool rejects(F f) {
  try {
    f();
    return false;
  } catch (const std::exception&) {
    return true;
  }
}
} // namespace

int main() {
  morphe::Suite s;
  // SymPy hermite_normal_form(A[:,::-1].T)[::-1,::-1].T, with pivot convention reversed.
  const auto a = mat(3, 4, {2, 4, 4, 0, 6, 6, 12, 4, -2, 8, -4, 2});
  auto h = row_hermite(a);
  s.require("independent upper row Hermite", h.form == mat(3, 4, {2, 4, 4, 0, 0, 6, 0, 6, 0, 0, 0, 10}));
  s.require("witnesses", verify(h, a) && h.inverse * h.form == a && h.pivots == std::vector<std::size_t>{0, 1, 3});
  auto bad = h;
  bad.inverse(0, 0) += 1;
  s.require("corrupt inverse", !verify(bad, a));
  bad = h;
  bad.pivots[1] = 55;
  s.require("corrupt pivot", !verify(bad, a));
  bad = h;
  bad.form.a.clear();
  s.require("truncated storage", !verify(bad, a) && rejects([&] { row_hermite(bad.form); }));
  bool valid = true, unique = true, generated = true, full = true;
  for (unsigned i = 0; i < 100; ++i) {
    Matrix m(i % 6, (i / 6) % 6);
    for (std::size_t j = 0; j < m.a.size(); ++j)
      m.a[j] = int((i * i + 7 * j + 3 * i * j + j * j) % 15) - 7;
    const auto result = row_hermite(m);
    valid = valid && verify(result, m) && result.rank() == morphe::algebra::smith(m).rank();
    if (m.rows > 1)
      for (std::size_t j = 0; j < m.cols; ++j) {
        m(0, j) += Integer(-13) * m(1, j);
        std::swap(m(0, j), m(1, j));
      }
    unique = unique && row_hermite(m).form == result.form;
    Submodule sub(m);
    auto sol = sub.reduce(m);
    generated = generated && sol.exact() && m * sol.coefficients == m && sub.contains(sub.basis());
    auto k = sub.kernel();
    full = full && (m * k).is_zero() && k.cols + sub.rank() == m.cols && morphe::algebra::smith(k).rank() == k.cols;
  }
  s.require("rectangular and rank deficient certificates", valid);
  s.require("unimodular row invariance", unique);
  s.require("simultaneous right sides", generated);
  s.require("integral nullspaces", full);
  auto big = morphe::arithmetic::pow(Integer(2), 180);
  auto bh = row_hermite(mat(2, 2, {big + 1, 2, big, 2}));
  s.require("arbitrary precision Euclidean elimination", bh.form == mat(2, 2, {1, 0, 0, 2}));
  const auto m = mat(2, 3, {2, 0, 2, 0, 3, 3});
  Submodule l(m);
  auto b = mat(2, 1, {-5, 11});
  auto d = l.reduce(b);
  s.require("Euclidean residues",
            !d.exact() && d.remainder == mat(2, 1, {1, 2}) && m * d.coefficients == mat(2, 1, {-6, 9}));
  s.require("index", l.index() == Integer(6) && !Submodule(a.transpose()).index());
  auto n = mat(2, 2, {3, 0, 0, 2});
  s.require("intersection of rectangular submodules", intersection(m, n) == mat(2, 2, {6, 0, 0, 6}));
  s.require("zero intersection", intersection(mat(2, 1, {1, 2}), mat(2, 1, {2, 3})) == Matrix(2, 0));
  s.require("dimension mismatch", rejects([&] { intersection(a, n); }));

  const auto A = mat(2, 1, {0, 6}), B = mat(2, 1, {0, 4}), F = mat(2, 2, {3, 0, 1, 2});
  AbelianGroup source(A), target(B);
  Homomorphism f(source, target, F);
  s.require("relation certificate", F * A == B * f.relation_witness());
  auto ker = f.kernel();
  s.require("kernel order and inclusion", ker.group.order() == Integer(3) &&
                                              source.element_order(ker.inclusion) == Integer(3) &&
                                              f.apply(ker.inclusion).is_zero());
  s.require("infinite image", f.image().invariants() == AbelianInvariants{1, {2}} && !f.image().order());
  s.require("cokernel invariants", f.cokernel().invariants() == AbelianInvariants{0, {6}});
  s.require("infinite and finite order",
            !source.element_order(mat(2, 1, {2, 0})) && source.element_order(mat(2, 1, {0, -3})) == Integer(2));
  auto y = mat(2, 1, {-6, 8});
  auto lift = f.lift(y);
  s.require("preimage modulo relations", lift && f.apply(lift->elements) == target.canonical(y));
  auto replay = F * lift->elements;
  auto correction = B * lift->relations;
  for (std::size_t j = 0; j < replay.a.size(); ++j)
    replay.a[j] += correction.a[j];
  s.require("preimage witness", replay == y);
  s.require("outside image", !f.lift(mat(2, 1, {3, 2})) && !f.lift(mat(2, 1, {1, 0})));
  s.require("relation obstruction", rejects([&] { Homomorphism invalid(source, target, Matrix::identity(2)); }));
  s.require("mixed relation order", AbelianGroup(m).element_order(mat(2, 1, {1, 1})) == Integer(6));
  bool cyclic = true;
  for (int p = 1; p <= 8; ++p)
    for (int q = 1; q <= 8; ++q)
      for (int k = 0; k < q; ++k) {
        auto make = [&] {
          return Homomorphism(AbelianGroup(mat(1, 1, {p})), AbelianGroup(mat(1, 1, {q})), mat(1, 1, {k}));
        };
        if (k * p % q) {
          cyclic = cyclic && rejects(make);
          continue;
        }
        auto map = make();
        int image = q / std::gcd(q, k);
        cyclic = cyclic && map.image().order() == Integer(image) && map.kernel().group.order() == Integer(p / image) &&
                 map.cokernel().order() == Integer(q / image);
        for (int j = 0; j < q; ++j) {
          bool hit = false;
          for (int r = 0; r < p; ++r)
            if (k * r % q == j) hit = true;
          auto witness = map.lift(mat(1, 1, {j}));
          cyclic = cyclic && bool(witness) == hit && (!hit || map.apply(witness->elements) == mat(1, 1, {j}));
        }
      }
  s.require("all maps and lifts on cyclic groups through order eight", cyclic);
  AbelianGroup zero(Matrix(0, 0)), free(Matrix(2, 0));
  Homomorphism kill(free, zero, Matrix(0, 2));
  s.require("map to trivial group", kill.kernel().group.invariants() == AbelianInvariants{2, {}} &&
                                        kill.image().invariants().trivial() && kill.cokernel().invariants().trivial());
  return s.done();
}
