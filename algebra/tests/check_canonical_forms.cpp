#include <morphe/algebra/canonical_forms.hpp>
#include <morphe/check.hpp>
#include <random>

using namespace morphe::algebra::polynomial_matrix;
namespace {
template <class F> bool rejects(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return true;
  }
  return false;
}
} // namespace
int main() {
  morphe::Suite s;
  const auto x = Poly::x(), a = x - 2, b = x * x + 1;
  const auto zero = Matrix(0, 0);
  s.require("inverse of the empty linear map", zero.inverse() == Matrix::identity(0));
  s.require("singular linear map", rejects([] { Matrix(1, 1).inverse(); }));
  s.require("empty matrix", verify(zero, frobenius(zero)) && verify(zero, jordan_chevalley(zero)));
  Matrix block(7, 7);
  block(0, 0) = 2;
  block(1, 1) = 2;
  block(2, 2) = 2;
  block(1, 2) = 1;
  block(3, 4) = -1;
  block(4, 3) = 1;
  block(5, 6) = -1;
  block(6, 5) = 1;
  block(3, 5) = 1;
  block(4, 6) = 1;
  Matrix nil(7, 7);
  nil(1, 2) = nil(3, 5) = nil(4, 6) = 1;
  Matrix transform = Matrix::identity(7);
  transform(1, 4) = Q(3, 5);
  transform(4, 0) = 2;
  transform(3, 5) = Q(-13, 2);
  transform(5, 2) = Q(11, 3);
  transform(0, 6) = -3;
  const auto inv = transform.inverse();
  auto m = transform * block * inv;
  auto form = frobenius(m);
  s.require("mixed split and nonsplit rational factors", form.factors == std::vector<Poly>{a, a * a * b * b});
  s.require("rational certificate", verify(m, form) && m * form.basis == form.basis * form.canonical());
  s.require("minimal polynomial", form.minimal() == a * a * b * b && evaluate(form.minimal(), m).is_zero());
  s.require("characteristic polynomial", form.characteristic() == a * a * a * b * b);
  s.require("constant and trace coefficients", form.characteristic().coefficient(0) == -m.determinant() &&
                                                   form.characteristic().coefficient(6) == -m.trace());
  auto decomposition = jordan_chevalley(m, form);
  s.require("commuting nilpotent component from nonsplit block", decomposition.nilpotent == transform * nil * inv);
  s.require("semisimple component",
            decomposition.semisimple == transform * (block - nil) * inv && verify(m, decomposition));
  s.require("square-free annihilator", decomposition.square_free_annihilator == a * b);
  auto witness = similarity(m, block);
  s.require("constructive similarity", witness && !witness->determinant().is_zero() && m * (*witness) == *witness * block);
  s.require("distinct despite same characteristic polynomial", !similarity(m, block - nil));
  auto primary = projector(m, a * a, b * b);
  Matrix split(7, 7);
  split(0, 0) = split(1, 1) = split(2, 2) = 1;
  s.require("primary projector", primary == transform * split * inv && primary * primary == primary);
  s.require("complementary projectors", primary + projector(m, b * b, a * a) == Matrix::identity(7));
  s.require("noncoprime rejected", rejects([&] { projector(m, a * b, a * b); }));
  s.require("underpowered factors rejected", rejects([&] { projector(m, a, b); }));
  auto bad = form;
  bad.factors.back() = x;
  s.require("corrupt invariant", !verify(m, bad) && rejects([&] { jordan_chevalley(m, bad); }));
  bad = form;
  bad.inverse(1, 1) += 1;
  s.require("corrupt inverse", !verify(m, bad));
  auto corrupted = decomposition;
  corrupted.square_free_annihilator *= a;
  s.require("repeated annihilator rejected", !verify(m, corrupted));
  corrupted = decomposition;
  corrupted.nilpotent = m;
  corrupted.semisimple = Matrix(7, 7);
  corrupted.square_free_annihilator = x;
  s.require("false nilpotence rejected", !verify(m, corrupted));
  auto jordan = companions({a * a * a * a * a * a * a});
  auto lifted = jordan_chevalley(jordan);
  s.require("high order lift", lifted.semisimple == Q(2) * Matrix::identity(7) && verify(jordan, lifted));
  const auto p = companions({x, x, x * x, x * x}), q = companions({x * x, x * x, x * x});
  auto fp = frobenius(p), fq = frobenius(q);
  s.require("characteristic and minimal do not determine similarity",
            fp.minimal() == fq.minimal() && fp.characteristic() == fq.characteristic() && !similarity(p, q));
  s.require("different dimensions", !similarity(m, p));
  s.require("malformed matrix", rejects([] { frobenius(Matrix(2, 1)); }));
  s.require("constant or nonmonic blocks", rejects([&] { companions({3 * x}); }) && rejects([] { companions({1}); }));
  // Independent characteristic samples by ordinary rational elimination.
  std::mt19937 rng(98);
  bool ok = true;
  for (size_t n = 1; n <= 6; ++n)
    for (int i = 0; i < 5; ++i) {
      Matrix matrix(n, n);
      for (auto& entry : matrix.a)
        entry = Q(int(rng() % 7) - 3);
      const auto f = frobenius(matrix);
      ok &= verify(matrix, f) && evaluate(f.minimal(), matrix).is_zero();
      const auto poly = f.characteristic();
      for (int t = -3; t <= 4; ++t)
        ok &= poly.at(t) == (Q(t) * Matrix::identity(n) - matrix).determinant();
      ok &= verify(matrix, jordan_chevalley(matrix, f));
    }
  s.require("30 matrices, direct determinant interpolation and additive parts", ok);
  return s.done();
}
