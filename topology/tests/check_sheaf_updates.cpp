#include "sheaf_cases.hpp"
#include <morphe/topology/sheaf_updates.hpp>
#include <random>

static void channels(Suite& suite) {
  auto t = sensors();
  auto& a = t.stages[1];
  auto r = s::restrict_to(t, 0, 1)[0], d = a.outgoing(0);
  s::Measurements m(d.transpose() * a.metric[1] * d, a.metric[0], r);
  auto old = m.reduction().form;
  suite.require("starting response", m.verify() && old == s::laplacian(t, 0, 1, 0).up());
  auto first = m.add(row({0, 1, 0, -1, 0}), 1);
  suite.require("free reading", first.removes_ambiguity && first.coefficient == Q(0));
  suite.require("new reading resolves y", m.reduction().ambiguity.cols == 1 && m.reduction().extension(3, 1) == Q(1));
  suite.require("energy unchanged", m.verify() && old == m.reduction().form);
  auto second = m.add(row({1, 0, -1, -1, 0}), 4);
  suite.require("constrained reading", !second.removes_ambiguity && second.coefficient == Q(20, 29));
  suite.require("constrained innovation", second.response == row({Q(3, 5), Q(-8, 5)}));
  auto late = s::laplacian(t, 0, 2, 0);
  suite.require("new fit matches full elimination", m.verify() && m.reduction().extension == late.source.extension);
  suite.require("new energy matches full elimination", m.reduction().form == late.up());
  suite.require("energy change", late.up() - old == second.coefficient * (second.response.transpose() * second.response));
  rejects(suite, "no downdates", [&] { m.add(row({1, 0, 0, 0, 0}), -1); });
  rejects(suite, "positive precision only", [&] { m.add(row({1, 0, 0, 0, 0}), 0); });
  rejects(suite, "row shape", [&] { m.add(row({1, 2}), 2); });
  suite.require("unmodified after invalid readings", m.verify() && m.reduction().form == late.up());
}

static void stress(Suite& suite) {
  std::mt19937 rng(2026);
  auto values = [&](Index n, Index p) {
    Matrix m(n, p);
    for (auto& q : m.a)
      q = Q(static_cast<int>(rng() % 5) - 2);
    return m;
  };
  // Mix unobserved, partially observed and fully observed systems.
  for (Index n = 2; n <= 6; ++n)
    for (Index p : {Index(0), n / 2, n}) {
      auto m = values(n, n), g = Matrix::identity(n) + m.transpose() * m;
      auto r = values(p, n);
      while (r.rank() != p)
        r = values(p, n);
      auto base = values(n % 3, n);
      auto k = base.transpose() * base;
      s::Measurements forward(k, g, r), reverse(k, g, r);
      s::Matrices rows;
      for (Index i = 0; i < n + 2; ++i)
        rows.push_back(values(1, n));
      rows.push_back(rows.front());
      rows.push_back(Matrix(1, n));
      bool exact = forward.verify(), monotone = true;
      for (Index i = 0; i < rows.size(); ++i) {
        auto before = forward.reduction();
        auto u = rows[i];
        Q weight(i + 1, n);
        auto inc = forward.add(u, weight);
        auto& now = forward.reduction();
        k = k + weight * (u.transpose() * u);
        auto full = s::Measurements(k, g, r);
        exact = exact && forward.verify() && forward.energy() == k && now.extension == full.reduction().extension &&
                now.form == full.reduction().form && forward.free_covariance() == full.free_covariance() &&
                forward.compliance() == full.compliance();
        monotone = monotone && inc.coefficient >= Q(0) &&
                   before.ambiguity.cols == now.ambiguity.cols + Index(inc.removes_ambiguity) &&
                   now.form - before.form == inc.coefficient * (inc.response.transpose() * inc.response);
      }
      for (Index j = rows.size(); j > 0; --j)
        reverse.add(rows[j - 1], Q(j, n));
      suite.require("stream agrees with full solve at every reading", exact);
      suite.require("positive rank-one change and ambiguity accounting", monotone);
      suite.require("order independent", reverse.verify() && forward.energy() == reverse.energy() &&
                                             forward.reduction().form == reverse.reduction().form &&
                                             forward.reduction().extension == reverse.reduction().extension &&
                                             forward.compliance() == reverse.compliance() &&
                                             forward.free_covariance() == reverse.free_covariance());
    }
  s::Measurements empty(Matrix(0, 0), Matrix(0, 0), Matrix(0, 0));
  auto increment = empty.add(Matrix(1, 0), 3);
  suite.require("empty stream", empty.verify() && increment.response.cols == 0 && !increment.removes_ambiguity);
}

int main() {
  Suite suite;
  channels(suite);
  stress(suite);
  return suite.done();
}
