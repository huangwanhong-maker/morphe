#pragma once
#include "../examples/sheaf_models.hpp"
#include <morphe/check.hpp>

using namespace sheaf_examples;
using morphe::Suite;
using s::Complex;
using s::Map;

template <class Error = std::invalid_argument> void rejects(Suite& suite, std::string_view what, auto f) {
  try {
    f();
  } catch (const Error&) {
    suite.require(what, true);
    return;
  }
  suite.require(what, false);
}
inline Map identity(const Complex& a) {
  Map out;
  for (auto& m : a.metric)
    out.push_back(Matrix::identity(m.rows));
  return out;
}

inline Q energy(const Matrix& form, const Matrix& x) { return (x.transpose() * form * x)(0, 0); }
