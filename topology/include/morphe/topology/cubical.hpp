// Cubical V and T constructions (Bleile et al., arXiv:2102.11397).
// See topology/cubical.md for conventions, cost and natural inclusions.
#pragma once

#include <morphe/topology/persistence.hpp>

#include <algorithm>
#include <bit>
#include <compare>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace morphe::topology {

enum class CubicalSamples { vertices, top_cells };

// An elementary cube is based at a lattice vertex, with a positive unit
// interval along each set bit of directions. Last coordinate varies fastest.
struct Cube {
  unsigned directions;
  std::size_t origin;
  auto operator<=>(const Cube&) const = default;
};

struct CubicalInclusion {
  std::size_t shift = 0;
  std::vector<std::vector<std::size_t>> image; // by dimension and source cell
};

class CubicalFiltration {
public:
  using Stage = std::optional<std::size_t>; // missing = absent from every sublevel

  CubicalFiltration(std::vector<std::size_t> shape, CubicalSamples placement, const std::vector<Stage>& stages,
                    std::vector<bool> periodic = {})
      : extent_(shape), periodic_(std::move(periodic)) {
    const std::size_t d = shape.size();
    if (d == 0 || d > 6) throw std::invalid_argument("expected one to six cubical axes");
    if (periodic_.empty()) periodic_.resize(d);
    if (periodic_.size() != d) throw std::invalid_argument("expected a periodicity flag per axis");
    if (placement != CubicalSamples::top_cells && placement != CubicalSamples::vertices)
      throw std::invalid_argument("unknown cubical sample placement");
    const bool top = placement == CubicalSamples::top_cells;
    std::size_t samples = 1;
    stride_.resize(d);
    for (std::size_t a = d; a-- > 0;) {
      if (shape[a] == 0) throw std::invalid_argument("empty cubical axis");
      samples = product(samples, shape[a]);
      if (top && !periodic_[a]) {
        if (shape[a] == std::numeric_limits<std::size_t>::max()) throw std::overflow_error("too many lattice vertices");
        ++extent_[a];
      }
      stride_[a] = lattice_size_;
      lattice_size_ = product(lattice_size_, extent_[a]);
    }
    if (stages.size() != samples) throw std::invalid_argument("cubical sample count disagrees with shape");
    const unsigned full = (1u << d) - 1;
    // One ordered map per direction set. Unobserved portions of the
    // lattice need no storage. The mapped values start as stages and
    // become basis indices once the complexes have been assembled.
    std::vector<std::map<std::size_t, std::size_t>> cells(full + 1);
    for (std::size_t s = 0; s < samples; ++s) {
      if (!stages[s]) continue;
      std::size_t vertex = 0, k = s;
      for (std::size_t a = d; a-- > 0;) {
        vertex += (k % shape[a]) * stride_[a];
        k /= shape[a];
      }
      cells[top ? full : 0].emplace_hint(cells[top ? full : 0].end(), vertex, *stages[s]);
    }
    if (top) {
      for (unsigned mask = full; mask; --mask) {
        for (unsigned bits = mask; bits; bits &= bits - 1) {
          const unsigned a = std::countr_zero(bits);
          auto& faces = cells[mask ^ (1u << a)];
          for (const auto& [v, grade] : cells[mask]) {
            for (auto w : {v, *successor(v, a)}) {
              auto it = faces.try_emplace(w, grade).first;
              it->second = std::min(it->second, grade);
            }
          }
        }
      }
    } else {
      for (unsigned mask = 1; mask <= full; ++mask) {
        const unsigned a = std::countr_zero(mask);
        const auto& faces = cells[mask & (mask - 1)];
        auto& cubes = cells[mask];
        for (const auto& [v, grade] : faces) {
          auto next = successor(v, a);
          if (!next) continue;
          auto it = faces.find(*next);
          if (it != faces.end()) cubes.emplace_hint(cubes.end(), v, std::max(grade, it->second));
        }
      }
    }
    basis_.resize(d + 1);
    if (d > 2) {
      complex_.higher.resize(d - 2);
      filtration_.higher.resize(d - 2);
    }
    for (unsigned m = 0; m <= full; ++m) {
      const unsigned k = std::popcount(m);
      auto& grades = k == 0   ? filtration_.vertex
                     : k == 1 ? filtration_.edge
                     : k == 2 ? filtration_.face
                              : filtration_.higher[k - 3];
      for (auto& [v, grade] : cells[m]) {
        grades.push_back(grade);
        grade = basis_[k].size();
        basis_[k].push_back({m, v});
      }
    }
    complex_.name = "filtered cubical lattice";
    complex_.vertices = basis_[0].size();
    for (const auto [m, v] : basis_[1]) {
      auto w = *successor(v, std::countr_zero(m));
      complex_.edges.push_back({cells[0].at(v), cells[0].at(w)});
    }
    if (d >= 2) {
      for (const auto [m, v] : basis_[2]) {
        const unsigned j = m & (m - 1), i = m ^ j;
        const auto vi = *successor(v, std::countr_zero(i)), vj = *successor(v, std::countr_zero(j));
        complex_.faces.push_back(
            {cells[0].at(v), {{cells[i].at(v), 1}, {cells[j].at(vi), 1}, {cells[i].at(vj), -1}, {cells[j].at(v), -1}}});
      }
    }
    // Product orientation: sum (-1)^r (upper_r - lower_r).
    // Only opposing faces on a one-vertex periodic axis can coincide.
    for (std::size_t k = 3; k <= d; ++k) {
      for (const auto [m, v] : basis_[k]) {
        Chain boundary;
        int sign = 1;
        for (unsigned bits = m; bits; bits &= bits - 1, sign = -sign) {
          const unsigned a = std::countr_zero(bits);
          auto w = *successor(v, a);
          if (w == v) continue;
          const auto& faces = cells[m ^ (1u << a)];
          boundary.push_back({faces.at(v), -sign});
          boundary.push_back({faces.at(w), sign});
        }
        std::sort(boundary.begin(), boundary.end(), [](const auto& x, const auto& y) { return x.index < y.index; });
        complex_.higher[k - 3].push_back(std::move(boundary));
      }
    }
  }

  const CWComplex& complex() const { return complex_; }
  const Filtration& filtration() const { return filtration_; }
  const std::vector<std::size_t>& lattice_shape() const { return extent_; }
  const std::vector<bool>& periodic_axes() const { return periodic_; }
  const Cube& cube(std::size_t dim, std::size_t index) const { return basis_.at(dim).at(index); }

  std::vector<std::size_t> coordinates(std::size_t origin) const {
    if (origin >= lattice_size_) throw std::out_of_range("vertex outside lattice");
    std::vector<std::size_t> p(extent_.size());
    for (std::size_t a = 0; a < p.size(); ++a)
      p[a] = origin / stride_[a] % extent_[a];
    return p;
  }

  PersistenceDiagram diagram(bool zero_length = false) const {
    return persistent_homology(complex_, filtration_, zero_length);
  }

  // Least uniform nonnegative stage shift inducing the identity-on-cubes
  // inclusion into other. A missing target cell obstructs this morphism.
  std::optional<CubicalInclusion> inclusion_into(const CubicalFiltration& other) const {
    if (extent_ != other.extent_ || periodic_ != other.periodic_) throw std::invalid_argument("cubical lattices differ");
    CubicalInclusion result;
    result.image.resize(basis_.size());
    for (std::size_t k = 0; k < basis_.size(); ++k) {
      auto& image = result.image[k];
      const auto& target = other.basis_[k];
      std::size_t j = 0;
      for (const auto& cell : basis_[k]) {
        while (j < target.size() && target[j] < cell)
          ++j;
        if (j == target.size() || target[j] != cell) return std::nullopt;
        const auto from = filtration_.stage(k, image.size()), to = other.filtration_.stage(k, j);
        if (to > from) result.shift = std::max(result.shift, to - from);
        image.push_back(j++);
      }
    }
    return result;
  }

private:
  static std::size_t product(std::size_t x, std::size_t y) {
    if (x > std::numeric_limits<std::size_t>::max() / y) throw std::overflow_error("lattice size overflow");
    return x * y;
  }

  std::optional<std::size_t> successor(std::size_t v, unsigned a) const {
    const auto step = stride_[a], last = extent_[a] - 1;
    if (v / step % extent_[a] < last) return v + step;
    if (!periodic_[a]) return std::nullopt;
    return v - last * step;
  }

  std::vector<std::size_t> extent_, stride_;
  std::vector<bool> periodic_;
  std::size_t lattice_size_ = 1;
  CWComplex complex_;
  Filtration filtration_;
  std::vector<std::vector<Cube>> basis_;
};

} // namespace morphe::topology
