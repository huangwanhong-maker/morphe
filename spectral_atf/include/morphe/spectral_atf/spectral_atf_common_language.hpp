#pragma once

// ============================================================================
// morphe/spectral_atf/spectral_atf_common_language.hpp
// Pure Zero-I/O C++20 Foundation Header for Common Language IV:
// Spectral Geometry and Arithmetic Tensor Fields (ATF, L_Spec).
//
// ADR 0281 | Author: Wanhong Huang
// Strict Policy: Pure mathematical computations only (zero file/stdio/network I/O,
// zero global mutable state, deterministic IEEE-754 double & int64 arithmetic).
// ============================================================================

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace morphe::spectral_atf {

// ----------------------------------------------------------------------------
// 1. Exact Dual-Place Arithmetic Tensor Field (ATF) Primitives (Suite SA1)
// ----------------------------------------------------------------------------

struct IntMat2 {
    int64_t a11{0}, a12{0}, a21{0}, a22{0};
};

inline int64_t mod_pos(int64_t x, int64_t p) noexcept {
    const int64_t r = x % p;
    return r < 0 ? r + p : r;
}

inline IntMat2 mat2_mul(const IntMat2& A, const IntMat2& B) noexcept {
    return {
        A.a11 * B.a11 + A.a12 * B.a21,
        A.a11 * B.a12 + A.a12 * B.a22,
        A.a21 * B.a11 + A.a22 * B.a21,
        A.a21 * B.a12 + A.a22 * B.a22
    };
}

inline int64_t mat2_tr(const IntMat2& A) noexcept { return A.a11 + A.a22; }
inline int64_t mat2_det(const IntMat2& A) noexcept { return A.a11 * A.a22 - A.a12 * A.a21; }

inline IntMat2 mat2_mod(const IntMat2& A, int64_t p) noexcept {
    return {mod_pos(A.a11, p), mod_pos(A.a12, p), mod_pos(A.a21, p), mod_pos(A.a22, p)};
}

inline int64_t padic_valuation(int64_t x, int64_t p) noexcept {
    if (x == 0 || p <= 1) return -1; // infinity sentinel
    int64_t ax = x < 0 ? -x : x;
    int64_t v = 0;
    while (ax % p == 0) {
        ax /= p;
        ++v;
    }
    return v;
}

struct DualPlaceAuditRow {
    int64_t prime;
    int64_t tr_arch;
    int64_t tr_mod_p;
    int64_t tr_of_mod_p;
    int64_t det_arch;
    int64_t det_mod_p;
    int64_t det_of_mod_p;
    int64_t v_p_det;
    bool trace_compatible;
    bool det_compatible;
};

inline DualPlaceAuditRow audit_dual_place_mat2(const IntMat2& A, int64_t p) noexcept {
    const IntMat2 Ap = mat2_mod(A, p);
    const int64_t trA = mat2_tr(A);
    const int64_t detA = mat2_det(A);
    const int64_t tr_mp = mod_pos(trA, p);
    const int64_t tr_of_mp = mod_pos(mat2_tr(Ap), p);
    const int64_t det_mp = mod_pos(detA, p);
    const int64_t det_of_mp = mod_pos(mat2_det(Ap), p);
    return {
        p, trA, tr_mp, tr_of_mp, detA, det_mp, det_of_mp,
        padic_valuation(detA, p),
        (tr_mp == tr_of_mp), (det_mp == det_of_mp)
    };
}

// ----------------------------------------------------------------------------
// 2. Deterministic Symmetric Jacobi Eigensolver & Spectral Zeta / Heat Kernel
// ----------------------------------------------------------------------------

using DenseMat = std::vector<std::vector<double>>;

struct EigenResult {
    std::vector<double> eigenvalues; // sorted ascending
    DenseMat eigenvectors;           // columns are unit eigenvectors
    double max_residual{0.0};
};

inline EigenResult jacobi_symmetric_eigen(const DenseMat& A_in,
                                          int max_sweeps = 200,
                                          double tol = 1e-14) {
    const std::size_t n = A_in.size();
    DenseMat A = A_in;
    DenseMat V(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) V[i][i] = 1.0;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double max_off = 0.0;
        std::size_t p = 0, q = 1;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                const double aij = std::abs(A[i][j]);
                if (aij > max_off) {
                    max_off = aij;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < tol) break;
        const double app = A[p][p];
        const double aqq = A[q][q];
        const double apq = A[p][q];
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0)
            ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
            : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;

        A[p][p] = app - t * apq;
        A[q][q] = aqq + t * apq;
        A[p][q] = 0.0;
        A[q][p] = 0.0;

        for (std::size_t k = 0; k < n; ++k) {
            if (k != p && k != q) {
                const double akp = A[k][p];
                const double akq = A[k][q];
                A[k][p] = c * akp - s * akq;
                A[p][k] = A[k][p];
                A[k][q] = s * akp + c * akq;
                A[q][k] = A[k][q];
            }
            const double vkp = V[k][p];
            const double vkq = V[k][q];
            V[k][p] = c * vkp - s * vkq;
            V[k][q] = s * vkp + c * vkq;
        }
    }

    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) {
        return A[i][i] < A[j][j];
    });

    EigenResult res;
    res.eigenvalues.resize(n);
    res.eigenvectors.assign(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) {
        res.eigenvalues[j] = A[order[j]][order[j]];
        for (std::size_t i = 0; i < n; ++i) {
            res.eigenvectors[i][j] = V[i][order[j]];
        }
    }

    double max_res = 0.0;
    for (std::size_t col = 0; col < n; ++col) {
        for (std::size_t i = 0; i < n; ++i) {
            double av = 0.0;
            for (std::size_t k = 0; k < n; ++k) av += A_in[i][k] * res.eigenvectors[k][col];
            const double diff = std::abs(av - res.eigenvalues[col] * res.eigenvectors[i][col]);
            if (diff > max_res) max_res = diff;
        }
    }
    res.max_residual = max_res;
    return res;
}

struct SpectralInvariants {
    std::vector<double> eigenvalues;
    int zero_modes{0};
    double fiedler_lambda2{0.0};
    double spectral_radius{0.0};
    double heat_trace_t05{0.0};
    double heat_trace_t10{0.0};
    double zeta_s1{0.0};
    double zeta_s2{0.0};
    double spectral_entropy_bits{0.0};
    double kirchhoff_trees{0.0};
    double max_eigen_residual{0.0};
};

inline SpectralInvariants analyze_laplacian_spectrum(const DenseMat& L) {
    const auto eig = jacobi_symmetric_eigen(L);
    const std::size_t n = L.size();
    SpectralInvariants out;
    out.eigenvalues = eig.eigenvalues;
    out.max_eigen_residual = eig.max_residual;

    double sum_pos = 0.0;
    double prod_pos = 1.0;
    bool got_fiedler = false;
    for (double lam : eig.eigenvalues) {
        const double l = (std::abs(lam) < 1e-11) ? 0.0 : lam;
        out.heat_trace_t05 += std::exp(-0.5 * l);
        out.heat_trace_t10 += std::exp(-1.0 * l);
        if (l <= 1e-11) {
            ++out.zero_modes;
        } else {
            if (!got_fiedler) {
                out.fiedler_lambda2 = l;
                got_fiedler = true;
            }
            out.spectral_radius = std::max(out.spectral_radius, l);
            out.zeta_s1 += 1.0 / l;
            out.zeta_s2 += 1.0 / (l * l);
            sum_pos += l;
            prod_pos *= l;
        }
    }
    if (sum_pos > 0.0) {
        double h = 0.0;
        for (double lam : eig.eigenvalues) {
            if (lam > 1e-11) {
                const double p = lam / sum_pos;
                h -= p * std::log2(p);
            }
        }
        out.spectral_entropy_bits = h;
    }
    if (out.zero_modes == 1 && n > 0) {
        out.kirchhoff_trees = prod_pos / static_cast<double>(n);
    }
    return out;
}

inline DenseMat build_graph_laplacian(std::size_t n,
                                      const std::vector<std::pair<std::size_t, std::size_t>>& edges) {
    DenseMat L(n, std::vector<double>(n, 0.0));
    for (const auto& [u, v] : edges) {
        L[u][u] += 1.0;
        L[v][v] += 1.0;
        L[u][v] -= 1.0;
        L[v][u] -= 1.0;
    }
    return L;
}

inline DenseMat build_adjacency_matrix(std::size_t n,
                                       const std::vector<std::pair<std::size_t, std::size_t>>& edges) {
    DenseMat A(n, std::vector<double>(n, 0.0));
    for (const auto& [u, v] : edges) {
        A[u][v] = 1.0;
        A[v][u] = 1.0;
    }
    return A;
}

inline DenseMat mat_mul_dense(const DenseMat& A, const DenseMat& B) {
    const std::size_t m = A.size();
    const std::size_t kdim = B.size();
    const std::size_t n = B[0].size();
    DenseMat C(m, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t k = 0; k < kdim; ++k) {
            const double aik = A[i][k];
            for (std::size_t j = 0; j < n; ++j) C[i][j] += aik * B[k][j];
        }
    }
    return C;
}

inline DenseMat mat_transpose(const DenseMat& A) {
    const std::size_t m = A.size();
    const std::size_t n = A[0].size();
    DenseMat AT(n, std::vector<double>(m, 0.0));
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j)
            AT[j][i] = A[i][j];
    return AT;
}

inline std::vector<int64_t> newton_trace_power_sums_int(const DenseMat& M, int max_k) {
    const std::size_t n = M.size();
    DenseMat P(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) P[i][i] = 1.0;
    std::vector<int64_t> traces;
    traces.reserve(static_cast<std::size_t>(max_k));
    for (int k = 1; k <= max_k; ++k) {
        P = mat_mul_dense(P, M);
        double tr = 0.0;
        for (std::size_t i = 0; i < n; ++i) tr += P[i][i];
        traces.push_back(static_cast<int64_t>(std::llround(tr)));
    }
    return traces;
}

// ----------------------------------------------------------------------------
// 3. Simplicial Hodge L1 Decomposition (Gradient / Curl / Harmonic, Suite SA2)
// ----------------------------------------------------------------------------

struct Hodge1Audit {
    std::string complex_name;
    int num_vertices{0};
    int num_edges{0};
    int num_faces{0};
    int beta0{0};
    int beta1{0};
    double fiedler_L0{0.0};
    double min_pos_L1{0.0};
    double total_energy{0.0};
    double grad_energy{0.0};
    double curl_energy{0.0};
    double harm_energy{0.0};
    double pythagorean_residual{0.0};
};

inline Hodge1Audit evaluate_hodge_complex_diamond(bool fill_upper_face, bool fill_lower_face) {
    // 4 vertices (0,1,2,3), 5 edges: e0=(0,1), e1=(1,2), e2=(2,0), e3=(1,3), e4=(3,2)
    // Face 0 (upper triangle): (0,1,2) -> +e0 +e1 +e2
    // Face 1 (lower triangle): (1,3,2) -> +e3 +e4 -e1
    const std::size_t V = 4, E = 5;
    DenseMat B1(V, std::vector<double>(E, 0.0));
    const std::array<std::pair<std::size_t, std::size_t>, 5> edges = {{
        {0, 1}, {1, 2}, {2, 0}, {1, 3}, {3, 2}
    }};
    for (std::size_t e = 0; e < E; ++e) {
        B1[edges[e].first][e] = -1.0;
        B1[edges[e].second][e] = +1.0;
    }
    DenseMat L0 = mat_mul_dense(B1, mat_transpose(B1));
    DenseMat L1_down = mat_mul_dense(mat_transpose(B1), B1);

    std::vector<std::vector<double>> face_cols;
    if (fill_upper_face) face_cols.push_back({1.0, 1.0, 1.0, 0.0, 0.0});
    if (fill_lower_face) face_cols.push_back({0.0, -1.0, 0.0, 1.0, 1.0});
    const std::size_t F = face_cols.size();

    DenseMat L1_up(E, std::vector<double>(E, 0.0));
    if (F > 0) {
        DenseMat B2(E, std::vector<double>(F, 0.0));
        for (std::size_t f = 0; f < F; ++f)
            for (std::size_t e = 0; e < E; ++e)
                B2[e][f] = face_cols[f][e];
        L1_up = mat_mul_dense(B2, mat_transpose(B2));
    }

    DenseMat L1(E, std::vector<double>(E, 0.0));
    for (std::size_t i = 0; i < E; ++i)
        for (std::size_t j = 0; j < E; ++j)
            L1[i][j] = L1_down[i][j] + L1_up[i][j];

    const auto spec0 = analyze_laplacian_spectrum(L0);
    const auto spec1 = analyze_laplacian_spectrum(L1);
    const auto eig_down = jacobi_symmetric_eigen(L1_down);
    const auto eig_up = jacobi_symmetric_eigen(L1_up);
    const auto eig_tot = jacobi_symmetric_eigen(L1);

    // Canonical test edge 1-cochain omega = [2.0, -1.0, 1.5, 0.5, 1.2]
    const std::array<double, 5> omega = {2.0, -1.0, 1.5, 0.5, 1.2};
    double e_tot = 0.0;
    for (double x : omega) e_tot += x * x;

    auto project_energy = [&](const EigenResult& er, bool keep_zero) -> double {
        double en = 0.0;
        for (std::size_t col = 0; col < E; ++col) {
            const bool is_zero = std::abs(er.eigenvalues[col]) < 1e-10;
            if (is_zero == keep_zero) {
                double dot = 0.0;
                for (std::size_t i = 0; i < E; ++i) dot += omega[i] * er.eigenvectors[i][col];
                en += dot * dot;
            }
        }
        return en;
    };

    const double e_grad = project_energy(eig_down, false);
    const double e_curl = (F > 0) ? project_energy(eig_up, false) : 0.0;
    const double e_harm = project_energy(eig_tot, true);

    std::string label = (F == 0) ? "Hollow diamond (2 cycles, F=0)"
                      : (F == 1) ? "Half-filled diamond (1 cycle, F=1)"
                                 : "Filled diamond (contractible, F=2)";
    return {
        label, static_cast<int>(V), static_cast<int>(E), static_cast<int>(F),
        spec0.zero_modes, spec1.zero_modes, spec0.fiedler_lambda2, spec1.fiedler_lambda2,
        e_tot, e_grad, e_curl, e_harm,
        std::abs(e_tot - (e_grad + e_curl + e_harm))
    };
}

// ----------------------------------------------------------------------------
// 4. Rank-2 Anisotropic Tensor Governance & Trace-Blindness Kernel (Suite SA3)
// ----------------------------------------------------------------------------

struct TensorDecomp3x3 {
    double trace{0.0};
    double total_frob_sq{0.0};
    double iso_frob_sq{0.0};
    double dev_frob_sq{0.0};
    double skew_frob_sq{0.0};
    double pythagorean_residual{0.0};
    double iso_dev_inner{0.0};
    double iso_skew_inner{0.0};
    double dev_skew_inner{0.0};
    double anisotropy_share{0.0};
    double iso_policy_leverage_on_aniso{0.0};
};

inline TensorDecomp3x3 decompose_tensor_3x3(const std::array<std::array<double, 3>, 3>& T) noexcept {
    const double tr = T[0][0] + T[1][1] + T[2][2];
    const double mu = tr / 3.0;
    std::array<std::array<double, 3>, 3> T_iso{}, T_dev{}, T_skew{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const double sym = 0.5 * (T[i][j] + T[j][i]);
            const double sk = 0.5 * (T[i][j] - T[j][i]);
            T_iso[i][j] = (i == j) ? mu : 0.0;
            T_dev[i][j] = sym - T_iso[i][j];
            T_skew[i][j] = sk;
        }
    }
    auto frob = [](const auto& A, const auto& B) {
        double s = 0.0;
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                s += A[i][j] * B[i][j];
        return s;
    };
    const double tot = frob(T, T);
    const double iso = frob(T_iso, T_iso);
    const double dev = frob(T_dev, T_dev);
    const double skw = frob(T_skew, T_skew);
    std::array<std::array<double, 3>, 3> I3{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    std::array<std::array<double, 3>, 3> aniso{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            aniso[i][j] = T_dev[i][j] + T_skew[i][j];
    return {
        tr, tot, iso, dev, skw,
        std::abs(tot - (iso + dev + skw)),
        frob(T_iso, T_dev), frob(T_iso, T_skew), frob(T_dev, T_skew),
        (tot > 0.0) ? ((dev + skw) / tot) : 0.0,
        frob(I3, aniso)
    };
}

// ----------------------------------------------------------------------------
// 5. Exact Cospectral Graph Verifier (Spec-Obstruction I, Suite SA4)
// ----------------------------------------------------------------------------

struct CospectralPairReport {
    std::string pair_name;
    std::string operator_type;
    std::vector<int> degrees_1;
    std::vector<int> degrees_2;
    std::vector<double> eig_1;
    std::vector<double> eig_2;
    double max_eig_diff{0.0};
    std::vector<int64_t> traces_1;
    std::vector<int64_t> traces_2;
    bool traces_identical{false};
    bool degrees_distinct{false};
    double heat_t1_1{0.0};
    double heat_t1_2{0.0};
    double zeta_s1_1{0.0};
    double zeta_s1_2{0.0};
    double kirchhoff_1{0.0};
    double kirchhoff_2{0.0};
};

inline std::vector<int> sorted_degrees(std::size_t n,
                                       const std::vector<std::pair<std::size_t, std::size_t>>& edges) {
    std::vector<int> d(n, 0);
    for (const auto& [u, v] : edges) {
        ++d[u];
        ++d[v];
    }
    std::sort(d.begin(), d.end());
    return d;
}

inline CospectralPairReport verify_cospectral_pair(
    const std::string& name,
    const std::string& op_type,
    std::size_t n,
    const std::vector<std::pair<std::size_t, std::size_t>>& e1,
    const std::vector<std::pair<std::size_t, std::size_t>>& e2) {
    const DenseMat M1 = (op_type == "Laplacian") ? build_graph_laplacian(n, e1) : build_adjacency_matrix(n, e1);
    const DenseMat M2 = (op_type == "Laplacian") ? build_graph_laplacian(n, e2) : build_adjacency_matrix(n, e2);
    const auto s1 = analyze_laplacian_spectrum(M1);
    const auto s2 = analyze_laplacian_spectrum(M2);
    const auto tr1 = newton_trace_power_sums_int(M1, static_cast<int>(n));
    const auto tr2 = newton_trace_power_sums_int(M2, static_cast<int>(n));
    const auto d1 = sorted_degrees(n, e1);
    const auto d2 = sorted_degrees(n, e2);
    double mdiff = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        mdiff = std::max(mdiff, std::abs(s1.eigenvalues[i] - s2.eigenvalues[i]));
    return {
        name, op_type, d1, d2, s1.eigenvalues, s2.eigenvalues, mdiff,
        tr1, tr2, (tr1 == tr2), (d1 != d2),
        s1.heat_trace_t10, s2.heat_trace_t10,
        s1.zeta_s1, s2.zeta_s1,
        s1.kirchhoff_trees, s2.kirchhoff_trees
    };
}

// ----------------------------------------------------------------------------
// 6. Discrete DFT Power Spectrum, Aliasing & Time-Reversal Phase Audit (SA5)
// ----------------------------------------------------------------------------

struct AliasingAuditRow {
    int grid_N;
    int freq_k1;
    int freq_k2;
    double max_sample_diff;
    double psd_peak_freq_k1;
    double psd_peak_freq_k2;
    bool aliased_indistinguishable;
};

inline AliasingAuditRow audit_discrete_aliasing(int N, int k1, int k2) {
    constexpr double TWO_PI = 6.28318530717958647692;
    double max_diff = 0.0;
    for (int n = 0; n < N; ++n) {
        const double x1 = std::cos(TWO_PI * static_cast<double>(k1 * n) / static_cast<double>(N));
        const double x2 = std::cos(TWO_PI * static_cast<double>(k2 * n) / static_cast<double>(N));
        max_diff = std::max(max_diff, std::abs(x1 - x2));
    }
    const int fold1 = std::min(k1 % N, N - (k1 % N));
    const int fold2 = std::min(k2 % N, N - (k2 % N));
    return {
        N, k1, k2, max_diff,
        static_cast<double>(fold1) / static_cast<double>(N),
        static_cast<double>(fold2) / static_cast<double>(N),
        (max_diff < 1e-12)
    };
}

struct TimeReversalSpectralAudit {
    double max_psd_diff{0.0};
    double max_autocorr_diff{0.0};
    double fwd_skew_cross_phase{0.0};
    double rev_skew_cross_phase{0.0};
    double fwd_ramp_slope{0.0};
    double rev_ramp_slope{0.0};
};

inline TimeReversalSpectralAudit audit_time_reversal_blindness(const std::vector<double>& x) {
    constexpr double TWO_PI = 6.28318530717958647692;
    const std::size_t N = x.size();
    std::vector<double> xr(x.rbegin(), x.rend());

    auto dft_psd = [&](const std::vector<double>& s) {
        std::vector<double> psd(N, 0.0);
        for (std::size_t k = 0; k < N; ++k) {
            double re = 0.0, im = 0.0;
            for (std::size_t n = 0; n < N; ++n) {
                const double ang = TWO_PI * static_cast<double>(k * n) / static_cast<double>(N);
                re += s[n] * std::cos(ang);
                im -= s[n] * std::sin(ang);
            }
            psd[k] = re * re + im * im;
        }
        return psd;
    };

    const auto p_fwd = dft_psd(x);
    const auto p_rev = dft_psd(xr);
    double max_psd = 0.0;
    for (std::size_t k = 0; k < N; ++k) max_psd = std::max(max_psd, std::abs(p_fwd[k] - p_rev[k]));

    double max_ac = 0.0;
    for (std::size_t lag = 0; lag < N; ++lag) {
        double a1 = 0.0, a2 = 0.0;
        for (std::size_t i = 0; i + lag < N; ++i) {
            a1 += x[i] * x[i + lag];
            a2 += xr[i] * xr[i + lag];
        }
        max_ac = std::max(max_ac, std::abs(a1 - a2));
    }

    // Antisymmetric lag-1 bilinear phase / area invariant: sum (x[t] x[t+1]^2 - x[t]^2 x[t+1])
    auto asym_phase = [&](const std::vector<double>& s) {
        double acc = 0.0;
        for (std::size_t i = 0; i + 1 < N; ++i)
            acc += s[i] * s[i + 1] * s[i + 1] - s[i] * s[i] * s[i + 1];
        return acc;
    };

    return {
        max_psd, max_ac,
        asym_phase(x), asym_phase(xr),
        x.back() - x.front(), xr.back() - xr.front()
    };
}

// ----------------------------------------------------------------------------
// 7. Biophysical mRNA 5' Expansion Spectral & ATF Operator Audit (Suite SA6)
// ----------------------------------------------------------------------------

struct SugimotoSpectralReport {
    std::vector<double> sym_eigenvalues;
    double trace_kcal{0.0};
    double frob_iso_sq{0.0};
    double frob_dev_sq{0.0};
    double frob_skew_sq{0.0};
    double anisotropy_share{0.0};
    double skew_asymmetry_share{0.0};
};

inline SugimotoSpectralReport audit_sugimoto_operator_spectrum() {
    // Sugimoto et al. (1995) 4x4 RNA:DNA hybrid nearest-neighbor dG37 (kcal/mol)
    // Order: 0=A, 1=C, 2=G, 3=U (rows=5' base, cols=3' base)
    const DenseMat G = {
        {-1.0, -2.1, -1.8, -0.9},
        {-0.9, -2.1, -1.7, -0.9},
        {-1.3, -2.7, -2.9, -1.1},
        {-0.6, -1.5, -1.6, -0.2}
    };
    DenseMat Gsym(4, std::vector<double>(4, 0.0));
    DenseMat Gskw(4, std::vector<double>(4, 0.0));
    double tr = 0.0, tot = 0.0, skw = 0.0;
    for (std::size_t i = 0; i < 4; ++i) {
        tr += G[i][i];
        for (std::size_t j = 0; j < 4; ++j) {
            Gsym[i][j] = 0.5 * (G[i][j] + G[j][i]);
            Gskw[i][j] = 0.5 * (G[i][j] - G[j][i]);
            tot += G[i][j] * G[i][j];
            skw += Gskw[i][j] * Gskw[i][j];
        }
    }
    const double mu = tr / 4.0;
    const double iso = 4.0 * mu * mu;
    double dev = 0.0;
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            const double d = Gsym[i][j] - ((i == j) ? mu : 0.0);
            dev += d * d;
        }
    }
    const auto eig = jacobi_symmetric_eigen(Gsym);
    return {
        eig.eigenvalues, tr, iso, dev, skw,
        (dev + skw) / tot, skw / tot
    };
}

// ----------------------------------------------------------------------------
// 8. 2-Complex + QFT/GFT Spectral/ATF Universality Reconstruction (Suite SA7)
// ----------------------------------------------------------------------------

struct SpectralUniversalityAudit {
    // (a) 11x11 Diamond 2-complex Simplicial Hodge-Dirac D(K2)
    int dirac_dim{11};
    double dirac_sq_offblock_err{0.0};
    double dirac_sq_trace{0.0};
    double l0_trace{0.0};
    double l1_trace{0.0};
    double l2_trace{0.0};
    int dirac_probe_count{0};
    double dirac_entrywise_max_err{0.0};
    // (b) V=6, E=7 Laplacian cospectrality breaking via single E00 probe
    double cospec_tr2_L1{0.0};
    double cospec_tr2_L2{0.0};
    double cospec_probe_tr2_L1{0.0};
    double cospec_probe_tr2_L2{0.0};
    double cospec_probe_max_eig_diff{0.0};
    // (c) 4x4 Hermitian covariant QFT/GFT operator H = K + i A via real-block probes
    int herm_dim{4};
    int herm_probe_count{0};
    double herm_K_max_err{0.0};
    double herm_A_max_err{0.0};
    double herm_holonomy_orig{0.0};
    double herm_holonomy_rec{0.0};
    // (d) Multi-prime CRT exact lift over {2,3,5,7} (mod 210)
    int crt_modulus{210};
    int crt_exact_matches{0};
};

inline double spectral_second_power_sum(const DenseMat& M) {
    const auto eig = jacobi_symmetric_eigen(M);
    double s2 = 0.0;
    for (double lam : eig.eigenvalues) s2 += lam * lam;
    return s2;
}

inline SpectralUniversalityAudit audit_2complex_spectral_universality() {
    SpectralUniversalityAudit rep{};

    // (a) Build 11x11 Simplicial Hodge-Dirac operator D(K2) for Diamond 2-complex
    // V=4 (0..3), E=5 (4..8), F=2 (9..10)
    const DenseMat B1 = {
        {-1,  0,  1,  0,  0},
        { 1, -1,  0, -1,  0},
        { 0,  1, -1,  0,  1},
        { 0,  0,  0,  1, -1}
    };
    const DenseMat B2 = {
        { 1,  0},
        { 1, -1},
        { 1,  0},
        { 0,  1},
        { 0,  1}
    };
    const std::size_t N = 11;
    DenseMat D(N, std::vector<double>(N, 0.0));
    for (std::size_t v = 0; v < 4; ++v) {
        for (std::size_t e = 0; e < 5; ++e) {
            D[v][4 + e] = B1[v][e];
            D[4 + e][v] = B1[v][e];
        }
    }
    for (std::size_t e = 0; e < 5; ++e) {
        for (std::size_t f = 0; f < 2; ++f) {
            D[4 + e][9 + f] = B2[e][f];
            D[9 + f][4 + e] = B2[e][f];
        }
    }
    // Check D^2 block-diagonality directly
    DenseMat D2(N, std::vector<double>(N, 0.0));
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j)
            for (std::size_t k = 0; k < N; ++k)
                D2[i][j] += D[i][k] * D[k][j];

    auto grade_of = [](std::size_t idx) -> int {
        return (idx < 4) ? 0 : ((idx < 9) ? 1 : 2);
    };
    for (std::size_t i = 0; i < N; ++i) {
        rep.dirac_sq_trace += D2[i][i];
        if (grade_of(i) == 0) rep.l0_trace += D2[i][i];
        else if (grade_of(i) == 1) rep.l1_trace += D2[i][i];
        else rep.l2_trace += D2[i][i];
        for (std::size_t j = 0; j < N; ++j) {
            if (grade_of(i) != grade_of(j)) {
                rep.dirac_sq_offblock_err = std::max(rep.dirac_sq_offblock_err, std::abs(D2[i][j]));
            }
        }
    }

    // Reconstruct ALL 121 entries of D(K2) strictly from Jacobi eigenvalue squares sum(lam^2)
    // of 1 + N + N*(N-1)/2 = 67 L_Spec probe instances!
    const double base_s2 = spectral_second_power_sum(D);
    int probes = 1;
    DenseMat D_rec(N, std::vector<double>(N, 0.0));
    for (std::size_t i = 0; i < N; ++i) {
        DenseMat M = D;
        M[i][i] += 1.0;
        const double s2 = spectral_second_power_sum(M);
        ++probes;
        D_rec[i][i] = 0.5 * (s2 - base_s2 - 1.0);
    }
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            DenseMat M = D;
            M[i][i] += 1.0; M[i][j] += 1.0;
            M[j][i] += 1.0; M[j][j] += 1.0;
            const double s2 = spectral_second_power_sum(M);
            ++probes;
            const double val = 0.25 * (s2 - base_s2 - 4.0 - 2.0 * D_rec[i][i] - 2.0 * D_rec[j][j]);
            D_rec[i][j] = val;
            D_rec[j][i] = val;
        }
    }
    rep.dirac_probe_count = probes;
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j)
            rep.dirac_entrywise_max_err = std::max(rep.dirac_entrywise_max_err, std::abs(D_rec[i][j] - D[i][j]));

    // (b) Connected V=6, E=7 Laplacian cospectrality breaking via single vertex-0 probe E00
    const std::vector<std::pair<int,int>> eL1 = {{0,1},{0,2},{0,3},{0,4},{1,2},{3,5},{4,5}};
    const std::vector<std::pair<int,int>> eL2 = {{0,1},{0,2},{0,3},{1,4},{1,5},{2,4},{2,5}};
    auto build_lap = [](std::size_t n, const std::vector<std::pair<int,int>>& ed) {
        DenseMat L(n, std::vector<double>(n, 0.0));
        for (auto [u, v] : ed) {
            L[static_cast<std::size_t>(u)][static_cast<std::size_t>(v)] = -1.0;
            L[static_cast<std::size_t>(v)][static_cast<std::size_t>(u)] = -1.0;
            L[static_cast<std::size_t>(u)][static_cast<std::size_t>(u)] += 1.0;
            L[static_cast<std::size_t>(v)][static_cast<std::size_t>(v)] += 1.0;
        }
        return L;
    };
    DenseMat L1 = build_lap(6, eL1);
    DenseMat L2 = build_lap(6, eL2);
    rep.cospec_tr2_L1 = spectral_second_power_sum(L1);
    rep.cospec_tr2_L2 = spectral_second_power_sum(L2);
    L1[0][0] += 1.0;
    L2[0][0] += 1.0;
    const auto eig1p = jacobi_symmetric_eigen(L1);
    const auto eig2p = jacobi_symmetric_eigen(L2);
    for (double x : eig1p.eigenvalues) rep.cospec_probe_tr2_L1 += x * x;
    for (double x : eig2p.eigenvalues) rep.cospec_probe_tr2_L2 += x * x;
    for (std::size_t i = 0; i < 6; ++i)
        rep.cospec_probe_max_eig_diff = std::max(rep.cospec_probe_max_eig_diff,
                                                 std::abs(eig1p.eigenvalues[i] - eig2p.eigenvalues[i]));

    // (c) 4x4 Complex Hermitian Covariant QFT/GFT Operator H = K + i A
    // (4-cycle with real kinetic hoppings and U(1) antisymmetric gauge fluxes A_ij)
    const std::size_t NH = 4;
    const DenseMat K = {
        { 2.1, -0.8,  0.2, -0.7},
        {-0.8,  1.9, -0.9,  0.1},
        { 0.2, -0.9,  2.3, -0.6},
        {-0.7,  0.1, -0.6,  1.8}
    };
    const DenseMat A = {
        { 0.0,  0.45, -0.10, -0.35},
        {-0.45, 0.0,   0.55,  0.15},
        { 0.10,-0.55,  0.0,   0.40},
        { 0.35,-0.15, -0.40,  0.0 }
    };
    auto build_real_block = [&](const DenseMat& Km, const DenseMat& Am) {
        DenseMat R(2 * NH, std::vector<double>(2 * NH, 0.0));
        for (std::size_t i = 0; i < NH; ++i) {
            for (std::size_t j = 0; j < NH; ++j) {
                R[i][j] = Km[i][j];
                R[NH + i][NH + j] = Km[i][j];
                R[i][NH + j] = -Am[i][j];
                R[NH + i][j] = Am[i][j];
            }
        }
        return R;
    };
    // Real-block Tr(R^2) = 2 * Tr(H^2), so 0.5 * sum(lam_R^2) = Tr(H^2)
    const double h_base = 0.5 * spectral_second_power_sum(build_real_block(K, A));
    int hprobes = 1;
    DenseMat K_rec(NH, std::vector<double>(NH, 0.0));
    DenseMat A_rec(NH, std::vector<double>(NH, 0.0));
    for (std::size_t i = 0; i < NH; ++i) {
        DenseMat Kp = K;
        Kp[i][i] += 1.0;
        const double s2 = 0.5 * spectral_second_power_sum(build_real_block(Kp, A));
        ++hprobes;
        K_rec[i][i] = 0.5 * (s2 - h_base - 1.0);
    }
    for (std::size_t i = 0; i < NH; ++i) {
        for (std::size_t j = i + 1; j < NH; ++j) {
            // Symmetric pair probe P_ij
            DenseMat Kp = K;
            Kp[i][i] += 1.0; Kp[i][j] += 1.0;
            Kp[j][i] += 1.0; Kp[j][j] += 1.0;
            const double s2k = 0.5 * spectral_second_power_sum(build_real_block(Kp, A));
            ++hprobes;
            const double kval = 0.25 * (s2k - h_base - 4.0 - 2.0 * K_rec[i][i] - 2.0 * K_rec[j][j]);
            K_rec[i][j] = kval;
            K_rec[j][i] = kval;

            // Hermitian skew probe Q_ij = i(e_i e_j^T - e_j e_i^T)
            DenseMat Ap = A;
            Ap[i][j] += 1.0;
            Ap[j][i] -= 1.0;
            const double s2a = 0.5 * spectral_second_power_sum(build_real_block(K, Ap));
            ++hprobes;
            const double aval = 0.25 * (s2a - h_base - 2.0);
            A_rec[i][j] = aval;
            A_rec[j][i] = -aval;
        }
    }
    rep.herm_probe_count = hprobes;
    for (std::size_t i = 0; i < NH; ++i) {
        for (std::size_t j = 0; j < NH; ++j) {
            rep.herm_K_max_err = std::max(rep.herm_K_max_err, std::abs(K_rec[i][j] - K[i][j]));
            rep.herm_A_max_err = std::max(rep.herm_A_max_err, std::abs(A_rec[i][j] - A[i][j]));
        }
    }
    // 4-cycle gauge flux loop 0->1->2->3->0
    rep.herm_holonomy_orig = A[0][1] + A[1][2] + A[2][3] + A[3][0];
    rep.herm_holonomy_rec  = A_rec[0][1] + A_rec[1][2] + A_rec[2][3] + A_rec[3][0];

    // (d) Exhaustive multi-prime CRT exact lift check across all 210 residues mod 2,3,5,7
    int matches = 0;
    for (int x = 0; x < 210; ++x) {
        const int lift = ((x % 2) * 105 + (x % 3) * 70 + (x % 5) * 126 + (x % 7) * 120) % 210;
        if (lift == x) ++matches;
    }
    rep.crt_exact_matches = matches;

    return rep;
}

} // namespace morphe::spectral_atf
