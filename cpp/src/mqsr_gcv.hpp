#ifndef PM10_MQSR_GCV_HPP
#define PM10_MQSR_GCV_HPP

// Official station-space GCV module for MQSR-PDE lambda selection.

#include "mqsr_station.hpp"

#include <fdaPDE/core.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pm10 {
namespace gcv {

// dense (S+q) block [I X]' diag(dg) [I X]
inline void add_IX_block(DMat& A, const StationData& sd, const DVec& dg, double sign = 1.0) {
    const int S = sd.S;
    const int q = sd.q;
    A.topLeftCorner(S, S).diagonal() += sign * dg;
    if (q > 0) {
        DMat DX = dg.asDiagonal() * sd.X;
        A.topRightCorner(S, q) += sign * DX;
        A.bottomLeftCorner(q, S) += sign * DX.transpose();
        A.bottomRightCorner(q, q) += sign * (sd.X.transpose() * DX);
    }
}

inline DVec IXt(const StationData& sd, const DVec& r) {   // [I X]' r
    const int S = sd.S;
    const int q = sd.q;
    DVec out(S + q);
    out.head(S) = r;
    if (q > 0) out.tail(q) = sd.X.transpose() * r;
    return out;
}

// Weighted least squares step in station space
inline void solve_wls(const StationData& sd, const SpatialOperators& op, const DVec& Om, const DVec& r, double lam,
                      bool covariates, DVec& v, DVec& b) {
    const int S = sd.S;
    const int q = sd.q;
    const int qq = covariates ? q : 0;
    DMat A = DMat::Zero(S + qq, S + qq);
    A.topLeftCorner(S, S) = lam * op.E;
    DVec rhs;
    if (covariates) {
        add_IX_block(A, sd, Om);
        rhs = IXt(sd, r);
    } else {
        A.topLeftCorner(S, S).diagonal() += Om;
        rhs = r;
    }
    DVec x = Eigen::LDLT<DMat>(A).solve(rhs);
    v = x.head(S);
    if (covariates) b = x.tail(q); else b = DVec::Zero(q);
}

// Single-quantile FPIRLS (clone of MQSRStation::fpirls), returning last Om and r passed to solve_wls
inline int fpirls(const StationData& sd, const SpatialOperators& op, const MQSROptions& opt, double alpha, double lam,
                  DVec& v, DVec& b, double& J_out, DVec& Om_last, DVec& r_last) {
    const int S = sd.S;
    const int q = sd.q;
    const int n = sd.n;
    const double inv_n = 1.0 / n;
    DVec Om = sd.m * inv_n, r = DVec::Zero(S);
    for (int s = 0; s < S; ++s)
        for (int k = sd.ptr[s]; k < sd.ptr[s + 1]; ++k) r(s) += sd.ys(k);
    r *= inv_n;
    DVec dummy;
    solve_wls(sd, op, Om, r, 2.0 * lam, false, v, dummy);
    Om_last = Om;
    r_last = r;
    DVec mu = v;
    b = DVec::Zero(q);
    DVec pW(n), py(n);
    double J_old = opt.fpirls_tol + 1.0, J_new = 0.0;
    int k = 0;
    while (k < opt.fpirls_max_iter && std::abs(J_new - J_old) > opt.fpirls_tol) {
        Om.setZero();
        r.setZero();
        for (int s = 0; s < S; ++s)
            for (int kk = sd.ptr[s]; kk < sd.ptr[s + 1]; ++kk) {
                double ar = std::abs(sd.ys(kk) - mu(s));
                double w = ar < opt.tol_weights ? 1.0 / (2.0 * (ar + opt.tol_weights)) : 1.0 / (2.0 * ar);
                double z = sd.ys(kk) - (1.0 - 2.0 * alpha) * ar;
                pW(kk) = w;
                py(kk) = z;
                Om(s) += w;
                r(s) += w * z;
            }
        Om *= inv_n;
        r *= inv_n;
        Om_last = Om;
        r_last = r;
        solve_wls(sd, op, Om, r, lam, q > 0, v, b);
        mu = v;
        if (q > 0) mu += sd.X * b;
        double dl = 0.0;
        for (int s = 0; s < S; ++s)
            for (int kk = sd.ptr[s]; kk < sd.ptr[s + 1]; ++kk) {
                double e = py(kk) - mu(s);
                dl += pW(kk) * e * e;
            }
        ++k;
        J_old = J_new;
        J_new = dl * inv_n + lam * v.dot(op.E * v);
    }
    J_out = J_new;
    return k;
}

// Exact effective degrees of freedom in station space: tr(H) = q + tr(S_lambda)
inline double edf_station(const StationData& sd, const SpatialOperators& op, const DVec& Om, double lam) {
    const int S = sd.S;
    const int q = sd.q;
    DMat A = DMat::Zero(S + q, S + q);
    A.topLeftCorner(S, S) = lam * op.E;
    add_IX_block(A, sd, Om);

    DMat B = DMat::Zero(S + q, S);
    B.topRows(S).setIdentity();
    if (q > 0) B.bottomRows(q) = sd.X.transpose();

    DMat M = Eigen::LDLT<DMat>(A).solve(B);
    double edf = 0.0;
    for (int s = 0; s < S; ++s) {
        double c_ss = M(s, s);
        for (int j = 0; j < q; ++j) {
            c_ss += sd.X(s, j) * M(S + j, s);
        }
        edf += Om(s) * c_ss;
    }
    return edf;
}

// Station-level GCV index: S * rss / (S - edf)^2
inline double gcv_station(const StationData& sd, const DVec& Om, const DVec& r, const DVec& qs, double edf) {
    const int S = sd.S;
    double rss = 0.0;
    for (int s = 0; s < S; ++s) {
        double diff = r(s) / Om(s) - qs(s);
        rss += Om(s) * diff * diff;
    }
    const double denom = static_cast<double>(S) - edf;
    if (denom <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return static_cast<double>(S) * rss / (denom * denom);
}

inline double log1pexp(double t) {
    return t > 0.0 ? t + std::log1p(std::exp(-t)) : std::log1p(std::exp(t));
}

// Diagnostic smoothed pinball (QSRPDE::norm) and exact pinball loss sums over all n observations
inline void compute_obs_losses(const StationData& sd, double alpha, const DVec& qs, double eps,
                               double& loss_smoothed_out, double& loss_exact_out) {
    double ls = 0.0;
    double le = 0.0;
    for (int s = 0; s < sd.S; ++s) {
        const double qhat = qs(s);
        for (int k = sd.ptr[s]; k < sd.ptr[s + 1]; ++k) {
            const double x = sd.ys(k) - qhat;
            ls += (alpha - 1.0) * x + eps * log1pexp(x / eps);
            le += 0.5 * std::abs(x) + (alpha - 0.5) * x;
        }
    }
    loss_smoothed_out = ls;
    loss_exact_out = le;
}

struct GCVPoint {
    double alpha = 0.0;
    double log10_lambda = 0.0;
    double lambda = 0.0;
    double gcv_station = 0.0;
    double edf = 0.0;
    double gcv_obs = 0.0;
    double loss_smoothed = 0.0;
    double loss_exact = 0.0;
    int fpirls_iter = 0;
    bool fpirls_maxed = false;
    bool selected = false;
};

struct GCVSelection {
    std::vector<double> alphas;
    std::vector<double> grid;
    DVec lambdas;
    std::vector<GCVPoint> table;
    std::vector<int> selected_idx;
    std::vector<bool> at_boundary;
    std::vector<DVec> qs_selected;
};

struct StationGCVFunctor {
    const StationData& sd;
    const SpatialOperators& op;
    const MQSROptions& opt;
    double alpha;
    double eps;
    std::vector<GCVPoint>& points;
    std::vector<DVec>& qs_list;

    double operator()(const SVector<1>& log10_lam_vec) {
        const double log10_lam = log10_lam_vec(0);
        const double lam = std::pow(10.0, log10_lam);
        DVec v = DVec::Zero(sd.S);
        DVec b = DVec::Zero(sd.q);
        DVec Om_last, r_last;
        double J_out = 0.0;
        int iters = fpirls(sd, op, opt, alpha, lam, v, b, J_out, Om_last, r_last);
        DVec qs = v;
        if (sd.q > 0) qs += sd.X * b;

        const double edf = edf_station(sd, op, Om_last, lam);
        const double gcv_st = gcv_station(sd, Om_last, r_last, qs, edf);

        double ls = 0.0, le = 0.0;
        compute_obs_losses(sd, alpha, qs, eps, ls, le);
        const double dor_obs = static_cast<double>(sd.n) - edf;
        const double gcv_obs = dor_obs > 0.0 ? (ls * ls) / (dor_obs * dor_obs)
                                             : std::numeric_limits<double>::infinity();

        GCVPoint pt;
        pt.alpha = alpha;
        pt.log10_lambda = log10_lam;
        pt.lambda = lam;
        pt.gcv_station = gcv_st;
        pt.edf = edf;
        pt.gcv_obs = gcv_obs;
        pt.loss_smoothed = ls;
        pt.loss_exact = le;
        pt.fpirls_iter = iters;
        pt.fpirls_maxed = (iters >= opt.fpirls_max_iter);
        pt.selected = false;

        points.push_back(pt);
        qs_list.push_back(std::move(qs));
        return gcv_st;
    }
};

inline GCVSelection select_lambdas(const StationData& sd, const SpatialOperators& op, const MQSROptions& opt,
                                   const std::vector<double>& alphas, const std::vector<double>& grid_vals,
                                   double eps) {
    if (alphas.empty()) throw std::runtime_error("alphas vector is empty in select_lambdas()");
    if (grid_vals.empty()) throw std::runtime_error("grid_vals vector is empty in select_lambdas()");

    std::vector<double> sorted_grid = grid_vals;
    std::sort(sorted_grid.begin(), sorted_grid.end());
    const int G = static_cast<int>(sorted_grid.size());
    const int h = static_cast<int>(alphas.size());

    Eigen::Matrix<double, Eigen::Dynamic, 1> grid_mat(G, 1);
    for (int g = 0; g < G; ++g) grid_mat(g, 0) = sorted_grid[g];

    GCVSelection sel;
    sel.alphas = alphas;
    sel.grid = sorted_grid;
    sel.lambdas = DVec::Zero(h);
    sel.selected_idx.assign(h, 0);
    sel.at_boundary.assign(h, false);
    sel.qs_selected.resize(h);

    std::vector<std::vector<GCVPoint>> per_alpha_pts(h);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int j = 0; j < h; ++j) {
        std::vector<GCVPoint> pts;
        pts.reserve(G);
        std::vector<DVec> qs_vec;
        qs_vec.reserve(G);

        StationGCVFunctor functor{sd, op, opt, alphas[j], eps, pts, qs_vec};
        fdapde::core::Grid<1> optimizer{};
        auto opt_vec = optimizer.optimize(functor, grid_mat);

        int best_idx = 0;
        double best_dist = std::numeric_limits<double>::infinity();
        for (int g = 0; g < G; ++g) {
            double d = std::abs(sorted_grid[g] - opt_vec(0));
            if (d < best_dist) {
                best_dist = d;
                best_idx = g;
            }
        }
        pts[best_idx].selected = true;
        sel.selected_idx[j] = best_idx;
        sel.at_boundary[j] = (best_idx == 0 || best_idx == G - 1);
        sel.lambdas(j) = pts[best_idx].lambda;
        sel.qs_selected[j] = std::move(qs_vec[best_idx]);
        per_alpha_pts[j] = std::move(pts);
    }

    sel.table.reserve(static_cast<std::size_t>(h) * static_cast<std::size_t>(G));
    for (int j = 0; j < h; ++j) {
        for (const auto& pt : per_alpha_pts[j]) {
            sel.table.push_back(pt);
        }
    }
    return sel;
}

inline void write_gcv_scores(const std::string& path, const GCVSelection& sel) {
    std::ofstream out(path);
    if (!out.is_open()) throw std::runtime_error("Cannot open output file: " + path);
    out << std::setprecision(17);
    out << "alpha,log10_lambda,lambda,gcv_station,edf,gcv_obs,loss_smoothed,loss_exact,fpirls_iter,fpirls_maxed,selected\n";
    for (const auto& pt : sel.table) {
        out << pt.alpha << "," << pt.log10_lambda << "," << pt.lambda << ","
            << pt.gcv_station << "," << pt.edf << "," << pt.gcv_obs << ","
            << pt.loss_smoothed << "," << pt.loss_exact << ","
            << pt.fpirls_iter << "," << (pt.fpirls_maxed ? 1 : 0) << "," << (pt.selected ? 1 : 0) << "\n";
    }
}

inline void write_lambda_selected(const std::string& path, const GCVSelection& sel) {
    std::ofstream out(path);
    if (!out.is_open()) throw std::runtime_error("Cannot open output file: " + path);
    out << std::setprecision(17);
    out << "alpha,log10_lambda,lambda,gcv_station_min,edf,at_boundary\n";
    const int G = static_cast<int>(sel.grid.size());
    const int h = static_cast<int>(sel.alphas.size());
    for (int j = 0; j < h; ++j) {
        const auto& pt = sel.table[static_cast<std::size_t>(j) * static_cast<std::size_t>(G) + sel.selected_idx[j]];
        out << pt.alpha << "," << pt.log10_lambda << "," << pt.lambda << ","
            << pt.gcv_station << "," << pt.edf << "," << (sel.at_boundary[j] ? 1 : 0) << "\n";
    }
}

inline std::string trim_ws(const std::string& s) {
    const std::size_t first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return "";
    const std::size_t last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}

inline DVec read_lambda_selected(const std::string& path, const std::vector<double>& alphas) {
    std::ifstream in(path);
    if (!in.is_open()) throw std::runtime_error("Cannot open lambdas file: " + path);

    std::string header;
    if (!std::getline(in, header)) throw std::runtime_error("Empty lambdas file: " + path);

    std::vector<double> file_alphas;
    std::vector<double> file_lambdas;
    std::string line;
    while (std::getline(in, line)) {
        line = trim_ws(line);
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string tok;
        std::vector<std::string> cols;
        while (std::getline(ss, tok, ',')) cols.push_back(trim_ws(tok));
        if (cols.size() < 3) {
            throw std::runtime_error("Malformed row in lambdas file (expected >= 3 columns): " + line);
        }
        file_alphas.push_back(std::stod(cols[0]));
        file_lambdas.push_back(std::stod(cols[2]));
    }

    if (file_alphas.size() != alphas.size()) {
        throw std::runtime_error("Row count mismatch in lambdas file: expected " + std::to_string(alphas.size()) +
                                 ", got " + std::to_string(file_alphas.size()));
    }

    DVec out(static_cast<int>(alphas.size()));
    for (std::size_t j = 0; j < alphas.size(); ++j) {
        if (std::abs(file_alphas[j] - alphas[j]) > 1e-9) {
            throw std::runtime_error("Alpha mismatch at row " + std::to_string(j) + ": expected " +
                                     std::to_string(alphas[j]) + ", got " + std::to_string(file_alphas[j]));
        }
        out(static_cast<int>(j)) = file_lambdas[j];
    }
    return out;
}

}  // namespace gcv
}  // namespace pm10

#endif  // PM10_MQSR_GCV_HPP
