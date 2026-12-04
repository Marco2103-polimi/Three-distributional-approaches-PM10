#ifndef PM10_MQSR_STATION_HPP
#define PM10_MQSR_STATION_HPP

// -----------------------------------------------------------------------------------------------
// MQSR-PDE (De Sanctis et al.) solved exactly in "station space".
//
// Why this is exact
// -----------------
// In the PM10 design every daily observation i is taken at one of S monitoring stations
// (S = 266, n ~ 4e5) and the covariates are constant per station. Hence, for every quantile
// level j, the fitted value at observation i only depends on its station s(i):
//     q_j(s) = (Psi f_j)(s) + x_s' beta_j.
// All the quantities entering one MM / FPIRLS step (Psi' W Psi, Psi' W z, X' W X, the crossing
// matrix D' Delta D, the vector v of the crossing majoriser, ...) are therefore sums over the
// observations of each station, i.e. they live on S points and not on n points.
//
// Moreover, for given station values u = Psi f the PDE penalty is minimised by a unique FE field,
//     min_f { f' P f : Psi f = u } = u' E u,   f = G u,   P = R1' R0^{-1} R1,
// where E (S x S) and G (N x S) are obtained ONCE from a single sparse saddle-point factorisation
//     [ R0   R1   0   ] [g]   [0]
//     [ R1'  0    Psi'] [f] = [0]
//     [ 0    Psi  0   ] [mu]  [u]      ->  f = G u,  mu = E u.
// Every linear system of the algorithm (the 2N saddle systems of QSRPDE/FPIRLS and the 2hN
// coupled MQSR system) is then equivalent to a dense (S+q) system (single quantile) or to a
// block-tridiagonal system with h blocks of size S+q (coupled quantiles). Same functional, same
// majorisers, same discretisation (same nodes, Psi, R0, R1; only the zero-area triangles of the
// mesh are dropped, see load_mesh_2d_clean): only the linear algebra changes.
//
// Differences w.r.t. the legacy MQSRPDE class (mqsrpde_light.hpp), all in the MM loop:
//   * crossing penalty on the per-observation scale of the data loss (gamma/n), see above;
//   * crossing weights 1/(2 delta) perturbed for delta < tol_delta (same rule as tol_weights);
//   * outer test: sum_{i,j} C_ij (sum over ALL observations and pairs, as in the legacy code)
//     <= tol_crossing_rel * range(y), i.e. without the legacy factors n and h;
//   * inner stop: relative change of the true objective J (legacy J doubled the PDE term).
// The non-crossing penalty acts at the observation locations only, as in the paper.
// -----------------------------------------------------------------------------------------------

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include <fdaPDE/core.h>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pm10 {

using DMat = Eigen::MatrixXd;
using DVec = Eigen::VectorXd;
using SpMat = Eigen::SparseMatrix<double>;

struct MQSROptions {
    // ---- single-quantile initialisation: mirrors fdapde::models::QSRPDE / FPIRLS ----
    int fpirls_max_iter = 200;
    double fpirls_tol = 1e-6;
    double tol_weights = 1e-6;
    // ---- coupled MM loop (non-crossing penalty) ----
    bool run_mm = true;
    double eps = 1e-6;              // non-crossing margin (units of y)
    double gamma0 = 1.0;            // initial crossing penalty
    double gamma_mult = 1.5;        // continuation factor C
    bool crossing_per_obs = true;   // gamma * (1/n) * sum_ij C_ij  (false: legacy gamma * sum_ij C_ij)
    int max_iter_inner = 50;
    int max_iter_outer = 20;
    double tol_inner_rel = 1e-7;    // inner stop: |J_k - J_{k-1}| <= tol_inner_rel * |J_k|
    double tol_crossing_rel = 1e-2; // outer test: sum_{i,j} C_ij <= tol_crossing_rel * range(y)
    double tol_delta = 1e-6;        // perturbation of crossing weights (same rule as tol_weights)
    int verbose = 1;
};

// optional command-line overrides shared by mqsr_fit / mqsr_cv / mqsr_boot (all have defaults)
//   --gamma0 --gamma-mult --crossing-per-obs (0/1) --eps --max-inner --max-outer --tol-inner
//   --tol-crossing-rel --tol-delta --fpirls-max-iter --run-mm (0/1) --verbose --clean-mesh (0/1)
template <typename ArgMap> MQSROptions options_from_args(const ArgMap& args) {
    auto get = [&](const std::string& k, double d) {
        auto it = args.find(k);
        return it == args.end() ? d : std::stod(it->second);
    };
    MQSROptions o;
    o.gamma0 = get("--gamma0", o.gamma0);
    o.gamma_mult = get("--gamma-mult", o.gamma_mult);
    o.crossing_per_obs = get("--crossing-per-obs", o.crossing_per_obs ? 1 : 0) != 0;
    o.eps = get("--eps", o.eps);
    o.max_iter_inner = static_cast<int>(get("--max-inner", o.max_iter_inner));
    o.max_iter_outer = static_cast<int>(get("--max-outer", o.max_iter_outer));
    o.tol_inner_rel = get("--tol-inner", o.tol_inner_rel);
    o.tol_crossing_rel = get("--tol-crossing-rel", o.tol_crossing_rel);
    o.tol_delta = get("--tol-delta", o.tol_delta);
    o.fpirls_max_iter = static_cast<int>(get("--fpirls-max-iter", o.fpirls_max_iter));
    o.run_mm = get("--run-mm", 1) != 0;
    o.verbose = static_cast<int>(get("--verbose", o.verbose));
    return o;
}

// ------------------------------------------------------------------------------------------------
// mesh loading with removal of degenerate (zero-area) triangles
//
// mesh_canotto_inla contains 11 flat triangles (collinear vertices on the straight outer edges of
// the buffer polygon). Their stiffness entries are ~1/area (up to 1e28), which makes every FE system
// (R1, and P = R1' R0^{-1} R1) numerically singular. Removing them leaves a conforming mesh with the
// same nodes (the flat triangles only connect nodes lying on the same boundary segment), hence the
// same FE coefficient vector layout; the R-side evaluation (eval.FEM on mesh.RData) is unaffected,
// since no point can fall in a zero-area triangle.
// ------------------------------------------------------------------------------------------------
inline fdapde::core::Triangulation<2, 2> load_mesh_2d_clean(const std::string& mesh_dir, double rel_area_tol = 1e-8,
                                                            int verbose = 1) {
    fdapde::core::CSVReader<double> double_reader{};
    fdapde::core::CSVReader<int> int_reader{};
    DMatrix<double> points = double_reader.parse_file<Eigen::Dense>(mesh_dir + "/points.csv");
    DMatrix<int> elements = (int_reader.parse_file<Eigen::Dense>(mesh_dir + "/elements.csv").array() - 1).matrix();
    DMatrix<int> boundary = int_reader.parse_file<Eigen::Dense>(mesh_dir + "/boundary.csv");

    const int nt = static_cast<int>(elements.rows());
    std::vector<double> area(nt);
    for (int t = 0; t < nt; ++t) {
        const auto a = points.row(elements(t, 0)), b = points.row(elements(t, 1)), c = points.row(elements(t, 2));
        area[t] = 0.5 * std::abs((b(0) - a(0)) * (c(1) - a(1)) - (b(1) - a(1)) * (c(0) - a(0)));
    }
    std::vector<double> sorted_area = area;
    std::nth_element(sorted_area.begin(), sorted_area.begin() + nt / 2, sorted_area.end());
    const double thr = rel_area_tol * sorted_area[nt / 2];
    std::vector<int> keep;
    keep.reserve(nt);
    for (int t = 0; t < nt; ++t)
        if (area[t] > thr) keep.push_back(t);
    const int removed = nt - static_cast<int>(keep.size());
    if (removed == 0) return fdapde::core::Triangulation<2, 2>(points, elements, boundary);

    DMatrix<int> el(keep.size(), 3);
    for (std::size_t k = 0; k < keep.size(); ++k) el.row(k) = elements.row(keep[k]);
    // recompute boundary markers: nodes on edges shared by a single triangle
    std::map<std::pair<int, int>, int> edge_count;
    for (int k = 0; k < el.rows(); ++k)
        for (int e = 0; e < 3; ++e) {
            int i = el(k, e), j = el(k, (e + 1) % 3);
            edge_count[std::make_pair(std::min(i, j), std::max(i, j))]++;
        }
    DMatrix<int> bnd = DMatrix<int>::Zero(points.rows(), 1);
    for (const auto& kv : edge_count)
        if (kv.second == 1) { bnd(kv.first.first, 0) = 1; bnd(kv.first.second, 0) = 1; }
    // check that every node is still used
    std::vector<int> used(points.rows(), 0);
    for (int k = 0; k < el.rows(); ++k)
        for (int e = 0; e < 3; ++e) used[el(k, e)] = 1;
    int unused = static_cast<int>(std::count(used.begin(), used.end(), 0));
    if (unused > 0) throw std::runtime_error("Mesh cleaning left unused nodes: aborting");
    if (verbose)
        std::cout << "[mesh] removed " << removed << " degenerate triangles (area <= " << thr << "); "
                  << el.rows() << " triangles, " << points.rows() << " nodes" << std::endl;
    return fdapde::core::Triangulation<2, 2>(points, el, bnd);
}

// ------------------------------------------------------------------------------------------------
// grouping of observations by (unique) spatial location
// ------------------------------------------------------------------------------------------------
struct StationData {
    int n = 0, S = 0, q = 0;
    std::vector<int> st;   // station index of each observation (original order)
    std::vector<int> ptr;  // CSR pointers: observations of station s are ord[ptr[s] .. ptr[s+1])
    std::vector<int> ord;
    DVec ys;   // y sorted by station (ys[k] = y[ord[k]])
    DVec m;    // number of observations per station
    DMat locs; // S x 2
    DMat X;    // S x q
    double y_range = 0.0;
};

inline StationData group_by_location(const DMat& y, const DMat& locs, const DMat& X) {
    StationData sd;
    sd.n = static_cast<int>(y.rows());
    sd.q = static_cast<int>(X.cols());
    if (locs.rows() != sd.n || X.rows() != sd.n) throw std::runtime_error("y, locs, X have different number of rows");
    std::map<std::pair<double, double>, int> key2st;
    sd.st.resize(sd.n);
    std::vector<int> first_obs;
    for (int i = 0; i < sd.n; ++i) {
        auto key = std::make_pair(locs(i, 0), locs(i, 1));
        auto it = key2st.find(key);
        if (it == key2st.end()) {
            int s = static_cast<int>(first_obs.size());
            key2st.emplace(key, s);
            first_obs.push_back(i);
            sd.st[i] = s;
        } else {
            sd.st[i] = it->second;
        }
    }
    sd.S = static_cast<int>(first_obs.size());
    sd.locs.resize(sd.S, 2);
    sd.X.resize(sd.S, sd.q);
    for (int s = 0; s < sd.S; ++s) {
        sd.locs.row(s) = locs.row(first_obs[s]);
        if (sd.q > 0) sd.X.row(s) = X.row(first_obs[s]);
    }
    // covariates must be constant within a location for the reduction to be exact
    for (int i = 0; i < sd.n && sd.q > 0; ++i) {
        if ((X.row(i) - sd.X.row(sd.st[i])).cwiseAbs().maxCoeff() > 1e-12 * (1.0 + sd.X.row(sd.st[i]).cwiseAbs().maxCoeff()))
            throw std::runtime_error("Covariates are not constant within a spatial location: station-space reduction not exact");
    }
    sd.m = DVec::Zero(sd.S);
    for (int i = 0; i < sd.n; ++i) sd.m(sd.st[i]) += 1.0;
    sd.ptr.assign(sd.S + 1, 0);
    for (int s = 0; s < sd.S; ++s) sd.ptr[s + 1] = sd.ptr[s] + static_cast<int>(sd.m(s));
    std::vector<int> fill(sd.ptr.begin(), sd.ptr.end() - 1);
    sd.ord.resize(sd.n);
    for (int i = 0; i < sd.n; ++i) sd.ord[fill[sd.st[i]]++] = i;
    sd.ys.resize(sd.n);
    for (int k = 0; k < sd.n; ++k) sd.ys(k) = y(sd.ord[k], 0);
    sd.y_range = y.maxCoeff() - y.minCoeff();
    return sd;
}

// ------------------------------------------------------------------------------------------------
// spatial operators: energy matrix E (S x S) and prolongation G (N x S)
// ------------------------------------------------------------------------------------------------
struct SpatialOperators {
    int N = 0, S = 0;
    DMat G;      // f = G u : minimum-energy FE field taking values u at the stations
    DMat E;      // u' E u = min { f' P f : Psi f = u }
    SpMat Psi;   // S x N
};

template <typename PDEType>
SpatialOperators build_spatial_operators(PDEType& pde, const DMat& locs_u, int verbose = 1) {
    auto t0 = std::chrono::high_resolution_clock::now();
    pde.init();
    const SpMat& R0 = pde.mass();
    const SpMat& R1 = pde.stiff();
    SpatialOperators op;
    op.Psi = pde.template eval_functional_basis<fdapde::core::pointwise_evaluation>(locs_u).first;
    op.N = static_cast<int>(R0.rows());
    op.S = static_cast<int>(op.Psi.rows());
    const int N = op.N, S = op.S, M = 2 * N + S;

    std::vector<Eigen::Triplet<double>> trip;
    trip.reserve(2 * R0.nonZeros() + 2 * R1.nonZeros() + 2 * op.Psi.nonZeros());
    for (int k = 0; k < R0.outerSize(); ++k)
        for (SpMat::InnerIterator it(R0, k); it; ++it) trip.emplace_back(it.row(), it.col(), it.value());
    for (int k = 0; k < R1.outerSize(); ++k)
        for (SpMat::InnerIterator it(R1, k); it; ++it) {
            trip.emplace_back(it.row(), N + it.col(), it.value());   // R1  (g-row, f-col)
            trip.emplace_back(N + it.col(), it.row(), it.value());   // R1' (f-row, g-col)
        }
    for (int k = 0; k < op.Psi.outerSize(); ++k)
        for (SpMat::InnerIterator it(op.Psi, k); it; ++it) {
            trip.emplace_back(2 * N + it.row(), N + it.col(), it.value());   // Psi
            trip.emplace_back(N + it.col(), 2 * N + it.row(), it.value());   // Psi'
        }
    SpMat K(M, M);
    K.setFromTriplets(trip.begin(), trip.end());
    K.makeCompressed();

    Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lu;
    lu.analyzePattern(K);
    lu.factorize(K);
    if (lu.info() != Eigen::Success)
        throw std::runtime_error("Saddle-point factorisation failed (are there >3 stations in one triangle?)");
    DMat rhs = DMat::Zero(M, S);
    rhs.bottomRows(S).setIdentity();
    DMat sol = lu.solve(rhs);
    op.G = sol.middleRows(N, N);
    op.E = sol.bottomRows(S);
    op.E = 0.5 * (op.E + op.E.transpose()).eval();

    if (verbose) {
        DMat PG = op.Psi * op.G;
        double err_interp = (PG - DMat::Identity(S, S)).cwiseAbs().maxCoeff();
        double err_null = (op.E * DVec::Ones(S)).cwiseAbs().maxCoeff() / op.E.cwiseAbs().maxCoeff();
        double t = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        std::cout << "[MQSR-station] N = " << N << " mesh nodes, S = " << S << " stations; saddle system " << M
                  << " solved in " << t << " s;  max|Psi G - I| = " << err_interp
                  << ",  max|E 1|/max|E| = " << err_null << std::endl;
    }
    return op;
}

// ------------------------------------------------------------------------------------------------
// MQSR solver (non-crossing penalty at the observation locations, as in the paper)
// ------------------------------------------------------------------------------------------------
struct MQSRSummary {   // one row of mqsr_summary.csv
    int n = 0, S = 0, h = 0;
    double y_range = 0.0, tol_crossing = 0.0;
    double crossing_sum_init = 0.0, max_crossing_init = 0.0, data_loss_init = 0.0;
    int crossing_pairs_init = 0;
    bool mm_entered = false;
    int outer = 0, inner = 0;
    double gamma_final = 0.0;
    double crossing_sum_final = 0.0, max_crossing_final = 0.0, data_loss_final = 0.0;
    int crossing_pairs_final = 0;
    double time_init = 0.0, time_mm = 0.0;
};

class MQSRStation {
   public:
    template <typename PDEType>
    MQSRStation(PDEType& pde, const DMat& y, const DMat& locs, const DMat& X, const std::vector<double>& alphas,
                const DVec& lambdas, const MQSROptions& opt)
        : opt_(opt), alphas_(alphas), lambdas_(lambdas) {
        h_ = static_cast<int>(alphas.size());
        if (lambdas_.size() != h_) throw std::runtime_error("lambdas and alphas have different length");
        sd_ = group_by_location(y, locs, X);
        S_ = sd_.S;
        q_ = sd_.q;
        n_ = sd_.n;
        op_ = build_spatial_operators(pde, sd_.locs, opt_.verbose);
        v_.assign(h_, DVec::Zero(S_));
        b_.assign(h_, DVec::Zero(q_));
        sum_.n = n_;
        sum_.S = S_;
        sum_.h = h_;
        sum_.y_range = sd_.y_range;
        sum_.tol_crossing = opt_.tol_crossing_rel * sd_.y_range;
    }

    // ---------------- single-quantile fits (FPIRLS, identical to fdaPDE QSRPDE) ----------------
    void init() {
        auto t0 = std::chrono::high_resolution_clock::now();
        fpirls_iters_.assign(h_, 0);
        std::vector<double> Jv(h_, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
        for (int j = 0; j < h_; ++j) fpirls_iters_[j] = fpirls(alphas_[j], lambdas_(j), v_[j], b_[j], Jv[j]);
        sum_.time_init = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        sum_.crossing_sum_init = crossing_sum();
        sum_.max_crossing_init = max_crossing();
        sum_.crossing_pairs_init = n_crossing_pairs();
        sum_.data_loss_init = data_loss();
        if (opt_.verbose >= 2)
            for (int j = 0; j < h_; ++j)
                std::cout << "--Initialization: alpha = " << alphas_[j] << ", FPIRLS iterations " << fpirls_iters_[j]
                          << ", J = " << Jv[j] << std::endl;
        if (opt_.verbose) {
            report("init (independent QSR)");
            std::cout << "[MQSR-station] initialisation time " << sum_.time_init << " s" << std::endl;
        }
    }

    // ---------------- coupled MM with non-crossing penalty ----------------
    void solve() {
        auto t0 = std::chrono::high_resolution_clock::now();
        double gamma = opt_.gamma0;
        int outer = 0, total_inner = 0;
        bool entered = false;
        const double cn = opt_.crossing_per_obs ? 1.0 / n_ : 1.0;
        while (opt_.run_mm && outer < opt_.max_iter_outer && crossing_sum() > sum_.tol_crossing) {
            entered = true;
            double J_old = std::numeric_limits<double>::infinity();
            double J_new = objective(gamma * cn);
            if (opt_.verbose)
                std::cout << "[MM] outer " << outer << "  gamma = " << gamma << "  crossing sum = " << crossing_sum()
                          << " > tol = " << sum_.tol_crossing << "  J_init = " << J_new << std::endl;
            int k = 0;
            while (k < opt_.max_iter_inner && std::abs(J_new - J_old) > opt_.tol_inner_rel * std::abs(J_new)) {
                mm_step(gamma * cn);
                J_old = J_new;
                J_new = objective(gamma * cn);
                ++k;
                if (opt_.verbose >= 2)
                    std::cout << "   [MM] k = " << k << "  J = " << std::setprecision(12) << J_new << std::setprecision(6)
                              << "  dJ = " << J_old - J_new << "  crossing sum = " << crossing_sum() << std::endl;
            }
            total_inner += k;
            if (opt_.verbose) {
                std::cout << "[MM] outer " << outer << " done: inner iterations " << k << std::endl;
                report("after outer " + std::to_string(outer));
            }
            sum_.gamma_final = gamma;
            gamma *= opt_.gamma_mult;
            ++outer;
        }
        sum_.mm_entered = entered;
        sum_.outer = outer;
        sum_.inner = total_inner;
        sum_.time_mm = std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - t0).count();
        sum_.crossing_sum_final = crossing_sum();
        sum_.max_crossing_final = max_crossing();
        sum_.crossing_pairs_final = n_crossing_pairs();
        sum_.data_loss_final = data_loss();
        if (opt_.verbose)
            std::cout << "[MQSR-station] MM: " << (entered ? "entered" : "not entered")
                      << " (crossing sum " << sum_.crossing_sum_init << " vs tol " << sum_.tol_crossing
                      << "); outer iterations " << outer << ", inner iterations " << total_inner << ", time "
                      << sum_.time_mm << " s" << std::endl;
    }

    // ---------------- outputs (same layout as the legacy MQSRPDE class) ----------------
    DMat f() const {   // h*N x 1
        DMat out(h_ * op_.N, 1);
        for (int j = 0; j < h_; ++j) out.block(j * op_.N, 0, op_.N, 1) = op_.G * v_[j];
        return out;
    }
    DMat fn() const {   // h*n x 1, Psi f at every observation (original order), without covariates
        DMat out(static_cast<Eigen::Index>(h_) * n_, 1);
        for (int j = 0; j < h_; ++j)
            for (int i = 0; i < n_; ++i) out(static_cast<Eigen::Index>(j) * n_ + i, 0) = v_[j](sd_.st[i]);
        return out;
    }
    DMat beta() const {   // h*q x 1
        DMat out(h_ * q_, 1);
        for (int j = 0; j < h_; ++j) out.block(j * q_, 0, q_, 1) = b_[j];
        return out;
    }
    DMat station_quantiles() const {   // S x h
        DMat out(S_, h_);
        for (int j = 0; j < h_; ++j) out.col(j) = qs(j);
        return out;
    }
    const StationData& stations() const { return sd_; }
    const SpatialOperators& operators() const { return op_; }
    const MQSRSummary& summary() const { return sum_; }

    // one-row CSV with header (diagnostics of the fit)
    void write_summary(const std::string& path) const {
        std::ofstream out(path);
        if (!out.is_open()) throw std::runtime_error("Cannot open output file: " + path);
        out << std::setprecision(10);
        out << "n_obs,n_stations,h,y_range,tol_crossing,crossing_sum_init,crossing_pairs_init,max_crossing_init,"
               "mm_entered,outer_iterations,inner_iterations,gamma_final,crossing_sum_final,crossing_pairs_final,"
               "max_crossing_final,data_loss_init,data_loss_final,time_init_s,time_mm_s\n";
        out << sum_.n << "," << sum_.S << "," << sum_.h << "," << sum_.y_range << "," << sum_.tol_crossing << ","
            << sum_.crossing_sum_init << "," << sum_.crossing_pairs_init << "," << sum_.max_crossing_init << ","
            << (sum_.mm_entered ? 1 : 0) << "," << sum_.outer << "," << sum_.inner << "," << sum_.gamma_final << ","
            << sum_.crossing_sum_final << "," << sum_.crossing_pairs_final << "," << sum_.max_crossing_final << ","
            << sum_.data_loss_init << "," << sum_.data_loss_final << "," << sum_.time_init << "," << sum_.time_mm
            << "\n";
    }

    // diagnostics -------------------------------------------------------------------------------
    double data_loss() const {   // 1/n sum_{i,j} rho
        double L = 0.0;
        for (int j = 0; j < h_; ++j) {
            const double a = alphas_[j];
            DVec qj = qs(j);
            for (int s = 0; s < S_; ++s)
                for (int k = sd_.ptr[s]; k < sd_.ptr[s + 1]; ++k) {
                    double r = sd_.ys(k) - qj(s);
                    L += 0.5 * std::abs(r) + (a - 0.5) * r;
                }
        }
        return L / n_;
    }
    double roughness() const {   // sum_j lambda_j/2 f_j' P f_j
        double R = 0.0;
        for (int j = 0; j < h_; ++j) R += 0.5 * lambdas_(j) * v_[j].dot(op_.E * v_[j]);
        return R;
    }
    double crossing_sum() const {   // sum_{i,j} max(0, eps - (q_{j+1}(p_i) - q_j(p_i))), over all observations
        double C = 0.0;
        for (int j = 0; j + 1 < h_; ++j) {
            DVec d = qs(j + 1) - qs(j);
            for (int s = 0; s < S_; ++s) C += sd_.m(s) * std::max(0.0, opt_.eps - d(s));
        }
        return C;
    }
    double max_crossing() const {   // max_{s,j} (q_j(s) - q_{j+1}(s))_+
        double c = 0.0;
        for (int j = 0; j + 1 < h_; ++j) c = std::max(c, (qs(j) - qs(j + 1)).maxCoeff());
        return std::max(c, 0.0);
    }
    int n_crossing_pairs() const {   // number of (station, j) with q_{j+1}(s) < q_j(s)
        int c = 0;
        for (int j = 0; j + 1 < h_; ++j) c += static_cast<int>(((qs(j) - qs(j + 1)).array() > 0.0).count());
        return c;
    }
    double objective(double gamma_eff) const { return data_loss() + roughness() + gamma_eff * crossing_sum(); }

    void report(const std::string& tag) const {
        std::cout << "[MQSR-station] " << tag << ": data loss = " << data_loss() << ", roughness = " << roughness()
                  << ", crossing sum = " << crossing_sum() << " (tol " << sum_.tol_crossing
                  << "), crossing pairs = " << n_crossing_pairs() << "/" << S_ * (h_ - 1)
                  << ", max crossing = " << max_crossing() << std::endl;
    }

   private:
    MQSROptions opt_;
    std::vector<double> alphas_;
    DVec lambdas_;
    int h_ = 0, S_ = 0, q_ = 0, n_ = 0;
    StationData sd_;
    SpatialOperators op_;
    std::vector<DVec> v_;   // station values of the FE field (Psi f_j)
    std::vector<DVec> b_;   // beta_j
    std::vector<int> fpirls_iters_;
    MQSRSummary sum_;

    DVec qs(int j) const {   // fitted quantile at the stations
        DVec out = v_[j];
        if (q_ > 0) out += sd_.X * b_[j];
        return out;
    }

    // dense (S+q) block [I X]' diag(dg) [I X]
    void add_IX_block(DMat& A, const DVec& dg, double sign = 1.0) const {
        A.topLeftCorner(S_, S_).diagonal() += sign * dg;
        if (q_ > 0) {
            DMat DX = dg.asDiagonal() * sd_.X;
            A.topRightCorner(S_, q_) += sign * DX;
            A.bottomLeftCorner(q_, S_) += sign * DX.transpose();
            A.bottomRightCorner(q_, q_) += sign * (sd_.X.transpose() * DX);
        }
    }
    DVec IXt(const DVec& r) const {   // [I X]' r
        DVec out(S_ + q_);
        out.head(S_) = r;
        if (q_ > 0) out.tail(q_) = sd_.X.transpose() * r;
        return out;
    }

    // weighted semiparametric PDE-penalised least squares in station space:
    // min 1/2 (v + X b)' diag(Om) (v + X b) - (v + X b)' r + lam/2 v' E v
    void solve_wls(const DVec& Om, const DVec& r, double lam, bool covariates, DVec& v, DVec& b) const {
        const int qq = covariates ? q_ : 0;
        DMat A = DMat::Zero(S_ + qq, S_ + qq);
        A.topLeftCorner(S_, S_) = lam * op_.E;
        DVec rhs;
        if (covariates) {
            add_IX_block(A, Om);
            rhs = IXt(r);
        } else {
            A.topLeftCorner(S_, S_).diagonal() += Om;
            rhs = r;
        }
        DVec x = Eigen::LDLT<DMat>(A).solve(rhs);
        v = x.head(S_);
        if (covariates) b = x.tail(q_); else b = DVec::Zero(q_);
    }

    // FPIRLS exactly as fdapde::models::FPIRLS<QSRPDE> (init: SRPDE with W = I/n and 2*lambda)
    int fpirls(double alpha, double lam, DVec& v, DVec& b, double& J_out) const {
        const double inv_n = 1.0 / n_;
        DVec Om = sd_.m * inv_n, r = DVec::Zero(S_);
        for (int s = 0; s < S_; ++s)
            for (int k = sd_.ptr[s]; k < sd_.ptr[s + 1]; ++k) r(s) += sd_.ys(k);
        r *= inv_n;
        DVec dummy;
        solve_wls(Om, r, 2.0 * lam, false, v, dummy);
        DVec mu = v;
        b = DVec::Zero(q_);
        DVec pW(n_), py(n_);
        double J_old = opt_.fpirls_tol + 1.0, J_new = 0.0;
        int k = 0;
        while (k < opt_.fpirls_max_iter && std::abs(J_new - J_old) > opt_.fpirls_tol) {
            Om.setZero();
            r.setZero();
            for (int s = 0; s < S_; ++s)
                for (int kk = sd_.ptr[s]; kk < sd_.ptr[s + 1]; ++kk) {
                    double ar = std::abs(sd_.ys(kk) - mu(s));
                    double w = ar < opt_.tol_weights ? 1.0 / (2.0 * (ar + opt_.tol_weights)) : 1.0 / (2.0 * ar);
                    double z = sd_.ys(kk) - (1.0 - 2.0 * alpha) * ar;
                    pW(kk) = w;
                    py(kk) = z;
                    Om(s) += w;
                    r(s) += w * z;
                }
            Om *= inv_n;
            r *= inv_n;
            solve_wls(Om, r, lam, q_ > 0, v, b);
            mu = v;
            if (q_ > 0) mu += sd_.X * b;
            double dl = 0.0;
            for (int s = 0; s < S_; ++s)
                for (int kk = sd_.ptr[s]; kk < sd_.ptr[s + 1]; ++kk) {
                    double e = py(kk) - mu(s);
                    dl += pW(kk) * e * e;
                }
            ++k;
            J_old = J_new;
            J_new = dl * inv_n + lam * v.dot(op_.E * v);
        }
        J_out = J_new;
        return k;
    }

    // one MM step on the coupled problem (paper Prop. 2 / eq. 10), solved by block-tridiagonal
    // (block Cholesky) elimination over the quantile index, with blocks of size S+q
    void mm_step(double gamma_eff) {
        const int B = S_ + q_;
        const double inv_n = 1.0 / n_;
        std::vector<DVec> qv(h_);
        for (int j = 0; j < h_; ++j) qv[j] = qs(j);
        // data majoriser: W = 1/(2 n |r|), z = y - (1 - 2 alpha)|r|
        std::vector<DVec> Om(h_, DVec::Zero(S_)), rq(h_, DVec::Zero(S_));
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int j = 0; j < h_; ++j) {
            const double a = alphas_[j];
            for (int s = 0; s < S_; ++s)
                for (int k = sd_.ptr[s]; k < sd_.ptr[s + 1]; ++k) {
                    double ar = std::abs(sd_.ys(k) - qv[j](s));
                    double z = sd_.ys(k) - (1.0 - 2.0 * a) * ar;
                    if (ar < opt_.tol_weights) ar += opt_.tol_weights;
                    double w = inv_n / (2.0 * ar);
                    Om[j](s) += w;
                    rq[j](s) += w * z;
                }
        }
        // crossing majoriser: Delta = 1/(2 delta), delta = |eps - d|; linear term eps*Delta + 1/2
        std::vector<DVec> kap(std::max(h_ - 1, 0), DVec::Zero(S_));
        for (int j = 0; j + 1 < h_; ++j) {
            for (int s = 0; s < S_; ++s) {
                double d = qv[j + 1](s) - qv[j](s);
                double del = std::abs(opt_.eps - d);
                if (del < opt_.tol_delta) del += opt_.tol_delta;
                double Dl = 1.0 / (2.0 * del);
                double c = gamma_eff * sd_.m(s);
                kap[j](s) = c * Dl;
                double lin = c * (Dl * opt_.eps + 0.5);
                rq[j + 1](s) += lin;
                rq[j](s) -= lin;
            }
        }
        // block-tridiagonal elimination
        std::vector<Eigen::LLT<DMat>> Cfac(h_);
        std::vector<DMat> Up(h_);
        std::vector<DVec> yv(h_);
        DMat Cprev_inv_U;
        for (int j = 0; j < h_; ++j) {
            DMat A = DMat::Zero(B, B);
            A.topLeftCorner(S_, S_) = lambdas_(j) * op_.E;
            DVec dg = Om[j];
            if (j > 0) dg += kap[j - 1];
            if (j + 1 < h_) dg += kap[j];
            add_IX_block(A, dg);
            DVec rhs = IXt(rq[j]);
            if (j > 0) {
                A.noalias() -= Up[j - 1].transpose() * Cprev_inv_U;
                rhs.noalias() -= Up[j - 1].transpose() * Cfac[j - 1].solve(yv[j - 1]);
            }
            A = 0.5 * (A + A.transpose()).eval();
            Cfac[j].compute(A);
            if (Cfac[j].info() != Eigen::Success) throw std::runtime_error("MM block factorisation failed (not SPD)");
            yv[j] = rhs;
            if (j + 1 < h_) {
                Up[j] = DMat::Zero(B, B);
                add_IX_block(Up[j], kap[j], -1.0);
                Cprev_inv_U = Cfac[j].solve(Up[j]);
            }
        }
        std::vector<DVec> x(h_);
        for (int j = h_ - 1; j >= 0; --j) {
            DVec rhs = yv[j];
            if (j + 1 < h_) rhs.noalias() -= Up[j] * x[j + 1];
            x[j] = Cfac[j].solve(rhs);
        }
        for (int j = 0; j < h_; ++j) {
            v_[j] = x[j].head(S_);
            b_[j] = q_ > 0 ? DVec(x[j].tail(q_)) : DVec::Zero(0);
        }
    }
};

}   // namespace pm10

#endif   // PM10_MQSR_STATION_HPP
