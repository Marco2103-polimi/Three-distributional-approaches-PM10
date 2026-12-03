#ifndef PM10_MQSRPDE_LIGHT_HPP
#define PM10_MQSRPDE_LIGHT_HPP

#include <fdaPDE/linear_algebra.h>
#include <fdaPDE/models/model_base.h>
#include <fdaPDE/models/model_macros.h>
#include <fdaPDE/models/model_traits.h>
#include <fdaPDE/models/regression/distributions.h>
#include <fdaPDE/models/regression/fpirls.h>
#include <fdaPDE/models/regression/qsrpde.h>
#include <fdaPDE/models/regression/regression_base.h>
#include <fdaPDE/models/sampling_design.h>
#include <fdaPDE/pde.h>
#include <fdaPDE/utils.h>

#include <algorithm>
#include <iostream>
#include <type_traits>
#include <vector>

namespace fdapde {
namespace models {

using fdapde::models::QSRPDE;

template <typename RegularizationType_>
class MQSRPDE : public RegressionBase<MQSRPDE<RegularizationType_>, RegularizationType_> {
   public:
    using RegularizationType = std::decay_t<RegularizationType_>;
    using This = MQSRPDE<RegularizationType>;
    using Base = RegressionBase<MQSRPDE<RegularizationType>, RegularizationType>;

   private:
    unsigned int h_ = 0;
    const std::vector<double> alphas_;
    bool coupled_assembled_ = false;

    double penalty0_ = 5.0;
    double eps_ = 1e-6;
    double C_ = 1.5;
    double tolerance_ = 1e-5;
    double tol_weights_ = 1e-6;
    double tol_crossing_rel_ = 1e-2;
    double tol_crossing_ = 0.0;
    std::size_t max_iter_ = 200;
    std::size_t max_iter_global_ = 10;
    unsigned int fpirls_iter_ = 200;

    std::size_t k_ = 0;
    std::size_t iter_ = 0;

    SparseBlockMatrix<double, 2, 2> A_{};
    fdapde::SparseLU<SpMatrix<double>> invA_;
    DVector<double> b_{};

    DVector<double> f_curr_{};
    DVector<double> fn_curr_{};
    DVector<double> g_curr_{};
    DVector<double> beta_curr_{};

    SpMatrix<double> Ih_;
    SpMatrix<double> In_;
    SpMatrix<double> Iq_;
    SpMatrix<double> Ihn_;
    SpMatrix<double> D_{};
    SpMatrix<double> D_script_{};
    DVector<double> l_hn_{};
    SpMatrix<double> Psi_multiple_{};
    SpMatrix<double> R0_multiple_{};
    SpMatrix<double> R1_multiple_{};
    DVector<double> z_{};
    DVector<double> w_{};
    DiagMatrix<double> W_bar_{};
    SpMatrix<double> W_multiple_{};
    DMatrix<double> X_multiple_{};
    DMatrix<double> XtWX_multiple_{};
    Eigen::PartialPivLU<DMatrix<double>> invXtWX_multiple_{};
    DMatrix<double> U_multiple_{};
    DMatrix<double> V_multiple_{};

   public:
    IMPORT_REGRESSION_SYMBOLS;
    using Base::invXtWX_;
    using Base::lambda_D;
    using Base::n_basis;
    using Base::P;
    using Base::W_;
    using Base::XtWX_;

    DVector<double> lambdas_D;

    MQSRPDE() = default;

    template <
      typename U = RegularizationType,
      typename std::enable_if<std::is_same<U, SpaceOnly>::value, int>::type = 0>
    MQSRPDE(const Base::PDE& pde, Sampling s, const std::vector<double>& alphas)
        : Base(pde, s), h_(static_cast<unsigned int>(alphas.size())), alphas_(alphas) {}

    const DVector<double>& f() const { return f_curr_; }
    const DVector<double>& fn() const { return fn_curr_; }
    const DVector<double>& g() const { return g_curr_; }
    const DVector<double>& beta() const { return beta_curr_; }
    double penalty_init() const { return penalty0_; }
    double tol_crossing() const { return tol_crossing_; }

    void init_model();
    void update_to_weights() { return; }
    virtual void solve();

    const bool crossing_constraints() const;

    void setLambdas_D(const DVector<double>& lambdas) { lambdas_D = lambdas; }

    void assemble_init_buffers() {
        f_curr_.resize(h_ * n_basis());
        fn_curr_.resize(h_ * n_locs());
        g_curr_.resize(h_ * n_basis());

        if (has_covariates()) {
            beta_curr_.resize(h_ * q());
        }
    }

    void assemble_coupled_matrices() {
        if (coupled_assembled_) return;
        coupled_assembled_ = true;

        Ih_.resize(h_, h_);
        Ih_.setIdentity();
        In_.resize(n_locs(), n_locs());
        In_.setIdentity();
        Iq_.resize(q(), q());
        Iq_.setIdentity();
        Ihn_.resize(h_ * n_locs(), h_ * n_locs());
        Ihn_.setIdentity();

        Psi_multiple_ = Kronecker(Ih_, Psi());
        R0_multiple_ = Kronecker(SpMatrix<double>(DiagMatrix<double>(lambdas_D)), R0());
        R1_multiple_ = Kronecker(SpMatrix<double>(DiagMatrix<double>(lambdas_D)), R1());

        if (has_covariates()) {
            X_multiple_ = Kronecker(DMatrix<double>(Ih_), X());
            XtWX_multiple_.resize(h_ * q(), h_ * q());
            U_multiple_.resize(2 * h_ * n_basis(), h_ * q());
            V_multiple_.resize(h_ * q(), 2 * h_ * n_basis());
        }

        l_hn_.resize(h_ * n_locs());
        l_hn_ = DVector<double>::Zero(h_ * n_locs());
        l_hn_.block(0, 0, n_locs(), 1) = -DVector<double>::Ones(n_locs());
        l_hn_.block((h_ - 1) * n_locs(), 0, n_locs(), 1) = DVector<double>::Ones(n_locs());

        SpMatrix<double> E_{};
        E_.resize(h_ - 1, h_);
        std::vector<fdapde::Triplet<double>> tripletList;
        tripletList.reserve(2 * (h_ - 1));
        for (std::size_t i = 0; i < h_ - 1; ++i) {
            tripletList.emplace_back(i, i + 1, 1.0);
            tripletList.emplace_back(i, i, -1.0);
        }
        E_.setFromTriplets(tripletList.begin(), tripletList.end());
        E_.makeCompressed();
        if (has_covariates()) {
            D_ = Kronecker(E_, Iq_);
        }
        D_script_ = Kronecker(E_, In_);
    }

    DMatrix<double> project_semiparam_rhs(const DMatrix<double>& v) const {
        if (!has_covariates()) return v;
        DMatrix<double> xtv = X_multiple_.transpose() * v;
        DMatrix<double> z = invXtWX_multiple_.solve(xtv);
        return v - W_multiple_ * X_multiple_ * z;
    }

    DVector<double> rho_alpha(const double&, const DVector<double>&) const;
    DVector<double> fitted(unsigned int j) const;
    DVector<double> fitted() const;
    void abs_res_adj(DVector<double>& res);
    double data_loss() const;
    double crossing_penalty() const;

    void set_max_iter(unsigned int max_it) { max_iter_ = max_it; }
    void set_max_iter_global(unsigned int max_it) { max_iter_global_ = max_it; }
    void set_crossing_penalty_init(double penalty) { penalty0_ = penalty; }
    void set_maxiter_fpirls_single(const unsigned int it) { fpirls_iter_ = it; }
    void set_tol_crossing(double rel_tol) { tol_crossing_rel_ = rel_tol; }

    virtual ~MQSRPDE() = default;
};

template <typename RegularizationType>
void MQSRPDE<RegularizationType>::init_model() {
    assemble_init_buffers();

    const double y_range = y().maxCoeff() - y().minCoeff();
    const double range_sum = y_range * static_cast<double>(n_locs());
    tol_crossing_ = tol_crossing_rel_ * range_sum * static_cast<double>(h_);

    for (std::size_t j = 0; j < h_; ++j) {
        std::cout << std::endl << "--Initialization: alpha = " << alphas_[j] << std::endl;

        Sampling s = SamplingBase<This>::sampling();
        QSRPDE<SpaceOnly> model_j(pde(), s, alphas_[j]);

        model_j.data() = data();
        model_j.set_lambda_D(lambdas_D[j]);
        model_j.set_spatial_locations(this->locs());
        model_j.set_fpirls_max_iter(fpirls_iter_);
        model_j.init();
        model_j.solve();

        f_curr_.block(j * n_basis(), 0, n_basis(), 1) = model_j.f();
        fn_curr_.block(j * n_locs(), 0, n_locs(), 1) = Psi() * model_j.f();
        g_curr_.block(j * n_basis(), 0, n_basis(), 1) = model_j.g();
        if (has_covariates()) {
            beta_curr_.block(j * q(), 0, q(), 1) = model_j.beta();
        }
    }
}

template <typename RegularizationType>
void MQSRPDE<RegularizationType>::solve() {
    while (crossing_constraints() && iter_ < max_iter_global_) {
        if (!coupled_assembled_) {
            assemble_coupled_matrices();
            w_.resize(h_ * n_locs());
            W_bar_.resize(h_ * n_locs());
            z_.resize(h_ * n_locs());
        }

        DiagMatrix<double> Delta_;
        Delta_.resize((h_ - 1) * n_locs());
        DVector<double> t(h_ * n_locs());
        double crossing_penalty_init = crossing_penalty();

        std::cout << "----- J_init = "
                  << data_loss() + g_curr_.dot(R0_multiple_ * g_curr_) + penalty0_ * crossing_penalty()
                  << " = " << data_loss() << " + " << g_curr_.dot(R0_multiple_ * g_curr_) << " + "
                  << penalty0_ * crossing_penalty() << std::endl;

        double J_old = tolerance_ + 1.0;
        double J_new = 0.0;
        k_ = 0;

        while (k_ < max_iter_ && std::abs(J_new - J_old) > tolerance_) {
            DVector<double> delta_((h_ - 1) * n_locs());

            for (int j = 0; j < h_; ++j) {
                DVector<double> abs_res_j = (y() - fitted(j)).cwiseAbs();
                DVector<double> delta_j;
                DVector<double> z_j;

                if (j < h_ - 1) {
                    delta_j = (2 * (eps_ * DVector<double>::Ones(n_locs()) -
                                    D_script_.block(j * n_locs(), 0, n_locs(), h_ * n_locs()) * fitted()))
                                .cwiseAbs()
                                .cwiseInverse();
                }

                z_j = y() - (1 - 2 * alphas_[j]) * abs_res_j;
                abs_res_adj(abs_res_j);
                w_.block(j * n_locs(), 0, n_locs(), 1) = 2 * n_locs() * abs_res_j;

                if (j < h_ - 1) delta_.block(j * n_locs(), 0, n_locs(), 1) = delta_j;
                z_.block(j * n_locs(), 0, n_locs(), 1) = z_j;
            }

            Delta_.diagonal() = delta_;
            W_bar_.diagonal() = w_.cwiseInverse();
            W_multiple_ = SpMatrix<double>(W_bar_) + penalty0_ * D_script_.transpose() * Delta_ * D_script_;
            t = D_script_.transpose() * Delta_ * eps_ * DVector<double>::Ones((h_ - 1) * n_locs()) + 0.5 * l_hn_;

            A_ = SparseBlockMatrix<double, 2, 2>(
              -Psi_multiple_.transpose() * W_multiple_ * Psi_multiple_, R1_multiple_.transpose(),
              R1_multiple_, R0_multiple_);
            invA_.compute(A_);

            b_.resize(A_.rows());
            DVector<double> b_g = u().replicate(h_, 1);
            std::size_t count_lambda = 0;
            for (std::size_t ind = 0; ind < h_ * n_basis(); ind += n_basis()) {
                b_g.block(ind, 0, n_basis(), 1) = lambdas_D(count_lambda) * b_g.block(ind, 0, n_basis(), 1);
                count_lambda++;
            }
            b_.block(h_ * n_basis(), 0, h_ * n_basis(), 1) = b_g;

            DVector<double> sol;
            if (!has_covariates()) {
                b_.block(0, 0, h_ * n_basis(), 1) = -Psi_multiple_.transpose() * (W_bar_ * z_ + penalty0_ * t);
                sol = invA_.solve(b_);
                f_curr_ = sol.head(h_ * n_basis());
                fn_curr_ = Psi_multiple_ * f_curr_;
            } else {
                XtWX_multiple_ = X_multiple_.transpose() * W_multiple_ * X_multiple_;
                invXtWX_multiple_ = XtWX_multiple_.partialPivLu();
                b_.block(0, 0, h_ * n_basis(), 1) = -Psi_multiple_.transpose() * project_semiparam_rhs(W_bar_ * z_ + penalty0_ * t);

                U_multiple_ = DMatrix<double>::Zero(2 * h_ * n_basis(), h_ * q());
                U_multiple_.block(0, 0, h_ * n_basis(), h_ * q()) = Psi_multiple_.transpose() * W_multiple_ * X_multiple_;
                V_multiple_ = DMatrix<double>::Zero(h_ * q(), 2 * h_ * n_basis());
                V_multiple_.block(0, 0, h_ * q(), h_ * n_basis()) = X_multiple_.transpose() * W_multiple_ * Psi_multiple_;

                sol = SMW<>().solve(invA_, U_multiple_, XtWX_multiple_, V_multiple_, b_);
                f_curr_ = sol.head(h_ * n_basis());
                fn_curr_ = Psi_multiple_ * f_curr_;
                beta_curr_ = invXtWX_multiple_.solve(
                  X_multiple_.transpose() * (W_bar_ * z_ - W_multiple_ * fn_curr_ + penalty0_ * t));
            }
            g_curr_ = sol.tail(h_ * n_basis());

            J_old = J_new;
            J_new = data_loss() + g_curr_.dot(R0_multiple_ * g_curr_) + penalty0_ * crossing_penalty();

            std::cout << "----- crossing global at iter k=" << k_ << " is " << crossing_penalty() << std::endl;
            std::cout << "----- J_new = " << J_new << " = " << data_loss() << " + "
                      << g_curr_.dot(R0_multiple_ * g_curr_) << std::endl;
            std::cout << "----- J_old - J_new = " << J_old - J_new << std::endl;

            k_++;
        }

        double crossing_penalty_new = crossing_penalty();
        std::cout << "----- cross new:  " << crossing_penalty_new << " , cross init: "
                  << crossing_penalty_init << std::endl;
        std::cout << "----- number of inner iterations = " << k_ << std::endl;

        penalty0_ *= C_;
        iter_++;
    }
}

template <typename RegularizationType>
DVector<double> MQSRPDE<RegularizationType>::fitted() const {
    DVector<double> fit = fn_curr_;
    if (has_covariates()) {
        for (std::size_t j = 0; j < h_; ++j) {
            fit.block(j * n_locs(), 0, n_locs(), 1) += X() * beta_curr_.block(j * q(), 0, q(), 1);
        }
    }
    return fit;
}

template <typename RegularizationType>
DVector<double> MQSRPDE<RegularizationType>::fitted(unsigned int j) const {
    DVector<double> fit = fn_curr_.block(j * n_locs(), 0, n_locs(), 1);
    if (has_covariates()) {
        fit += X() * beta_curr_.block(j * q(), 0, q(), 1);
    }
    return fit;
}

template <typename RegularizationType>
const bool MQSRPDE<RegularizationType>::crossing_constraints() const {
    return crossing_penalty() > tol_crossing_;
}

template <typename RegularizationType>
double MQSRPDE<RegularizationType>::data_loss() const {
    double loss = 0.0;
    for (auto j = 0; j < h_; ++j) {
        loss += (rho_alpha(alphas_[j], y() - fitted(j))).sum();
    }
    return loss / n_locs();
}

template <typename RegularizationType>
double MQSRPDE<RegularizationType>::crossing_penalty() const {
    double pen = 0.0;
    for (int j = 0; j < h_ - 1; ++j) {
        pen += (eps_ * DVector<double>::Ones(n_locs()) - (fitted(j + 1) - fitted(j))).cwiseMax(0.0).sum();
    }
    return pen;
}

template <typename RegularizationType>
DVector<double> MQSRPDE<RegularizationType>::rho_alpha(const double& alpha, const DVector<double>& x) const {
    return 0.5 * x.cwiseAbs() + (alpha - 0.5) * x;
}

template <typename RegularizationType>
void MQSRPDE<RegularizationType>::abs_res_adj(DVector<double>& res) {
    for (int i = 0; i < res.size(); ++i) {
        if (res(i) < tol_weights_) {
            res(i) += tol_weights_;
        }
    }
}

}  // namespace models
}  // namespace fdapde

#endif  // PM10_MQSRPDE_LIGHT_HPP
