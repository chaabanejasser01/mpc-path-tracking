#include "mpc/qp_solver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace mpc {

OcpQp::OcpQp(int horizon)
    : N(horizon),
      A(static_cast<std::size_t>(horizon), MatA::Identity()),
      B(static_cast<std::size_t>(horizon), MatB::Zero()),
      c(static_cast<std::size_t>(horizon), State::Zero()),
      Q(static_cast<std::size_t>(horizon) + 1, MatQ::Zero()),
      q(static_cast<std::size_t>(horizon) + 1, State::Zero()),
      R(static_cast<std::size_t>(horizon), MatR::Identity()),
      r(static_cast<std::size_t>(horizon), Input::Zero()),
      con(static_cast<std::size_t>(horizon) + 1)
{
}

double OcpQp::cost(const std::vector<State>& x, const std::vector<Input>& u) const
{
    double j = 0.0;
    for (std::size_t k = 0; k < static_cast<std::size_t>(N); ++k) {
        j += 0.5 * x[k].dot(Q[k] * x[k]) + q[k].dot(x[k]);
        j += 0.5 * u[k].dot(R[k] * u[k]) + r[k].dot(u[k]);
    }
    const auto n = static_cast<std::size_t>(N);
    j += 0.5 * x[n].dot(Q[n] * x[n]) + q[n].dot(x[n]);
    return j;
}

int OcpQp::num_constraints() const
{
    std::size_t m = 0;
    for (const auto& stage : con) {
        m += stage.size();
    }
    return static_cast<int>(m);
}

RiccatiIpm::RiccatiIpm(QpSettings settings) : settings_(settings) {}

bool RiccatiIpm::structure_matches(const OcpQp& qp) const
{
    if (qp.N != n_) {
        return false;
    }
    for (std::size_t k = 0; k < qp.con.size(); ++k) {
        if (static_cast<int>(qp.con[k].size()) != offset_[k + 1] - offset_[k]) {
            return false;
        }
    }
    return true;
}

void RiccatiIpm::resize(const OcpQp& qp)
{
    n_ = qp.N;
    const auto n = static_cast<std::size_t>(qp.N);
    offset_.assign(n + 2, 0);
    for (std::size_t k = 0; k <= n; ++k) {
        offset_[k + 1] = offset_[k] + static_cast<int>(qp.con[k].size());
    }
    m_ = offset_[n + 1];
    const auto m = static_cast<std::size_t>(m_);
    for (auto* v : {&s_, &lam_, &w_, &rp_, &rc_, &ds_, &dlam_, &ds_aff_, &dlam_aff_}) {
        v->assign(m, 0.0);
    }
    P_.assign(n + 1, MatQ::Zero());
    p_.assign(n + 1, State::Zero());
    K_.assign(n, MatS::Zero());
    H_.assign(n, MatS::Zero());
    kff_.assign(n, Input::Zero());
    chol_.assign(n, MatR::Zero());
    rdx_.assign(n + 1, State::Zero());
    gx_.assign(n + 1, State::Zero());
    dx_.assign(n + 1, State::Zero());
    rdu_.assign(n, Input::Zero());
    gu_.assign(n, Input::Zero());
    du_.assign(n, Input::Zero());
}

void RiccatiIpm::compute_residuals(const OcpQp& qp, const std::vector<State>& x,
                                   const std::vector<Input>& u, QpResult* res)
{
    const auto n = static_cast<std::size_t>(qp.N);
    double rp_max = 0.0;
    double mu_sum = 0.0;

    // Gradient of the Lagrangian without the dynamics terms.
    for (std::size_t k = 0; k <= n; ++k) {
        rdx_[k] = qp.Q[k] * x[k] + qp.q[k];
        if (k < n) {
            rdu_[k] = qp.R[k] * u[k] + qp.r[k];
        }
        const auto& stage = qp.con[k];
        for (std::size_t j = 0; j < stage.size(); ++j) {
            const auto i = static_cast<std::size_t>(offset_[k]) + j;
            const StageConstraint& sc = stage[j];
            double g = sc.cx.dot(x[k]);
            if (k < n) {
                g += sc.cu.dot(u[k]);
                rdu_[k] += lam_[i] * sc.cu.transpose();
            }
            rdx_[k] += lam_[i] * sc.cx.transpose();
            rp_[i] = g + s_[i] - sc.d;
            rp_max = std::max(rp_max, std::fabs(rp_[i]));
            mu_sum += s_[i] * lam_[i];
        }
    }

    // Costates from the stationarity conditions in x; the remaining
    // stationarity conditions in u are the dual residual.
    State pi = rdx_[n];
    double rd_max = 0.0;
    for (std::size_t k = n; k-- > 0;) {
        const Input res_u = rdu_[k] + qp.B[k].transpose() * pi;
        rd_max = std::max(rd_max, res_u.cwiseAbs().maxCoeff());
        if (k > 0) {
            pi = rdx_[k] + qp.A[k].transpose() * pi;
        }
    }
    res->primal_residual = rp_max;
    res->dual_residual = rd_max;
    res->mu = m_ > 0 ? mu_sum / m_ : 0.0;
}

bool RiccatiIpm::factorize(const OcpQp& qp)
{
    const auto n = static_cast<std::size_t>(qp.N);
    // Terminal stage.
    P_[n] = qp.Q[n];
    for (std::size_t j = 0; j < qp.con[n].size(); ++j) {
        const auto i = static_cast<std::size_t>(offset_[n]) + j;
        const RowX& cx = qp.con[n][j].cx;
        P_[n].noalias() += w_[i] * cx.transpose() * cx;
    }
    for (std::size_t k = n; k-- > 0;) {
        MatQ qt = qp.Q[k];
        MatR rt = qp.R[k] + settings_.regularization * MatR::Identity();
        MatS st = MatS::Zero();
        for (std::size_t j = 0; j < qp.con[k].size(); ++j) {
            const auto i = static_cast<std::size_t>(offset_[k]) + j;
            const StageConstraint& sc = qp.con[k][j];
            qt.noalias() += w_[i] * sc.cx.transpose() * sc.cx;
            rt.noalias() += w_[i] * sc.cu.transpose() * sc.cu;
            st.noalias() += w_[i] * sc.cu.transpose() * sc.cx;
        }
        const MatQ& pn = P_[k + 1];
        const Eigen::Matrix<double, NX, NU> pb = pn * qp.B[k];
        const MatR g = rt + qp.B[k].transpose() * pb;
        H_[k] = st + pb.transpose() * qp.A[k];
        const Eigen::LLT<MatR> llt(g);
        if (llt.info() != Eigen::Success) {
            return false;
        }
        chol_[k] = llt.matrixL();
        K_[k] = -llt.solve(H_[k]);
        if (k > 0) {
            MatQ pk = qt + qp.A[k].transpose() * pn * qp.A[k] + H_[k].transpose() * K_[k];
            P_[k] = 0.5 * (pk + pk.transpose());
        }
    }
    return true;
}

void RiccatiIpm::newton_direction(const OcpQp& qp)
{
    const auto n = static_cast<std::size_t>(qp.N);
    // Right-hand side of the reduced Newton system.
    for (std::size_t k = 0; k <= n; ++k) {
        gx_[k] = rdx_[k];
        if (k < n) {
            gu_[k] = rdu_[k];
        }
        for (std::size_t j = 0; j < qp.con[k].size(); ++j) {
            const auto i = static_cast<std::size_t>(offset_[k]) + j;
            const double t = w_[i] * rp_[i] - rc_[i] / s_[i];
            gx_[k] += t * qp.con[k][j].cx.transpose();
            if (k < n) {
                gu_[k] += t * qp.con[k][j].cu.transpose();
            }
        }
    }
    // Backward pass (vectors only; the matrices come from factorize()).
    p_[n] = gx_[n];
    for (std::size_t k = n; k-- > 0;) {
        // kff = -G^-1 h with G = L L' from factorize()
        Input h = gu_[k] + qp.B[k].transpose() * p_[k + 1];
        chol_[k].triangularView<Eigen::Lower>().solveInPlace(h);
        chol_[k].transpose().triangularView<Eigen::Upper>().solveInPlace(h);
        kff_[k] = -h;
        if (k > 0) {
            p_[k] = gx_[k] + qp.A[k].transpose() * p_[k + 1] + H_[k].transpose() * kff_[k];
        }
    }
    // Forward pass: the direction keeps the dynamics satisfied (dx_0 = 0).
    dx_[0].setZero();
    for (std::size_t k = 0; k < n; ++k) {
        du_[k] = K_[k] * dx_[k] + kff_[k];
        dx_[k + 1] = qp.A[k] * dx_[k] + qp.B[k] * du_[k];
    }
    // Slack and multiplier directions.
    for (std::size_t k = 0; k <= n; ++k) {
        for (std::size_t j = 0; j < qp.con[k].size(); ++j) {
            const auto i = static_cast<std::size_t>(offset_[k]) + j;
            double dg = qp.con[k][j].cx.dot(dx_[k]);
            if (k < n) {
                dg += qp.con[k][j].cu.dot(du_[k]);
            }
            ds_[i] = -rp_[i] - dg;
            dlam_[i] = -(rc_[i] + lam_[i] * ds_[i]) / s_[i];
        }
    }
}

double RiccatiIpm::max_step(const std::vector<double>& ds, const std::vector<double>& dlam) const
{
    double alpha = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < static_cast<std::size_t>(m_); ++i) {
        if (ds[i] < 0.0) {
            alpha = std::min(alpha, -s_[i] / ds[i]);
        }
        if (dlam[i] < 0.0) {
            alpha = std::min(alpha, -lam_[i] / dlam[i]);
        }
    }
    return alpha;
}

QpResult RiccatiIpm::solve(const OcpQp& qp, std::vector<Input>& u, std::vector<State>& x)
{
    if (!structure_matches(qp)) {
        resize(qp);
    }
    const auto n = static_cast<std::size_t>(qp.N);
    u.resize(n, Input::Zero());
    x.resize(n + 1, State::Zero());

    // Start from a trajectory that satisfies the dynamics; every Newton
    // direction keeps it that way.
    x[0] = qp.x0;
    for (std::size_t k = 0; k < n; ++k) {
        x[k + 1] = qp.A[k] * x[k] + qp.B[k] * u[k] + qp.c[k];
    }
    for (std::size_t k = 0; k <= n; ++k) {
        for (std::size_t j = 0; j < qp.con[k].size(); ++j) {
            const auto i = static_cast<std::size_t>(offset_[k]) + j;
            const StageConstraint& sc = qp.con[k][j];
            double g = sc.cx.dot(x[k]);
            if (k < n) {
                g += sc.cu.dot(u[k]);
            }
            s_[i] = std::max(sc.d - g, 1.0);
            lam_[i] = 1.0;
        }
    }

    QpResult res;
    for (int iter = 0; iter < settings_.max_iterations; ++iter) {
        compute_residuals(qp, x, u, &res);
        res.iterations = iter;
        if (res.primal_residual <= settings_.tol_primal && res.dual_residual <= settings_.tol_dual &&
            res.mu <= settings_.tol_mu) {
            res.status = QpStatus::Solved;
            return res;
        }
        for (std::size_t i = 0; i < static_cast<std::size_t>(m_); ++i) {
            w_[i] = lam_[i] / s_[i];
        }
        if (!factorize(qp)) {
            res.status = QpStatus::NumericalError;
            return res;
        }

        double alpha = 1.0;
        if (m_ > 0) {
            // Predictor (affine-scaling) direction.
            for (std::size_t i = 0; i < static_cast<std::size_t>(m_); ++i) {
                rc_[i] = s_[i] * lam_[i];
            }
            newton_direction(qp);
            ds_aff_ = ds_;
            dlam_aff_ = dlam_;
            const double alpha_aff = std::min(1.0, max_step(ds_aff_, dlam_aff_));
            double mu_aff = 0.0;
            for (std::size_t i = 0; i < static_cast<std::size_t>(m_); ++i) {
                mu_aff += (s_[i] + alpha_aff * ds_aff_[i]) * (lam_[i] + alpha_aff * dlam_aff_[i]);
            }
            mu_aff /= m_;
            const double sigma = std::pow(std::clamp(mu_aff / res.mu, 0.0, 1.0), 3);

            // Corrector direction with the same factorisation.
            for (std::size_t i = 0; i < static_cast<std::size_t>(m_); ++i) {
                rc_[i] = s_[i] * lam_[i] + ds_aff_[i] * dlam_aff_[i] - sigma * res.mu;
            }
            newton_direction(qp);
            alpha = std::min(1.0, settings_.step_fraction * max_step(ds_, dlam_));
        } else {
            newton_direction(qp);
        }

        for (std::size_t k = 0; k <= n; ++k) {
            x[k] += alpha * dx_[k];
            if (k < n) {
                u[k] += alpha * du_[k];
            }
        }
        for (std::size_t i = 0; i < static_cast<std::size_t>(m_); ++i) {
            s_[i] += alpha * ds_[i];
            lam_[i] += alpha * dlam_[i];
        }
    }
    compute_residuals(qp, x, u, &res);
    res.iterations = settings_.max_iterations;
    res.status = QpStatus::MaxIterations;
    return res;
}

}  // namespace mpc
