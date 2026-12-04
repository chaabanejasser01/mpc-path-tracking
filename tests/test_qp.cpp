#include <gtest/gtest.h>

#include <random>
#include <vector>

#include "mpc/qp_solver.hpp"

using namespace mpc;

namespace {

struct RandomProblem {
    OcpQp qp;
    std::vector<State> x_ref;  // a strictly feasible trajectory
    std::vector<Input> u_ref;
};

/// Random OCP-QP. If `constrained`, adds input boxes, state bounds and mixed
/// rows, with bounds chosen so that a random reference trajectory is strictly
/// feasible.
RandomProblem random_problem(int n, unsigned seed, bool constrained)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    auto rnd = [&](auto m) {
        for (int i = 0; i < m.rows(); ++i) {
            for (int j = 0; j < m.cols(); ++j) {
                m(i, j) = uni(rng);
            }
        }
        return m;
    };
    RandomProblem p{OcpQp(n), {}, {}};
    OcpQp& qp = p.qp;
    qp.x0 = rnd(State());
    for (int k = 0; k < n; ++k) {
        const auto ku = static_cast<std::size_t>(k);
        qp.A[ku] = MatA::Identity() + 0.15 * rnd(MatA());
        qp.B[ku] = 0.3 * rnd(MatB());
        qp.c[ku] = 0.05 * rnd(State());
        const MatR lr = rnd(MatR());
        qp.R[ku] = lr * lr.transpose() + 0.1 * MatR::Identity();
        qp.r[ku] = rnd(Input());
    }
    for (int k = 0; k <= n; ++k) {
        const auto ku = static_cast<std::size_t>(k);
        const MatQ lq = rnd(MatQ());
        qp.Q[ku] = lq * lq.transpose() + 0.1 * MatQ::Identity();
        qp.q[ku] = rnd(State());
    }

    // Feasible reference trajectory.
    p.u_ref.resize(static_cast<std::size_t>(n));
    p.x_ref.resize(static_cast<std::size_t>(n) + 1);
    p.x_ref[0] = qp.x0;
    for (std::size_t k = 0; k < static_cast<std::size_t>(n); ++k) {
        p.u_ref[k] = 0.3 * rnd(Input());
        p.x_ref[k + 1] = qp.A[k] * p.x_ref[k] + qp.B[k] * p.u_ref[k] + qp.c[k];
    }
    if (constrained) {
        std::uniform_real_distribution<double> margin(0.02, 0.4);
        for (std::size_t k = 0; k <= static_cast<std::size_t>(n); ++k) {
            const bool has_u = k < static_cast<std::size_t>(n);
            auto add = [&](const RowX& cx, const RowU& cu) {
                StageConstraint sc;
                sc.cx = cx;
                sc.cu = has_u ? cu : RowU::Zero();
                double g = sc.cx.dot(p.x_ref[k]);
                if (has_u) {
                    g += sc.cu.dot(p.u_ref[k]);
                }
                sc.d = g + margin(rng);
                qp.con[k].push_back(sc);
            };
            if (has_u) {  // input box
                for (int j = 0; j < NU; ++j) {
                    RowU e = RowU::Zero();
                    e(j) = 1.0;
                    add(RowX::Zero(), e);
                    add(RowX::Zero(), -e);
                }
            }
            if (k > 0) {  // bounds on two states and one mixed row
                for (int j : {3, 4}) {
                    RowX e = RowX::Zero();
                    e(j) = 1.0;
                    add(e, RowU::Zero());
                    add(-e, RowU::Zero());
                }
                add(rnd(RowX()), rnd(RowU()));
            }
        }
    }
    return p;
}

/// The QP written as a dense problem in the inputs U = [u_0; ...; u_{N-1}]:
/// min 1/2 U'HU + f'U  s.t.  G U <= g.
struct DenseQp {
    Eigen::MatrixXd H, G;
    Eigen::VectorXd f, g;
};

DenseQp condense(const OcpQp& qp)
{
    const int n = qp.N;
    const int nu = n * NU;
    const int nxs = (n + 1) * NX;
    Eigen::MatrixXd su = Eigen::MatrixXd::Zero(nxs, nu);
    Eigen::VectorXd x0 = Eigen::VectorXd::Zero(nxs);  // states for U = 0
    x0.segment<NX>(0) = qp.x0;
    for (int k = 0; k < n; ++k) {
        const auto ku = static_cast<std::size_t>(k);
        su.block(NX * (k + 1), 0, NX, nu) = qp.A[ku] * su.block(NX * k, 0, NX, nu);
        su.block(NX * (k + 1), NU * k, NX, NU) += qp.B[ku];
        x0.segment<NX>(NX * (k + 1)) = qp.A[ku] * x0.segment<NX>(NX * k) + qp.c[ku];
    }
    DenseQp d;
    d.H = Eigen::MatrixXd::Zero(nu, nu);
    d.f = Eigen::VectorXd::Zero(nu);
    for (int k = 0; k <= n; ++k) {
        const auto ku = static_cast<std::size_t>(k);
        const Eigen::MatrixXd sk = su.block(NX * k, 0, NX, nu);
        d.H += sk.transpose() * qp.Q[ku] * sk;
        d.f += sk.transpose() * (qp.Q[ku] * x0.segment<NX>(NX * k) + qp.q[ku]);
        if (k < n) {
            d.H.block(NU * k, NU * k, NU, NU) += qp.R[ku];
            d.f.segment<NU>(NU * k) += qp.r[ku];
        }
    }
    const int m = qp.num_constraints();
    d.G = Eigen::MatrixXd::Zero(m, nu);
    d.g = Eigen::VectorXd::Zero(m);
    int row = 0;
    for (int k = 0; k <= n; ++k) {
        for (const StageConstraint& sc : qp.con[static_cast<std::size_t>(k)]) {
            d.G.row(row) = sc.cx * su.block(NX * k, 0, NX, nu);
            if (k < n) {
                d.G.block(row, NU * k, 1, NU) += sc.cu;
            }
            d.g(row) = sc.d - sc.cx.dot(x0.segment<NX>(NX * k));
            ++row;
        }
    }
    return d;
}

Eigen::VectorXd stack(const std::vector<Input>& u)
{
    Eigen::VectorXd out(static_cast<Eigen::Index>(u.size()) * NU);
    for (std::size_t k = 0; k < u.size(); ++k) {
        out.segment<NU>(static_cast<Eigen::Index>(k) * NU) = u[k];
    }
    return out;
}

}  // namespace

TEST(RiccatiIpm, UnconstrainedMatchesDenseSolution)
{
    for (unsigned seed = 1; seed <= 5; ++seed) {
        RandomProblem p = random_problem(15, seed, false);
        RiccatiIpm solver;
        std::vector<Input> u(15, Input::Zero());
        std::vector<State> x;
        const QpResult res = solver.solve(p.qp, u, x);
        ASSERT_EQ(res.status, QpStatus::Solved);
        EXPECT_LE(res.iterations, 2);
        const DenseQp d = condense(p.qp);
        const Eigen::VectorXd u_dense = d.H.llt().solve(-d.f);
        EXPECT_LT((stack(u) - u_dense).cwiseAbs().maxCoeff(), 1e-8) << "seed " << seed;
    }
}

TEST(RiccatiIpm, ConstrainedSolutionSatisfiesKktConditions)
{
    for (unsigned seed = 10; seed < 30; ++seed) {
        RandomProblem p = random_problem(20, seed, true);
        RiccatiIpm solver;
        std::vector<Input> u(20, Input::Zero());
        std::vector<State> x;
        const QpResult res = solver.solve(p.qp, u, x);
        ASSERT_EQ(res.status, QpStatus::Solved) << "seed " << seed;
        EXPECT_LT(res.iterations, 30);

        // Independent check on the dense problem: primal feasibility, dual
        // feasibility, complementarity and stationarity of the Lagrangian.
        const DenseQp d = condense(p.qp);
        const Eigen::VectorXd uu = stack(u);
        const Eigen::VectorXd slack = d.g - d.G * uu;
        const auto& lam_std = solver.multipliers();
        const Eigen::Map<const Eigen::VectorXd> lam(lam_std.data(),
                                                    static_cast<Eigen::Index>(lam_std.size()));
        EXPECT_GT(slack.minCoeff(), -1e-7) << "seed " << seed;
        EXPECT_GT(lam.minCoeff(), 0.0);
        EXPECT_LT(lam.cwiseProduct(slack).cwiseAbs().maxCoeff(), 1e-7);
        const Eigen::VectorXd grad = d.H * uu + d.f + d.G.transpose() * lam;
        EXPECT_LT(grad.cwiseAbs().maxCoeff(), 1e-6) << "seed " << seed;

        // Some constraints must be active, or the test proves little.
        EXPECT_GT((lam.array() > 1e-3).count(), 0);
        // And the optimum is no worse than the feasible reference.
        EXPECT_LE(p.qp.cost(x, u), p.qp.cost(p.x_ref, p.u_ref) + 1e-9);
    }
}

TEST(RiccatiIpm, ConvergesFromPoorInitialGuess)
{
    RandomProblem p = random_problem(25, 99, true);
    RiccatiIpm solver;
    std::vector<Input> u_cold(25, Input::Constant(5.0));
    std::vector<State> x;
    const QpResult res = solver.solve(p.qp, u_cold, x);
    ASSERT_EQ(res.status, QpStatus::Solved);

    std::vector<Input> u_zero(25, Input::Zero());
    std::vector<State> x2;
    ASSERT_EQ(solver.solve(p.qp, u_zero, x2).status, QpStatus::Solved);
    EXPECT_LT((stack(u_cold) - stack(u_zero)).cwiseAbs().maxCoeff(), 1e-6);
}

TEST(RiccatiIpm, StateTrajectorySatisfiesDynamics)
{
    RandomProblem p = random_problem(12, 5, true);
    RiccatiIpm solver;
    std::vector<Input> u(12, Input::Zero());
    std::vector<State> x;
    ASSERT_EQ(solver.solve(p.qp, u, x).status, QpStatus::Solved);
    EXPECT_LT((x[0] - p.qp.x0).norm(), 1e-15);
    for (std::size_t k = 0; k < 12; ++k) {
        const State pred = p.qp.A[k] * x[k] + p.qp.B[k] * u[k] + p.qp.c[k];
        EXPECT_LT((x[k + 1] - pred).cwiseAbs().maxCoeff(), 1e-10);
    }
}
