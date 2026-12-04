#pragma once

#include <vector>

#include "mpc/types.hpp"

namespace mpc {

/// One linear inequality on a stage: cx * x_k + cu * u_k <= d.
struct StageConstraint {
    RowX cx = RowX::Zero();
    RowU cu = RowU::Zero();
    double d = 0.0;
};

/// QP with optimal-control structure:
///
///   min  sum_{k=0}^{N-1} ( 1/2 x_k'Q_k x_k + q_k'x_k + 1/2 u_k'R_k u_k + r_k'u_k )
///        + 1/2 x_N'Q_N x_N + q_N'x_N
///   s.t. x_0 given,   x_{k+1} = A_k x_k + B_k u_k + c_k,
///        cx x_k + cu u_k <= d   for every constraint of stage k
///        (stage N constrains x_N only).
struct OcpQp {
    explicit OcpQp(int horizon);

    int N;
    State x0 = State::Zero();
    std::vector<MatA> A;    ///< N
    std::vector<MatB> B;    ///< N
    std::vector<State> c;   ///< N
    std::vector<MatQ> Q;    ///< N+1 (Q[0] and q[0] have no effect: x_0 is fixed)
    std::vector<State> q;   ///< N+1
    std::vector<MatR> R;    ///< N
    std::vector<Input> r;   ///< N
    std::vector<std::vector<StageConstraint>> con;  ///< N+1

    /// Objective value of a trajectory.
    double cost(const std::vector<State>& x, const std::vector<Input>& u) const;
    int num_constraints() const;
};

struct QpSettings {
    int max_iterations = 50;
    double tol_primal = 1e-8;      ///< max |constraint residual|
    double tol_dual = 1e-7;        ///< max |stationarity residual|
    double tol_mu = 1e-9;          ///< average complementarity s'lambda / m
    double step_fraction = 0.995;  ///< fraction-to-the-boundary rule
    double regularization = 1e-10;
};

enum class QpStatus { Solved, MaxIterations, NumericalError };

struct QpResult {
    QpStatus status = QpStatus::NumericalError;
    int iterations = 0;
    double primal_residual = 0.0;
    double dual_residual = 0.0;
    double mu = 0.0;
};

/// Primal-dual interior-point method (Mehrotra predictor-corrector) for
/// OcpQp. Each Newton system is solved with a Riccati recursion, so one
/// iteration costs O(N) instead of O(N^3) for a dense solver. The
/// factorisation is shared by the predictor and corrector solves.
///
/// All memory is allocated in `resize`; `solve` does not allocate while the
/// problem structure (horizon and number of constraints per stage) is
/// unchanged.
class RiccatiIpm {
public:
    explicit RiccatiIpm(QpSettings settings = {});

    /// Allocate the workspace for a problem with this structure.
    void resize(const OcpQp& qp);

    /// Solve the QP. On entry `u` (size N) holds an initial guess for the
    /// inputs; on exit `u` and `x` (size N+1) hold the solution.
    QpResult solve(const OcpQp& qp, std::vector<Input>& u, std::vector<State>& x);

    /// Inequality multipliers, stage by stage in constraint order.
    const std::vector<double>& multipliers() const { return lam_; }
    /// Inequality slacks d - cx x - cu u at the solution.
    const std::vector<double>& slacks() const { return s_; }

    const QpSettings& settings() const { return settings_; }

private:
    bool factorize(const OcpQp& qp);
    void newton_direction(const OcpQp& qp);
    void compute_residuals(const OcpQp& qp, const std::vector<State>& x,
                           const std::vector<Input>& u, QpResult* res);
    double max_step(const std::vector<double>& ds, const std::vector<double>& dlam) const;
    bool structure_matches(const OcpQp& qp) const;

    QpSettings settings_;
    int n_ = -1;
    int m_ = 0;
    std::vector<int> offset_;  ///< first constraint index of each stage, N+2 entries

    // per constraint
    std::vector<double> s_, lam_, w_, rp_, rc_, ds_, dlam_, ds_aff_, dlam_aff_;
    // per stage
    std::vector<MatQ> P_;
    std::vector<State> p_;
    std::vector<MatS> K_, H_;
    std::vector<Input> kff_;
    std::vector<MatR> chol_;  ///< Cholesky factor L of the reduced input Hessian, G = L L'
    std::vector<State> rdx_, gx_, dx_;
    std::vector<Input> rdu_, gu_, du_;
};

}  // namespace mpc
