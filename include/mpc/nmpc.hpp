#pragma once

#include <vector>

#include "mpc/path.hpp"
#include "mpc/qp_solver.hpp"
#include "mpc/tracker.hpp"
#include "mpc/types.hpp"

namespace mpc {

struct NmpcWeights {
    double lateral = 40.0;    ///< on (lateral error [m])^2
    double heading = 3.0;     ///< on (heading error [rad])^2
    double speed = 1.0;       ///< on (v - v_ref [m/s])^2
    double omega = 0.1;       ///< on (w - kappa v [rad/s])^2
    double accel = 0.2;       ///< on (a [m/s^2])^2
    double ang_accel = 0.02;  ///< on (alpha [rad/s^2])^2
    double goal = 40.0;       ///< on (distance driven past the goal [m])^2
    double terminal = 5.0;    ///< multiplier on the path-error weights at the last step
};

struct NmpcConfig {
    int horizon = 40;          ///< prediction steps
    double dt = 0.05;          ///< control period and prediction step [s]
    double v_cruise = 1.0;     ///< desired speed [m/s]
    double stop_decel = 0.5;   ///< deceleration planned for the stop at the goal [m/s^2]
    /// Fraction of the lateral acceleration limit held back for model errors
    /// (wheel radii, wheel lag): the constraint is on the predicted motion,
    /// the limit applies to the real one.
    double a_lat_margin = 0.03;
    RobotGeometry geometry;
    RobotLimits limits;
    NmpcWeights weights;
    QpSettings qp;
    int first_sqp_iterations = 5;  ///< full SQP on the first call, one iteration after that

    /// Offset-free tracking: a Kalman filter estimates the curvature bias
    /// beta [1/m] (unequal wheel radii, tyre wear, load) from the odometry
    /// and the localisation heading; the prediction model turns at w + beta v.
    bool estimate_bias = true;
    double bias_heading_noise = 0.01;  ///< localisation heading noise, standard deviation [rad]
    double bias_odom_noise = 1e-3;     ///< heading prediction error per period [rad]
    double bias_drift = 5e-4;          ///< random walk of beta per period [1/m]
    double bias_max = 0.1;             ///< bound on the estimate [1/m]
};

struct NmpcStats {
    QpStatus status = QpStatus::Solved;
    int qp_iterations = 0;
    double solve_time_us = 0.0;  ///< whole compute() call: linearise, build, solve
    bool fallback = false;       ///< QP failed; the previous plan was used
};

/// Nonlinear model predictive controller for path following.
///
/// Real-time iteration scheme: every period the previous plan is shifted,
/// simulated with the nonlinear model from the measured pose, linearised,
/// and one QP is solved. Errors are measured relative to the path at the
/// projection of each predicted pose. Constraints: speed, yaw rate,
/// acceleration, wheel rim speeds and lateral acceleration.
class Nmpc : public PathTracker {
public:
    /// The path is held by reference and must outlive the controller.
    Nmpc(const NmpcConfig& cfg, const Path& path);

    void reset(const Pose& pose, const VelocityCommand& initial) override;
    VelocityCommand compute(const Pose& pose, const VelocityCommand& odom) override;
    double progress() const override { return s_now_; }
    const char* name() const override { return "MPC"; }

    /// Predicted states of the last solution, x_0 ... x_N.
    const std::vector<State>& prediction() const { return x_; }
    /// Estimated curvature bias [1/m] (0 if estimation is off).
    double curvature_bias() const { return beta_; }
    const NmpcStats& stats() const { return stats_; }
    const NmpcConfig& config() const { return cfg_; }
    /// Reference speed along the path: the cruise speed, reduced to the
    /// fastest speed the limits allow on the local curvature, and to stop at
    /// the goal.
    double speed_reference(double s) const;
    /// Fastest steady speed on a curve of curvature kappa within the yaw-rate,
    /// wheel-speed and lateral-acceleration limits (the latter with its margin).
    double curve_speed(double kappa) const;

private:
    void update_bias(const Pose& pose, const VelocityCommand& odom);
    void linearize_plan();
    void update_references();
    void build_qp();

    NmpcConfig cfg_;
    const Path& path_;
    OcpQp qp_;
    RiccatiIpm solver_;

    std::vector<State> x_;      ///< plan (linearisation point, then solution)
    std::vector<Input> u_;
    std::vector<Input> u_prev_; ///< warm start kept for the fallback
    std::vector<double> s_ref_; ///< path arc length assigned to each predicted state
    State x0_ = State::Zero();
    double s_now_ = 0.0;
    double v_cmd_ = 0.0;
    double w_cmd_ = 0.0;
    bool first_ = true;
    NmpcStats stats_;

    // Bias filter: state (heading, beta), covariance p00 p01 p11. The bias is
    // a property of the base, so it is kept across reset().
    double theta_hat_ = 0.0;
    double beta_ = 0.0;
    double p00_ = 0.0;
    double p01_ = 0.0;
    double p11_ = 0.0;
    VelocityCommand odom_prev_;
    bool filter_ready_ = false;
};

}  // namespace mpc
