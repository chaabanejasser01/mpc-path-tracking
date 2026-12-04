#include "mpc/nmpc.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

#include "mpc/model.hpp"

namespace mpc {

namespace {

// Rows of each stage: 4 input rows (|a| <= a_max, |alpha| <= alpha_max) for
// k < N, then 10 state rows for k > 0: speed (2), yaw rate (2), wheel rim
// speeds (4) and lateral acceleration (2).
constexpr std::size_t kInputRows = 4;
constexpr std::size_t kLatRow = 8;  // first lateral-acceleration row among the state rows

RowX unit_x(int i)
{
    RowX r = RowX::Zero();
    r(i) = 1.0;
    return r;
}

RowU unit_u(int i)
{
    RowU r = RowU::Zero();
    r(i) = 1.0;
    return r;
}

/// Adds w * (a x - b)^2 to the stage cost 1/2 x'Qx + q'x.
void add_square(MatQ& qm, State& qv, const RowX& a, double b, double w)
{
    qm.noalias() += (2.0 * w) * a.transpose() * a;
    qv.noalias() -= (2.0 * w * b) * a.transpose();
}

StageConstraint row(const RowX& cx, const RowU& cu, double d)
{
    StageConstraint sc;
    sc.cx = cx;
    sc.cu = cu;
    sc.d = d;
    return sc;
}

}  // namespace

Nmpc::Nmpc(const NmpcConfig& cfg, const Path& path)
    : cfg_(cfg), path_(path), qp_(cfg.horizon), solver_(cfg.qp)
{
    const auto n = static_cast<std::size_t>(cfg_.horizon);
    x_.assign(n + 1, State::Zero());
    u_.assign(n, Input::Zero());
    u_prev_.assign(n, Input::Zero());
    s_ref_.assign(n + 1, 0.0);

    const RobotLimits& lim = cfg_.limits;
    const double half = 0.5 * cfg_.geometry.track_width;
    const RowX ev = unit_x(IV);
    const RowX ew = unit_x(IW);
    const RowU zero_u = RowU::Zero();
    const RowX zero_x = RowX::Zero();

    // Fixed constraint structure: stage 0 has input rows only (x_0 is
    // measured), stages 1..N-1 have input and state rows, stage N state rows.
    for (std::size_t k = 0; k <= n; ++k) {
        auto& con = qp_.con[k];
        con.clear();
        if (k < n) {
            con.push_back(row(zero_x, unit_u(IA), lim.a_max));
            con.push_back(row(zero_x, -unit_u(IA), lim.a_max));
            con.push_back(row(zero_x, unit_u(IALPHA), lim.alpha_max));
            con.push_back(row(zero_x, -unit_u(IALPHA), lim.alpha_max));
        }
        if (k > 0) {
            con.push_back(row(ev, zero_u, lim.v_max));
            con.push_back(row(-ev, zero_u, -lim.v_min));
            con.push_back(row(ew, zero_u, lim.w_max));
            con.push_back(row(-ew, zero_u, lim.w_max));
            // wheel rim speeds v +/- (b/2) w
            con.push_back(row(ev + half * ew, zero_u, lim.wheel_speed_max));
            con.push_back(row(ev - half * ew, zero_u, lim.wheel_speed_max));
            con.push_back(row(-ev + half * ew, zero_u, lim.wheel_speed_max));
            con.push_back(row(-ev - half * ew, zero_u, lim.wheel_speed_max));
            // lateral acceleration, linearised each period in build_qp()
            con.push_back(row(zero_x, zero_u, lim.a_lat_max));
            con.push_back(row(zero_x, zero_u, lim.a_lat_max));
        }
    }
    MatR rw = MatR::Zero();
    rw(IA, IA) = 2.0 * cfg_.weights.accel;
    rw(IALPHA, IALPHA) = 2.0 * cfg_.weights.ang_accel;
    for (std::size_t k = 0; k < n; ++k) {
        qp_.R[k] = rw;
        qp_.r[k].setZero();
    }
    solver_.resize(qp_);
    p11_ = 0.05 * 0.05;
}

double Nmpc::curve_speed(double kappa) const
{
    const RobotLimits& lim = cfg_.limits;
    const double k = std::fabs(kappa);
    double v = lim.v_max;
    if (k > 1e-9) {
        const double a_lat = (1.0 - cfg_.a_lat_margin) * lim.a_lat_max;
        v = std::min({v, std::sqrt(a_lat / k), lim.w_max / k,
                      lim.wheel_speed_max / (1.0 + 0.5 * cfg_.geometry.track_width * k)});
    }
    return v;
}

double Nmpc::speed_reference(double s) const
{
    const double remaining = std::max(path_.length() - s, 0.0);
    return std::min({cfg_.v_cruise, curve_speed(path_.at(s).kappa),
                     std::sqrt(2.0 * cfg_.stop_decel * remaining)});
}

void Nmpc::reset(const Pose& pose, const VelocityCommand& initial)
{
    v_cmd_ = initial.v;
    w_cmd_ = initial.w;
    s_now_ = path_.project(pose.x, pose.y, 0.0, std::min(path_.length(), 1.0));
    x0_ << pose.x, pose.y, unwrap_near(pose.theta, path_.at(s_now_).theta), v_cmd_, w_cmd_;
    for (auto& u : u_) {
        u.setZero();
    }
    first_ = true;
    filter_ready_ = false;
}

void Nmpc::update_bias(const Pose& pose, const VelocityCommand& odom)
{
    const double r = cfg_.bias_heading_noise * cfg_.bias_heading_noise;
    if (!filter_ready_) {
        theta_hat_ = unwrap_near(pose.theta, x0_(ITH));
        p00_ = r;
        p01_ = 0.0;
        odom_prev_ = odom;
        filter_ready_ = true;
        return;
    }
    // Predict the heading over the last period with the odometry
    // (trapezoidal average of the two samples) and the current bias.
    const double v = 0.5 * (odom.v + odom_prev_.v);
    const double w = 0.5 * (odom.w + odom_prev_.w);
    odom_prev_ = odom;
    const double f = v * cfg_.dt;  // d theta+ / d beta
    theta_hat_ += (w + beta_ * v) * cfg_.dt;
    const double q0 = cfg_.bias_odom_noise * cfg_.bias_odom_noise;
    const double q1 = cfg_.bias_drift * cfg_.bias_drift;
    const double m00 = p00_ + 2.0 * f * p01_ + f * f * p11_ + q0;
    const double m01 = p01_ + f * p11_;
    const double m11 = p11_ + q1;

    // Correct with the localisation heading.
    const double innovation = unwrap_near(pose.theta, theta_hat_) - theta_hat_;
    const double s = m00 + r;
    const double k0 = m00 / s;
    const double k1 = m01 / s;
    theta_hat_ += k0 * innovation;
    beta_ = std::clamp(beta_ + k1 * innovation, -cfg_.bias_max, cfg_.bias_max);
    p00_ = (1.0 - k0) * m00;
    p01_ = (1.0 - k0) * m01;
    p11_ = m11 - k1 * m01;
}

void Nmpc::linearize_plan()
{
    const auto n = static_cast<std::size_t>(cfg_.horizon);
    qp_.x0 = x0_;
    x_[0] = x0_;
    for (std::size_t k = 0; k < n; ++k) {
        linearize(x_[k], u_[k], cfg_.dt, &x_[k + 1], &qp_.A[k], &qp_.B[k], beta_);
        qp_.c[k] = x_[k + 1] - qp_.A[k] * x_[k] - qp_.B[k] * u_[k];
    }
}

void Nmpc::update_references()
{
    const auto n = static_cast<std::size_t>(cfg_.horizon);
    s_ref_[0] = s_now_;
    for (std::size_t k = 1; k <= n; ++k) {
        const double lo = s_ref_[k - 1];
        const double hi = lo + std::fabs(x_[k](IV)) * cfg_.dt + 0.2;
        s_ref_[k] = path_.project(x_[k](IX), x_[k](IY), lo, hi);
    }
}

void Nmpc::build_qp()
{
    const auto n = static_cast<std::size_t>(cfg_.horizon);
    const NmpcWeights& w = cfg_.weights;
    qp_.Q[0].setZero();
    qp_.q[0].setZero();
    for (std::size_t k = 1; k <= n; ++k) {
        const PathPoint p = path_.at(s_ref_[k]);
        const double scale = (k == n) ? w.terminal : 1.0;
        MatQ& qm = qp_.Q[k];
        State& qv = qp_.q[k];
        qm.setZero();
        qv.setZero();

        // Lateral error: normal . (position - path point).
        const double c = std::cos(p.theta);
        const double s = std::sin(p.theta);
        RowX normal = RowX::Zero();
        normal(IX) = -s;
        normal(IY) = c;
        add_square(qm, qv, normal, -s * p.x + c * p.y, scale * w.lateral);
        // Heading error, with the reference unwrapped next to the plan.
        add_square(qm, qv, unit_x(ITH), unwrap_near(p.theta, x_[k](ITH)), scale * w.heading);
        // Speed and yaw-rate references; the base turns at w + beta v, so the
        // yaw-rate command that follows the curvature is (kappa - beta) v.
        add_square(qm, qv, unit_x(IV), speed_reference(s_ref_[k]), w.speed);
        add_square(qm, qv, unit_x(IW), (p.kappa - beta_) * x_[k](IV), w.omega);
        // Past the end of the path: penalise the distance driven beyond the goal.
        if (s_ref_[k] >= path_.length()) {
            RowX tangent = RowX::Zero();
            tangent(IX) = c;
            tangent(IY) = s;
            add_square(qm, qv, tangent, c * p.x + s * p.y, scale * w.goal);
        }

        // Lateral acceleration g = v (w + beta v), |g| <= a_lat, linearised at
        // the plan (vb, wb): (wb + 2 beta vb) v + vb w <= a_lat + vb wb + beta vb^2.
        const double vb = x_[k](IV);
        const double wb = x_[k](IW);
        const double a_lat = (1.0 - cfg_.a_lat_margin) * cfg_.limits.a_lat_max;
        const double gv = wb + 2.0 * beta_ * vb;
        const double offset = vb * wb + beta_ * vb * vb;
        const std::size_t base = (k < n) ? kInputRows : 0;
        StageConstraint& up = qp_.con[k][base + kLatRow];
        up.cx.setZero();
        up.cx(IV) = gv;
        up.cx(IW) = vb;
        up.d = a_lat + offset;
        StageConstraint& lo = qp_.con[k][base + kLatRow + 1];
        lo.cx.setZero();
        lo.cx(IV) = -gv;
        lo.cx(IW) = -vb;
        lo.d = a_lat - offset;
    }
}

VelocityCommand Nmpc::compute(const Pose& pose, const VelocityCommand& odom)
{
    const auto t_start = std::chrono::steady_clock::now();
    const auto n = static_cast<std::size_t>(cfg_.horizon);

    // Measured pose; velocities from the command integrator, so the output
    // stays smooth and within the acceleration limits.
    x0_(IX) = pose.x;
    x0_(IY) = pose.y;
    x0_(ITH) = unwrap_near(pose.theta, x0_(ITH));
    x0_(IV) = v_cmd_;
    x0_(IW) = w_cmd_;
    s_now_ = path_.project(pose.x, pose.y, s_now_ - 0.25, s_now_ + 0.5);
    if (cfg_.estimate_bias) {
        update_bias(pose, odom);
    }

    // Warm start: shift the previous plan by one period.
    if (!first_) {
        for (std::size_t k = 0; k + 1 < n; ++k) {
            u_[k] = u_[k + 1];
        }
        u_[n - 1].setZero();
    }

    const int iterations = first_ ? cfg_.first_sqp_iterations : 1;
    stats_.fallback = false;
    stats_.qp_iterations = 0;
    for (int it = 0; it < iterations; ++it) {
        linearize_plan();
        update_references();
        build_qp();
        u_prev_ = u_;
        const QpResult res = solver_.solve(qp_, u_, x_);
        stats_.status = res.status;
        stats_.qp_iterations += res.iterations;
        if (res.status != QpStatus::Solved) {
            // Keep the previous (shifted) plan: dynamically consistent and
            // within the input limits.
            u_ = u_prev_;
            linearize_plan();
            stats_.fallback = true;
            break;
        }
    }
    first_ = false;

    v_cmd_ = x_[1](IV);
    w_cmd_ = x_[1](IW);
    const auto t_end = std::chrono::steady_clock::now();
    stats_.solve_time_us = std::chrono::duration<double, std::micro>(t_end - t_start).count();
    return VelocityCommand{v_cmd_, w_cmd_};
}

}  // namespace mpc
