// Controller tests on an ideal base that follows the velocity commands
// exactly (optionally with a curvature bias), without noise, so that the
// expected behaviour can be stated precisely.

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

#include "mpc/model.hpp"
#include "mpc/nmpc.hpp"
#include "mpc/path.hpp"

namespace mpc {
namespace {

struct Step {
    double t;
    Pose pose;
    VelocityCommand cmd;
    double s;        // progress of the true pose
    double lateral;  // lateral error of the true pose
};

/// Base that turns at w + beta v, like a robot with unequal wheel radii.
/// Its odometry reports the commanded velocities (the encoders cannot see the
/// radius error).
class IdealBase {
public:
    IdealBase(const Pose& pose, double beta) : pose_(pose), beta_(beta) {}

    void step(const VelocityCommand& cmd, double dt)
    {
        State x;
        x << pose_.x, pose_.y, pose_.theta, cmd.v, cmd.w;
        for (int i = 0; i < 10; ++i) {
            x = discrete_step(x, Input::Zero(), dt / 10.0, beta_);
        }
        pose_ = Pose{x(IX), x(IY), x(ITH)};
        odom_ = cmd;
    }

    /// Pose as a localisation system reports it: heading wrapped to [-pi, pi).
    Pose measured() const { return Pose{pose_.x, pose_.y, wrap_angle(pose_.theta)}; }
    const Pose& pose() const { return pose_; }
    const VelocityCommand& odom() const { return odom_; }

private:
    Pose pose_;
    double beta_;
    VelocityCommand odom_;
};

/// Runs the controller until it stops at the goal or the time runs out.
/// `check` is called after every compute() call.
std::vector<Step> run(Nmpc& mpc, const Path& path, const Pose& start, double beta, double t_max,
                      const std::function<void(const Nmpc&)>& check = {})
{
    IdealBase base(start, beta);
    mpc.reset(base.measured(), VelocityCommand{});
    std::vector<Step> log;
    double s = path.project(start.x, start.y, 0.0, std::min(1.0, path.length()));
    const double dt = mpc.config().dt;
    const PathPoint goal = path.at(path.length());
    for (double t = 0.0; t < t_max; t += dt) {
        const VelocityCommand cmd = mpc.compute(base.measured(), base.odom());
        if (check) {
            check(mpc);
        }
        base.step(cmd, dt);
        const Pose& p = base.pose();
        s = path.project(p.x, p.y, s - 0.25, s + 0.5);
        log.push_back(Step{t + dt, p, cmd, s, path.lateral_offset(p.x, p.y, s)});
        const bool stopped = std::fabs(cmd.v) < 1e-3 && std::fabs(cmd.w) < 1e-2;
        if (stopped && std::hypot(p.x - goal.x, p.y - goal.y) < 0.05) {
            break;
        }
    }
    return log;
}

TEST(Nmpc, ConvergesToStraightPathAndStopsAtGoal)
{
    Path path(0.0, 0.0, 0.0);
    path.straight(12.0);
    Nmpc mpc(NmpcConfig{}, path);
    const auto log = run(mpc, path, Pose{0.0, 0.3, 0.0}, 0.0, 40.0);

    double min_lateral = 1.0;
    for (const Step& st : log) {
        min_lateral = std::min(min_lateral, st.lateral);
        if (st.s > 5.0) {
            EXPECT_LT(std::fabs(st.lateral), 1e-3) << "s = " << st.s;
        }
    }
    EXPECT_GT(min_lateral, -0.03) << "overshoot beyond 10 % of the initial offset";

    const Step& last = log.back();
    EXPECT_NEAR(last.pose.x, 12.0, 0.02);
    EXPECT_NEAR(last.pose.y, 0.0, 1e-3);
    EXPECT_LT(std::fabs(last.cmd.v), 1e-3);
    EXPECT_LT(last.t, 20.0);
    EXPECT_FALSE(mpc.stats().fallback);
}

TEST(Nmpc, DrivesCircleAtLateralAccelerationLimit)
{
    const double radius = 1.0;
    Path path(0.0, 0.0, 0.0);
    path.straight(1.0).arc(radius, 3.0 * kPi).straight(2.0);
    NmpcConfig cfg;
    Nmpc mpc(cfg, path);
    const double v_expected = std::sqrt((1.0 - cfg.a_lat_margin) * cfg.limits.a_lat_max * radius);
    EXPECT_NEAR(mpc.curve_speed(1.0 / radius), v_expected, 1e-12);

    const auto log = run(mpc, path, Pose{0.0, 0.0, 0.0}, 0.0, 40.0);
    int steady = 0;
    for (const Step& st : log) {
        EXPECT_LE(std::fabs(st.cmd.v * st.cmd.w), cfg.limits.a_lat_max);
        // Second half of the arc. With the constraint active, the error left
        // by the arc entry can only be removed slowly (a few millimetres
        // over ~2 s), so the first part is skipped.
        if (st.s > 1.0 + 4.0 && st.s < 1.0 + 3.0 * kPi * radius - 1.5) {
            EXPECT_NEAR(st.cmd.v, v_expected, 0.005);
            EXPECT_NEAR(st.cmd.w, st.cmd.v / radius, 0.005);
            EXPECT_LT(std::fabs(st.lateral), 1e-3);
            ++steady;
        }
    }
    EXPECT_GT(steady, 50);
}

TEST(Nmpc, PredictionsRespectTheLimits)
{
    Path path(0.0, 0.0, 0.0);
    path.straight(3.0).arc(0.45, kPi).straight(3.0);
    NmpcConfig cfg;
    Nmpc mpc(cfg, path);
    const RobotLimits& lim = cfg.limits;
    const double half = 0.5 * cfg.geometry.track_width;
    const double tol = 1e-6;
    int calls = 0;
    auto check = [&](const Nmpc& m) {
        ++calls;
        EXPECT_EQ(m.stats().status, QpStatus::Solved);
        EXPECT_FALSE(m.stats().fallback);
        const auto& x = m.prediction();
        for (std::size_t k = 1; k < x.size(); ++k) {
            const double v = x[k](IV);
            const double w = x[k](IW);
            EXPECT_GE(v, lim.v_min - tol);
            EXPECT_LE(v, lim.v_max + tol);
            EXPECT_LE(std::fabs(w), lim.w_max + tol);
            EXPECT_LE(std::fabs(v) + half * std::fabs(w), lim.wheel_speed_max + tol);
            EXPECT_LE(std::fabs(x[k](IV) - x[k - 1](IV)), lim.a_max * cfg.dt + tol);
            EXPECT_LE(std::fabs(x[k](IW) - x[k - 1](IW)), lim.alpha_max * cfg.dt + tol);
            // linearised in the QP, so allow a little over the planned value
            EXPECT_LE(std::fabs(v * w), lim.a_lat_max + 0.02);
        }
    };
    const auto log = run(mpc, path, Pose{0.0, 0.0, 0.0}, 0.0, 30.0, check);
    EXPECT_GT(calls, 100);
    double max_lateral = 0.0;
    for (const Step& st : log) {
        max_lateral = std::max(max_lateral, std::fabs(st.lateral));
    }
    EXPECT_LT(max_lateral, 0.02);
}

TEST(Nmpc, FollowsFigureEightThroughTheCrossing)
{
    const double r = 1.0;
    const double a = r / std::sqrt(2.0);
    Path path(-a, -a, kPi / 4);
    path.straight(2.0 * r).arc(r, 1.5 * kPi).straight(2.0 * r).arc(r, -1.5 * kPi).straight(r);
    Nmpc mpc(NmpcConfig{}, path);
    double s_prev = 0.0;
    auto check = [&](const Nmpc& m) {
        // progress never jumps to the other branch at the crossing
        EXPECT_GE(m.progress(), s_prev - 1e-9);
        EXPECT_LE(m.progress(), s_prev + 0.06);
        s_prev = m.progress();
    };
    const auto log = run(mpc, path, Pose{-a, -a, kPi / 4}, 0.0, 40.0, check);
    double max_lateral = 0.0;
    for (const Step& st : log) {
        max_lateral = std::max(max_lateral, std::fabs(st.lateral));
    }
    EXPECT_LT(max_lateral, 0.02);
    EXPECT_NEAR(log.back().s, path.length(), 0.03);
}

TEST(Nmpc, HandlesHeadingWrapAroundPi)
{
    // Driving toward -x: the measured heading flips between +pi and -pi.
    Path path(0.0, 0.0, kPi);
    path.straight(6.0);
    Nmpc mpc(NmpcConfig{}, path);
    const auto log = run(mpc, path, Pose{0.0, 0.05, -kPi + 0.02}, 0.0, 30.0);
    for (const Step& st : log) {
        EXPECT_LT(std::fabs(st.lateral), 0.06);
        EXPECT_LT(std::fabs(st.cmd.w), 0.5);
    }
    EXPECT_NEAR(log.back().pose.x, -6.0, 0.02);
}

TEST(Nmpc, EstimatesCurvatureBiasAndRemovesOffset)
{
    const double beta_true = -0.03;  // e.g. right wheel 1.35 % smaller on a 0.45 m track
    Path path(0.0, 0.0, 0.0);
    path.straight(14.0);

    NmpcConfig with;
    Nmpc mpc(with, path);
    const auto log = run(mpc, path, Pose{0.0, 0.0, 0.0}, beta_true, 40.0);
    EXPECT_NEAR(mpc.curvature_bias(), beta_true, 2e-3);

    NmpcConfig without;
    without.estimate_bias = false;
    Nmpc plain(without, path);
    const auto log_plain = run(plain, path, Pose{0.0, 0.0, 0.0}, beta_true, 40.0);
    EXPECT_EQ(plain.curvature_bias(), 0.0);

    // Steady state at cruise speed, s in [6, 10] m.
    auto worst = [](const std::vector<Step>& l) {
        double e = 0.0;
        for (const Step& st : l) {
            if (st.s > 6.0 && st.s < 10.0) {
                e = std::max(e, std::fabs(st.lateral));
            }
        }
        return e;
    };
    EXPECT_LT(worst(log), 1e-3);
    EXPECT_GT(worst(log_plain), 5.0 * worst(log));
}

}  // namespace
}  // namespace mpc
