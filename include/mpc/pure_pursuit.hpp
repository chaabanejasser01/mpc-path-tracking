#pragma once

#include "mpc/path.hpp"
#include "mpc/tracker.hpp"
#include "mpc/types.hpp"

namespace mpc {

/// Parameters of the Regulated Pure Pursuit baseline. Names follow the Nav2
/// controller; values are Nav2's defaults except where this robot's 1 m/s
/// cruise speed and limits call for a change.
struct RppConfig {
    double desired_linear_vel = 1.0;
    double lookahead_time = 1.5;             ///< velocity-scaled lookahead [s]
    double min_lookahead_dist = 0.3;
    double max_lookahead_dist = 0.9;
    /// Nav2 default 0.9 m. Raised so that the regulated speed
    /// v = v_max r / r_min keeps v^2 / r within a_lat_max = 0.8 m/s^2 on every
    /// radius: r_min = v_max^2 / a_lat_max = 1.25 m.
    double regulated_linear_scaling_min_radius = 1.25;
    double regulated_linear_scaling_min_speed = 0.25;
    /// Nav2 default 0.6 m. Raised so that the linear approach ramp from
    /// 1 m/s needs at most a_max = 0.8 m/s^2: d = v_max^2 / a_max = 1.25 m.
    double approach_velocity_scaling_dist = 1.25;
    double min_approach_linear_velocity = 0.05;
    double dt = 0.05;
    /// Limits applied afterwards by the velocity smoother, axis by axis
    /// (speed, yaw rate, acceleration). Wheel and lateral-acceleration limits
    /// are not known to this controller.
    RobotLimits limits;
};

/// Regulated Pure Pursuit followed by a velocity smoother, as in a typical
/// Nav2 setup: steer toward a lookahead point on the path, slow down on
/// tight curvature and near the goal.
class RegulatedPurePursuit : public PathTracker {
public:
    /// The path is held by reference and must outlive the controller.
    RegulatedPurePursuit(const RppConfig& cfg, const Path& path);

    void reset(const Pose& pose, const VelocityCommand& initial) override;
    VelocityCommand compute(const Pose& pose, const VelocityCommand& odom) override;
    double progress() const override { return s_now_; }
    const char* name() const override { return "RPP"; }

    /// Lookahead point used in the last call.
    const PathPoint& carrot() const { return carrot_; }

private:
    RppConfig cfg_;
    const Path& path_;
    double s_now_ = 0.0;
    PathPoint carrot_;
    VelocityCommand last_;
};

}  // namespace mpc
