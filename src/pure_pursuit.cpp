#include "mpc/pure_pursuit.hpp"

#include <algorithm>
#include <cmath>

namespace mpc {

RegulatedPurePursuit::RegulatedPurePursuit(const RppConfig& cfg, const Path& path)
    : cfg_(cfg), path_(path)
{
}

void RegulatedPurePursuit::reset(const Pose& pose, const VelocityCommand& initial)
{
    s_now_ = path_.project(pose.x, pose.y, 0.0, std::min(path_.length(), 1.0));
    last_ = initial;
}

VelocityCommand RegulatedPurePursuit::compute(const Pose& pose, const VelocityCommand& odom)
{
    const double length = path_.length();
    s_now_ = path_.project(pose.x, pose.y, s_now_ - 0.25, s_now_ + 0.5);

    // Velocity-scaled lookahead distance.
    const double lookahead = std::clamp(std::fabs(odom.v) * cfg_.lookahead_time,
                                        cfg_.min_lookahead_dist, cfg_.max_lookahead_dist);

    // Carrot: first path point ahead whose distance from the robot reaches
    // the lookahead, refined by bisection; the goal if none does.
    auto dist = [&](double s) {
        const PathPoint p = path_.at(s);
        return std::hypot(p.x - pose.x, p.y - pose.y);
    };
    double s_c = length;
    for (double s = s_now_; s < length; s += 0.02) {
        const double s_next = std::min(s + 0.02, length);
        if (dist(s_next) >= lookahead) {
            double lo = s;
            double hi = s_next;
            for (int i = 0; i < 30; ++i) {
                const double mid = 0.5 * (lo + hi);
                (dist(mid) >= lookahead ? hi : lo) = mid;
            }
            s_c = hi;
            break;
        }
    }
    carrot_ = path_.at(s_c);

    // Carrot in the robot frame and the curvature of the arc through it.
    const double dx = carrot_.x - pose.x;
    const double dy = carrot_.y - pose.y;
    const double c = std::cos(pose.theta);
    const double s = std::sin(pose.theta);
    const double xr = c * dx + s * dy;
    const double yr = -s * dx + c * dy;
    const double d2 = xr * xr + yr * yr;
    const double curvature = d2 > 1e-9 ? 2.0 * yr / d2 : 0.0;

    // Regulated linear velocity.
    double v = cfg_.desired_linear_vel;
    if (std::fabs(curvature) > 1e-9) {
        const double radius = 1.0 / std::fabs(curvature);
        if (radius < cfg_.regulated_linear_scaling_min_radius) {
            v *= radius / cfg_.regulated_linear_scaling_min_radius;
        }
    }
    v = std::max(v, cfg_.regulated_linear_scaling_min_speed);
    const double remaining = length - s_now_;
    if (remaining < cfg_.approach_velocity_scaling_dist) {
        const double approach = std::max(v * remaining / cfg_.approach_velocity_scaling_dist,
                                         cfg_.min_approach_linear_velocity);
        v = std::min(v, approach);
    }
    if (remaining < 0.01) {
        v = 0.0;
    }
    double w = v * curvature;

    // Velocity smoother: limits each axis independently.
    const RobotLimits& lim = cfg_.limits;
    v = std::clamp(v, lim.v_min, lim.v_max);
    w = std::clamp(w, -lim.w_max, lim.w_max);
    v = std::clamp(v, last_.v - lim.a_max * cfg_.dt, last_.v + lim.a_max * cfg_.dt);
    w = std::clamp(w, last_.w - lim.alpha_max * cfg_.dt, last_.w + lim.alpha_max * cfg_.dt);
    last_ = VelocityCommand{v, w};
    return last_;
}

}  // namespace mpc
