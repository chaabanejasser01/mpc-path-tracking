#include "sim/plant.hpp"

#include <algorithm>
#include <cmath>

namespace sim {

DiffDrivePlant::DiffDrivePlant(const PlantConfig& cfg, const mpc::Pose& pose,
                               const mpc::VelocityCommand& velocity)
    : cfg_(cfg), pose_(pose), rng_(cfg.seed)
{
    const double half = 0.5 * cfg_.track_width;
    wheel_left_ = velocity.v - half * velocity.w;
    wheel_right_ = (velocity.v + half * velocity.w) / cfg_.right_wheel_scale;
    sp_left_ = wheel_left_;
    sp_right_ = wheel_right_;
}

mpc::VelocityCommand DiffDrivePlant::velocity() const
{
    const double ground_left = wheel_left_;
    const double ground_right = cfg_.right_wheel_scale * wheel_right_;
    return mpc::VelocityCommand{0.5 * (ground_left + ground_right),
                                (ground_right - ground_left) / cfg_.track_width};
}

void DiffDrivePlant::step(const mpc::VelocityCommand& cmd, double dt)
{
    const double half = 0.5 * cfg_.track_width;
    const double limit = cfg_.wheel_speed_max;
    sp_left_ = cmd.v - half * cmd.w;
    sp_right_ = cmd.v + half * cmd.w;
    saturated_ = std::fabs(sp_left_) > limit + 1e-9 || std::fabs(sp_right_) > limit + 1e-9;
    const double target_left = std::clamp(sp_left_, -limit, limit);
    const double target_right = std::clamp(sp_right_, -limit, limit);

    const int n = std::max(1, static_cast<int>(std::lround(dt / cfg_.substep)));
    const double h = dt / n;
    const double decay = std::exp(-h / cfg_.wheel_tau);
    for (int i = 0; i < n; ++i) {
        wheel_left_ = target_left + (wheel_left_ - target_left) * decay;
        wheel_right_ = target_right + (wheel_right_ - target_right) * decay;
        const mpc::VelocityCommand vel = velocity();
        const double th_mid = pose_.theta + 0.5 * vel.w * h;
        pose_.x += vel.v * h * std::cos(th_mid);
        pose_.y += vel.v * h * std::sin(th_mid);
        pose_.theta += vel.w * h;
    }
}

mpc::Pose DiffDrivePlant::measured_pose()
{
    mpc::Pose p = pose_;
    p.x += cfg_.pose_noise_xy * normal_(rng_);
    p.y += cfg_.pose_noise_xy * normal_(rng_);
    p.theta = mpc::wrap_angle(p.theta + cfg_.pose_noise_theta * normal_(rng_));
    return p;
}

mpc::VelocityCommand DiffDrivePlant::measured_velocity()
{
    mpc::VelocityCommand odom{0.5 * (wheel_left_ + wheel_right_),
                              (wheel_right_ - wheel_left_) / cfg_.track_width};
    odom.v += cfg_.odom_noise * normal_(rng_);
    odom.w += cfg_.odom_noise * normal_(rng_);
    return odom;
}

}  // namespace sim
