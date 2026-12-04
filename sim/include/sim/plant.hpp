#pragma once

#include <random>

#include "mpc/types.hpp"

namespace sim {

/// Imperfections of the simulated base, chosen to resemble a small AMR.
struct PlantConfig {
    double track_width = 0.45;         ///< [m], the value the controllers assume
    double wheel_tau = 0.08;           ///< time constant of the wheel speed loops [s]
    double wheel_speed_max = 1.2;      ///< rim speed at which each motor saturates [m/s]
    double right_wheel_scale = 0.985;  ///< actual / nominal radius of the right wheel
    double pose_noise_xy = 0.01;       ///< localisation noise, standard deviation [m]
    double pose_noise_theta = 0.01;    ///< [rad]
    double odom_noise = 0.01;          ///< odometry noise, standard deviation [m/s] and [rad/s]
    double substep = 0.001;            ///< integration step [s]
    unsigned seed = 1;
};

/// Differential-drive base driven by body velocity commands (cmd_vel).
///
/// The base converts each command into wheel speed setpoints with the
/// nominal geometry. Each wheel follows its setpoint with a first-order lag
/// and saturates at the motor limit; the right wheel is slightly smaller than
/// nominal. Localisation and odometry outputs are noisy, and the measured
/// heading is wrapped to [-pi, pi) like a real localisation output.
class DiffDrivePlant {
public:
    DiffDrivePlant(const PlantConfig& cfg, const mpc::Pose& pose,
                   const mpc::VelocityCommand& velocity);

    /// Apply a velocity command for dt seconds (zero-order hold).
    void step(const mpc::VelocityCommand& cmd, double dt);

    /// True pose; the heading is continuous (not wrapped).
    const mpc::Pose& pose() const { return pose_; }
    /// True body velocity.
    mpc::VelocityCommand velocity() const;

    /// Wheel rim speed setpoints of the last command, before saturation.
    double setpoint_left() const { return sp_left_; }
    double setpoint_right() const { return sp_right_; }
    /// True if the last command asked a wheel for more than the motor limit.
    bool saturated() const { return saturated_; }

    /// Localisation estimate: true pose plus noise.
    mpc::Pose measured_pose();
    /// Odometry from the wheel encoders with the nominal geometry, plus noise.
    mpc::VelocityCommand measured_velocity();

private:
    PlantConfig cfg_;
    mpc::Pose pose_;
    double wheel_left_ = 0.0;   ///< wheel speeds times the nominal radius [m/s]
    double wheel_right_ = 0.0;
    double sp_left_ = 0.0;
    double sp_right_ = 0.0;
    bool saturated_ = false;
    std::mt19937 rng_;
    std::normal_distribution<double> normal_{0.0, 1.0};
};

}  // namespace sim
