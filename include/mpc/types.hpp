#pragma once

#include <Eigen/Dense>

namespace mpc {

constexpr double kPi = 3.14159265358979323846;

/// Prediction-model state: position, heading, linear and angular velocity.
constexpr int NX = 5;
/// Prediction-model input: linear and angular acceleration.
constexpr int NU = 2;

enum StateIndex : int { IX = 0, IY = 1, ITH = 2, IV = 3, IW = 4 };
enum InputIndex : int { IA = 0, IALPHA = 1 };

using State = Eigen::Matrix<double, NX, 1>;
using Input = Eigen::Matrix<double, NU, 1>;
using MatA = Eigen::Matrix<double, NX, NX>;
using MatB = Eigen::Matrix<double, NX, NU>;
using MatQ = Eigen::Matrix<double, NX, NX>;
using MatR = Eigen::Matrix<double, NU, NU>;
using MatS = Eigen::Matrix<double, NU, NX>;
using RowX = Eigen::Matrix<double, 1, NX>;
using RowU = Eigen::Matrix<double, 1, NU>;

/// Differential-drive geometry.
struct RobotGeometry {
    double track_width = 0.45;  ///< distance between the wheels [m]
};

/// Limits the controller must respect.
struct RobotLimits {
    double v_min = 0.0;            ///< [m/s] no reversing while tracking
    double v_max = 1.0;            ///< [m/s]
    double w_max = 1.5;            ///< [rad/s]
    double a_max = 0.8;            ///< [m/s^2]
    double alpha_max = 3.0;        ///< [rad/s^2]
    double wheel_speed_max = 1.2;  ///< wheel rim speed [m/s]
    double a_lat_max = 0.8;        ///< lateral (centripetal) acceleration |v*w| [m/s^2]
};

/// Pose of the robot in the map frame.
struct Pose {
    double x = 0.0;
    double y = 0.0;
    double theta = 0.0;
};

/// Body-frame velocity command, as sent to the base (like ROS cmd_vel).
struct VelocityCommand {
    double v = 0.0;
    double w = 0.0;
};

/// Wrap an angle to [-pi, pi).
double wrap_angle(double a);

/// Return the angle equal to `a` modulo 2*pi that is closest to `ref`.
double unwrap_near(double a, double ref);

}  // namespace mpc
