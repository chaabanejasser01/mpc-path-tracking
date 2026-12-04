#pragma once

#include <memory>
#include <string>
#include <vector>

#include "mpc/tracker.hpp"
#include "mpc/types.hpp"
#include "sim/plant.hpp"
#include "sim/scenarios.hpp"

namespace sim {

struct RunConfig {
    double dt = 0.05;               ///< control period [s] (20 Hz, as in Nav2)
    double timeout = 60.0;          ///< [s]
    double goal_tolerance = 0.05;   ///< distance to the goal [m]
    double stopped_speed = 0.01;    ///< below this linear speed [m/s] ...
    double stopped_yaw_rate = 0.05; ///< ... and yaw rate [rad/s] the robot is stopped
    int prediction_every = 10;      ///< store the MPC prediction every n periods
    mpc::RobotLimits limits;        ///< used to score the runs
    PlantConfig plant;
};

/// One control period. Pose, velocity and errors are true values, taken at
/// the start of the period; the command is the one applied during it.
struct TraceRow {
    double t;
    double x;
    double y;
    double theta;
    double v;
    double w;
    double v_cmd;
    double w_cmd;
    double wheel_left_sp;   ///< wheel rim speed setpoints of the command [m/s]
    double wheel_right_sp;
    double s;               ///< progress along the path [m]
    double lateral_error;   ///< signed, positive left of the path [m]
    double heading_error;   ///< [rad]
    double a_lat;           ///< lateral acceleration v*w [m/s^2]
    double compute_us;      ///< controller time for this period [us]
    int qp_iterations;      ///< interior-point iterations (MPC only)
    double curvature_bias;  ///< estimated curvature bias [1/m] (MPC only)
};

/// A point of an MPC prediction made at time t.
struct PredictionSample {
    double t;
    int k;
    double x;
    double y;
    double v;
    double w;
};

struct Metrics {
    bool reached_goal = false;
    double time = 0.0;              ///< time to reach the goal, or the timeout [s]
    double rms_lateral = 0.0;       ///< [m]
    double max_lateral = 0.0;       ///< [m]
    double final_error = 0.0;       ///< distance to the goal at the end [m]
    double max_a_lat = 0.0;         ///< peak |v w| [m/s^2]
    double a_lat_excess_time = 0.0; ///< time spent above the lateral acceleration limit [s]
    double saturation_time = 0.0;   ///< time a wheel setpoint was above the motor limit [s]
    double max_wheel_sp = 0.0;      ///< largest wheel setpoint [m/s]
    double mean_compute_us = 0.0;
    double max_compute_us = 0.0;
    int fallbacks = 0;              ///< MPC periods where the QP failed
};

struct RunResult {
    std::string scenario;
    std::string controller;
    Metrics metrics;
    std::vector<TraceRow> trace;
    std::vector<PredictionSample> predictions;
};

/// Controllers by name with their default configuration: "mpc", "rpp", or
/// "mpc-nobias" (MPC without the curvature-bias estimate, for comparison).
std::unique_ptr<mpc::PathTracker> make_controller(const std::string& name, const mpc::Path& path);

/// Drive the scenario's path in closed loop until the robot is stopped
/// within the goal tolerance, or the timeout.
RunResult run_closed_loop(const Scenario& scenario, mpc::PathTracker& controller,
                          const RunConfig& cfg = {});

}  // namespace sim
