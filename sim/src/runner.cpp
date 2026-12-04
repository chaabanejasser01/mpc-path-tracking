#include "sim/runner.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

#include "mpc/nmpc.hpp"
#include "mpc/pure_pursuit.hpp"

namespace sim {

std::unique_ptr<mpc::PathTracker> make_controller(const std::string& name, const mpc::Path& path)
{
    if (name == "mpc") {
        return std::make_unique<mpc::Nmpc>(mpc::NmpcConfig{}, path);
    }
    if (name == "mpc-nobias") {  // ablation: no curvature-bias estimation
        mpc::NmpcConfig cfg;
        cfg.estimate_bias = false;
        return std::make_unique<mpc::Nmpc>(cfg, path);
    }
    if (name == "rpp") {
        return std::make_unique<mpc::RegulatedPurePursuit>(mpc::RppConfig{}, path);
    }
    throw std::invalid_argument("unknown controller: " + name);
}

RunResult run_closed_loop(const Scenario& scenario, mpc::PathTracker& controller,
                          const RunConfig& cfg)
{
    RunResult res;
    res.scenario = scenario.name;
    res.controller = controller.name();
    Metrics& m = res.metrics;

    const mpc::Path& path = scenario.path;
    const double length = path.length();
    const mpc::PathPoint goal = path.at(length);
    const auto* nmpc = dynamic_cast<const mpc::Nmpc*>(&controller);

    DiffDrivePlant plant(cfg.plant, scenario.start, mpc::VelocityCommand{});
    controller.reset(plant.measured_pose(), mpc::VelocityCommand{});

    double s = path.project(scenario.start.x, scenario.start.y, 0.0, std::min(length, 1.0));
    const int max_steps = static_cast<int>(std::ceil(cfg.timeout / cfg.dt));
    res.trace.reserve(static_cast<std::size_t>(max_steps) + 1);
    double sum_e2 = 0.0;
    double sum_us = 0.0;

    for (int step = 0;; ++step) {
        const double t = step * cfg.dt;
        const mpc::Pose truth = plant.pose();
        const mpc::VelocityCommand vel = plant.velocity();
        s = path.project(truth.x, truth.y, s - 0.25, s + 0.5);
        const mpc::PathPoint ref = path.at(s);
        const double dist_goal = std::hypot(truth.x - goal.x, truth.y - goal.y);

        // Goal checker: near the end of the path, within tolerance and stopped.
        const bool stopped = std::fabs(vel.v) < cfg.stopped_speed &&
                             std::fabs(vel.w) < cfg.stopped_yaw_rate;
        if (s > length - 0.5 && dist_goal < cfg.goal_tolerance && stopped) {
            m.reached_goal = true;
            m.time = t;
            m.final_error = dist_goal;
            break;
        }
        if (step >= max_steps) {
            m.time = t;
            m.final_error = dist_goal;
            break;
        }

        const mpc::Pose measured = plant.measured_pose();
        const mpc::VelocityCommand odom = plant.measured_velocity();
        const auto t0 = std::chrono::steady_clock::now();
        const mpc::VelocityCommand cmd = controller.compute(measured, odom);
        const auto t1 = std::chrono::steady_clock::now();
        const double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
        plant.step(cmd, cfg.dt);

        TraceRow row{};
        row.t = t;
        row.x = truth.x;
        row.y = truth.y;
        row.theta = truth.theta;
        row.v = vel.v;
        row.w = vel.w;
        row.v_cmd = cmd.v;
        row.w_cmd = cmd.w;
        row.wheel_left_sp = plant.setpoint_left();
        row.wheel_right_sp = plant.setpoint_right();
        row.s = s;
        row.lateral_error = path.lateral_offset(truth.x, truth.y, s);
        row.heading_error = mpc::wrap_angle(truth.theta - ref.theta);
        row.a_lat = vel.v * vel.w;
        row.compute_us = us;
        row.qp_iterations = nmpc != nullptr ? nmpc->stats().qp_iterations : 0;
        row.curvature_bias = nmpc != nullptr ? nmpc->curvature_bias() : 0.0;
        res.trace.push_back(row);

        sum_e2 += row.lateral_error * row.lateral_error;
        m.max_lateral = std::max(m.max_lateral, std::fabs(row.lateral_error));
        m.max_a_lat = std::max(m.max_a_lat, std::fabs(row.a_lat));
        if (std::fabs(row.a_lat) > cfg.limits.a_lat_max) {
            m.a_lat_excess_time += cfg.dt;
        }
        if (plant.saturated()) {
            m.saturation_time += cfg.dt;
        }
        m.max_wheel_sp = std::max({m.max_wheel_sp, std::fabs(row.wheel_left_sp),
                                   std::fabs(row.wheel_right_sp)});
        sum_us += us;
        m.max_compute_us = std::max(m.max_compute_us, us);

        if (nmpc != nullptr) {
            if (nmpc->stats().fallback) {
                ++m.fallbacks;
            }
            if (cfg.prediction_every > 0 && step % cfg.prediction_every == 0) {
                const auto& pred = nmpc->prediction();
                for (std::size_t k = 0; k < pred.size(); ++k) {
                    const mpc::State& xk = pred[k];
                    res.predictions.push_back(PredictionSample{
                        t, static_cast<int>(k), xk(mpc::IX), xk(mpc::IY), xk(mpc::IV), xk(mpc::IW)});
                }
            }
        }
    }

    if (!res.trace.empty()) {
        const auto n = static_cast<double>(res.trace.size());
        m.rms_lateral = std::sqrt(sum_e2 / n);
        m.mean_compute_us = sum_us / n;
    }
    return res;
}

}  // namespace sim
