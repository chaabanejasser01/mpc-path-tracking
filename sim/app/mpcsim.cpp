// mpcsim: runs the path-tracking scenarios in closed loop with the MPC and
// the Regulated Pure Pursuit baseline, writes the traces as CSV and prints
// a summary table.

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "sim/runner.hpp"
#include "sim/scenarios.hpp"

namespace {

void usage()
{
    std::cout << "usage: mpcsim [--scenario NAME|all] [--controller mpc|rpp|mpc-nobias|both]\n"
                 "              [--outdir DIR] [--seed N] [--no-noise]\n"
                 "scenarios:";
    for (const auto& n : sim::scenario_names()) {
        std::cout << ' ' << n;
    }
    std::cout << '\n';
}

void write_path(const std::string& file, const mpc::Path& path)
{
    std::ofstream out(file);
    out << "s,x,y,theta,kappa\n";
    char buf[160];
    const int n = static_cast<int>(path.length() / 0.02);
    for (int i = 0; i <= n + 1; ++i) {
        const mpc::PathPoint p = path.at(std::min(i * 0.02, path.length()));
        std::snprintf(buf, sizeof buf, "%.4f,%.6f,%.6f,%.6f,%.6f\n", p.s, p.x, p.y, p.theta, p.kappa);
        out << buf;
    }
}

void write_trace(const std::string& file, const sim::RunResult& r)
{
    std::ofstream out(file);
    out << "t,x,y,theta,v,w,v_cmd,w_cmd,wheel_left_sp,wheel_right_sp,s,lateral_error,"
           "heading_error,a_lat,compute_us,qp_iterations,curvature_bias\n";
    char buf[512];
    for (const auto& row : r.trace) {
        std::snprintf(buf, sizeof buf,
                      "%.3f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.2f,%d,%.6f\n",
                      row.t, row.x, row.y, row.theta, row.v, row.w, row.v_cmd, row.w_cmd,
                      row.wheel_left_sp, row.wheel_right_sp, row.s, row.lateral_error,
                      row.heading_error, row.a_lat, row.compute_us, row.qp_iterations,
                      row.curvature_bias);
        out << buf;
    }
}

void write_predictions(const std::string& file, const sim::RunResult& r)
{
    std::ofstream out(file);
    out << "t,k,x,y,v,w\n";
    char buf[160];
    for (const auto& p : r.predictions) {
        std::snprintf(buf, sizeof buf, "%.3f,%d,%.6f,%.6f,%.6f,%.6f\n", p.t, p.k, p.x, p.y, p.v, p.w);
        out << buf;
    }
}

}  // namespace

int main(int argc, char** argv)
{
    std::string scenario = "all";
    std::string controller = "both";
    std::string outdir = "out";
    unsigned seed = 1;
    bool noise = true;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        const bool has_value = i + 1 < argc;
        if (arg == "--scenario" && has_value) {
            scenario = argv[++i];
        } else if (arg == "--controller" && has_value) {
            controller = argv[++i];
        } else if (arg == "--outdir" && has_value) {
            outdir = argv[++i];
        } else if (arg == "--seed" && has_value) {
            seed = static_cast<unsigned>(std::strtoul(argv[++i], nullptr, 10));
        } else if (arg == "--no-noise") {
            noise = false;
        } else if (arg == "-h" || arg == "--help") {
            usage();
            return 0;
        } else {
            usage();
            return 2;
        }
    }

    std::vector<std::string> scenarios;
    if (scenario == "all") {
        scenarios = sim::scenario_names();
    } else {
        scenarios.push_back(scenario);
    }
    std::vector<std::string> controllers;
    if (controller == "both") {
        controllers = {"mpc", "rpp"};
    } else {
        controllers.push_back(controller);
    }

    sim::RunConfig cfg;
    cfg.plant.seed = seed;
    if (!noise) {
        cfg.plant.pose_noise_xy = 0.0;
        cfg.plant.pose_noise_theta = 0.0;
        cfg.plant.odom_noise = 0.0;
    }

    try {
        std::filesystem::create_directories(outdir);
        std::ofstream summary(outdir + "/summary.csv");
        summary << "scenario,controller,reached_goal,time_s,rms_lateral_m,max_lateral_m,final_error_m,"
                   "max_a_lat,a_lat_excess_s,saturation_s,max_wheel_sp,mean_compute_us,"
                   "max_compute_us,fallbacks\n";
        std::printf("%-13s %-4s %-4s %7s %8s %8s %9s %8s %8s %8s %9s %9s\n", "scenario", "ctrl",
                    "goal", "time_s", "rms_cm", "max_cm", "final_cm", "a_lat", "a_lat>_s",
                    "sat_s", "mean_us", "max_us");
        for (const auto& name : scenarios) {
            const sim::Scenario sc = sim::make_scenario(name);
            write_path(outdir + "/" + name + "_path.csv", sc.path);
            for (const auto& cname : controllers) {
                auto ctrl = sim::make_controller(cname, sc.path);
                const sim::RunResult r = sim::run_closed_loop(sc, *ctrl, cfg);
                const sim::Metrics& m = r.metrics;
                write_trace(outdir + "/" + name + "_" + cname + ".csv", r);
                if (!r.predictions.empty()) {
                    write_predictions(outdir + "/" + name + "_" + cname + "_pred.csv", r);
                }
                std::printf("%-13s %-4s %-4s %7.2f %8.2f %8.2f %9.2f %8.3f %8.2f %8.2f %9.1f %9.1f\n",
                            name.c_str(), r.controller.c_str(), m.reached_goal ? "yes" : "NO",
                            m.time, 100.0 * m.rms_lateral, 100.0 * m.max_lateral,
                            100.0 * m.final_error, m.max_a_lat, m.a_lat_excess_time,
                            m.saturation_time, m.mean_compute_us, m.max_compute_us);
                char buf[512];
                std::snprintf(buf, sizeof buf,
                              "%s,%s,%d,%.3f,%.5f,%.5f,%.5f,%.4f,%.3f,%.3f,%.4f,%.2f,%.2f,%d\n",
                              name.c_str(), r.controller.c_str(), m.reached_goal ? 1 : 0, m.time,
                              m.rms_lateral, m.max_lateral, m.final_error, m.max_a_lat,
                              m.a_lat_excess_time, m.saturation_time, m.max_wheel_sp,
                              m.mean_compute_us, m.max_compute_us, m.fallbacks);
                summary << buf;
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "mpcsim: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
