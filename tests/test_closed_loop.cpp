// Closed-loop tests on the simulated base (wheel lag and saturation, unequal
// wheel radii, localisation and odometry noise), for every scenario.

#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <string>

#include "mpc/nmpc.hpp"
#include "sim/runner.hpp"
#include "sim/scenarios.hpp"

namespace sim {
namespace {

struct Pair {
    RunResult mpc;
    RunResult rpp;
};

/// Each scenario is simulated once with both controllers and shared by the tests.
const Pair& results(const std::string& name)
{
    static std::map<std::string, Pair> cache;
    auto it = cache.find(name);
    if (it == cache.end()) {
        const Scenario sc = make_scenario(name);
        auto mpc = make_controller("mpc", sc.path);
        auto rpp = make_controller("rpp", sc.path);
        Pair p{run_closed_loop(sc, *mpc), run_closed_loop(sc, *rpp)};
        it = cache.emplace(name, std::move(p)).first;
    }
    return it->second;
}

class ClosedLoop : public ::testing::TestWithParam<std::string> {};

TEST_P(ClosedLoop, BothControllersStopAtTheGoal)
{
    const Pair& r = results(GetParam());
    EXPECT_TRUE(r.mpc.metrics.reached_goal);
    EXPECT_TRUE(r.rpp.metrics.reached_goal);
    EXPECT_LT(r.mpc.metrics.final_error, 0.05);
    EXPECT_LT(r.rpp.metrics.final_error, 0.05);
}

TEST_P(ClosedLoop, MpcRespectsTheLimits)
{
    const Metrics& m = results(GetParam()).mpc.metrics;
    const mpc::RobotLimits lim;
    EXPECT_EQ(m.saturation_time, 0.0);
    EXPECT_LE(m.max_wheel_sp, lim.wheel_speed_max + 1e-6);
    // measured on the simulated motion, not on the prediction
    EXPECT_LE(m.max_a_lat, lim.a_lat_max);
    EXPECT_EQ(m.a_lat_excess_time, 0.0);
    EXPECT_EQ(m.fallbacks, 0);
}

TEST_P(ClosedLoop, MpcTracksTheLine)
{
    const RunResult& r = results(GetParam()).mpc;
    if (GetParam() == "offset_start") {
        // Converges from 0.5 m off within the first 3 m of path.
        for (const TraceRow& row : r.trace) {
            if (row.s > 3.0) {
                EXPECT_LT(std::fabs(row.lateral_error), 0.02) << "t = " << row.t;
            }
        }
    } else {
        EXPECT_LT(r.metrics.rms_lateral, 0.01);
        EXPECT_LT(r.metrics.max_lateral, 0.03);
    }
}

TEST_P(ClosedLoop, MpcIsMoreAccurateAndFasterThanRpp)
{
    const Pair& r = results(GetParam());
    EXPECT_LT(r.mpc.metrics.rms_lateral, r.rpp.metrics.rms_lateral);
    EXPECT_LT(r.mpc.metrics.max_lateral, r.rpp.metrics.max_lateral);
    EXPECT_LT(r.mpc.metrics.time, r.rpp.metrics.time);
}

INSTANTIATE_TEST_SUITE_P(Scenarios, ClosedLoop, ::testing::ValuesIn(scenario_names()),
                         [](const ::testing::TestParamInfo<std::string>& p) { return p.param; });

TEST(ClosedLoopRuns, AreDeterministicForAGivenSeed)
{
    const Scenario sc = make_scenario("warehouse");
    auto a = make_controller("mpc", sc.path);
    auto b = make_controller("mpc", sc.path);
    const RunResult ra = run_closed_loop(sc, *a);
    const RunResult rb = run_closed_loop(sc, *b);
    ASSERT_EQ(ra.trace.size(), rb.trace.size());
    for (std::size_t i = 0; i < ra.trace.size(); ++i) {
        ASSERT_EQ(ra.trace[i].x, rb.trace[i].x);
        ASSERT_EQ(ra.trace[i].y, rb.trace[i].y);
        ASSERT_EQ(ra.trace[i].v_cmd, rb.trace[i].v_cmd);
        ASSERT_EQ(ra.trace[i].w_cmd, rb.trace[i].w_cmd);
    }
}

TEST(ClosedLoopRuns, MpcIsRobustToTheNoiseRealisation)
{
    const Scenario sc = make_scenario("hairpin");
    for (unsigned seed = 2; seed <= 6; ++seed) {
        RunConfig cfg;
        cfg.plant.seed = seed;
        auto ctrl = make_controller("mpc", sc.path);
        const Metrics m = run_closed_loop(sc, *ctrl, cfg).metrics;
        EXPECT_TRUE(m.reached_goal) << "seed " << seed;
        EXPECT_LT(m.rms_lateral, 0.01) << "seed " << seed;
        EXPECT_LE(m.max_a_lat, cfg.limits.a_lat_max) << "seed " << seed;
        EXPECT_EQ(m.saturation_time, 0.0) << "seed " << seed;
        EXPECT_EQ(m.fallbacks, 0) << "seed " << seed;
    }
}

TEST(ClosedLoopRuns, BiasEstimationReducesTrackingError)
{
    const Scenario sc = make_scenario("warehouse");
    mpc::NmpcConfig without;
    without.estimate_bias = false;
    mpc::Nmpc plain(without, sc.path);
    const Metrics m_plain = run_closed_loop(sc, plain).metrics;
    const Metrics& m = results("warehouse").mpc.metrics;
    EXPECT_TRUE(m_plain.reached_goal);
    EXPECT_LT(m.rms_lateral, m_plain.rms_lateral);
}

}  // namespace
}  // namespace sim
