#include "sim/scenarios.hpp"

#include <cmath>
#include <stdexcept>

namespace sim {

namespace {
constexpr double kPi = mpc::kPi;
}

std::vector<std::string> scenario_names()
{
    return {"warehouse", "hairpin", "slalom", "figure8", "offset_start"};
}

Scenario make_scenario(const std::string& name)
{
    Scenario sc;
    sc.name = name;
    if (name == "warehouse") {
        // Pick route: main aisle, two tight turns into and out of a side
        // aisle, then a wider turn back toward the dock.
        sc.description = "Warehouse route, turns of radius 0.6 m and 1.0 m";
        sc.path = mpc::Path(0.0, 0.0, 0.0);
        sc.path.straight(4.0).arc(0.6, kPi / 2).straight(3.0).arc(0.6, -kPi / 2).straight(2.0)
            .arc(1.0, -kPi / 2).straight(3.0);
    } else if (name == "hairpin") {
        sc.description = "U-turn of radius 0.45 m";
        sc.path = mpc::Path(0.0, 0.0, 0.0);
        sc.path.straight(3.0).arc(0.45, kPi).straight(3.0);
    } else if (name == "slalom") {
        // Curvature reverses instantly between the arcs.
        sc.description = "S-bends of radius 1.0 m";
        sc.path = mpc::Path(0.0, 0.0, 0.0);
        sc.path.straight(1.5);
        const double angle = 70.0 * kPi / 180.0;
        sc.path.arc(1.0, angle / 2).arc(1.0, -angle).arc(1.0, angle).arc(1.0, -angle)
            .arc(1.0, angle / 2);
        sc.path.straight(1.5);
    } else if (name == "figure8") {
        // Two 270-degree loops of radius 1.0 m joined by straights that cross
        // at the origin: the projection must stay on the right branch.
        sc.description = "Figure eight of radius 1.0 m, crossing itself";
        const double r = 1.0;
        const double a = r / std::sqrt(2.0);
        sc.path = mpc::Path(-a, -a, kPi / 4);
        sc.path.straight(2.0 * r).arc(r, 1.5 * kPi).straight(2.0 * r).arc(r, -1.5 * kPi)
            .straight(r);
    } else if (name == "offset_start") {
        sc.description = "Straight path, robot starts 0.5 m off and turned 30 degrees away";
        sc.path = mpc::Path(0.0, 0.0, 0.0);
        sc.path.straight(8.0);
        sc.start = mpc::Pose{0.0, 0.5, kPi / 6};
        return sc;
    } else {
        throw std::invalid_argument("unknown scenario: " + name);
    }
    const mpc::PathPoint p0 = sc.path.at(0.0);
    sc.start = mpc::Pose{p0.x, p0.y, p0.theta};
    return sc;
}

}  // namespace sim
