#pragma once

#include <string>
#include <vector>

#include "mpc/path.hpp"
#include "mpc/types.hpp"

namespace sim {

struct Scenario {
    std::string name;
    std::string description;
    mpc::Path path;
    mpc::Pose start;  ///< initial pose of the robot, which starts at rest
};

/// Names of the built-in scenarios, in a fixed order.
std::vector<std::string> scenario_names();

/// Build a scenario by name. Throws std::invalid_argument for unknown names.
Scenario make_scenario(const std::string& name);

}  // namespace sim
