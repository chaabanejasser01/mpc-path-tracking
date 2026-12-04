#pragma once

#include "mpc/types.hpp"

namespace mpc {

/// Common interface of the path-tracking controllers, in the shape of a
/// Nav2 controller plugin: pose and odometry in, velocity command out.
class PathTracker {
public:
    virtual ~PathTracker() = default;

    /// Start tracking from this pose, with the base moving at `initial`.
    virtual void reset(const Pose& pose, const VelocityCommand& initial) = 0;

    /// One control period. `pose` is the localisation estimate and `odom`
    /// the measured body velocity. Returns the command for the next period.
    virtual VelocityCommand compute(const Pose& pose, const VelocityCommand& odom) = 0;

    /// Arc length of the robot's projection on the path.
    virtual double progress() const = 0;

    virtual const char* name() const = 0;
};

}  // namespace mpc
