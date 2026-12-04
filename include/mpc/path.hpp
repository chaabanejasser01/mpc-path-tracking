#pragma once

#include <vector>

namespace mpc {

/// A point on the path, parameterised by arc length s.
struct PathPoint {
    double s = 0.0;
    double x = 0.0;
    double y = 0.0;
    double theta = 0.0;  ///< tangent direction, continuous (not wrapped) along the path
    double kappa = 0.0;  ///< curvature [1/m], positive when turning left
};

/// A planar path made of straight lines and circular arcs, like the output of
/// a lattice or Dubins/Reeds-Shepp planner. Poses are evaluated exactly from
/// the segment geometry; a dense sampling is only used to speed up projection.
class Path {
public:
    explicit Path(double x0 = 0.0, double y0 = 0.0, double theta0 = 0.0);

    /// Append a straight segment.
    Path& straight(double length);
    /// Append a circular arc. A positive angle turns left (counter-clockwise).
    Path& arc(double radius, double angle);

    double length() const { return length_; }

    /// Pose and curvature at arc length s (clamped to [0, length]).
    PathPoint at(double s) const;

    /// Arc length of the point closest to (px, py), searched only in [s_lo, s_hi].
    /// The window keeps the projection on the right branch when the path
    /// crosses itself, as in a figure eight.
    double project(double px, double py, double s_lo, double s_hi) const;

    /// Projection over the whole path.
    double project(double px, double py) const { return project(px, py, 0.0, length_); }

    /// Signed lateral offset of (px, py) from the path at arc length s
    /// (positive to the left of the path direction).
    double lateral_offset(double px, double py, double s) const;

private:
    struct Segment {
        double s0;
        double len;
        double kappa;
        double x0;
        double y0;
        double th0;
    };

    static PathPoint eval(const Segment& seg, double l);
    void append(double len, double kappa);

    std::vector<Segment> segs_;
    std::vector<PathPoint> samples_;  ///< every kSampleDs, plus the end point
    double length_ = 0.0;
    double end_x_;
    double end_y_;
    double end_th_;
};

}  // namespace mpc
