#include "mpc/path.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mpc {

namespace {
constexpr double kSampleDs = 0.02;  // [m] spacing of the projection samples
}

Path::Path(double x0, double y0, double theta0) : end_x_(x0), end_y_(y0), end_th_(theta0)
{
    samples_.push_back(PathPoint{0.0, x0, y0, theta0, 0.0});
}

Path& Path::straight(double length)
{
    if (!(length > 0.0)) {
        throw std::invalid_argument("straight: length must be positive");
    }
    append(length, 0.0);
    return *this;
}

Path& Path::arc(double radius, double angle)
{
    if (!(radius > 0.0) || angle == 0.0) {
        throw std::invalid_argument("arc: radius must be positive and angle non-zero");
    }
    const double kappa = (angle > 0.0 ? 1.0 : -1.0) / radius;
    append(radius * std::fabs(angle), kappa);
    return *this;
}

void Path::append(double len, double kappa)
{
    const Segment seg{length_, len, kappa, end_x_, end_y_, end_th_};
    segs_.push_back(seg);
    const PathPoint end = eval(seg, len);
    length_ += len;
    end_x_ = end.x;
    end_y_ = end.y;
    end_th_ = end.theta;

    // Uniform samples at s = i * kSampleDs, plus the end point.
    samples_.clear();
    const auto count = static_cast<std::size_t>(std::floor(length_ / kSampleDs));
    for (std::size_t i = 0; i <= count; ++i) {
        const double s = static_cast<double>(i) * kSampleDs;
        if (s < length_ - 1e-9) {
            samples_.push_back(at(s));
        }
    }
    PathPoint last = end;
    last.s = length_;
    samples_.push_back(last);
}

PathPoint Path::eval(const Segment& seg, double l)
{
    PathPoint p;
    p.s = seg.s0 + l;
    p.kappa = seg.kappa;
    if (seg.kappa == 0.0) {
        p.x = seg.x0 + l * std::cos(seg.th0);
        p.y = seg.y0 + l * std::sin(seg.th0);
        p.theta = seg.th0;
    } else {
        const double th = seg.th0 + seg.kappa * l;
        p.x = seg.x0 + (std::sin(th) - std::sin(seg.th0)) / seg.kappa;
        p.y = seg.y0 - (std::cos(th) - std::cos(seg.th0)) / seg.kappa;
        p.theta = th;
    }
    return p;
}

PathPoint Path::at(double s) const
{
    if (segs_.empty()) {
        return samples_.front();
    }
    s = std::clamp(s, 0.0, length_);
    // last segment whose start is <= s
    auto it = std::upper_bound(segs_.begin(), segs_.end(), s,
                               [](double value, const Segment& seg) { return value < seg.s0; });
    const Segment& seg = (it == segs_.begin()) ? segs_.front() : *(it - 1);
    return eval(seg, s - seg.s0);
}

double Path::project(double px, double py, double s_lo, double s_hi) const
{
    if (segs_.empty()) {
        return 0.0;
    }
    s_lo = std::clamp(s_lo, 0.0, length_);
    s_hi = std::clamp(s_hi, s_lo, length_);

    // Coarse search over the samples in the window.
    const auto n = static_cast<long>(samples_.size());
    long i_lo = static_cast<long>(std::floor(s_lo / kSampleDs));
    long i_hi = static_cast<long>(std::ceil(s_hi / kSampleDs));
    i_lo = std::clamp(i_lo, 0L, n - 1);
    i_hi = std::clamp(i_hi, i_lo, n - 1);
    long best_i = i_lo;
    double best_d2 = std::numeric_limits<double>::infinity();
    for (long i = i_lo; i <= i_hi; ++i) {
        const PathPoint& p = samples_[static_cast<std::size_t>(i)];
        const double d2 = (p.x - px) * (p.x - px) + (p.y - py) * (p.y - py);
        if (d2 < best_d2) {
            best_d2 = d2;
            best_i = i;
        }
    }

    // Refine on the chords to the neighbouring samples.
    double best_s = samples_[static_cast<std::size_t>(best_i)].s;
    best_d2 = std::numeric_limits<double>::infinity();
    for (long j = std::max(best_i - 1, 0L); j < std::min(best_i + 1, n - 1); ++j) {
        const PathPoint& a = samples_[static_cast<std::size_t>(j)];
        const PathPoint& b = samples_[static_cast<std::size_t>(j + 1)];
        const double ex = b.x - a.x;
        const double ey = b.y - a.y;
        const double len2 = ex * ex + ey * ey;
        double t = len2 > 0.0 ? ((px - a.x) * ex + (py - a.y) * ey) / len2 : 0.0;
        t = std::clamp(t, 0.0, 1.0);
        const double qx = a.x + t * ex;
        const double qy = a.y + t * ey;
        const double d2 = (qx - px) * (qx - px) + (qy - py) * (qy - py);
        if (d2 < best_d2) {
            best_d2 = d2;
            best_s = a.s + t * (b.s - a.s);
        }
    }
    best_s = std::clamp(best_s, s_lo, s_hi);

    // Newton steps on the exact geometry: f(s) = t(s).(p(s) - q) = 0, with
    // f'(s) = 1 + kappa n.(p - q). Removes the chord error on arcs.
    for (int it = 0; it < 3; ++it) {
        const PathPoint pt = at(best_s);
        const double tx = std::cos(pt.theta);
        const double ty = std::sin(pt.theta);
        const double ex = pt.x - px;
        const double ey = pt.y - py;
        const double f = tx * ex + ty * ey;
        const double fp = 1.0 + pt.kappa * (-ty * ex + tx * ey);
        if (fp < 0.1) {
            break;  // too close to the centre of curvature: keep the coarse result
        }
        const double s_new = std::clamp(best_s - f / fp, s_lo, s_hi);
        const bool done = std::fabs(s_new - best_s) < 1e-12;
        best_s = s_new;
        if (done) {
            break;
        }
    }
    return best_s;
}

double Path::lateral_offset(double px, double py, double s) const
{
    const PathPoint p = at(s);
    return -std::sin(p.theta) * (px - p.x) + std::cos(p.theta) * (py - p.y);
}

}  // namespace mpc
