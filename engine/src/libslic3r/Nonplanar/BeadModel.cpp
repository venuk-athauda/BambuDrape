#include "BeadModel.hpp"

#include "libslic3r/Point.hpp"
#include "libslic3r/libslic3r.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>
#include <utility>

// Bead geometry. The implementations live in Rust (engine/rust/drape-core/src/bead.rs)
// when SLIC3R_RUST is on, which is the default; the original C++ bodies are kept verbatim
// in the #else branch so the two can be diffed and so the option can be turned off.
//
// The two must agree exactly: the bead tests check both paths, and a dome slice has to come
// out byte-identical apart from its timestamp.
extern "C" {
double      drape_bead_charge_length(const double *a, const double *b, const double *axis);
double      drape_bead_area(double width, double height);
double      drape_bead_height_for_area(double width, double area);
double      drape_bead_segment_volume(const double *a, const double *b, double width, float height_a, float height_b,
                                      const double *axis);
double      drape_bead_bridge_sag(double span, unsigned char bridged);
std::size_t drape_bead_limit_feedrates(const double *pts, std::size_t n_pts, const double *nominal, std::size_t n_nominal,
                                       const void *limits, double quantum, const double *caps, std::size_t n_caps,
                                       const unsigned char *glides, std::size_t n_glides, const double *move_length,
                                       std::size_t n_move, double *out, std::size_t out_cap);
}

namespace Slic3r::Nonplanar {

std::vector<double> limit_feedrates(const std::vector<Vec3d> &pts, double nominal,
                                    const MotionLimits &limits, double quantum, const std::vector<double> *caps)
{
    return limit_feedrates(pts, std::vector<double>(pts.size() < 2 ? 0 : pts.size() - 1, nominal), limits, quantum, caps);
}

#ifdef DRAPE_RUST_BEAD

static_assert(sizeof(Vec3d) == 3 * sizeof(double), "Vec3d must be three packed doubles to hand to Rust");
static_assert(sizeof(MotionLimits) == 8 * sizeof(double), "MotionLimits must match the Rust repr(C) struct");

double charge_length(const Vec3d &a, const Vec3d &b, const Vec3d &tool_axis)
{
    return drape_bead_charge_length(a.data(), b.data(), tool_axis.data());
}

double bead_area(double width, double height) { return drape_bead_area(width, height); }

double bead_height_for_area(double width, double area) { return drape_bead_height_for_area(width, area); }

double segment_volume(const Vec3d &a, const Vec3d &b, double width, float height_a, float height_b,
                      const Vec3d &tool_axis)
{
    return drape_bead_segment_volume(a.data(), b.data(), width, height_a, height_b, tool_axis.data());
}

double bridge_sag(double span, bool bridged) { return drape_bead_bridge_sag(span, bridged ? 1u : 0u); }

std::vector<double> limit_feedrates(const std::vector<Vec3d> &pts, const std::vector<double> &nominal,
                                    const MotionLimits &limits, double quantum, const std::vector<double> *caps,
                                    const std::vector<bool> *glides, const std::vector<double> *move_length)
{
    if (pts.size() < 2)
        return {};
    std::vector<unsigned char> glide_bytes;
    if (glides != nullptr) {
        glide_bytes.reserve(glides->size());
        for (bool g : *glides)
            glide_bytes.push_back(g ? 1u : 0u);
    }
    std::vector<double> out(pts.size() - 1, 0.);
    const std::size_t   written = drape_bead_limit_feedrates(
        pts.front().data(), pts.size(), nominal.data(), nominal.size(), &limits, quantum,
        caps != nullptr ? caps->data() : nullptr, caps != nullptr ? caps->size() : 0,
        glide_bytes.empty() ? nullptr : glide_bytes.data(), glide_bytes.size(),
        move_length != nullptr ? move_length->data() : nullptr, move_length != nullptr ? move_length->size() : 0,
        out.data(), out.size());
    out.resize(written);
    return out;
}

#else


double charge_length(const Vec3d &a, const Vec3d &b, const Vec3d &tool_axis)
{
    const Vec3d d = b - a;
    return (d - d.dot(tool_axis) * tool_axis).norm();
}

double bead_area(double width, double height)
{
    return height * (width - height * (1. - 0.25 * PI));
}

double bead_height_for_area(double width, double area)
{
    const double a    = 1. - 0.25 * PI;
    const double disc = width * width - 4. * a * area;
    return (width - std::sqrt(std::max(0., disc))) / (2. * a);
}

double segment_volume(const Vec3d &a, const Vec3d &b, double width, float height_a, float height_b,
                      const Vec3d &tool_axis)
{
    const double h = 0.5 * (double(height_a) + double(height_b));
    return std::max(0., bead_area(width, h)) * charge_length(a, b, tool_axis);
}

double bridge_sag(double span, bool bridged)
{
    const double sag = std::min(BridgeSagMax, BridgeSagCoefficient * span * span);
    return bridged ? BridgedSagFactor * sag : sag;
}

namespace {

std::vector<double> shallow_junction_caps(const std::vector<Vec3d> &pts, const std::vector<double> &length,
                                          const MotionLimits &limits)
{
    const size_t        n = length.size();
    std::vector<double> cap(n + 1, std::numeric_limits<double>::infinity());
    const double        cos_shallow = std::cos(PI / 4.);
    for (size_t i = 1; i < n; ++i) {
        if (length[i - 1] <= 0. || length[i] <= 0.)
            continue;
        const Vec3d  u0 = (pts[i] - pts[i - 1]) / length[i - 1];
        const Vec3d  u1 = (pts[i + 1] - pts[i]) / length[i];
        const double c  = u0.dot(u1);
        if (c < cos_shallow || c > 1. - 1e-12)
            continue;
        double       v        = std::numeric_limits<double>::infinity();
        const double sin_half = std::sqrt(0.5 * (1. - c));
        if (limits.junction_deviation > 0. && limits.max_a_xy > 0.) {
            const double s = std::min(std::sqrt(0.5 * (1. + c)), 1. - 1e-9);
            v = std::sqrt(limits.max_a_xy * limits.junction_deviation * s / (1. - s));
        } else {
            const Vec3d dv = (u1 - u0).cwiseAbs();
            if (limits.max_jerk_xy > 0.)
                v = std::min(v, limits.max_jerk_xy / std::max({ dv.x(), dv.y(), 1e-12 }));
            if (limits.max_jerk_z > 0. && dv.z() > 1e-12)
                v = std::min(v, limits.max_jerk_z / dv.z());
        }
        if (limits.max_a_xy > 0. && sin_half > 1e-9)
            v = std::min(v, std::sqrt(limits.max_a_xy * 0.25 * (length[i - 1] + length[i]) / sin_half));
        cap[i] = v;
    }
    return cap;
}

double road_speed(const std::vector<double> &soft, const std::vector<double> &length, size_t begin, size_t end, double fraction)
{
    std::vector<std::pair<double, double>> v;
    double                                 total = 0.;
    for (size_t i = begin; i < end; ++i)
        if (length[i] > 0.) {
            v.emplace_back(soft[i], length[i]);
            total += length[i];
        }
    if (v.empty())
        return soft[begin];
    std::sort(v.begin(), v.end());
    double below = 0.;
    for (const auto &[speed, l] : v) {
        below += l;
        if (below >= (1. - fraction) * total)
            return speed;
    }
    return v.back().first;
}

}

std::vector<double> limit_feedrates(const std::vector<Vec3d> &pts, const std::vector<double> &nominal,
                                    const MotionLimits &limits, double quantum, const std::vector<double> *caps,
                                    const std::vector<bool> *glides, const std::vector<double> *move_length)
{
    if (pts.size() < 2)
        return {};
    const size_t n = pts.size() - 1;
    auto glide = [glides](size_t i) { return glides != nullptr && i < glides->size() && (*glides)[i]; };
    std::vector<double> length(n), slope(n), hard = nominal, soft = nominal;
    for (size_t i = 0; i < n; ++i) {
        const Vec3d d = pts[i + 1] - pts[i];
        length[i]     = d.norm() < EPSILON ? 0. : d.norm();
        slope[i]      = length[i] > 0. ? d.z() / length[i] : 0.;
        if (caps != nullptr && i < caps->size() && !glide(i))
            hard[i] = std::min(hard[i], (*caps)[i]);
        if (length[i] <= 0.)
            continue;
        if (limits.max_v_z > 0. && std::abs(slope[i]) > 0.)
            hard[i] = std::min(hard[i], limits.max_v_z / std::abs(slope[i]));
        if (limits.max_v_xy > 0.) {
            const double xy = d.head<2>().norm() / length[i];
            if (xy > 0.)
                hard[i] = std::min(hard[i], limits.max_v_xy / xy);
        }
    }

    if (limits.max_a_z > 0.)
        for (size_t i = 1; i < n; ++i) {
            const double ds = 0.5 * (length[i - 1] + length[i]);
            if (ds <= 0.)
                continue;
            const double curvature = std::abs(slope[i] - slope[i - 1]) / ds;
            if (curvature <= 0.)
                continue;
            const double cap = std::sqrt(limits.max_a_z / curvature);
            hard[i - 1]      = std::min(hard[i - 1], cap);
            hard[i]          = std::min(hard[i], cap);
        }

    if (limits.segment_rate > 0.)
        for (size_t i = 0; i < n; ++i)
            soft[i] = std::min(soft[i], limits.segment_rate * (move_length != nullptr && length[i] > 0. ? (*move_length)[i] : length[i]));
    const std::vector<double> junction = shallow_junction_caps(pts, length, limits);
    auto reach = [&limits](double cap, double l) {
        return limits.max_a_xy > 0. && std::isfinite(cap) ? std::sqrt(cap * cap + 0.5 * limits.max_a_xy * l) : cap;
    };
    for (size_t i = 0; i < n; ++i)
        if (!glide(i))
            soft[i] = std::min({ soft[i], reach(junction[i], length[i]), reach(junction[i + 1], length[i]) });

    std::vector<double> v(n);
    for (size_t begin = 0; begin < n;) {
        size_t end = begin + 1;
        while (end < n && nominal[end] == nominal[begin])
            ++end;
        const double road = road_speed(soft, length, begin, end, 0.5);
        for (size_t i = begin; i < end; ++i)
            v[i] = std::min(road, hard[i]);
        begin = end;
    }

    if (quantum > 0. && quantum < 1.) {
        const double step = std::log(1. - quantum);
        for (size_t i = 0; i < n; ++i) {
            double &s = v[i];
            if (nominal[i] <= 0.)
                continue;
            if (s >= nominal[i] * (1. - 1e-9)) {
                s = nominal[i];
                continue;
            }
            const double k = std::ceil(std::log(std::max(s, 1e-6) / nominal[i]) / step - 1e-9);
            s              = nominal[i] * std::exp(k * step);
        }
    }
    return v;
}

#endif

}
