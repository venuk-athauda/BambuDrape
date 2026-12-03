// The bottom-surface counterpart to ConformalShells: curved shells that follow the
// underside of a part.
//
// Shares the patch machinery, with the sampling and the support interface inverted. Gated
// by bottom_shells_enabled(), so on a fixed head it needs Manual with a non-zero
// nonplanar_bottom_shells -- a setting with no control in the web UI.

#include "libslic3r/GCode/ConformalEmit.hpp"
#include "libslic3r/Nonplanar/HeightField.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include <functional>
#include "ConformalBottom.hpp"
#include "Repair.hpp"

#include "AutoMode.hpp"
#include "ConformalShells.hpp"
#include "HeadEnvelope.hpp"
#include "PatchTools.hpp"
#include "SurfaceClip.hpp"

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/SLA/IndexedMesh.hpp"
#include "libslic3r/ShortestPath.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include <boost/log/trivial.hpp>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

namespace Slic3r::Nonplanar {

namespace {

constexpr float Inf = std::numeric_limits<float>::infinity();

struct BottomSettings
{
    int    region_id    = -1;
    int    shells       = 0;
    double shell_height = 0.;
    double max_slope    = 0.;
    double max_error    = 0.;
    double min_area     = 0.;
    double pitch        = 0.2;
    bool   banded       = false;
};

BottomSettings bottom_settings(const PrintObject &object, size_t region_id)
{
    BottomSettings s;
    const PrintRegionConfig &cfg = object.printing_region(region_id).config();
    if (!bottom_shells_enabled(cfg, object.config()))
        return s;
    s.region_id    = int(region_id);
    s.shells       = cfg.nonplanar_bottom_shells.value;
    s.shell_height = cfg.nonplanar_shell_layer_height.value > 0. ? cfg.nonplanar_shell_layer_height.value :
                                                                    automatic_shell_height(object);
    s.max_slope    = Geometry::deg2rad(cfg.nonplanar_max_slope.value);
    s.max_error    = cfg.nonplanar_max_surface_error.value;
    s.min_area     = cfg.nonplanar_min_patch_area.value;
    s.pitch        = std::max(0.05, object.config().nonplanar_surface_resolution.value);
    s.banded       = effective_fallback(cfg, object.config()) == NonplanarFallback::None;
    if (const bool full = object.config().nonplanar_mode.value == NonplanarMode::Auto; full || s.shells < 0) {
        const AutoObjectSettings a = auto_object_settings(object, object.printing_region(region_id), s.shell_height);
        s.shells = a.bottom_shells;
        if (full) {
            s.max_slope = 0.;
            s.max_error = a.max_error;
            s.min_area  = a.min_area;
        }
    }
    return s;
}

HeightField component_minorant(const HeightField &S, const Mask &mask, const HeadEnvelope &head, const std::function<void()> &cancel)
{
    int                    n_comp = 0;
    const std::vector<int> label  = label_components(mask, S.nx(), S.ny(), n_comp);
    struct Extent { int ix0, iy0, ix1, iy1; };
    std::vector<Extent> ext(size_t(n_comp), Extent{ S.nx(), S.ny(), -1, -1 });
    for (int iy = 0; iy < S.ny(); ++iy)
        for (int ix = 0; ix < S.nx(); ++ix)
            if (const int c = label[size_t(iy) * S.nx() + ix]; c >= 0) {
                Extent &e = ext[size_t(c)];
                e.ix0 = std::min(e.ix0, ix), e.iy0 = std::min(e.iy0, iy), e.ix1 = std::max(e.ix1, ix), e.iy1 = std::max(e.iy1, iy);
            }
    HeightField out(S.bbox(), S.pitch());
    tbb::parallel_for(tbb::blocked_range<int>(0, n_comp), [&](const tbb::blocked_range<int> &range) {
        for (int c = range.begin(); c < range.end(); ++c) {
            const Extent &e  = ext[size_t(c)];
            HeightField   in = crop(S, e.ix0, e.iy0, e.ix1, e.iy1);
            for (int iy = 0; iy < in.ny(); ++iy)
                for (int ix = 0; ix < in.nx(); ++ix)
                    if (label[size_t(e.iy0 + iy) * S.nx() + e.ix0 + ix] != c)
                        in.at(ix, iy) = HeightField::NoData;
            const HeightField s1 = head_lipschitz_minorant(in, head, 8, cancel);
            for (int iy = 0; iy < s1.ny(); ++iy)
                for (int ix = 0; ix < s1.nx(); ++ix)
                    if (label[size_t(e.iy0 + iy) * S.nx() + e.ix0 + ix] == c)
                        out.at(e.ix0 + ix, e.iy0 + iy) = s1.at(ix, iy);
        }
    });
    return out;
}

bool contains(const ExPolygons &area, const std::vector<BoundingBox> &bboxes, const Point &p)
{
    for (size_t i = 0; i < area.size(); ++i)
        if (bboxes[i].contains(p) && area[i].contains(p))
            return true;
    return false;
}

std::vector<BoundingBox> extents(const ExPolygons &area)
{
    std::vector<BoundingBox> out;
    out.reserve(area.size());
    for (const ExPolygon &expoly : area)
        out.emplace_back(get_extents(expoly.contour));
    return out;
}

}

HeightField sample_bottom_surface(const sla::IndexedMesh &mesh, const HeightField &ray_start, double z_offset,
                                  const std::function<void()> &throw_if_canceled)
{
    HeightField S = ray_start;
    tbb::parallel_for(tbb::blocked_range<int>(0, S.ny()), [&](const tbb::blocked_range<int> &range) {
        for (int iy = range.begin(); iy < range.end(); ++iy) {
            if (throw_if_canceled)
                throw_if_canceled();
            for (int ix = 0; ix < S.nx(); ++ix) {
                const float start = ray_start.at(ix, iy);
                if (std::isnan(start))
                    continue;
                const double z = vertical_ray_hit(mesh, S.node(ix, iy), start + mesh.ground_level(), 1.);
                S.at(ix, iy)   = float(z - mesh.ground_level() + z_offset);
            }
        }
    });
    return S;
}

static void build_region_bottom(PrintObject &object, ConformalResult &result, size_t region_id)
{
    LayerPtrs &layers = object.layers();
    const BottomSettings settings = bottom_settings(object, region_id);
    if (settings.shells <= 0 || layers.size() < 2)
        return;
    if (result.planar_exclusion.size() != layers.size())
        result.planar_exclusion.assign(layers.size(), ExPolygons());

    const double h_c   = settings.shell_height;
    const double h_min = 0.5 * h_c;
    const PrintRegion &region = object.printing_region(size_t(settings.region_id));
    const double h_max = 0.8 * region.flow(object, frSolidInfill, h_c).nozzle_diameter();
    if (h_c > h_max)
        return;
    const double gap   = object.config().support_top_z_distance.value;
    const double pitch = settings.pitch;
    auto         cancel = [&object]() { throw_if_canceled(object); };

    Polygons          silhouette;
    const HeightField grid      = object_grid(object, pitch, &silhouette);
    const size_t      n_nodes   = grid.data().size();
    HeightField       ray_start = grid;
    Polygons          bottoms;
    for (size_t i = 1; i < layers.size(); ++i) {
        ExPolygons layer_bottoms;
        for (const LayerRegion *layerm : layers[i]->regions())
            if (&layerm->region() == &object.printing_region(region_id))
                for (const Surface &surface : layerm->slices.surfaces)
                    if (surface.surface_type == stBottom || surface.surface_type == stBottomBridge)
                        layer_bottoms.emplace_back(surface.expolygon);
        if (layer_bottoms.empty())
            continue;
        const Mask  m     = rasterize(layer_bottoms, grid);
        const float start = float(layers[i - 1]->slice_z - layers[i - 1]->height);
        for (size_t n = 0; n < n_nodes; ++n)
            if (m[n] && !(ray_start.data()[n] <= start))
                ray_start.data()[n] = start;
        polygons_append(bottoms, to_polygons(layer_bottoms));
    }
    if (bottoms.empty())
        return;
    const float      seam      = float(scale_(0.01));
    ExPolygons       candidate = offset_ex(union_ex(offset(bottoms, seam)), -seam);
    const sla::IndexedMesh &imesh  = object_mesh(object, result).imesh;
    const double            z_shift = object.slicing_parameters().object_print_z_min;
    const HeightField       Sb      = sample_bottom_surface(imesh, ray_start, z_shift, cancel);
    ExPolygons skins;
    for (const ConformalPatch &patch : result.patches)
        if (patch.kind == PatchKind::Overhang) {
            if (!settings.banded) {
                append(skins, patch.footprint);
                continue;
            }
            Polygons covered;
            for (const ExtrusionEntityCollection &shell : patch.shell_paths)
                for (const ExtrusionEntity *ee : shell.entities)
                    if (const auto *path = dynamic_cast<const ExtrusionPathConformal *>(ee)) {
                        Polyline pl;
                        for (const Point3 &q : path->polyline.points)
                            pl.points.emplace_back(q.x(), q.y());
                        polygons_append(covered, offset(pl, float(scale_(0.5 * path->width + 1.))));
                    }
            const Mask near = rasterize(union_ex(covered), grid);
            Mask       same(n_nodes, 0);
            bool       any = false;
            for (size_t i = 0; i < n_nodes; ++i)
                if (near[i] && !std::isnan(Sb.data()[i]))
                    if (const float z = patch.surface.sample(grid.node(int(i % grid.nx()), int(i / grid.nx())));
                        !std::isnan(z) && std::abs(z - Sb.data()[i]) <= 1.)
                        same[i] = 1, any = true;
            if (any)
                append(skins, offset_ex(mask_to_expolygons(same, grid), float(scale_(pitch))));
        }
    if (!skins.empty())
        candidate = diff_ex(candidate, settings.banded ? union_ex(skins) : offset_ex(union_ex(skins), float(scale_(1.))));
    const Mask       cand_mask = rasterize(candidate, grid);

    const HeadEnvelope head = resolve_head_envelope(object.print()->config());

    HeightField S0 = Sb;
    for (size_t i = 0; i < n_nodes; ++i)
        if (!cand_mask[i])
            S0.data()[i] = HeightField::NoData;
    if (settings.max_slope > 0.)
        S0 = slope_cap_minorant(S0, settings.max_slope);
    Mask mask(n_nodes, 0);
    for (size_t i = 0; i < n_nodes; ++i)
        mask[i] = cand_mask[i] && !std::isnan(S0.data()[i]);
    if (const RepairHints *hints = object.nonplanar_repair(); hints != nullptr && !hints->planar.empty()) {
        const std::vector<uint8_t> off = planar_disc_mask(*hints, grid);
        for (size_t i = 0; i < n_nodes && i < off.size(); ++i)
            if (off[i])
                mask[i] = 0;
    }
    if (const double slab = full_conformal_thickness(region.config(), object); settings.banded && slab > 0.)
        tbb::parallel_for(tbb::blocked_range<size_t>(0, n_nodes), [&](const tbb::blocked_range<size_t> &range) {
            for (size_t i = range.begin(); i < range.end(); ++i)
                if (mask[i]) {
                    const double z   = Sb.data()[i] - z_shift + imesh.ground_level();
                    const double top = vertical_ray_hit(imesh, grid.node(int(i % grid.nx()), int(i / grid.nx())), z + 0.01, 1., true);
                    if (!std::isnan(top) && top - z <= slab + EPSILON)
                        mask[i] = 0;
                }
        });
    if (settings.banded) {
        double wall = std::tan(Geometry::deg2rad(60.));
        if (object.config().nonplanar_mode.value == NonplanarMode::Auto)
            wall = std::min(wall, auto_curved_underside_slope());
        for (int iy = 0; iy < grid.ny(); ++iy)
            for (int ix = 0; ix < grid.nx(); ++ix)
                if (const size_t i = size_t(iy) * grid.nx() + ix; mask[i]) {
                    const Vec2d gr = S0.gradient(grid.node(ix, iy));
                    if (!std::isnan(gr.x()) && !std::isnan(gr.y()) && gr.norm() > wall)
                        mask[i] = 0;
                }
    }
    HeightField S1 = S0;
    if (!settings.banded) {
        drop_unsafe_nodes(S0, head, h_c, settings.max_error, mask);
        S1 = component_minorant(S0, mask, head, cancel);
        for (size_t i = 0; i < n_nodes; ++i)
            if (mask[i] && (std::isnan(S1.data()[i]) || Sb.data()[i] - S1.data()[i] > settings.max_error))
                mask[i] = 0;
        S1 = component_minorant(S0, mask, head, cancel);
    }

    std::vector<double> layer_bottom(layers.size());
    for (size_t i = 0; i < layers.size(); ++i)
        layer_bottom[i] = layers[i]->print_z - layers[i]->height;
    std::vector<int> floor_layer(n_nodes, -1);
    for (size_t i = 0; i < n_nodes; ++i) {
        if (!mask[i] || std::isnan(S1.data()[i]))
            continue;
        floor_layer[i] = planar_transition_layer(layer_bottom, S1.data()[i] + (settings.shells - 1) * h_c,
                                                  h_c, h_min, h_max, PatchKind::Bottom);
        if (floor_layer[i] < 0)
            mask[i] = 0;
    }
    throw_if_canceled(object);
    const double       line_width = region.flow(object, frSolidInfill, h_c).width();
    const double       wall_width = std::max(0, region.config().wall_loops.value) *
                                region.flow(object, frPerimeter, settings.shell_height).width();
    const ExPolygons   band_cand  = wall_width > 0. ?
                                        diff_ex(candidate, offset_ex(union_ex(silhouette), float(-scale_(wall_width)))) :
                                        ExPolygons();

    ExPolygons components = opening_ex(mask_to_expolygons(mask, grid), float(scale_(line_width)));
    components            = settings.banded ? intersection_ex(components, candidate) :
                                              intersection_ex(offset_ex(expolygons_simplify(components, scale_(pitch)), -float(scale_(pitch))),
                                                              candidate);
    double band_relief = std::max(h_c, (settings.shells - 1) * h_c + h_min + gap - settings.max_error);
    if (effective_patch_height_cap(object) > 0.)
        band_relief = std::min(band_relief, effective_patch_height_cap(object));
    const size_t first_patch = result.patches.size();
    std::vector<HeightField> floors;
    std::vector<std::pair<float, float>> band_range;
    std::vector<int>         component_of;
    int                      n_components = 0;
    double                   covered = 0.;
    for (const ExPolygon &component : components) {
        if (!settings.banded && component.area() * SCALING_FACTOR * SCALING_FACTOR < settings.min_area)
            continue;
        const Mask cmask = rasterize({ component }, grid);
        int        ix0 = grid.nx(), iy0 = grid.ny(), ix1 = -1, iy1 = -1;
        float      zlo = Inf, zhi = -Inf;
        for (int iy = 0; iy < grid.ny(); ++iy)
            for (int ix = 0; ix < grid.nx(); ++ix)
                if (const size_t i = size_t(iy) * grid.nx() + ix; cmask[i] && floor_layer[i] >= 0) {
                    ix0 = std::min(ix0, ix), iy0 = std::min(iy0, iy), ix1 = std::max(ix1, ix), iy1 = std::max(iy1, iy);
                    zlo = std::min(zlo, S1.data()[i]), zhi = std::max(zhi, S1.data()[i]);
                }
        if (ix1 < 0 || zhi - zlo < 0.01)
            continue;
        const int pad = 3;
        ix0 = std::max(0, ix0 - pad), iy0 = std::max(0, iy0 - pad);
        ix1 = std::min(grid.nx() - 1, ix1 + pad), iy1 = std::min(grid.ny() - 1, iy1 + pad);
        HeightField surface = crop(S1, ix0, iy0, ix1, iy1);
        for (int iy = 0; iy < surface.ny(); ++iy)
            for (int ix = 0; ix < surface.nx(); ++ix)
                if (const size_t i = size_t(iy0 + iy) * grid.nx() + ix0 + ix; !cmask[i] || floor_layer[i] < 0)
                    surface.at(ix, iy) = HeightField::NoData;
        HeightField component_floor = surface;
        for (int iy = 0; iy < surface.ny(); ++iy)
            for (int ix = 0; ix < surface.nx(); ++ix)
                if (!std::isnan(surface.at(ix, iy)))
                    component_floor.at(ix, iy) = float(layer_bottom[size_t(floor_layer[size_t(iy0 + iy) * grid.nx() + ix0 + ix])]);
        HeightField padded = surface, padded_floor = component_floor;
        pad_lowest(padded, pad);
        bool printable = true;
        for (size_t i = 0; i < padded.data().size(); ++i) {
            if (std::isnan(padded.data()[i]))
                continue;
            const int layer = planar_transition_layer(layer_bottom, padded.data()[i] + (settings.shells - 1) * h_c,
                                                       h_c, h_min, h_max, PatchKind::Bottom);
            if (layer < 0) {
                if (std::isnan(surface.data()[i]))
                    continue;
                printable = false;
                break;
            }
            padded_floor.data()[i] = float(layer_bottom[size_t(layer)]);
        }
        if (!printable)
            continue;
        pad_lowest(padded_floor, pad);

        int fl_lo = int(layers.size()), fl_hi = -1;
        for (int iy = iy0; iy <= iy1; ++iy)
            for (int ix = ix0; ix <= ix1; ++ix)
                if (const size_t i = size_t(iy) * grid.nx() + ix; cmask[i] && floor_layer[i] >= 0)
                    fl_lo = std::min(fl_lo, floor_layer[i]), fl_hi = std::max(fl_hi, floor_layer[i]);
        const int    n_bands = settings.banded ? fl_hi - fl_lo + 1 : std::max(1, int(std::ceil((zhi - zlo) / band_relief - 1e-6)));
        const double band_h  = (zhi - zlo) / n_bands;
        for (int band = 0; band < n_bands; ++band) {
            Mask   bmask(n_nodes, 0);
            size_t host = layers.size();
            for (int iy = iy0; iy <= iy1; ++iy)
                for (int ix = ix0; ix <= ix1; ++ix)
                    if (const size_t i = size_t(iy) * grid.nx() + ix; cmask[i] && floor_layer[i] >= 0 &&
                        (settings.banded ? floor_layer[i] == fl_lo + band :
                                           std::min(n_bands - 1, int(std::floor((S1.data()[i] - zlo) / band_h))) == band)) {
                        bmask[i] = 1;
                        host     = std::min(host, size_t(floor_layer[i]));
                    }
            ExPolygons footprint = intersection_ex(mask_to_expolygons(bmask, grid), ExPolygons{ component });
            if (host >= layers.size() || footprint.empty())
                continue;

            ConformalPatch patch;
            patch.id           = int(result.patches.size());
            patch.kind         = PatchKind::Bottom;
            patch.footprint    = std::move(footprint);
            patch.wall_band    = intersection_ex(patch.footprint, band_cand);
            patch.shells       = settings.shells;
            patch.shell_height = h_c;
            patch.region_id    = settings.region_id;
            patch.surface      = padded;
            patch.base         = padded_floor;
            patch.host_layer   = host;
            if (settings.banded)
                patch.band = band;
            patch.z_min        = Inf;
            patch.z_max        = -Inf;

            PatchDiagnostics diag;
            diag.patch_id = patch.id;
            double err_sq = 0.;
            size_t err_n  = 0;
            for (int iy = 0; iy < surface.ny(); ++iy)
                for (int ix = 0; ix < surface.nx(); ++ix) {
                    const size_t i = size_t(iy0 + iy) * grid.nx() + ix0 + ix;
                    if (!bmask[i])
                        continue;
                    patch.z_min    = std::min(patch.z_min, double(surface.at(ix, iy)));
                    patch.z_max    = std::max(patch.z_max, double(component_floor.at(ix, iy)));
                    const double e = Sb.data()[i] - surface.at(ix, iy);
                    diag.max_surface_error = std::max(diag.max_surface_error, e);
                    err_sq += e * e;
                    ++err_n;
                    const Vec2d g = surface.gradient(surface.node(ix, iy));
                    if (!std::isnan(g.x()) && !std::isnan(g.y()))
                        diag.max_slope_deg = std::max(diag.max_slope_deg, Geometry::rad2deg(std::atan(g.norm())));
                }
            diag.rms_surface_error = err_n > 0 ? std::sqrt(err_sq / err_n) : 0.;
            covered += area(patch.footprint);
            float lo = Inf, hi = -Inf;
            for (size_t i = 0; i < n_nodes; ++i)
                if (bmask[i])
                    lo = std::min(lo, S1.data()[i]), hi = std::max(hi, S1.data()[i]);
            band_range.emplace_back(lo, hi);
            component_of.emplace_back(n_components);
            floors.emplace_back(component_floor);
            result.diagnostics.emplace_back(std::move(diag));
            result.patches.emplace_back(std::move(patch));
        }
        ++n_components;
    }
    if (const double fallback = std::max(0., area(candidate) - covered) * SCALING_FACTOR * SCALING_FACTOR; fallback > 0.) {
        PatchDiagnostics diag;
        diag.fallback_area = fallback;
        diag.fallback_reason = "bottom";
        result.diagnostics.emplace_back(std::move(diag));
    }
    if (result.patches.size() == first_patch) {
        BOOST_LOG_TRIVIAL(info) << "Non-planar: no curved bottom patch in " << object.model_object()->name;
        return;
    }

    const Flow       flow       = region.flow(object, frSolidInfill, h_c);
    const double     base_angle = Geometry::deg2rad(region.config().solid_infill_direction.value);
    const double     overlap    = 0.01 * region.config().top_bottom_infill_wall_overlap.value * line_width;
    std::vector<ExPolygons> shell_areas(result.patches.size());
    for (size_t idx = first_patch; idx < result.patches.size(); ++idx)
        shell_areas[idx] = diff_ex(result.patches[idx].footprint, result.patches[idx].wall_band);
    auto shell_flow = [&](int k) {
        return settings.banded && k == 1 ? flow.with_width(std::min(flow.width(), float(0.75 * flow.nozzle_diameter()))) : flow;
    };
    auto lift_at = [&](const ConformalPatch &patch, size_t idx, int k) {
        return [&patch, idx, k, &settings, &band_range, &layer_bottom, first_patch, h_c, h_min, h_max](const Vec2d &p, double &z,
                                                                                                     float &bead) {
            const float s = patch.surface.sample(p);
            if (std::isnan(s))
                return false;
            const auto &[lo, hi] = band_range[idx - first_patch];
            if (settings.banded && (s < lo - h_min || s > hi + h_min))
                return false;
            z    = s + k * h_c;
            bead = float(h_c);
            if (k == patch.shells) {
                const float f = settings.banded ? float(layer_bottom[patch.host_layer]) : patch.base.sample(p);
                if (std::isnan(f))
                    return false;
                z    = f;
                bead = float(z - (s + (k - 1) * h_c));
                if (settings.banded)
                    bead = float(std::clamp(double(bead), 0.5 * h_min, h_max));
            }
            return true;
        };
    };
    auto band_start = [](const ConformalPatch &patch) {
        const Mask inside = rasterize(patch.footprint, patch.surface);
        Point      start;
        float      lowest = Inf;
        for (int iy = 0; iy < patch.surface.ny(); ++iy)
            for (int ix = 0; ix < patch.surface.nx(); ++ix)
                if (const float z = patch.surface.at(ix, iy); inside[size_t(iy) * patch.surface.nx() + ix] && z < lowest) {
                    lowest        = z;
                    const Vec2d p = patch.surface.node(ix, iy);
                    start         = Point::new_scale(p.x(), p.y());
                }
        return start;
    };
    auto finish_shell = [&](ConformalPatch &patch, size_t idx, int k, const Polylines &polylines, const Point &start) {
        const Flow          kflow = shell_flow(k);
        const ExtrusionPath proto(k == 1 ? erBottomSurface : erSolidInfill, kflow.mm3_per_mm(), float(kflow.width()), float(h_c));
        ExtrusionEntityCollection shell;
        lift_polylines(polylines, proto, lift_at(patch, idx, k), layers[patch.host_layer]->print_z, pitch, patch.id, k - 1, shell.entities);
        chain_and_reorder_extrusion_entities(shell.entities, &start);
        shell.no_sort = true;
        patch.shell_paths.emplace_back(std::move(shell));
    };
    if (settings.banded) {
        std::vector<std::vector<size_t>> members(static_cast<size_t>(n_components));
        for (size_t idx = first_patch; idx < result.patches.size(); ++idx)
            members[size_t(component_of[idx - first_patch])].emplace_back(idx);
        tbb::parallel_for(tbb::blocked_range<size_t>(0, members.size()), [&](const tbb::blocked_range<size_t> &range) {
            for (size_t c = range.begin(); c < range.end(); ++c) {
                const std::vector<size_t> &bands = members[c];
                if (bands.empty())
                    continue;
                ExPolygons area, footprint;
                std::map<int, size_t> by_floor;
                for (size_t idx : bands) {
                    append(area, shell_areas[idx]);
                    append(footprint, result.patches[idx].footprint);
                    by_floor[int(result.patches[idx].host_layer)] = idx;
                }
                area = intersection_ex(offset_ex(union_ex(area), float(scale_(overlap))), union_ex(footprint));
                const HeightField &surface = result.patches[bands.front()].surface;
                auto owner_at = [&](const Vec2d &q) {
                    const float s = surface.sample(q);
                    if (std::isnan(s))
                        return -1;
                    const auto it = by_floor.find(planar_transition_layer(layer_bottom, s + (settings.shells - 1) * h_c, h_c, h_min,
                                                                          h_max, PatchKind::Bottom));
                    return it == by_floor.end() ? -1 : int(it->second);
                };
                std::vector<Point> starts;
                for (size_t idx : bands)
                    starts.emplace_back(band_start(result.patches[idx]));
                for (int k = 1; k <= settings.shells; ++k) {
                    throw_if_canceled(object);
                    const Flow kflow = shell_flow(k);
                    std::map<size_t, Polylines> pieces;
                    split_by_owner(fill_solid(area, k == 1 ? ipMonotonic : ipRectilinear, kflow.spacing(), base_angle + (k - 1) * 0.5 * PI,
                                              k == 1, kflow, layers[result.patches[bands.front()].host_layer]->print_z),
                                   owner_at, 0.5 * pitch, [&pieces](int o, Polyline &&pl) { pieces[size_t(o)].emplace_back(std::move(pl)); });
                    for (size_t b = 0; b < bands.size(); ++b)
                        finish_shell(result.patches[bands[b]], bands[b], k, pieces[bands[b]], starts[b]);
                }
            }
        });
    } else {
        tbb::parallel_for(tbb::blocked_range<size_t>(first_patch, result.patches.size()), [&](const tbb::blocked_range<size_t> &range) {
            for (size_t idx = range.begin(); idx < range.end(); ++idx) {
                ConformalPatch  &patch = result.patches[idx];
                const ExPolygons area  = intersection_ex(offset_ex(shell_areas[idx], float(scale_(overlap))), patch.footprint);
                const Point      start = band_start(patch);
                for (int k = 1; k <= patch.shells; ++k) {
                    throw_if_canceled(object);
                    const Flow kflow = shell_flow(k);
                    finish_shell(patch, idx, k,
                                 fill_solid(area, k == 1 ? ipMonotonic : ipRectilinear, kflow.spacing(), base_angle + (k - 1) * 0.5 * PI,
                                            k == 1, kflow, layers[patch.host_layer]->print_z),
                                 start);
                }
            }
        });
    }

    for (size_t idx = first_patch; idx < result.patches.size(); ++idx) {
        const ConformalPatch &patch = result.patches[idx];
        layers[patch.host_layer]->conformal_patches_before.emplace_back(patch.id);
        for (size_t i = 0; i < layers.size(); ++i)
            if (layers[i]->print_z > patch.z_min + EPSILON && layer_bottom[i] < patch.z_max - EPSILON)
                layers[i]->conformal_covered = true;
    }
    tbb::parallel_for(tbb::blocked_range<size_t>(0, layers.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t i = range.begin(); i < range.end(); ++i) {
            throw_if_canceled(object);
            ExPolygons excl;
            for (size_t idx = first_patch; idx < result.patches.size(); ++idx) {
                const ConformalPatch &patch = result.patches[idx];
                if (layers[i]->print_z <= patch.z_min + EPSILON || layer_bottom[i] >= patch.z_max - EPSILON)
                    continue;
                const HeightField &F = floors[idx - first_patch];
                Mask               below(F.data().size(), 0);
                bool               any = false;
                for (size_t n = 0; n < below.size(); ++n)
                    if (!std::isnan(F.data()[n]) && layer_bottom[i] < F.data()[n] - EPSILON) {
                        below[n] = 1;
                        any      = true;
                    }
                if (any)
                    append(excl, intersection_ex(mask_to_expolygons(below, F), shell_areas[idx]));
            }
            if (excl.empty())
                continue;
            excl                        = union_ex(excl);
            const BoundingBox excl_bbox = get_extents(excl);
            for (LayerRegion *layerm : layers[i]->regions()) {
                clip_extrusions(layerm->fills, excl, excl_bbox);
                clip_extrusions(layerm->perimeters, excl, excl_bbox);
            }
            append(result.planar_exclusion[i], std::move(excl));
            result.planar_exclusion[i] = union_ex(result.planar_exclusion[i]);
        }
    });

    BOOST_LOG_TRIVIAL(info) << "Non-planar: " << result.patches.size() - first_patch << " curved bottom patch(es) in "
                            << object.model_object()->name;
}

void build_conformal_bottom(PrintObject &object, ConformalResult &result)
{
    for (size_t region_id = 0; region_id < object.num_printing_regions(); ++region_id)
        build_region_bottom(object, result, region_id);
}

void contour_support_interface(PrintObject &object)
{
    const ConformalResult &conformal = object.conformal();
    std::vector<const ConformalPatch *> patches;
    double                              z_lo = Inf, z_hi = -Inf;
    for (const ConformalPatch &patch : conformal.patches)
        if (patch.kind == PatchKind::Bottom || patch.kind == PatchKind::Volume) {
            patches.emplace_back(&patch);
            z_lo = std::min(z_lo, patch.z_min);
            z_hi = std::max(z_hi, patch.z_max);
        }
    SupportLayerPtrs &support_layers = object.support_layers();
    if (patches.empty() || support_layers.empty())
        return;
    const double gap     = object.config().support_top_z_distance.value;
    const double z_first = support_layers.front()->print_z;
    auto underside = [](const ConformalPatch &patch) -> const HeightField & {
        return patch.kind == PatchKind::Volume ? patch.base : patch.surface;
    };
    std::vector<std::vector<BoundingBox>> footprint_bboxes;
    for (const ConformalPatch *patch : patches)
        footprint_bboxes.emplace_back(extents(patch->footprint));

    auto in_range = [&](const SupportLayer &layer) {
        return layer.print_z >= z_lo - gap - layer.height - EPSILON && layer.print_z <= z_hi - gap + layer.height + EPSILON;
    };
    std::vector<ExPolygons> covered_above(support_layers.size());
    tbb::parallel_for(tbb::blocked_range<size_t>(0, support_layers.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t j = range.begin(); j < range.end(); ++j)
            if (in_range(*support_layers[j]) && j + 1 < support_layers.size())
                covered_above[j] = union_ex(support_layers[j + 1]->support_fills.polygons_covered_by_width(float(SCALED_EPSILON)));
    });
    tbb::parallel_for(tbb::blocked_range<size_t>(0, support_layers.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t j = range.begin(); j < range.end(); ++j) {
            throw_if_canceled(object);
            SupportLayer &layer = *support_layers[j];
            if (!in_range(layer))
                continue;
            const double                    z_s          = layer.print_z, h_s = layer.height;
            if (z_s - h_s < EPSILON)
                continue;
            const ExPolygons               &above        = covered_above[j];
            const std::vector<BoundingBox>  above_bboxes = extents(above);

            auto lift = [&](const Vec2d &p) {
                const Point pt = Point::new_scale(p.x(), p.y());
                if (contains(above, above_bboxes, pt))
                    return 0.;
                for (size_t k = 0; k < patches.size(); ++k)
                    if (contains(patches[k]->footprint, footprint_bboxes[k], pt))
                        if (const float s = underside(*patches[k]).sample(p); !std::isnan(s)) {
                            const double min_bead = object.printing_region(size_t(patches[k]->region_id)).config().zaa_min_z.value;
                            const double max_down = std::max(0., h_s - min_bead);
                            const double dz       = std::max(s - gap - z_s, z_first - z_s);
                            return std::abs(dz) <= h_s ? std::max(dz, -max_down) : 0.;
                        }
                return 0.;
            };
            auto contour_path = [&](ExtrusionPath &path) {
                if ((path.role() != erSupportMaterialInterface && path.role() != erSupportMaterial) || path.z_contoured ||
                    path.polyline.points.size() < 2)
                    return;
                const double resample = patches.front()->surface.pitch();
                Points3      out;
                bool         lifted = false;
                const Points3 &pts  = path.polyline.points;
                for (size_t i = 0; i + 1 < pts.size(); ++i) {
                    const Vec2d a = unscale(pts[i].to_point()), b = unscale(pts[i + 1].to_point());
                    const int   n = std::max(1, int(std::ceil((b - a).norm() / resample)));
                    for (int step = i == 0 ? 0 : 1; step <= n; ++step) {
                        const Vec2d  p  = a + (b - a) * (double(step) / n);
                        const double dz = lift(p);
                        lifted |= std::abs(dz) > EPSILON;
                        out.emplace_back(coord_t(scale_(p.x())), coord_t(scale_(p.y())), coord_t(scale_(dz)));
                    }
                }
                if (!lifted)
                    return;
                path.polyline    = Polyline3(std::move(out));
                path.z_contoured = true;
            };
            std::function<void(ExtrusionEntityCollection &)> visit = [&](ExtrusionEntityCollection &collection) {
                for (ExtrusionEntity *ee : collection.entities) {
                    if (auto *sub = dynamic_cast<ExtrusionEntityCollection *>(ee))
                        visit(*sub);
                    else if (auto *loop = dynamic_cast<ExtrusionLoop *>(ee))
                        for (ExtrusionPath &path : loop->paths)
                            contour_path(path);
                    else if (auto *multi = dynamic_cast<ExtrusionMultiPath *>(ee))
                        for (ExtrusionPath &path : multi->paths)
                            contour_path(path);
                    else if (auto *path = dynamic_cast<ExtrusionPath *>(ee); path != nullptr && typeid(*path) == typeid(ExtrusionPath))
                        contour_path(*path);
                }
            };
            visit(layer.support_fills);
        }
    });
}

bool pass_prints(const ExtrusionEntityCollection &pass)
{
    return std::any_of(pass.entities.begin(), pass.entities.end(), [](const ExtrusionEntity *ee) {
        const auto *path = dynamic_cast<const ExtrusionPathConformal *>(ee);
        return path != nullptr && (path->preserve_points || unscale<double>(path->polyline.length()) >= ConformalMinPath);
    });
}

bool patch_has_extrusions(const ConformalPatch &patch)
{
    return pass_prints(patch.ironing) || std::any_of(patch.shell_paths.begin(), patch.shell_paths.end(),
                                                     [](const ExtrusionEntityCollection &shell) { return pass_prints(shell); });
}

int patch_filament_id(const PrintObject &object, const ConformalPatch &patch)
{
    if (patch.kind != PatchKind::SupportInterface && patch.host_layer < object.layers().size()) {
        int filament = 0;
        for (const auto &[z, extruder] : multi_as_single_tool_changes(object))
            if (z < object.layers()[patch.host_layer]->print_z + EPSILON)
                filament = int(extruder);
        if (filament > 0)
            return filament;
    }
    const PrintRegionConfig &cfg = object.printing_region(size_t(patch.region_id)).config();
    switch (patch.kind) {
    case PatchKind::Top: return cfg.top_surface_filament_id.value;
    case PatchKind::Bottom:
    case PatchKind::Overhang: return cfg.bottom_surface_filament_id.value;
    case PatchKind::Chunk:
    case PatchKind::Field:
    case PatchKind::Skin:
    case PatchKind::Volume:
    case PatchKind::Bridge: break;
    case PatchKind::SupportInterface: {
        const PrintObjectConfig &ocfg = object.config();
        if (ocfg.support_interface_filament.value > 0)
            return ocfg.support_interface_filament.value;
        if (ocfg.support_filament.value > 0)
            return ocfg.support_filament.value;
        break;
    }
    }
    return cfg.outer_wall_filament_id.value;
}

}
