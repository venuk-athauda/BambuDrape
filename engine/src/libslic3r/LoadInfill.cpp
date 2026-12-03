#include "LoadInfill.hpp"

#include "ClipperUtils.hpp"
#include "ExPolygon.hpp"
#include "Layer.hpp"
#include "Model.hpp"
#include "Print.hpp"
#include "Surface.hpp"
#include "TriangleSelector.hpp"
#include "libslic3r.h"

#include "Nonplanar/HeightField.hpp"
#include "Nonplanar/PatchTools.hpp"

#include <boost/log/trivial.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#ifdef DRAPE_RUST_LOAD
extern "C" {
struct DrapeLoadParams
{
    std::uint32_t iterations;
    double        omega;
    double        flux_percentile;
    double        gamma;
    float         min_density;
    float         max_density;
    double        spacing;
};
void          drape_load_default_params(DrapeLoadParams *out);
std::uint32_t drape_load_solve(std::uint32_t nx, std::uint32_t ny, std::uint32_t nz, const std::uint8_t *occ,
                               const float *source, const std::uint8_t *sink, const DrapeLoadParams *params,
                               float *potential, float *flux, float *direction, float *density,
                               std::uint32_t *sweeps, double *residual);
}
#endif

namespace Slic3r {

#ifdef DRAPE_RUST_LOAD

namespace {

constexpr int MaxPaintLevel = 8;

struct Grid
{
    Nonplanar::HeightField plane;
    double                 pitch = 0.;
    std::size_t            nz    = 0;

    std::size_t nx() const { return std::size_t(plane.nx()); }
    std::size_t ny() const { return std::size_t(plane.ny()); }
    std::size_t cells() const { return nx() * ny() * nz; }
    std::size_t at(std::size_t ix, std::size_t iy, std::size_t k) const { return (ix * ny() + iy) * nz + k; }
};

bool any_load_painted(const ModelObject &object)
{
    for (const ModelVolume *mv : object.volumes)
        if (mv->is_model_part() && mv->is_load_painted())
            return true;
    return false;
}

ExPolygon cell_square(const Vec2d &centre, double pitch)
{
    const double h = 0.5 * pitch;
    Polygon      square;
    square.points = { Point(scale_(centre.x() - h), scale_(centre.y() - h)),
                      Point(scale_(centre.x() + h), scale_(centre.y() - h)),
                      Point(scale_(centre.x() + h), scale_(centre.y() + h)),
                      Point(scale_(centre.x() - h), scale_(centre.y() + h)) };
    return ExPolygon(std::move(square));
}

}

void apply_load_infill(PrintObject &object)
{
    const PrintObjectConfig &config = object.config();
    if (!config.load_infill.value || object.layers().empty())
        return;
    const ModelObject *model = object.model_object();
    if (model == nullptr || !any_load_painted(*model))
        return;

    BoundingBox extent;
    for (const Layer *layer : object.layers())
        extent.merge(get_extents(layer->lslices));
    if (!extent.defined)
        return;

    const double pitch = std::max(0.5, config.load_infill_grid.value);
    BoundingBoxf box(unscale(extent.min), unscale(extent.max));
    box.offset(pitch);

    Grid grid;
    grid.plane = Nonplanar::HeightField::layout(box, pitch);
    grid.pitch = pitch;
    grid.nz    = std::size_t(std::ceil(object.layers().back()->print_z / pitch)) + 1;
    if (grid.nx() == 0 || grid.ny() == 0 || grid.nz == 0)
        return;

    std::vector<std::uint8_t> occupancy(grid.cells(), 0), sink(grid.cells(), 0);
    std::vector<Nonplanar::Mask> masks(object.layers().size());
    std::vector<char>            have(object.layers().size(), 0);
    std::vector<std::size_t>     layer_of_k(grid.nz, 0);
    {
        std::size_t li = 0;
        for (std::size_t k = 0; k < grid.nz; ++k) {
            const double z = double(k) * pitch;
            while (li + 1 < object.layers().size() && object.layers()[li]->print_z < z)
                ++li;
            layer_of_k[k] = li;
            if (have[li] == 0) {
                masks[li] = Nonplanar::rasterize(object.layers()[li]->lslices, grid.plane);
                have[li]  = 1;
            }
            const Nonplanar::Mask &mask = masks[li];
            for (std::size_t iy = 0; iy < grid.ny(); ++iy)
                for (std::size_t ix = 0; ix < grid.nx(); ++ix)
                    if (mask[iy * grid.nx() + ix] != 0) {
                        const std::size_t idx = grid.at(ix, iy, k);
                        occupancy[idx] = 1;
                        if (k == 0)
                            sink[idx] = 1;
                    }
        }
    }

    std::vector<float>  source(grid.cells(), 0.f);
    const Transform3d   object_trafo = object.trafo_sliced();
    std::size_t         painted_cells = 0;
    for (const ModelVolume *mv : model->volumes) {
        if (!mv->is_model_part() || !mv->is_load_painted())
            continue;
        const Transform3d trafo = object_trafo * mv->get_matrix();
        for (int level = 1; level <= MaxPaintLevel; ++level) {
            const indexed_triangle_set painted = mv->load_facets.get_facets(*mv, EnforcerBlockerType(level));
            if (painted.indices.empty())
                continue;
            const float intensity = float(level) / float(MaxPaintLevel);
            for (const auto &triangle : painted.indices)
                for (int corner = 0; corner < 3; ++corner) {
                    const Vec3d p  = trafo * painted.vertices[triangle[corner]].cast<double>();
                    const int   ix = int(std::lround((p.x() - grid.plane.origin().x()) / pitch));
                    const int   iy = int(std::lround((p.y() - grid.plane.origin().y()) / pitch));
                    const int   k  = int(std::lround(p.z() / pitch));
                    if (ix < 0 || iy < 0 || k < 0 || ix >= grid.plane.nx() || iy >= grid.plane.ny() || k >= int(grid.nz))
                        continue;
                    const std::size_t idx = grid.at(std::size_t(ix), std::size_t(iy), std::size_t(k));
                    if (occupancy[idx] == 0)
                        continue;
                    if (source[idx] <= 0.f)
                        ++painted_cells;
                    source[idx] = std::max(source[idx], intensity);
                }
        }
    }
    if (painted_cells == 0) {
        BOOST_LOG_TRIVIAL(info) << "Load-aware infill: " << model->name << " has paint, but none of it landed inside the sliced body";
        return;
    }

    DrapeLoadParams params;
    drape_load_default_params(&params);
    params.spacing     = pitch;
    params.min_density = 0.f;
    params.max_density = 1.f;
    params.gamma       = 1.;

    std::vector<float> carried(grid.cells(), 0.f);
    std::uint32_t      iterations = 0;
    double             residual   = 0.;
    const std::uint32_t failed = drape_load_solve(std::uint32_t(grid.nx()), std::uint32_t(grid.ny()), std::uint32_t(grid.nz),
                                                  occupancy.data(), source.data(), sink.data(), &params, nullptr, nullptr,
                                                  nullptr, carried.data(), &iterations, &residual);
    if (failed != 0) {
        BOOST_LOG_TRIVIAL(error) << "Load-aware infill: the load solver refused the grid, code " << failed;
        return;
    }
    BOOST_LOG_TRIVIAL(info) << "Load-aware infill: " << model->name << " solved " << grid.nx() << "x" << grid.ny() << "x"
                            << grid.nz << " on a " << pitch << " mm grid, " << painted_cells << " painted cells, "
                            << iterations << " iterations, relative residual " << residual;

    const int    bands = std::max(2, config.load_infill_bands.value);
    const double peak  = config.load_infill_max_density.value;

    for (Layer *layer : object.layers()) {
        const double      middle = 0.5 * (layer->bottom_z() + layer->print_z);
        const std::size_t k      = std::min(grid.nz - 1, std::size_t(std::max<long>(0, std::lround(middle / pitch))));
        std::vector<ExPolygons> band { std::size_t(bands), ExPolygons {} };
        for (std::size_t iy = 0; iy < grid.ny(); ++iy)
            for (std::size_t ix = 0; ix < grid.nx(); ++ix) {
                const std::size_t idx = grid.at(ix, iy, k);
                if (occupancy[idx] == 0)
                    continue;
                const double t = std::clamp(double(carried[idx]), 0., 1.);
                int          b = int(std::floor(t * double(bands)));
                b              = std::clamp(b, 0, bands - 1);
                if (b == 0)
                    continue;
                band[std::size_t(b)].emplace_back(cell_square(grid.plane.node(int(ix), int(iy)), pitch));
            }
        bool any = false;
        for (int b = 1; b < bands; ++b)
            if (!band[std::size_t(b)].empty()) {
                band[std::size_t(b)] = union_ex(band[std::size_t(b)]);
                any                  = true;
            }
        if (!any)
            continue;

        for (LayerRegion *region : layer->regions()) {
            const double floor_density = region->region().config().sparse_infill_density.value;
            if (peak <= floor_density)
                continue;
            Surfaces out;
            out.reserve(region->fill_surfaces.surfaces.size());
            for (const Surface &surface : region->fill_surfaces.surfaces) {
                if (surface.surface_type != stInternal) {
                    out.emplace_back(surface);
                    continue;
                }
                ExPolygons rest { surface.expolygon };
                for (int b = bands - 1; b >= 1 && !rest.empty(); --b) {
                    if (band[std::size_t(b)].empty())
                        continue;
                    ExPolygons hit = intersection_ex(rest, band[std::size_t(b)]);
                    if (hit.empty())
                        continue;
                    rest           = diff_ex(rest, band[std::size_t(b)]);
                    const double t = (double(b) + 0.5) / double(bands);
                    const float  d = float(floor_density + (peak - floor_density) * t);
                    for (const ExPolygon &piece : hit) {
                        Surface split(surface, piece);
                        split.density_override = d;
                        out.emplace_back(std::move(split));
                    }
                }
                for (const ExPolygon &piece : rest)
                    out.emplace_back(Surface(surface, piece));
            }
            region->fill_surfaces.surfaces = std::move(out);
        }
    }
}

#else

void apply_load_infill(PrintObject &object)
{
    if (object.config().load_infill.value && object.model_object() != nullptr)
        BOOST_LOG_TRIVIAL(warning) << "Load-aware infill needs the Rust core; configure the engine with -DSLIC3R_RUST=ON";
}

#endif

}
