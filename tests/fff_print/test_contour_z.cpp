#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include "test_helpers.hpp"

using namespace Slic3r;

namespace {

constexpr double layer_height = 0.1;
// The printer takes lines from 0.05 to 0.3 mm thick, so a 0.1 mm line may rise by a whole layer and
// drop by half of one.
constexpr double raise_height    = 0.1;
constexpr double lowering_depth  = 0.05;
// A shallow cone: its top slopes at atan(2 / 20), about 5.7 degrees.
constexpr double cone_radius = 20.;
constexpr double cone_height = 2.;

DynamicPrintConfig contour_config(bool zaa_enabled, const std::string &zaa_type,
                                  const std::vector<std::pair<std::string, std::string>> &overrides = {})
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "layer_height", layer_height },
                                    { "initial_layer_print_height", 0.2 },
                                    { "max_layer_height", "0.3" },
                                    { "min_layer_height", "0.05" },
                                    { "zaa_enabled", zaa_enabled ? "1" : "0" },
                                    { "zaa_type", zaa_type },
                                    { "skirt_loops", 0 },
                                    { "brim_type", "no_brim" } });
    for (const auto &[key, value] : overrides)
        config.set_deserialize_strict(key, value);
    return config;
}

// Slices one object made of the given parts.
void slice_parts(std::vector<TriangleMesh> parts, const DynamicPrintConfig &config, Print &print, Model &model)
{
    ModelObject *object = model.add_object();
    for (TriangleMesh &part : parts)
        object->add_volume(std::move(part));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
}

// How the printed top fits the surface: of the spots between inner and outer distance from the
// object's centre, the share whose top, the highest extrusion over the spot, is within a third of a
// layer of the height `surface` gives there. Each extrusion covers a 0.4 mm wide band along its move;
// lines spaced wider leave narrow gaps that show a lower layer, which a share, unlike an average,
// shrugs off.
double top_share_within_third_layer(const std::string &gcode, double inner, double outer, const std::function<double(double)> &surface)
{
    struct Move { Vec3d a, b; };
    std::vector<Move> moves;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&moves](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (line.extruding(self) && line.dist_XY(self) > 0.)
            moves.push_back({ Vec3d(self.x(), self.y(), self.z()), Vec3d(line.new_X(self), line.new_Y(self), line.new_Z(self)) });
    });
    REQUIRE(! moves.empty());
    BoundingBoxf extents;
    for (const Move &move : moves)
        if (move.a.z() > 0.5) {
            extents.merge(move.a.head<2>());
            extents.merge(move.b.head<2>());
        }
    const Vec2d  centre = extents.center();
    const double cell   = 0.05;
    const double half   = 0.2;
    const int    cells  = int(std::ceil(2. * (outer + 1.) / cell));
    std::vector<double> top(size_t(cells) * cells, -1.);
    const auto cell_of = [&](double v, double c) { return int(std::floor((v - c + outer + 1.) / cell)); };
    for (const Move &move : moves) {
        const double length = (move.b.head<2>() - move.a.head<2>()).norm();
        const int    steps  = std::max(1, int(std::ceil(length / cell)));
        for (int i = 0; i <= steps; ++ i) {
            const Vec3d p = move.a + (move.b - move.a) * (double(i) / steps);
            for (int cy = cell_of(p.y() - half, centre.y()); cy <= cell_of(p.y() + half, centre.y()); ++ cy)
                for (int cx = cell_of(p.x() - half, centre.x()); cx <= cell_of(p.x() + half, centre.x()); ++ cx) {
                    if (cx < 0 || cy < 0 || cx >= cells || cy >= cells)
                        continue;
                    const Vec2d c(centre.x() - outer - 1. + (cx + 0.5) * cell, centre.y() - outer - 1. + (cy + 0.5) * cell);
                    if ((c - p.head<2>()).squaredNorm() <= half * half)
                        top[size_t(cy) * cells + cx] = std::max(top[size_t(cy) * cells + cx], p.z());
                }
        }
    }
    size_t close = 0;
    size_t count = 0;
    for (int cy = 0; cy < cells; ++ cy)
        for (int cx = 0; cx < cells; ++ cx) {
            const double rho = Vec2d((cx + 0.5) * cell - outer - 1., (cy + 0.5) * cell - outer - 1.).norm();
            const double z   = top[size_t(cy) * cells + cx];
            if (rho < inner || rho > outer || z < 0.)
                continue;
            if (std::abs(z - surface(rho)) <= layer_height / 3.)
                ++ close;
            ++ count;
        }
    REQUIRE(count > 1000);
    return double(close) / double(count);
}

double cone_surface(double rho, double height) { return height * (1. - rho / cone_radius); }

// Calls visit for every extrusion path of an entity, loops and collections included.
void for_each_path(const ExtrusionEntity &entity, const std::function<void(const ExtrusionPath &)> &visit)
{
    if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
        visit(*path);
    else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity))
        for (const ExtrusionPath &p : multipath->paths)
            visit(p);
    else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
        for (const ExtrusionPath &p : loop->paths)
            visit(p);
    else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
        for (const ExtrusionEntity *e : collection->entities)
            for_each_path(*e, visit);
}

// Calls visit for every contoured extrusion point, with its Z offset from its layer's top.
void for_each_contoured_point(const Print &print, const std::function<void(const Layer &, const ExtrusionPath &, double)> &visit)
{
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntityCollection *collection : { &region->perimeters, &region->fills })
                for_each_path(*collection, [&](const ExtrusionPath &path) {
                    if (path.z_contoured)
                        for (const Point3 &p : path.polyline.points)
                            visit(*layer, path, unscale<double>(p.z()));
                });
}

double distance_to_segment(const Vec2d &p, const Vec2d &a, const Vec2d &b)
{
    const Vec2d  ab = b - a;
    const double l2 = ab.squaredNorm();
    const double t  = l2 > 0. ? std::clamp((p - a).dot(ab) / l2, 0., 1.) : 0.;
    return (a + t * ab - p).norm();
}

double sliced_area(const Print &print)
{
    double area = 0.;
    for (const Layer *layer : print.objects().front()->layers())
        for (const ExPolygon &expoly : layer->lslices)
            area += expoly.area();
    return unscale<double>(unscale<double>(area));
}

} // namespace

TEST_CASE("Raising lines from the layer below follows a shallow slope more closely than plain slicing", "[ContourZ]")
{
    auto fit_for = [](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ make_cone(cone_radius, cone_height) }, contour_config(zaa_enabled, "raise"), print, model);
        return top_share_within_third_layer(Test::gcode(print), 3., cone_radius - 1.5, [](double rho) { return cone_surface(rho, cone_height); });
    };
    const double plain  = fit_for(false);
    const double raised = fit_for(true);
    CAPTURE(plain, raised);
    // Plain slicing leaves steps of a whole layer, so its top is off by up to half a layer, evenly:
    // two thirds of it lie within a third of a layer.
    CHECK(plain < 0.75);
    CHECK(raised > 0.8);
}

TEST_CASE("Raising lines measures a part resting on another at its own top", "[ContourZ]")
{
    // A taller cone over a shallower one, as water over ground: the top to follow is the taller cone's.
    const double outer_height = 2.4;
    auto fit_for = [outer_height](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ make_cone(cone_radius, cone_height), make_cone(cone_radius, outer_height) },
                    contour_config(zaa_enabled, "raise"), print, model);
        return top_share_within_third_layer(Test::gcode(print), 3., cone_radius - 1.5, [outer_height](double rho) { return cone_surface(rho, outer_height); });
    };
    const double plain  = fit_for(false);
    const double raised = fit_for(true);
    CAPTURE(plain, raised);
    CHECK(plain < 0.75);
    CHECK(raised > 0.8);
}

TEST_CASE("Raising lines lifts walls and keeps every line within the lowering depth below and one raise above", "[ContourZ]")
{
    Print print;
    Model model;
    slice_parts({ make_cone(cone_radius, cone_height) }, contour_config(true, "raise"), print, model);

    size_t raised_wall_points = 0;
    for_each_contoured_point(print, [&](const Layer &layer, const ExtrusionPath &path, double dz) {
        CAPTURE(layer.print_z, dz);
        CHECK(dz >= -lowering_depth - EPSILON);
        CHECK(dz <= raise_height + EPSILON);
        if (path.role() == erExternalPerimeter && dz > 0.01)
            ++ raised_wall_points;
    });
    CHECK(raised_wall_points > 100);
}

TEST_CASE("Raise and lowering limits follow the printer's maximum and minimum layer heights", "[ContourZ]")
{
    FullPrintConfig config;
    config.max_layer_height.values = { 0.28 };
    config.min_layer_height.values = { 0.08 };
    // A line rises until it is as tall as the maximum layer height, by at most the layer above.
    CHECK_THAT(Layer::zaa_raise_height(config, 0.2, 0.2), Catch::Matchers::WithinAbs(0.08, 1e-9));
    CHECK_THAT(Layer::zaa_raise_height(config, 0.08, 0.08), Catch::Matchers::WithinAbs(0.08, 1e-9));
    CHECK_THAT(Layer::zaa_raise_height(config, 0.28, 0.2), Catch::Matchers::WithinAbs(0., 1e-9));
    // A line drops until it is as thin as the minimum layer height, by at most half its layer.
    CHECK_THAT(Layer::zaa_lowering_depth(config, 0.08), Catch::Matchers::WithinAbs(0., 1e-9));
    CHECK_THAT(Layer::zaa_lowering_depth(config, 0.12), Catch::Matchers::WithinAbs(0.04, 1e-9));
    CHECK_THAT(Layer::zaa_lowering_depth(config, 0.2), Catch::Matchers::WithinAbs(0.1, 1e-9));
    // With two extruders, the stricter limit holds.
    config.max_layer_height.values = { 0.28, 0.24 };
    config.min_layer_height.values = { 0.08, 0.1 };
    CHECK_THAT(Layer::zaa_raise_height(config, 0.2, 0.2), Catch::Matchers::WithinAbs(0.04, 1e-9));
    CHECK_THAT(Layer::zaa_lowering_depth(config, 0.12), Catch::Matchers::WithinAbs(0.02, 1e-9));
}

TEST_CASE("Raised and lowered lines stay within the printer's layer height limits", "[ContourZ]")
{
    // 0.2 mm layers under a 0.28 mm maximum may rise by only 0.08 mm; a minimum equal to the layer
    // height leaves no room to drop.
    const bool   tall_layers = GENERATE(true, false);
    const double height      = tall_layers ? 0.2 : layer_height;
    const double max_line    = tall_layers ? 0.28 : 0.3;
    const double min_line    = tall_layers ? 0.05 : layer_height;
    CAPTURE(tall_layers);
    Print print;
    Model model;
    slice_parts({ make_cone(cone_radius, cone_height) },
                contour_config(true, "raise", { { "layer_height", std::to_string(height) },
                                                { "max_layer_height", std::to_string(max_line) },
                                                { "min_layer_height", std::to_string(min_line) } }),
                print, model);
    size_t points = 0;
    for_each_contoured_point(print, [&](const Layer &layer, const ExtrusionPath &, double dz) {
        CAPTURE(layer.print_z, layer.height, dz);
        CHECK(layer.height + dz <= max_line + EPSILON);
        CHECK(layer.height + dz >= std::min(layer.height, std::max(min_line, 0.5 * layer.height)) - EPSILON);
        ++ points;
    });
    CHECK(points > 100);
}

TEST_CASE("Travels within a layer pass over the lines raised in it", "[ContourZ]")
{
    Print print;
    Model model;
    slice_parts({ make_cone(cone_radius, cone_height) }, contour_config(true, "raise"), print, model);

    double highest_extrusion = 0.;
    size_t travels_checked   = 0;
    GCodeReader reader;
    reader.parse_buffer(Test::gcode(print), [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string_view comment = line.comment();
        if (comment.find("CHANGE_LAYER") != std::string_view::npos || comment.find("LAYER_CHANGE") != std::string_view::npos) {
            highest_extrusion = 0.;
            return;
        }
        if (line.extruding(self)) {
            highest_extrusion = std::max({ highest_extrusion, double(self.z()), double(line.new_Z(self)) });
        } else if (line.travel() && line.dist_XY(self) > 0.01 && highest_extrusion > 0.) {
            CAPTURE(self.z(), line.new_Z(self), highest_extrusion);
            CHECK(self.z() >= highest_extrusion - 1e-3);
            CHECK(line.new_Z(self) >= highest_extrusion - 1e-3);
            ++ travels_checked;
        }
    });
    CHECK(travels_checked > 10);
}

TEST_CASE("The retraction wipe never runs below the contoured line it passes over", "[ContourZ]")
{
    const std::string zaa_type = GENERATE(std::string("raise"), std::string("classic"));
    CAPTURE(zaa_type);
    Print print;
    Model model;
    slice_parts({ make_cone(cone_radius, cone_height) },
                contour_config(true, zaa_type, { { "wipe", "1" }, { "wipe_distance", "2" } }), print, model);

    // The extrusions since the last move that did not extrude, which a wipe runs back over.
    std::vector<Vec3d> run;
    bool               extruded_last = false;
    bool               wiping        = false;
    size_t             wipe_moves    = 0;
    GCodeReader reader;
    reader.parse_buffer(Test::gcode(print), [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string_view comment = line.comment();
        if (comment.find("WIPE_START") != std::string_view::npos)
            wiping = true;
        else if (comment.find("WIPE_END") != std::string_view::npos)
            wiping = false;
        if (line.extruding(self) && line.dist_XY(self) > 0.) {
            if (! extruded_last)
                run.clear();
            run.emplace_back(self.x(), self.y(), self.z());
            run.emplace_back(line.new_X(self), line.new_Y(self), line.new_Z(self));
            extruded_last = true;
            return;
        }
        if (wiping && line.dist_XY(self) > 0.) {
            const Vec2d a(self.x(), self.y());
            const Vec2d b(line.new_X(self), line.new_Y(self));
            double      under = std::numeric_limits<double>::lowest();
            for (const Vec3d &p : run)
                if (distance_to_segment(p.head<2>(), a, b) <= 0.4 - 0.01)
                    under = std::max(under, p.z());
            CAPTURE(a, b, self.z(), under);
            CHECK(self.z() >= under - 1e-3);
            CHECK(line.new_Z(self) >= under - 1e-3);
            ++ wipe_moves;
        }
        if (line.cmd_is("G1") || line.cmd_is("G2") || line.cmd_is("G3"))
            extruded_last = false;
    });
    CHECK(wipe_moves > 10);
}

TEST_CASE("The lift over raised lines comes after the retraction", "[ContourZ]")
{
    Print print;
    Model model;
    slice_parts({ make_cone(cone_radius, cone_height) }, contour_config(true, "raise"), print, model);

    // Whether the nozzle has lifted, and whether the filament retracted, since the last extrusion.
    bool   lifted = false, retracted = false;
    size_t lifts  = 0;
    GCodeReader reader;
    reader.parse_buffer(Test::gcode(print), [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string_view comment = line.comment();
        if (comment.find("CHANGE_LAYER") != std::string_view::npos || comment.find("LAYER_CHANGE") != std::string_view::npos) {
            // The layer change's own lift is not a lift over raised lines.
            lifted    = false;
            retracted = true;
            return;
        }
        if (line.extruding(self)) {
            lifted = retracted = false;
        } else if (line.retracting(self)) {
            CAPTURE(self.z());
            CHECK(! lifted);
            retracted = true;
        } else if (line.travel() && line.dist_XY(self) == 0. && line.dist_Z(self) > 0.) {
            if (! retracted)
                lifted = true;
            ++ lifts;
        }
    });
    CHECK(lifts > 10);
}

TEST_CASE("Raising lines leaves vertical and steep sides sliced as usual", "[ContourZ]")
{
    // A box and a 45 degree cone: the layer below can't raise a full-width line onto their sides.
    const bool   box   = GENERATE(true, false);
    TriangleMesh shape = box ? make_cube(20., 20., 5.) : make_cone(5., 5.);
    CAPTURE(box);
    auto area_for = [&shape](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ shape }, contour_config(zaa_enabled, "raise"), print, model);
        return sliced_area(print);
    };
    const double plain  = area_for(false);
    const double raised = area_for(true);
    CAPTURE(plain, raised);
    CHECK(std::abs(raised - plain) < 1e-3 * plain);
}

TEST_CASE("Raising lines drops the thin spots of a shallow slope from the layer above", "[ContourZ]")
{
    auto area_for = [](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ make_cone(cone_radius, cone_height) }, contour_config(zaa_enabled, "raise"), print, model);
        return sliced_area(print);
    };
    const double plain  = area_for(false);
    const double raised = area_for(true);
    CAPTURE(plain, raised);
    // Each layer above the first loses the outer half of its step, a ring half a step wide.
    CHECK(raised < plain - 0.2 * plain / (cone_height / layer_height));
}
