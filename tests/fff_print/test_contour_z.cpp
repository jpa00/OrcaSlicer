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
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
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

// The cap of a sphere: its top `height` above a flat base, as `sectors` wedges in `rings` bands. Its
// slope grows from flat at the pole to asin(base radius / sphere radius) at the base. Each vertex of
// its top sits up to `roughness` off the sphere, as in a mesh from a modelling program.
TriangleMesh make_dome(double sphere, double height, int sectors, int rings, double roughness)
{
    indexed_triangle_set its;
    const double base = std::sqrt(height * (2. * sphere - height));
    its.vertices.emplace_back(0.f, 0.f, float(height));
    for (int ring = 1; ring <= rings; ++ ring) {
        const double rho = base * ring / rings;
        const double z   = ring == rings ? 0. : std::sqrt(sphere * sphere - rho * rho) - (sphere - height);
        for (int sector = 0; sector < sectors; ++ sector) {
            const double angle = 2. * PI * sector / sectors;
            // A fixed pseudo-random offset, the same on every run.
            const double noise = ring == rings ? 0. : roughness * std::sin(12.9898 * sector + 78.233 * ring);
            its.vertices.emplace_back(float(rho * std::cos(angle)), float(rho * std::sin(angle)), float(z + noise));
        }
    }
    const int bottom = int(its.vertices.size());
    its.vertices.emplace_back(0.f, 0.f, 0.f);
    const auto at = [sectors](int ring, int sector) { return 1 + (ring - 1) * sectors + sector % sectors; };
    for (int sector = 0; sector < sectors; ++ sector) {
        its.indices.emplace_back(0, at(1, sector), at(1, sector + 1));
        for (int ring = 1; ring < rings; ++ ring) {
            its.indices.emplace_back(at(ring, sector), at(ring + 1, sector), at(ring + 1, sector + 1));
            its.indices.emplace_back(at(ring, sector), at(ring + 1, sector + 1), at(ring, sector + 1));
        }
        its.indices.emplace_back(bottom, at(rings, sector + 1), at(rings, sector));
    }
    return TriangleMesh(std::move(its));
}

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

TEST_CASE("Raising lines keeps a thin ledge in the second layer, as the first never rises", "[ContourZ]")
{
    // A ledge 0.07 mm over the 0.2 mm first layer, around a tower: the second layer overshoots it, but
    // the first layer's lines, printed flat on the bed, cannot rise to meet it.
    auto second_layer_area = [](bool zaa_enabled) {
        TriangleMesh tower = make_cube(6., 6., 2.);
        tower.translate(7., 7., 0.);
        Print print;
        Model model;
        slice_parts({ make_cube(20., 20., 0.27), std::move(tower) }, contour_config(zaa_enabled, "raise"), print, model);
        double area = 0.;
        for (const ExPolygon &expoly : print.objects().front()->layers()[1]->lslices)
            area += expoly.area();
        return unscale<double>(unscale<double>(area));
    };
    const double plain  = second_layer_area(false);
    const double raised = second_layer_area(true);
    CAPTURE(plain, raised);
    CHECK(plain > 350.);
    CHECK(std::abs(raised - plain) < 0.001 * plain);
}

TEST_CASE("Raising lines drops a slope's thin spots in long runs, not in specks", "[ContourZ]")
{
    // A dome whose slope passes through the steepest one the layer below can rise onto: the step
    // there is about a line wide, so the mesh's unevenness alone would tip the choice back and forth.
    const TriangleMesh dome = make_dome(43., 1.7, 96, 48, 0.01);
    auto slices_for = [&dome](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ dome }, contour_config(zaa_enabled, "raise"), print, model);
        std::vector<ExPolygons> slices;
        for (const Layer *layer : print.objects().front()->layers())
            slices.push_back(layer->lslices);
        return slices;
    };
    const std::vector<ExPolygons> plain  = slices_for(false);
    const std::vector<ExPolygons> raised = slices_for(true);
    REQUIRE(plain.size() == raised.size());
    size_t dropped_layers = 0;
    for (size_t layer_id = 1; layer_id < plain.size(); ++ layer_id) {
        // No sliver of the layer is left cut off by what is dropped.
        CAPTURE(layer_id);
        CHECK(raised[layer_id].size() <= plain[layer_id].size());
        const ExPolygons dropped = diff_ex(plain[layer_id], raised[layer_id]);
        if (dropped.empty())
            continue;
        ++ dropped_layers;
        // A layer this small is its dome's top: all of it may be one short thin spot.
        double outline = 0.;
        for (const ExPolygon &expoly : plain[layer_id])
            outline += unscale<double>(expoly.contour.length());
        if (outline < 20.)
            continue;
        for (const ExPolygon &piece : dropped) {
            // A dropped run's outline goes along the run and back.
            const double length = 0.5 * unscale<double>(piece.contour.length());
            CAPTURE(layer_id, length, dropped.size());
            CHECK(length > 1.5);
        }
    }
    CHECK(dropped_layers > 3);
}

TEST_CASE("A painted slope keeps its paint on top where raising lines drops thin spots", "[ContourZ]")
{
    // The shallow cone's top is painted with filament 2, with a minimum paint depth. Each layer's step is about a
    // millimetre wide, so raising lines drops the outer half of it from the layer above. The edge a drop leaves is
    // not on the cone's surface, and must not count as an unpainted surface: what shows of every layer, the part
    // the layer above does not cover, is filament 2.
    const bool zaa_enabled = GENERATE(false, true);
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    ModelVolume *volume = object->add_volume(make_cone(cone_radius, cone_height));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    const indexed_triangle_set &faces = volume->mesh().its;
    TriangleSelector            selector(volume->mesh());
    for (size_t facet_idx = 0; facet_idx < faces.indices.size(); ++ facet_idx)
        if (its_face_normal(faces, int(facet_idx)).z() > 0.5f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder2);
    REQUIRE(volume->mmu_segmentation_facets.set(selector));
    const DynamicPrintConfig config = Test::multifilament_config(2, {
        { "layer_height", layer_height }, { "initial_layer_print_height", 0.2 }, { "max_layer_height", "0.3" }, { "min_layer_height", "0.05" },
        { "zaa_enabled", zaa_enabled ? "1" : "0" }, { "zaa_type", "raise" }, { "skirt_loops", 0 }, { "brim_type", "no_brim" },
        { "minimum_paint_depth", "0.5" }, { "enable_prime_tower", "0" } });
    print.apply(model, config);
    print.set_status_silent();
    print.process();

    const auto layers = print.objects().front()->layers();
    double shown = 0.;
    double base  = 0.;
    for (size_t layer_id = 0; layer_id + 1 < layers.size(); ++ layer_id) {
        const Layer &layer = *layers[layer_id];
        // Within the depth of the cone's unpainted bottom, the bottom's filament is right.
        if (layer.print_z < 0.7)
            continue;
        ExPolygons filament_1;
        for (const LayerRegion *region : layer.regions())
            if (region->region().config().outer_wall_filament_id.value == 1)
                for (const Surface &surface : region->slices.surfaces)
                    filament_1.emplace_back(surface.expolygon);
        const ExPolygons top = diff_ex(layer.lslices, layers[layer_id + 1]->lslices);
        const double     top_area  = area(top);
        const double     base_area = area(intersection_ex(top, filament_1));
        CAPTURE(layer.print_z, unscale<double>(unscale<double>(top_area)), unscale<double>(unscale<double>(base_area)));
        CHECK(base_area < 0.01 * top_area);
        shown += top_area;
        base  += base_area;
    }
    CAPTURE(zaa_enabled, unscale<double>(unscale<double>(shown)), unscale<double>(unscale<double>(base)));
    CHECK(shown > 0.);
}

TEST_CASE("A painted slope keeps its paint depth under the thin spots raising lines drops", "[ContourZ]")
{
    // The shallow cone's top is painted with filament 2, to a depth of two layers. Under what shows of a layer, the part
    // the layer above does not cover, the layer below is filament 2. Where raising lines drops a thin spot from the
    // layer above, the lines rising into it stay under its top, so the depth counts from the top of the layer that shows.
    const bool zaa_enabled = GENERATE(false, true);
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    ModelVolume *volume = object->add_volume(make_cone(cone_radius, cone_height));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    const indexed_triangle_set &faces = volume->mesh().its;
    TriangleSelector            selector(volume->mesh());
    for (size_t facet_idx = 0; facet_idx < faces.indices.size(); ++ facet_idx)
        if (its_face_normal(faces, int(facet_idx)).z() > 0.5f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder2);
    REQUIRE(volume->mmu_segmentation_facets.set(selector));
    print.apply(model, Test::multifilament_config(2, {
        { "layer_height", layer_height }, { "initial_layer_print_height", 0.2 }, { "max_layer_height", "0.3" }, { "min_layer_height", "0.05" },
        { "zaa_enabled", zaa_enabled ? "1" : "0" }, { "zaa_type", "raise" }, { "skirt_loops", 0 }, { "brim_type", "no_brim" },
        { "minimum_paint_depth", "0.2" }, { "enable_prime_tower", "0" } }));
    print.set_status_silent();
    print.process();

    const auto layers = print.objects().front()->layers();
    double shown = 0.;
    double base  = 0.;
    for (size_t layer_id = 0; layer_id + 2 < layers.size(); ++ layer_id) {
        const Layer &layer = *layers[layer_id];
        // Within the depth of the cone's unpainted bottom, the bottom's filament is right.
        if (layer.print_z < 0.5)
            continue;
        ExPolygons filament_2;
        for (const LayerRegion *region : layer.regions())
            if (region->region().config().outer_wall_filament_id.value == 2)
                for (const Surface &surface : region->slices.surfaces)
                    filament_2.emplace_back(surface.expolygon);
        // What shows of the layer above, clear of its edges, where the paint of the cone's side meets it.
        const ExPolygons above     = offset_ex(diff_ex(layers[layer_id + 1]->lslices, layers[layer_id + 2]->lslices), -scaled<float>(0.05));
        const double     top_area  = area(above);
        const double     base_area = area(diff_ex(above, filament_2));
        CAPTURE(layer.print_z, unscale<double>(unscale<double>(top_area)), unscale<double>(unscale<double>(base_area)));
        CHECK(base_area < 0.02 * top_area);
        shown += top_area;
        base  += base_area;
    }
    CAPTURE(zaa_enabled, unscale<double>(unscale<double>(shown)), unscale<double>(unscale<double>(base)));
    CHECK(shown > 0.);
}

TEST_CASE("Raising lines keeps the thin edge of a shallow lake that lies on another filament", "[ContourZ]")
{
    // A 20 x 20 x 2 mm block of ground in filament 1, under water in filament 2 whose top rises from the block's top at
    // x = 0 to 0.5 mm above it at x = 20, 1.4 degrees: each layer's step is 4 mm wide. Along the shore the water is a
    // single layer deep, on the ground. Dropping its thin edge there would raise the ground into it, and the ground
    // would show where the water should: so what shows of the ground is what shows without raising lines. Over water,
    // thin spots still drop.
    auto slice = [](bool zaa_enabled, Print &print, Model &model) {
        indexed_triangle_set wedge;
        wedge.vertices = { { 0.f, 0.f, 2.f }, { 20.f, 0.f, 2.f }, { 20.f, 20.f, 2.f }, { 0.f, 20.f, 2.f }, { 20.f, 0.f, 2.5f }, { 20.f, 20.f, 2.5f } };
        wedge.indices  = { { 0, 2, 1 }, { 0, 3, 2 }, { 0, 4, 5 }, { 0, 5, 3 }, { 1, 2, 5 }, { 1, 5, 4 }, { 0, 1, 4 }, { 3, 5, 2 } };
        ModelObject *object = model.add_object();
        object->add_volume(make_cube(20., 20., 2.));
        object->add_volume(TriangleMesh(std::move(wedge)))->config.set("extruder", 2);
        object->add_instance()->set_offset(Vec3d(100., 100., 0.));
        object->ensure_on_bed();
        print.apply(model, Test::multifilament_config(2, {
            { "layer_height", layer_height }, { "initial_layer_print_height", 0.2 }, { "max_layer_height", "0.3" }, { "min_layer_height", "0.05" },
            { "zaa_enabled", zaa_enabled ? "1" : "0" }, { "zaa_type", "raise" }, { "skirt_loops", 0 }, { "brim_type", "no_brim" },
            { "enable_prime_tower", "0" } }));
        print.set_status_silent();
        print.process();
    };
    struct Shown { double ground = 0., water_layers = 0.; };
    auto shown = [&slice](bool zaa_enabled) {
        Print print;
        Model model;
        slice(zaa_enabled, print, model);
        const auto layers = print.objects().front()->layers();
        Shown      out;
        for (size_t layer_id = 0; layer_id + 1 < layers.size(); ++ layer_id) {
            const Layer &layer = *layers[layer_id];
            ExPolygons   ground;
            for (const LayerRegion *region : layer.regions())
                if (region->region().config().outer_wall_filament_id.value == 1)
                    for (const Surface &surface : region->slices.surfaces)
                        ground.emplace_back(surface.expolygon);
            out.ground += unscale<double>(unscale<double>(area(intersection_ex(diff_ex(layer.lslices, layers[layer_id + 1]->lslices), ground))));
            if (layer.print_z > 2.15)
                out.water_layers += unscale<double>(unscale<double>(area(layer.lslices)));
        }
        return out;
    };
    const Shown plain  = shown(false);
    const Shown raised = shown(true);
    CAPTURE(plain.ground, raised.ground, plain.water_layers, raised.water_layers);
    // Plain slicing shows the ground where the water is under half a layer deep, x 0 .. 2.
    CHECK_THAT(plain.ground, Catch::Matchers::WithinAbs(40., 4.));
    CHECK_THAT(raised.ground, Catch::Matchers::WithinAbs(plain.ground, 2.));
    // Over water, the 4 mm steps drop their thin halves.
    CHECK(raised.water_layers < plain.water_layers - 50.);
}

TEST_CASE("Raising lines keeps a narrow strip of water printable over the ground beside it", "[ContourZ]")
{
    // Water in filament 2 on a steeper slope of ground in filament 1, both falling towards x = 8 mm: the water's top
    // 8.5 degrees, a step of 0.67 mm a layer, the ground's 17, a step of 0.33 mm. Each layer's water is a strip between
    // the ground and the layer's edge, and the layer below has ground under the strip's uphill side and water under the
    // rest. The ground also rises along y, as steeply, so the shore cuts across the strip at 45 degrees and each
    // layer's strip narrows to a tip. Over the water below, the strip's thin edge drops; where that leaves the strip
    // too narrow for a line, the ground under it shows. So the ground that no line of the layer above covers is what it
    // is without raising lines.
    constexpr float length = 8.f, width = 4.f, top = 4.f, water_slope = 0.15f, ground_slope = 0.3f, ground_tilt = 0.3f;
    auto ground_z = [&](const Vec2f &p) { return top - 0.01f - ground_slope * p.x() + ground_tilt * p.y(); };
    auto water_z  = [&](const Vec2f &p) { return top - water_slope * p.x(); };
    auto slice = [&](bool zaa_enabled, Print &print, Model &model) {
        const std::vector<Vec2f> corners { { 0.f, 0.f }, { length, 0.f }, { length, width }, { 0.f, width } };
        // The water lies between the two tops, where the water's is the higher: its corners, and where the shore
        // crosses the sides.
        std::vector<Vec3f> ground, water;
        for (size_t i = 0; i < corners.size(); ++ i) {
            const Vec2f &p = corners[i], &q = corners[(i + 1) % corners.size()];
            ground.emplace_back(p.x(), p.y(), 0.f);
            ground.emplace_back(p.x(), p.y(), ground_z(p));
            const float depth_p = water_z(p) - ground_z(p), depth_q = water_z(q) - ground_z(q);
            if (depth_p > 0.f) {
                water.emplace_back(p.x(), p.y(), ground_z(p));
                water.emplace_back(p.x(), p.y(), water_z(p));
            }
            if ((depth_p > 0.f) != (depth_q > 0.f)) {
                const Vec2f shore = p + (q - p) * (depth_p / (depth_p - depth_q));
                water.emplace_back(shore.x(), shore.y(), water_z(shore));
            }
        }
        ModelObject *object = model.add_object();
        object->add_volume(TriangleMesh(its_convex_hull(ground)));
        object->add_volume(TriangleMesh(its_convex_hull(water)))->config.set("extruder", 2);
        object->add_instance()->set_offset(Vec3d(100., 100., 0.));
        object->ensure_on_bed();
        print.apply(model, Test::multifilament_config(2, {
            { "layer_height", layer_height }, { "initial_layer_print_height", 0.2 }, { "max_layer_height", "0.3" }, { "min_layer_height", "0.05" },
            { "zaa_enabled", zaa_enabled ? "1" : "0" }, { "zaa_type", "raise" }, { "skirt_loops", 0 }, { "brim_type", "no_brim" },
            { "enable_prime_tower", "0" }, { "wall_generator", "arachne" } }));
        print.set_status_silent();
        print.process();
    };
    auto bare_ground = [&slice](bool zaa_enabled) {
        Print print;
        Model model;
        slice(zaa_enabled, print, model);
        // Leaving out the half millimetre along the object's ends in y, where the walls turn the corner.
        const ExPolygons inner { ExPolygon(Polygon::new_scale({ { -10., 0.5 - 0.5 * width }, { 10., 0.5 - 0.5 * width }, { 10., 0.5 * width - 0.5 },
                                                                { -10., 0.5 * width - 0.5 } })) };
        std::vector<double> bare;
        for (const Layer *layer : print.objects().front()->layers()) {
            bare.push_back(0.);
            if (layer->upper_layer == nullptr || layer->upper_layer->upper_layer == nullptr)
                continue;
            ExPolygons ground;
            for (const LayerRegion *region : layer->regions())
                if (region->region().config().outer_wall_filament_id.value == 1)
                    for (const Surface &surface : region->slices.surfaces)
                        ground.emplace_back(surface.expolygon);
            // Of the layer above, its top shows: if no line covers it, the ground under it shows.
            Polygons covered;
            for (const LayerRegion *region : layer->upper_layer->regions())
                for (const ExtrusionEntityCollection *collection : { &region->perimeters, &region->fills })
                    for_each_path(*collection, [&covered](const ExtrusionPath &path) {
                        Polyline line;
                        for (const Point3 &p : path.polyline.points)
                            line.points.emplace_back(p.x(), p.y());
                        append(covered, offset(line, scaled<float>(0.5 * path.width + 0.02)));
                    });
            const ExPolygons shown      = diff_ex(diff_ex(intersection_ex(ground, layer->upper_layer->lslices), layer->upper_layer->upper_layer->lslices),
                                                  covered);
            bare.back() = unscale<double>(unscale<double>(area(intersection_ex(opening_ex(shown, scaled<float>(0.03)), inner))));
        }
        return bare;
    };
    const std::vector<double> plain  = bare_ground(false);
    const std::vector<double> raised = bare_ground(true);
    REQUIRE(plain.size() == raised.size());
    std::string more;
    for (size_t layer_id = 0; layer_id < plain.size(); ++ layer_id)
        if (raised[layer_id] > plain[layer_id] + 0.001)
            more += "layer " + std::to_string(layer_id) + ": " + std::to_string(plain[layer_id]) + " -> " + std::to_string(raised[layer_id]) + "; ";
    CAPTURE(more);
    // A tip prints a little differently once lines rise, by under a hundredth of a square millimetre: the ground the
    // drop would bare is a few hundredths.
    for (size_t layer_id = 0; layer_id < plain.size(); ++ layer_id)
        CHECK(raised[layer_id] < plain[layer_id] + 0.02);
}

TEST_CASE("Raising lines drops a dome's thin ring whole, not in arcs", "[ContourZ]")
{
    // On the layer whose step below is about a line wide, the mesh's unevenness gives some arcs of the
    // ring room for a whole line and others a little less: the ring is dropped all round or not at all.
    const TriangleMesh dome = make_dome(43., 1.7, 96, 48, 0.01);
    auto slices_for = [&dome](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ dome }, contour_config(zaa_enabled, "raise"), print, model);
        std::vector<ExPolygons> slices;
        for (const Layer *layer : print.objects().front()->layers())
            slices.push_back(layer->lslices);
        return slices;
    };
    const std::vector<ExPolygons> plain  = slices_for(false);
    const std::vector<ExPolygons> raised = slices_for(true);
    REQUIRE(plain.size() == raised.size());
    constexpr int sectors = 72;
    for (size_t layer_id = 1; layer_id < plain.size(); ++ layer_id) {
        double outline = 0.;
        for (const ExPolygon &expoly : plain[layer_id])
            outline += unscale<double>(expoly.contour.length());
        // The dome's top may be all one thin spot.
        if (outline < 20.)
            continue;
        const ExPolygons dropped = diff_ex(plain[layer_id], raised[layer_id]);
        if (dropped.empty())
            continue;
        // The sectors around the dome's axis the dropped ring reaches.
        const Vec2d centre = get_extents(plain[layer_id]).center().cast<double>();
        std::vector<char> reached(sectors, 0);
        for (const ExPolygon &piece : dropped)
            for (const Line &line : piece.contour.lines())
                for (double t = 0.; t <= 1.; t += 0.05) {
                    const Vec2d v = line.a.cast<double>() + t * (line.b - line.a).cast<double>() - centre;
                    reached[std::min(sectors - 1, int((std::atan2(v.y(), v.x()) + M_PI) / (2. * M_PI) * sectors))] = 1;
                }
        CAPTURE(layer_id, dropped.size(), std::count(reached.begin(), reached.end(), 1), outline);
        CHECK(std::count(reached.begin(), reached.end(), 1) == sectors);
    }
}

TEST_CASE("Raising lines leaves no short spikes of a layer between the pieces it drops along the edge", "[ContourZ]")
{
    // A dome stretched along one axis slopes more steeply across it, so a layer's step below leaves room for a
    // full line toward the ends of the long axis and less toward the short one. Where the room bottoms out at
    // about half a line, it stays there along a stretch of the edge, and the mesh's unevenness tips the choice
    // to drop the rest of the thin ring every few tenths of a millimetre. A spot kept between dropped pieces
    // reaches out to the edge, and the outer wall traces it as a tooth: along the edge, kept and dropped
    // alternate only in runs.
    const double sphere    = GENERATE(15., 25.);
    const double stretch   = GENERATE(1.5, 2.);
    const double roughness = GENERATE(0.01, 0.02);
    TriangleMesh dome = make_dome(sphere, 4., 96, 64, roughness);
    dome.scale(Vec3f(float(stretch), 1.f, 1.f));
    auto slices_for = [&dome](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ dome }, contour_config(zaa_enabled, "raise"), print, model);
        std::vector<ExPolygons> slices;
        for (const Layer *layer : print.objects().front()->layers())
            slices.push_back(layer->lslices);
        return slices;
    };
    const std::vector<ExPolygons> plain  = slices_for(false);
    const std::vector<ExPolygons> raised = slices_for(true);
    REQUIRE(plain.size() == raised.size());
    const double step = 0.05;
    for (size_t layer_id = 1; layer_id < plain.size(); ++ layer_id) {
        if (plain[layer_id].size() != 1 || diff_ex(plain[layer_id], raised[layer_id]).empty())
            continue;
        const Polygon &outline = plain[layer_id].front().contour;
        // The dome's top may be all one thin spot.
        if (unscale<double>(outline.length()) < 20.)
            continue;
        // Along the layer's outline, whether the layer still reaches it.
        const ExPolygons  reach = offset_ex(raised[layer_id], float(scale_(step)));
        std::vector<char> kept;
        for (const Line &line : outline.lines()) {
            const int samples = std::max(1, int(std::ceil(unscale<double>(line.length()) / step)));
            for (int i = 0; i < samples; ++ i) {
                const Point p = line.a + ((line.b - line.a).cast<double>() * (double(i) / samples)).cast<coord_t>();
                kept.push_back(std::any_of(reach.begin(), reach.end(), [&p](const ExPolygon &e) { return e.contains(p); }));
            }
        }
        const auto first_dropped = std::find(kept.begin(), kept.end(), 0);
        if (first_dropped == kept.end() || std::find(kept.begin(), kept.end(), 1) == kept.end())
            continue;
        // The kept runs, going round from a dropped spot.
        std::rotate(kept.begin(), first_dropped, kept.end());
        const double sample = unscale<double>(outline.length()) / kept.size();
        double       run    = 0.;
        double       shortest = std::numeric_limits<double>::max();
        for (char k : kept)
            if (k)
                run += sample;
            else if (run > 0.) {
                shortest = std::min(shortest, run);
                run      = 0.;
            }
        if (run > 0.)
            shortest = std::min(shortest, run);
        CAPTURE(sphere, stretch, roughness, layer_id, shortest);
        CHECK(shortest > 1.);
    }
}

TEST_CASE("An inner wall along the outline of the layer above rises smoothly, not in patches", "[ContourZ]")
{
    // On a dome the inner walls of some layers run right along the next layer's outline, which the
    // mesh's unevenness moves back and forth across them.
    Print print;
    Model model;
    slice_parts({ make_dome(43., 1.7, 96, 48, 0.01) }, contour_config(true, "raise"), print, model);
    // Neighbouring points of a line lie at most a sample apart, 0.1 mm, where the dome's own slope
    // changes a line's height by a few hundredths of a millimetre at most.
    const double max_step = 0.04;
    size_t       raised   = 0;
    size_t       jumps    = 0;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for_each_path(region->perimeters, [&](const ExtrusionPath &path) {
                if (! path.z_contoured || path.role() != erPerimeter)
                    return;
                const Points3 &points = path.polyline.points;
                for (size_t i = 1; i < points.size(); ++ i) {
                    const double step = unscale<double>(std::abs(points[i].z() - points[i - 1].z()));
                    const double run  = unscale<double>((points[i] - points[i - 1]).head<2>().cast<double>().norm());
                    if (unscale<double>(points[i].z()) > 0.02)
                        ++ raised;
                    if (run < 0.15 && step > max_step) {
                        CAPTURE(layer->id(), step, run);
                        ++ jumps;
                    }
                }
            });
    CHECK(raised > 100);
    CHECK(jumps == 0);
}

TEST_CASE("The top band along a dome layer's edge stays whole, with no inner wall spur across it", "[ContourZ]")
{
    // With one wall under the top surface, the band of top along each layer's edge is close to the minimum
    // top surface width inside the outer wall, so the mesh's unevenness pinches it below that here and there.
    Print print;
    Model model;
    slice_parts({ make_dome(43., 1.7, 96, 48, 0.01) },
                contour_config(true, "raise", { { "wall_generator", "arachne" }, { "only_one_wall_top", "1" },
                                                { "top_surface_expansion", "0" }, { "min_width_top_surface", "100%" } }),
                print, model);
    // A wall line, open or closed, its paths of each width together.
    size_t      spurs = 0;
    std::string where;
    std::function<void(const Layer &, const ExtrusionEntity &)> visit = [&](const Layer &layer, const ExtrusionEntity &entity) {
        if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
            for (const ExtrusionEntity *e : collection->entities)
                visit(layer, *e);
            return;
        }
        if (entity.role() != erPerimeter)
            return;
        double length = 0.;
        for_each_path(entity, [&length](const ExtrusionPath &path) { length += unscale<double>(path.polyline.length()); });
        if (length < 1.) {
            const Point p = entity.first_point();
            where += "layer " + std::to_string(layer.id()) + " at " + std::to_string(unscale<double>(p.x())) + "," +
                     std::to_string(unscale<double>(p.y())) + " length " + std::to_string(length) + "; ";
            ++ spurs;
        }
    };
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            visit(*layer, region->perimeters);
    CAPTURE(where);
    CHECK(spurs == 0);
}

TEST_CASE("A slope's top band keeps its concentric loops off the layer above, so they start at its edge", "[ContourZ]")
{
    // On a 5.7 degree cone each layer steps out by a millimetre, so with one wall under the top surface the
    // band of top along each layer's edge is wider than a line. Grown into the solid shell under the next layer,
    // as plain slicing does, its loops would be spaced across the grown area, and one straddles that layer's edge.
    auto loop_points_under_layer_above = [](bool zaa_enabled) {
        Print print;
        Model model;
        slice_parts({ make_cone(cone_radius, cone_height) },
                    contour_config(zaa_enabled, "raise", { { "wall_generator", "arachne" }, { "only_one_wall_top", "1" },
                                                           { "top_surface_pattern", "concentric" }, { "top_surface_expansion", "0" } }),
                    print, model);
        size_t under = 0;
        for (const Layer *layer : print.objects().front()->layers()) {
            if (layer->upper_layer == nullptr)
                continue;
            // Under the layer above by more than a tenth of a millimetre.
            const ExPolygons covered = offset_ex(layer->upper_layer->lslices, -scaled<float>(0.1));
            for (const LayerRegion *region : layer->regions())
                for_each_path(region->fills, [&](const ExtrusionPath &path) {
                    if (path.role() == erTopSolidInfill)
                        for (const Point3 &p : path.polyline.points)
                            under += size_t(std::any_of(covered.begin(), covered.end(), [&p](const ExPolygon &expoly) {
                                return expoly.contains(Point(p.x(), p.y()));
                            }));
                });
        }
        return under;
    };
    const size_t plain  = loop_points_under_layer_above(false);
    const size_t raised = loop_points_under_layer_above(true);
    CAPTURE(plain, raised);
    CHECK(plain > 100);
    CHECK(raised == 0);
}

TEST_CASE("A dome's top band about a line wide prints whole, not in dashes", "[ContourZ]")
{
    // A dome's layers step out further towards its pole, so on one layer the band of top along the edge, inside the
    // one wall under the top surface, is about a line wide, and the mesh's unevenness makes it a little narrower or
    // wider along its length. Filled on its own, it would be shrunk by half a line from each side down to slivers.
    const double height = GENERATE(1.7, 2.5);
    Print        print;
    Model        model;
    slice_parts({ make_dome(43., height, 96, 48, 0.01) },
                contour_config(true, "raise", { { "wall_generator", "arachne" }, { "only_one_wall_top", "1" },
                                                { "top_surface_pattern", "concentric" }, { "top_surface_expansion", "0" } }),
                print, model);
    // What shows of each layer and no line covers, leaving out the small caps near the pole.
    double      bare = 0.;
    std::string where;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->upper_layer == nullptr || unscale<double>(unscale<double>(area(layer->upper_layer->lslices))) < 40.)
            continue;
        Polygons covered;
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntityCollection *collection : { &region->perimeters, &region->fills })
                for_each_path(*collection, [&covered](const ExtrusionPath &path) {
                    Polyline line;
                    for (const Point3 &p : path.polyline.points)
                        line.points.emplace_back(p.x(), p.y());
                    append(covered, offset(line, scaled<float>(0.5 * path.width + 0.02)));
                });
        const double layer_bare = unscale<double>(unscale<double>(area(
            opening_ex(diff_ex(diff_ex(layer->lslices, layer->upper_layer->lslices), covered), scaled<float>(0.03)))));
        if (layer_bare > 0.01)
            where += "layer " + std::to_string(layer->id()) + ": " + std::to_string(layer_bare) + " mm2; ";
        bare += layer_bare;
    }
    CAPTURE(height, where);
    CHECK(bare < 0.1);
}

TEST_CASE("A dome's top band leaves its inner walls whole where it widens for a short stretch", "[ContourZ]")
{
    // With one wall under the top surface, the band of top along each dome layer's edge is close to the minimum top
    // surface width inside the outer wall, and the mesh's unevenness takes it over that for short stretches. Taken
    // as top there, it would print as a small loop of top fill, with the rising inner walls bent around it.
    Print print;
    Model model;
    slice_parts({ make_dome(150., 3., 400, 150, 0.005) },
                contour_config(true, "raise", { { "layer_height", "0.08" }, { "wall_generator", "arachne" }, { "only_one_wall_top", "1" },
                                                { "wall_loops", "20" }, { "top_surface_pattern", "concentric" },
                                                { "top_surface_expansion", "0" }, { "min_width_top_surface", "100%" } }),
                print, model);
    // The pieces of top fill, leaving out the small caps near the pole.
    size_t      short_pieces = 0;
    size_t      pieces       = 0;
    std::string where;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (layer->upper_layer == nullptr || unscale<double>(unscale<double>(area(layer->upper_layer->lslices))) < 40.)
            continue;
        Polygons top_fill;
        for (const LayerRegion *region : layer->regions())
            for_each_path(region->fills, [&top_fill](const ExtrusionPath &path) {
                if (path.role() != erTopSolidInfill)
                    return;
                Polyline line;
                for (const Point3 &p : path.polyline.points)
                    line.points.emplace_back(p.x(), p.y());
                append(top_fill, offset(line, scaled<float>(0.5 * path.width + 0.02)));
            });
        for (const ExPolygon &piece : union_ex(top_fill)) {
            ++ pieces;
            // A loop of top fill around a stretch under a millimetre or two long, leaving out degenerate bits.
            if (const double length = unscale<double>(piece.contour.length()); length > 1. && length < 4.) {
                where += "layer " + std::to_string(layer->id()) + " length " + std::to_string(length) + "; ";
                ++ short_pieces;
            }
        }
    }
    CAPTURE(pieces, where);
    CHECK(pieces > 0);
    CHECK(short_pieces == 0);
}

TEST_CASE("A strip under two lines wide inside the outer wall keeps its inner wall where the layer above leaves a sliver", "[ContourZ]")
{
    // A ridge 1.3 mm wide whose top tilts across it and rises along it, so each layer's edge crosses it at a shallow
    // angle and leaves a sliver of top along one side of the strip inside the outer wall, a little over a line wide.
    // With one wall under the top surface, the sliver grown to hide the wall line takes the whole strip, where the fill
    // fits no loop of its own.
    const float width = 1.3f, length = 40.f, along = 0.08f / 5.f, across = along * 5.f / width * 0.5f;
    auto top_z = [&](float x, float y) { return 1.f + along * x - across * y; };
    indexed_triangle_set its;
    its.vertices = { { 0.f, 0.f, 0.f }, { length, 0.f, 0.f }, { length, width, 0.f }, { 0.f, width, 0.f },
                     { 0.f, 0.f, top_z(0.f, 0.f) }, { length, 0.f, top_z(length, 0.f) }, { length, width, top_z(length, width) },
                     { 0.f, width, top_z(0.f, width) } };
    its.indices  = { { 0, 2, 1 }, { 0, 3, 2 }, { 4, 5, 6 }, { 4, 6, 7 }, { 0, 1, 5 }, { 0, 5, 4 },
                     { 1, 2, 6 }, { 1, 6, 5 }, { 2, 3, 7 }, { 2, 7, 6 }, { 3, 0, 4 }, { 3, 4, 7 } };
    const TriangleMesh ridge(std::move(its));
    // What no line covers, by layer, from the layer where the top starts.
    auto bare_by_layer = [&ridge](bool only_one_wall_top) {
        Print print;
        Model model;
        slice_parts({ ridge },
                    contour_config(true, "raise", { { "layer_height", "0.08" }, { "wall_generator", "arachne" },
                                                    { "only_one_wall_top", only_one_wall_top ? "1" : "0" }, { "wall_loops", "20" },
                                                    { "top_surface_pattern", "concentric" }, { "top_surface_expansion", "0" },
                                                    { "gap_fill_target", "topbottom" }, { "min_width_top_surface", "100%" } }),
                    print, model);
        std::vector<double> bare;
        for (const Layer *layer : print.objects().front()->layers()) {
            if (layer->print_z < 0.95)
                continue;
            Polygons covered;
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntityCollection *collection : { &region->perimeters, &region->fills })
                    for_each_path(*collection, [&covered](const ExtrusionPath &path) {
                        Polyline line;
                        for (const Point3 &p : path.polyline.points)
                            line.points.emplace_back(p.x(), p.y());
                        append(covered, offset(line, scaled<float>(0.5 * path.width + 0.02)));
                    });
            bare.push_back(unscale<double>(unscale<double>(area(opening_ex(diff_ex(layer->lslices, covered), scaled<float>(0.03))))));
        }
        return bare;
    };
    const std::vector<double> all_walls = bare_by_layer(false);
    const std::vector<double> one_wall  = bare_by_layer(true);
    REQUIRE(all_walls.size() == one_wall.size());
    CHECK(all_walls.size() > 5);
    // Uncut, the inner wall leaves what all walls leave, the strip's corners and ends; cut, a fifth of a square
    // millimetre more on each layer.
    for (size_t i = 0; i < all_walls.size(); ++ i) {
        CAPTURE(i, all_walls[i], one_wall[i]);
        CHECK(one_wall[i] < all_walls[i] + 0.05);
    }
}

TEST_CASE("A lower full-rise share lets the inner walls just under the next layer's edge rise", "[ContourZ]")
{
    // On an 11 degree cone each layer steps out by half a millimetre, a little more than a line, so each
    // layer's inner wall lies mostly under the next layer and only a strip of it shows.
    auto inner_wall_rise = [](const std::string &share) {
        Print print;
        Model model;
        slice_parts({ make_cone(cone_radius, 4.) }, contour_config(true, "raise", { { "zaa_raise_full_share", share } }), print, model);
        double rise = 0.;
        for_each_contoured_point(print, [&rise](const Layer &, const ExtrusionPath &path, double dz) {
            CHECK(dz <= raise_height + EPSILON);
            if (path.role() == erPerimeter)
                rise += std::max(0., dz);
        });
        return rise;
    };
    const double faded = inner_wall_rise("50%");
    const double full  = inner_wall_rise("20%");
    CAPTURE(faded, full);
    CHECK(full > 1.5 * faded);
}

TEST_CASE("Raised and lowered lines declare their height to the G-code viewer", "[ContourZ]")
{
    Print print;
    Model model;
    slice_parts({ make_cone(cone_radius, cone_height) }, contour_config(true, "raise"), print, model);
    const std::string gcode = Test::gcode(print);
    // The tags' wording depends on the printer, which exporting the G-code set.
    const std::string height_tag = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Height);
    const std::string layer_tag  = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Layer_Change);
    const auto        layers     = print.objects().front()->layers();
    // Each extruding move's height is its layer's own plus how far its end sits above the layer's top.
    int    layer_id = -1;
    double declared = 0.;
    size_t checked  = 0;
    size_t raised   = 0;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string_view raw = line.raw();
        if (raw.rfind(layer_tag, 0) == 0)
            ++ layer_id;
        else if (raw.rfind(height_tag, 0) == 0)
            declared = std::stod(std::string(raw.substr(height_tag.size())));
        else if (line.extruding(self) && line.dist_XY(self) > 0. && layer_id > 0 &&
                 std::abs(line.new_Z(self) - layers[std::min(size_t(layer_id), layers.size() - 1)]->print_z) > 0.001) {
            // A move off its layer's top is a contoured one.
            REQUIRE(size_t(layer_id) < layers.size());
            const Layer &layer  = *layers[layer_id];
            const double height = layer.height + line.new_Z(self) - layer.print_z;
            CAPTURE(layer_id, line.new_Z(self), height, declared);
            CHECK_THAT(declared, Catch::Matchers::WithinAbs(height, 0.0105));
            ++ checked;
            if (height > layer.height + 0.02)
                ++ raised;
        }
    });
    CHECK(checked > 1000);
    CHECK(raised > 100);
}
