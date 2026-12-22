#include <catch2/catch_all.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/libslic3r.h"

#include "test_helpers.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;
using Catch::Matchers::WithinAbs;

namespace {

// Paints the top face of `volume` with filament 2 and its bottom face with filament 3.
void paint_top_and_bottom(ModelVolume &volume)
{
    const TriangleMesh  &mesh = volume.mesh();
    const BoundingBoxf3  bbox = mesh.bounding_box();
    TriangleSelector     selector(mesh);
    for (int i = 0; i < int(mesh.its.indices.size()); ++i) {
        bool top = true, bottom = true;
        for (int j = 0; j < 3; ++j) {
            const double z = mesh.its.vertices[mesh.its.indices[i][j]].z();
            top    = top && std::abs(z - bbox.max.z()) < EPSILON;
            bottom = bottom && std::abs(z - bbox.min.z()) < EPSILON;
        }
        if (top)
            selector.set_facet(i, EnforcerBlockerType::Extruder2);
        else if (bottom)
            selector.set_facet(i, EnforcerBlockerType::Extruder3);
    }
    REQUIRE(volume.mmu_segmentation_facets.set(selector));
}

constexpr double CUBE = 20.;

// Two-filament config with explicit wall widths and shells, so that the shell thickness is known:
// walls 0.42 + (wall_loops - 1) x 0.45, shells top/bottom_shell_layers x layer_height.
DynamicPrintConfig painted_cube_config(double depth, const std::vector<std::pair<std::string, std::string>> &extra = {}, int num_filaments = 2)
{
    DynamicPrintConfig config = multifilament_config(num_filaments, {
        { "layer_height", "0.2" }, { "initial_layer_print_height", "0.2" },
        { "wall_loops", "2" }, { "outer_wall_line_width", "0.42" }, { "inner_wall_line_width", "0.45" },
        { "top_shell_layers", "3" }, { "bottom_shell_layers", "3" }, { "top_shell_thickness", "0" }, { "bottom_shell_thickness", "0" },
        { "sparse_infill_density", "15%" }, { "enable_prime_tower", "0" },
        { "minimum_paint_depth", std::to_string(depth) } });
    for (const auto &[key, value] : extra)
        config.set_deserialize_strict(key, value);
    return config;
}

// A 20 mm cube whose facets with a normal close to `normal` are painted with filament 2.
void init_painted_cube(Print &print, Model &model, const DynamicPrintConfig &config, const Vec3f &normal)
{
    ModelObject *object = model.add_object();
    object->name        = "painted_cube";
    ModelVolume *volume = object->add_volume(make_cube(CUBE, CUBE, CUBE));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();

    const indexed_triangle_set &its = volume->mesh().its;
    TriangleSelector            selector(volume->mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx)
        if (its_face_normal(its, int(facet_idx)).dot(normal) > 0.99f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder2);
    REQUIRE(volume->mmu_segmentation_facets.set(selector));

    print.apply(model, config);
    print.set_status_silent();
}

const Layer *layer_at(const PrintObject &object, double print_z)
{
    for (const Layer *layer : object.layers())
        if (std::abs(layer->print_z - print_z) < 0.01)
            return layer;
    return nullptr;
}

// Slices of the layer printed with a filament, by default filament 2 (the painted filament).
ExPolygons painted_area(const Layer &layer, int filament = 2)
{
    ExPolygons out;
    for (const LayerRegion *region : layer.regions())
        if (region->region().config().outer_wall_filament_id.value == filament)
            for (const Surface &surface : region->slices.surfaces)
                out.emplace_back(surface.expolygon);
    return union_ex(out);
}

bool painted_at(const Layer &layer, const Point &pt)
{
    for (const ExPolygon &expoly : painted_area(layer))
        if (expoly.contains(pt))
            return true;
    return false;
}

// A sx x sy x sz box whose top is split into strips at the given x, so that a strip can be painted on its own.
TriangleMesh box_with_top_strips(float sx, float sy, float sz, const std::vector<float> &split_x)
{
    std::vector<float> xs{ 0.f };
    append(xs, split_x);
    xs.emplace_back(sx);
    const int            n = int(xs.size());
    indexed_triangle_set its;
    its.vertices = { { 0.f, 0.f, 0.f }, { sx, 0.f, 0.f }, { sx, sy, 0.f }, { 0.f, sy, 0.f } };
    for (float x : xs)
        its.vertices.emplace_back(x, 0.f, sz); // front of the top: 4 .. 4 + n - 1
    for (float x : xs)
        its.vertices.emplace_back(x, sy, sz);  // back of the top: 4 + n .. 4 + 2n - 1
    auto front = [](int i) { return 4 + i; };
    auto back  = [n](int i) { return 4 + n + i; };
    its.indices = { { 0, 3, 2 }, { 0, 2, 1 },                                    // bottom
                    { 0, front(0), back(0) }, { 0, back(0), 3 },                 // x = 0
                    { 1, 2, back(n - 1) }, { 1, back(n - 1), front(n - 1) } };   // x = sx
    for (int i = 0; i + 1 < n; ++i) {
        its.indices.emplace_back(front(i), front(i + 1), back(i + 1));          // top
        its.indices.emplace_back(front(i), back(i + 1), back(i));
    }
    for (int i = n - 1; i > 0; --i)
        its.indices.emplace_back(0, i == n - 1 ? 1 : front(i + 1), front(i));  // y = 0, fanned from vertex 0
    its.indices.emplace_back(0, front(1), front(0));
    for (int i = 0; i + 1 < n; ++i)
        its.indices.emplace_back(2, back(i), back(i + 1));                      // y = sy, fanned from vertex 2
    its.indices.emplace_back(2, 3, back(0));
    return TriangleMesh(its);
}

// Paints the facets of the top of a volume whose centroid lies between x0 and x1, measured from the volume's minimum x
// (add_volume centers the mesh).
void paint_top_strip(ModelVolume &volume, float x0, float x1, EnforcerBlockerType filament)
{
    const indexed_triangle_set &its   = volume.mesh().its;
    const float                 min_x = float(volume.mesh().bounding_box().min.x());
    TriangleSelector            selector(volume.mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx) {
        const stl_triangle_vertex_indices &facet    = its.indices[facet_idx];
        const float centroid = (its.vertices[facet(0)].x() + its.vertices[facet(1)].x() + its.vertices[facet(2)].x()) / 3.f - min_x;
        if (its_face_normal(its, int(facet_idx)).z() > 0.99f && centroid > x0 && centroid < x1)
            selector.set_facet(int(facet_idx), filament);
    }
    REQUIRE(volume.mmu_segmentation_facets.set(selector));
}

size_t layers_with_filament(const PrintObject &object, int filament_id)
{
    size_t count = 0;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            if (region->region().config().outer_wall_filament_id.value == filament_id && !region->slices.empty()) {
                ++count;
                break;
            }
    return count;
}

// The x range of the area printed with a filament, relative to the layer's own extents.
std::pair<double, double> x_range(const Layer &layer, int filament)
{
    const BoundingBox layer_bbox = get_extents(layer.lslices);
    const BoundingBox bbox       = get_extents(painted_area(layer, filament));
    return { unscaled(bbox.min.x() - layer_bbox.min.x()), unscaled(bbox.max.x() - layer_bbox.min.x()) };
}

bool warns_about_paint_depth(const Print &print)
{
    std::vector<StringObjectException> warnings;
    print.validate(&warnings);
    for (const StringObjectException &warning : warnings)
        if (warning.opt_key == "minimum_paint_depth")
            return true;
    return false;
}

} // namespace

TEST_CASE("Painted top and bottom surfaces color their paint penetration layers", "[MultiMaterialSegmentation]")
{
    // 0 follows the shell layers; other values apply as set, below or above the shell.
    const auto [top_penetration, bottom_penetration, expected_top, expected_bottom] =
        GENERATE(table<int, int, size_t, size_t>({{0, 0, 5, 4}, {2, 3, 2, 3}, {7, 6, 7, 6}}));
    CAPTURE(top_penetration, bottom_penetration);

    // A 4 mm cube at 0.2 mm layers has 20 layers, enough to keep the top and bottom bands apart.
    DynamicPrintConfig config = Test::multifilament_config(3, {
        {"layer_height", "0.2"},
        {"initial_layer_print_height", "0.2"},
        {"top_shell_layers", "5"},
        {"bottom_shell_layers", "4"},
        {"top_color_penetration_layers", std::to_string(top_penetration)},
        {"bottom_color_penetration_layers", std::to_string(bottom_penetration)},
        {"gcode_comments", "1"}, // Match init_print so the second apply changes only the model.
    });

    Print print;
    Model model;
    Test::init_print({TriangleMesh(its_make_cube(20, 20, 4))}, print, model, config);
    paint_top_and_bottom(*model.objects.front()->volumes.front());
    print.apply(model, config);

    REQUIRE(print.objects().size() == 1);
    PrintObject &object = *print.get_object(0);
    object.slice();
    REQUIRE(object.layers().size() == 20);

    CHECK(layers_with_filament(object, 2) == expected_top);
    CHECK(layers_with_filament(object, 3) == expected_bottom);
}

TEST_CASE("Minimum paint depth extends side paint near corners of unpainted faces", "[MultiMaterialSegmentation]")
{
    // The front face is painted. Without a minimum depth, the Voronoi split with the unpainted side
    // faces leaves a painted point at distance s from a corner only s deep. With a depth of 2 mm, a point
    // behind the front face is painted while its distance to the front face is less than 1.5 times its
    // distance to an unpainted side face (a paint depth bias of 1.5), so the band 1.9 mm deep is painted from
    // 1.9 / 1.5 = 1.27 mm beside the side faces on, and the side faces keep their own filament next to them.
    const double depth = GENERATE(0., 2.);
    Print        print;
    Model        model;
    init_painted_cube(print, model, painted_cube_config(depth, { { "minimum_paint_depth_bias", "1.5" } }), Vec3f(0.f, -1.f, 0.f));
    print.process();

    const Layer *layer = layer_at(*print.objects().front(), 10.);
    REQUIRE(layer != nullptr);
    const BoundingBox bbox = get_extents(layer->lslices);
    const coord_t     side = scaled<coord_t>(1.4);
    const Polygon     band({ { bbox.min.x() + side, bbox.min.y() + scaled<coord_t>(0.1) }, { bbox.max.x() - side, bbox.min.y() + scaled<coord_t>(0.1) },
                             { bbox.max.x() - side, bbox.min.y() + scaled<coord_t>(1.9) }, { bbox.min.x() + side, bbox.min.y() + scaled<coord_t>(1.9) } });
    const double      unpainted_mm2 = area(diff_ex(ExPolygon(band), painted_area(*layer))) * SCALING_FACTOR * SCALING_FACTOR;
    // 0.1 to 0.5 mm from the left side face and 1 to 1.9 mm behind the front face: nearer to the unpainted side face.
    const Polygon     beside_side({ { bbox.min.x() + scaled<coord_t>(0.1), bbox.min.y() + scaled<coord_t>(1.) }, { bbox.min.x() + scaled<coord_t>(0.5), bbox.min.y() + scaled<coord_t>(1.) },
                                    { bbox.min.x() + scaled<coord_t>(0.5), bbox.min.y() + scaled<coord_t>(1.9) }, { bbox.min.x() + scaled<coord_t>(0.1), bbox.min.y() + scaled<coord_t>(1.9) } });
    const double      painted_beside_side_mm2 = area(intersection_ex(ExPolygon(beside_side), painted_area(*layer))) * SCALING_FACTOR * SCALING_FACTOR;

    DYNAMIC_SECTION("minimum_paint_depth " << depth)
    {
        if (depth > 0.)
            CHECK(unpainted_mm2 < 0.02);
        else
            // Two corner triangles of the band, (1.9 - 1.4)^2 / 2 each, belong to the side faces.
            CHECK(unpainted_mm2 > 0.15);
        CHECK(painted_beside_side_mm2 < 0.02);
    }
}

TEST_CASE("Minimum paint depth projects a painted top below the top shell", "[MultiMaterialSegmentation]")
{
    // 3 top shell layers of 0.2 mm project a painted top of the cube (print_z 20) down to print_z 19.6.
    // A depth of 1.0 mm projects it down to print_z 19.2, whose layer ends 1.0 mm below the top.
    const double depth = GENERATE(0., 1.);
    Print        print;
    Model        model;
    init_painted_cube(print, model, painted_cube_config(depth), Vec3f(0.f, 0.f, 1.f));
    print.process();

    const PrintObject &object = *print.objects().front();
    const Layer       *top    = layer_at(object, CUBE);
    REQUIRE(top != nullptr);
    const Point centre = get_extents(top->lslices).center();

    DYNAMIC_SECTION("minimum_paint_depth " << depth)
    {
        for (double print_z : { 20.0, 19.8, 19.6 }) {
            const Layer *layer = layer_at(object, print_z);
            REQUIRE(layer != nullptr);
            CHECK(painted_at(*layer, centre));
        }
        const Layer *deep = layer_at(object, 19.2);
        REQUIRE(deep != nullptr);
        CHECK(painted_at(*deep, centre) == (depth > 0.));
        const Layer *below = layer_at(object, 18.8);
        REQUIRE(below != nullptr);
        CHECK_FALSE(painted_at(*below, centre));
    }
}

TEST_CASE("Paint on a flat top reaches straight down beside the unpainted rest of the top", "[MultiMaterialSegmentation]")
{
    // A strip x 9..11 of the cube's top (at z 20) is painted. With a depth of 1 mm, it reaches below the 3 top shell layers
    // of 0.2 mm, down to the layer at print_z 19.2; there the painted strip and the unpainted rest of the top, 0.7 mm above
    // it, reach the layer at the same growth step, and their common edge decides, not the step.
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "strip_on_top";
    ModelVolume *volume = object->add_volume(box_with_top_strips(float(CUBE), float(CUBE), float(CUBE), { 9.f, 11.f }));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    paint_top_strip(*volume, 9.f, 11.f, EnforcerBlockerType::Extruder2);
    print.apply(model, painted_cube_config(1.0));
    print.set_status_silent();
    print.process();

    const Layer *layer = layer_at(*print.objects().front(), 19.4);
    REQUIRE(layer != nullptr);
    REQUIRE_FALSE(painted_area(*layer).empty());
    const auto [x0, x1] = x_range(*layer, 2);
    CHECK_THAT(x0, WithinAbs(9., 0.1));
    CHECK_THAT(x1, WithinAbs(11., 0.1));
}

TEST_CASE("Behind a part whose surface counts as painted, the part it covers keeps its own colors", "[MultiMaterialSegmentation]")
{
    // A water part (filament 2) covers the cube's top at x 10..20, z 19.9..20.5, sunk 0.1 mm into it. A strip x 14..15 of
    // the cube's top, under the water, is painted with filament 3. With a depth of 1 mm, the water reaches down to 19.5;
    // behind it, the strip reaches straight down from the cube's surface, to 19.0, and the cube keeps its own filament
    // beside it.
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "cube_under_water";
    ModelVolume *cube   = object->add_volume(box_with_top_strips(float(CUBE), float(CUBE), float(CUBE), { 14.f, 15.f }));
    TriangleMesh water  = make_cube(10., CUBE, 0.6);
    water.translate(10.f, 0.f, float(CUBE - 0.1));
    ModelVolume *water_volume = object->add_volume(std::move(water));
    water_volume->config.set("extruder", 2);
    water_volume->config.set("paint_depth_part_surface", true);
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    paint_top_strip(*cube, 14.f, 15.f, EnforcerBlockerType::Extruder3);
    print.apply(model, painted_cube_config(1.0, {}, 3));
    print.set_status_silent();
    print.process();

    const PrintObject &print_object = *print.objects().front();
    const Layer       *in_reach     = layer_at(print_object, 19.8);
    const Layer       *behind       = layer_at(print_object, 19.2);
    REQUIRE(in_reach != nullptr);
    REQUIRE(behind != nullptr);
    // Within the water's depth, below the water, the water's filament (near the water's edge, the cube's own top beside it
    // is nearer).
    CHECK(painted_area(*in_reach, 3).empty());
    const BoundingBox in_reach_bbox = get_extents(in_reach->lslices);
    CHECK(painted_at(*in_reach, in_reach_bbox.min + Point(scaled<coord_t>(15.), scaled<coord_t>(10.))));
    CHECK(painted_at(*in_reach, in_reach_bbox.min + Point(scaled<coord_t>(11.), scaled<coord_t>(10.))));
    // Behind it, the strip, and nothing of the water.
    CHECK(painted_area(*behind, 2).empty());
    REQUIRE_FALSE(painted_area(*behind, 3).empty());
    const auto [x0, x1] = x_range(*behind, 3);
    CHECK_THAT(x0, WithinAbs(14., 0.1));
    CHECK_THAT(x1, WithinAbs(15., 0.1));
}

TEST_CASE("A project override of one filament's paint depth replaces the object's depth for that filament", "[MultiMaterialSegmentation]")
{
    // The object asks for 1 mm below the painted top; the project overrides filament 2 to 0.4 mm. 3 top shell
    // layers of 0.2 mm still paint the top down to print_z 19.6, but no longer down to 19.2.
    Print              print;
    Model              model;
    DynamicPrintConfig config = painted_cube_config(1.0);
    config.set_key_value("filament_minimum_paint_depth", new ConfigOptionFloats({ -1., 0.4 }));
    init_painted_cube(print, model, config, Vec3f(0.f, 0.f, 1.f));
    print.process();

    const PrintObject &object = *print.objects().front();
    const Layer       *top    = layer_at(object, CUBE);
    REQUIRE(top != nullptr);
    const Point  centre  = get_extents(top->lslices).center();
    const Layer *shell   = layer_at(object, 19.6);
    const Layer *deep    = layer_at(object, 19.2);
    REQUIRE(shell != nullptr);
    REQUIRE(deep != nullptr);
    CHECK(painted_at(*shell, centre));
    CHECK_FALSE(painted_at(*deep, centre));
}

TEST_CASE("A part whose surface counts as painted is printed even where it is thinner than a layer", "[MultiMaterialSegmentation]")
{
    // A 10 x 10 x 0.05 mm "water" part in filament 2 lies in the top layer of the 20 mm cube (19.8 to 20.0), flush
    // with its top. The layer is cut at 19.9, below the water, so without the option the water is not printed at
    // all. Counting its surface as painted, with a minimum paint depth of 0.15 mm, gives the top layer its filament.
    const bool counts_as_paint = GENERATE(false, true);
    Print      print;
    Model      model;
    ModelObject *object = model.add_object();
    object->name        = "cube_with_water";
    object->add_volume(make_cube(CUBE, CUBE, CUBE));
    TriangleMesh water = make_cube(10., 10., 0.05);
    water.translate(5.f, 5.f, float(CUBE - 0.05));
    ModelVolume *water_volume = object->add_volume(std::move(water));
    water_volume->config.set("extruder", 2);
    water_volume->config.set("paint_depth_part_surface", counts_as_paint);
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    print.apply(model, painted_cube_config(0.15));
    print.set_status_silent();
    print.process();

    const Layer *top = layer_at(*print.objects().front(), CUBE);
    REQUIRE(top != nullptr);
    DYNAMIC_SECTION("paint_depth_part_surface " << counts_as_paint)
    {
        CHECK(painted_at(*top, get_extents(top->lslices).center()) == counts_as_paint);
    }
}

TEST_CASE("Turning on a part's surface counting as painted in an existing print regenerates its painted regions", "[MultiMaterialSegmentation]")
{
    // As in the GUI: the print is sliced, then the option is turned on for the water part and the same print is
    // applied and sliced again. The option adds the water's filament to the painting extruders without any change
    // to the paint data; the painted regions must be regenerated for it (slicing used to crash here).
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "cube_with_water";
    object->add_volume(make_cube(CUBE, CUBE, CUBE));
    TriangleMesh water = make_cube(10., 10., 0.05);
    water.translate(5.f, 5.f, float(CUBE - 0.05));
    ModelVolume *water_volume = object->add_volume(std::move(water));
    water_volume->config.set("extruder", 2);
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    const DynamicPrintConfig config = painted_cube_config(0.15);
    print.apply(model, config);
    print.set_status_silent();
    print.process();
    {
        const Layer *top = layer_at(*print.objects().front(), CUBE);
        REQUIRE(top != nullptr);
        CHECK_FALSE(painted_at(*top, get_extents(top->lslices).center()));
    }

    water_volume->config.set("paint_depth_part_surface", true);
    print.apply(model, config);
    print.process();
    const Layer *top = layer_at(*print.objects().front(), CUBE);
    REQUIRE(top != nullptr);
    CHECK(painted_at(*top, get_extents(top->lslices).center()));
}

TEST_CASE("Keeping paint within its part stops paint at the boundary of the painted part", "[MultiMaterialSegmentation]")
{
    // Part A, a 1 mm plate at x 0..1 in filament 1, is painted with filament 3 on its outer face x = 0. Part B, the
    // block x 1..20 behind it, is in filament 2. The segmentation splits the union of both, so without the option
    // filament 3 reaches past A into B: 1.4 mm into it without a minimum depth, 0.5 mm with a depth of 1.5 mm.
    // With the option, B keeps its own filament from the boundary on, and A is still painted.
    const double depth            = GENERATE(0., 1.5);
    const bool   keep_within_part = GENERATE(false, true);
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "plate_on_block";
    ModelVolume *plate  = object->add_volume(make_cube(1., 20., 10.));
    TriangleMesh block  = make_cube(19., 20., 10.);
    block.translate(1.f, 0.f, 0.f);
    object->add_volume(std::move(block))->config.set("extruder", 2);
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    const indexed_triangle_set &its = plate->mesh().its;
    TriangleSelector            selector(plate->mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx)
        if (its_face_normal(its, int(facet_idx)).x() < -0.99f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder3);
    REQUIRE(plate->mmu_segmentation_facets.set(selector));
    print.apply(model, painted_cube_config(depth, { { "paint_keep_within_part", keep_within_part ? "1" : "0" } }, 3));
    print.set_status_silent();
    print.process();

    const Layer *layer = layer_at(*print.objects().front(), 5.);
    REQUIRE(layer != nullptr);
    const BoundingBox bbox = get_extents(layer->lslices);
    auto strip_mm2 = [&](double x0, double x1, int filament) {
        const Polygon strip({ { bbox.min.x() + scaled<coord_t>(x0), bbox.min.y() + scaled<coord_t>(2.) }, { bbox.min.x() + scaled<coord_t>(x1), bbox.min.y() + scaled<coord_t>(2.) },
                              { bbox.min.x() + scaled<coord_t>(x1), bbox.max.y() - scaled<coord_t>(2.) }, { bbox.min.x() + scaled<coord_t>(x0), bbox.max.y() - scaled<coord_t>(2.) } });
        return area(intersection_ex(ExPolygon(strip), painted_area(*layer, filament))) * SCALING_FACTOR * SCALING_FACTOR;
    };

    DYNAMIC_SECTION("minimum_paint_depth " << depth << ", paint_keep_within_part " << keep_within_part)
    {
        // Within A, 16 mm long, and 0.1 to 0.4 mm into B.
        CHECK(strip_mm2(0.1, 0.9, 3) > 0.7 * 16.);
        if (keep_within_part) {
            CHECK(strip_mm2(1.05, 3., 3) < 0.02);
            CHECK(strip_mm2(1.05, 3., 2) > 0.95 * 1.95 * 16.);
        } else
            CHECK(strip_mm2(1.1, 1.4, 3) > 0.9 * 0.3 * 16.);
    }
}

TEST_CASE("Whether a part's surface counts as painted comes from the part, else its object, else the print", "[MultiMaterialSegmentation]")
{
    Model        model;
    ModelObject *object = model.add_object();
    ModelVolume *volume = object->add_volume(make_cube(10., 10., 10.));
    PrintRegionConfig print_default;
    CHECK_FALSE(volume_surface_counts_as_paint(*volume, print_default));
    print_default.paint_depth_part_surface.value = true;
    CHECK(volume_surface_counts_as_paint(*volume, print_default));
    object->config.set("paint_depth_part_surface", false);
    CHECK_FALSE(volume_surface_counts_as_paint(*volume, print_default));
    volume->config.set("paint_depth_part_surface", true);
    CHECK(volume_surface_counts_as_paint(*volume, print_default));
}

TEST_CASE("Paint depth warning fires only beyond the thinnest outer shell", "[MultiMaterialSegmentation]")
{
    struct Case
    {
        const char *description;
        double      depth;
        std::vector<std::pair<std::string, std::string>> extra;
        bool        warns;
    };
    // Walls: 0.42 + 0.45 = 0.87. Shells: 3 x 0.2 = 0.6, unless set otherwise.
    const std::vector<Case> cases = {
        { "disabled", 0., {}, false },
        { "within the shells", 0.6, {}, false },
        { "beyond the 0.6 mm shells", 0.7, {}, true },
        { "shell thickness raises both shells to 1.2, walls 0.87 are thinnest", 0.85,
          { { "top_shell_thickness", "1.2" }, { "bottom_shell_thickness", "1.2" } }, false },
        { "beyond the 0.87 mm walls", 0.9, { { "top_shell_thickness", "1.2" }, { "bottom_shell_thickness", "1.2" } }, true },
        { "no top shell at all", 0.1, { { "top_shell_layers", "0" }, { "top_shell_thickness", "1.2" } }, true },
        { "one wall loop is 0.42", 0.5, { { "wall_loops", "1" }, { "top_shell_layers", "5" }, { "bottom_shell_layers", "5" } }, true },
    };
    for (const Case &c : cases) {
        DYNAMIC_SECTION(c.description)
        {
            Print print;
            Model model;
            init_painted_cube(print, model, painted_cube_config(c.depth, c.extra), Vec3f(0.f, -1.f, 0.f));
            CHECK(warns_about_paint_depth(print) == c.warns);
        }
    }
}

TEST_CASE("Outer shell thickness uses the smallest layer height and the shell thickness options", "[MultiMaterialSegmentation]")
{
    PrintRegionConfig region;
    PrintObjectConfig object;
    PrintConfig       print;
    print.nozzle_diameter.values = { 0.4 };
    region.outer_wall_line_width.value   = 0.42;
    region.outer_wall_line_width.percent = false;
    region.inner_wall_line_width.value   = 0.45;
    region.inner_wall_line_width.percent = false;
    region.wall_loops.value              = 3;
    region.top_shell_layers.value        = 5;
    region.bottom_shell_layers.value     = 4;
    region.top_shell_thickness.value     = 0.;
    region.bottom_shell_thickness.value  = 0.;

    // Walls 0.42 + 2 x 0.45 = 1.32; at 0.2 mm layers the 4 bottom layers (0.8) are thinnest.
    CHECK_THAT(min_outer_shell_thickness(region, object, print, 0.2), WithinAbs(0.8, 1e-9));
    // With variable layer height the thinnest layer counts: 4 x 0.08.
    CHECK_THAT(min_outer_shell_thickness(region, object, print, 0.08), WithinAbs(0.32, 1e-9));
    // bottom_shell_thickness adds layers to a thin bottom shell; then the 5 top layers (1.0) are thinnest.
    region.bottom_shell_thickness.value = 1.5;
    CHECK_THAT(min_outer_shell_thickness(region, object, print, 0.2), WithinAbs(1.0, 1e-9));
    // Without top layers there is no top shell, whatever top_shell_thickness says.
    region.top_shell_layers.value    = 0;
    region.top_shell_thickness.value = 2.;
    CHECK_THAT(min_outer_shell_thickness(region, object, print, 0.2), WithinAbs(0., 1e-9));
}

TEST_CASE("Unprintable color areas go to one filament where paint cuts a printable peak into specks", "[MultiMaterialSegmentation]")
{
    // A 0.3 x 0.3 mm pillar on a 5 x 5 x 1 mm base. Its sides facing +x and -y are painted with filament 2, -x with
    // filament 3, and +y keeps the object's filament 1, so every layer of the pillar is cut into four wedges of about
    // 0.0225 mm2: each too small for the Arachne wall generator (a quarter of the outer wall spacing squared, about
    // 0.04 mm2), the 0.09 mm2 whole not. The modes pick filament 2 (the largest area, two wedges), 1 or 3.
    const auto [mode, expected] = GENERATE(table<std::string, int>(
        { { "off", 0 }, { "largest_area", 2 }, { "filament_order", 1 }, { "reverse_filament_order", 3 } }));
    CAPTURE(mode);

    DynamicPrintConfig config = Test::multifilament_config(3, {
        { "layer_height", "0.2" },
        { "initial_layer_print_height", "0.2" },
        { "nozzle_diameter", "0.4,0.4,0.4" },
        { "wall_generator", "arachne" },
        { "enable_prime_tower", "0" },
        { "paint_unprintable_areas", mode },
    });
    TriangleMesh mesh   = make_cube(5., 5., 1.);
    TriangleMesh pillar = make_cube(0.3, 0.3, 1.1);
    pillar.translate(2.35f, 2.35f, 0.9f);
    mesh.merge(pillar);

    Print print;
    Model model;
    Test::init_print({ mesh }, print, model, config);
    ModelVolume                &volume = *model.objects.front()->volumes.front();
    const indexed_triangle_set &its    = volume.mesh().its;
    const float                 min_z  = float(volume.mesh().bounding_box().min.z());
    TriangleSelector            selector(volume.mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx) {
        const stl_triangle_vertex_indices &facet = its.indices[facet_idx];
        if ((its.vertices[facet(0)].z() + its.vertices[facet(1)].z() + its.vertices[facet(2)].z()) / 3.f - min_z < 1.05f)
            continue; // The base.
        const Vec3f normal = its_face_normal(its, int(facet_idx));
        if (normal.x() > 0.99f || normal.y() < -0.99f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder2);
        else if (normal.x() < -0.99f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder3);
    }
    REQUIRE(volume.mmu_segmentation_facets.set(selector));
    print.apply(model, config);
    print.process();

    const Layer *layer = layer_at(*print.objects().front(), 1.6);
    REQUIRE(layer != nullptr);
    size_t perimeters = 0;
    for (const LayerRegion *region : layer->regions())
        perimeters += region->perimeters.entities.size();
    if (expected == 0) {
        // The premise: the paint cuts the pillar into areas of all three filaments, and none of them prints.
        for (int filament = 1; filament <= 3; ++filament) {
            INFO("filament " << filament);
            CHECK(!painted_area(*layer, filament).empty());
        }
        CHECK(perimeters == 0);
    } else {
        CHECK_THAT(area(painted_area(*layer, expected)) * SCALING_FACTOR * SCALING_FACTOR, WithinAbs(0.09, 0.01));
        CHECK(perimeters > 0);
    }
}

TEST_CASE("Unprintable color areas cross into a neighbouring part only when allowed", "[MultiMaterialSegmentation]")
{
    // Part A, a 4 x 4 x 2 mm block in filament 1, painted with filament 3 on its face x = 0. Part B, a 0.12 x 0.25 mm
    // sliver in filament 2 against its face x = 4: too small for the Arachne wall generator, so it prints nothing.
    // Its only printing neighbour is A's filament 1, which part B may not take with paint_keep_within_part, unless
    // paint_unprintable_areas_cross_parts lets it go to A.
    const bool cross_parts = GENERATE(false, true);
    CAPTURE(cross_parts);
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "sliver_on_block";
    ModelVolume *block  = object->add_volume(make_cube(4., 4., 2.));
    TriangleMesh sliver = make_cube(0.12, 0.25, 2.);
    sliver.translate(4.f, 1.875f, 0.f);
    object->add_volume(std::move(sliver))->config.set("extruder", 2);
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    const indexed_triangle_set &its = block->mesh().its;
    TriangleSelector            selector(block->mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx)
        if (its_face_normal(its, int(facet_idx)).x() < -0.99f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder3);
    REQUIRE(block->mmu_segmentation_facets.set(selector));
    print.apply(model, painted_cube_config(0., { { "wall_generator", "arachne" },
                                                 { "paint_keep_within_part", "1" },
                                                 { "paint_unprintable_areas", "largest_area" },
                                                 { "paint_unprintable_areas_cross_parts", cross_parts ? "1" : "0" } }, 3));
    print.set_status_silent();
    print.process();

    const Layer *layer = layer_at(*print.objects().front(), 1.);
    REQUIRE(layer != nullptr);
    const double sliver_mm2 = area(painted_area(*layer, 2)) * SCALING_FACTOR * SCALING_FACTOR;
    if (cross_parts) {
        CHECK(sliver_mm2 < 0.001);
        CHECK_THAT(area(painted_area(*layer, 1)) * SCALING_FACTOR * SCALING_FACTOR + area(painted_area(*layer, 3)) * SCALING_FACTOR * SCALING_FACTOR,
                   WithinAbs(16.03, 0.01));
    } else
        CHECK_THAT(sliver_mm2, WithinAbs(0.03, 0.005));
}
