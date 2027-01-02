#include <catch2/catch_all.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/GCode/ToolOrdering.hpp"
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

// A 20 mm cube whose facets with a normal close to `normal` are painted, by default with filament 2.
void init_painted_cube(Print &print, Model &model, const DynamicPrintConfig &config, const Vec3f &normal,
                       EnforcerBlockerType filament = EnforcerBlockerType::Extruder2)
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
            selector.set_facet(int(facet_idx), filament);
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

TEST_CASE("A mixed slot of one filament paints with its own depth and prints with that filament", "[MultiMaterialSegmentation][MixedFilament]")
{
    // Filament 3 is a mixed slot of filament 2 alone, with a project depth of 0.4 mm; the object asks for 1 mm.
    // The top painted with filament 3 reaches down to print_z 19.6 but not to 19.2, as with a physical filament's
    // override, and the slot prints with filament 2: a thin skin of filament 2 where filament 2 itself paints 1 mm.
    Print              print;
    Model              model;
    DynamicPrintConfig config = painted_cube_config(1.0, { { "filament_is_mixed", "0,0,1" },
                                                           { "filament_mixed_components", ";;2" },
                                                           { "filament_mixed_sublayer_ratios", ";;1" },
                                                           { "filament_mixed_gradient", "0,0,0" },
                                                           { "filament_mixed_gradient_range", ";;" },
                                                           { "filament_mixed_gradient_curve", ";;" },
                                                           { "filament_mixed_gradient_per_part", "0,0,0" } }, 3);
    config.set_key_value("filament_minimum_paint_depth", new ConfigOptionFloats({ -1., -1., 0.4 }));
    init_painted_cube(print, model, config, Vec3f(0.f, 0.f, 1.f), EnforcerBlockerType::Extruder3);
    print.process();

    const PrintObject &object = *print.objects().front();
    const Layer       *top    = layer_at(object, CUBE);
    REQUIRE(top != nullptr);
    const Point  centre = get_extents(top->lslices).center();
    const Layer *shell  = layer_at(object, 19.6);
    const Layer *deep   = layer_at(object, 19.2);
    REQUIRE(shell != nullptr);
    REQUIRE(deep != nullptr);
    CHECK_FALSE(painted_area(*shell, 3).empty());
    CHECK(painted_area(*deep, 3).empty());

    // The slot resolves to filament 2 (0-based 1) on the layers it paints.
    size_t resolved = 0;
    for (const LayerTools &lt : const_cast<ToolOrdering &>(print.tool_ordering()).layer_tools())
        if (auto it = lt.mixed_filament_resolution.find(2); it != lt.mixed_filament_resolution.end()) {
            CHECK(it->second == 1u);
            ++resolved;
        }
    CHECK(resolved > 0);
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

TEST_CASE("An unprintable speck of one part in a hole of another goes to it across the meshes' gap", "[MultiMaterialSegmentation]")
{
    // A 4 x 4 x 2 mm frame in filament 2 around a hole a little larger than a 0.2 x 0.2 mm pin of filament 1 standing in
    // it, as the tip of a submerged peak stands in a layer of the water over it: the two parts' slices are `gap` apart.
    // The pin is too small for the Arachne wall generator and prints nothing; it goes to the frame's filament, which
    // takes the gap with it, so that the frame prints as one area with no hole to wall around.
    const double gap = GENERATE(0.002, 0.02);
    CAPTURE(gap);
    const float  lo = float(1.9 - gap), hi = float(2.1 + gap);
    TriangleMesh frame;
    for (const auto &[x0, y0, x1, y1] : { std::array<float, 4>{ 0.f, 0.f, lo, 4.f }, std::array<float, 4>{ hi, 0.f, 4.f, 4.f },
                                          std::array<float, 4>{ lo, 0.f, hi, lo }, std::array<float, 4>{ lo, hi, hi, 4.f } }) {
        TriangleMesh piece = make_cube(x1 - x0, y1 - y0, 2.);
        piece.translate(x0, y0, 0.f);
        frame.merge(piece);
    }
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "pin_in_frame";
    ModelVolume *water  = object->add_volume(std::move(frame));
    water->config.set("extruder", 2);
    TriangleMesh pin = make_cube(0.2, 0.2, 2.);
    pin.translate(1.9f, 1.9f, 0.f);
    object->add_volume(std::move(pin));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    // Paint on the frame's face x = 0, so that the object is segmented.
    const indexed_triangle_set &its   = water->mesh().its;
    const float                 min_x = float(water->mesh().bounding_box().min.x());
    TriangleSelector            selector(water->mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx)
        if (its_face_normal(its, int(facet_idx)).x() < -0.99f && std::abs(its.vertices[its.indices[facet_idx][0]].x() - min_x) < EPSILON)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder3);
    REQUIRE(water->mmu_segmentation_facets.set(selector));
    print.apply(model, painted_cube_config(0., { { "wall_generator", "arachne" },
                                                 { "paint_keep_within_part", "1" },
                                                 { "paint_unprintable_areas", "reverse_filament_order" },
                                                 { "paint_unprintable_areas_cross_parts", "1" } }, 3));
    print.set_status_silent();
    print.process();

    const Layer *layer = layer_at(*print.objects().front(), 1.);
    REQUIRE(layer != nullptr);
    CHECK(area(painted_area(*layer, 1)) * SCALING_FACTOR * SCALING_FACTOR < 0.001);
    // The frame's filament and its paint on the face x = 0.
    const ExPolygons frame_area = union_ex(painted_area(*layer, 2), painted_area(*layer, 3));
    CHECK_THAT(area(frame_area) * SCALING_FACTOR * SCALING_FACTOR, WithinAbs(16., 0.05));
    size_t holes = 0;
    for (const ExPolygon &expoly : frame_area)
        holes += expoly.holes.size();
    CHECK(holes == 0);
}

TEST_CASE("An unprintable speck of one part just outside another keeps its filament across the meshes' gap", "[MultiMaterialSegmentation]")
{
    // A 4 x 4 x 2 mm block in filament 2 with a 0.2 x 0.2 mm pin of filament 1 standing `gap` off its face x = 4, as a
    // peak of land just above the water stands beside a shore. The pin is too small for the Arachne wall generator and
    // prints nothing, but it is no tip in a hole of the block: it keeps its filament.
    const double gap = GENERATE(0.002, 0.02);
    CAPTURE(gap);
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "pin_beside_block";
    ModelVolume *water  = object->add_volume(make_cube(4., 4., 2.));
    water->config.set("extruder", 2);
    TriangleMesh pin = make_cube(0.2, 0.2, 2.);
    pin.translate(float(4. + gap), 1.9f, 0.f);
    object->add_volume(std::move(pin));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    // Paint on the block's face x = 0, so that the object is segmented.
    const indexed_triangle_set &its = water->mesh().its;
    TriangleSelector            selector(water->mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx)
        if (its_face_normal(its, int(facet_idx)).x() < -0.99f)
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder3);
    REQUIRE(water->mmu_segmentation_facets.set(selector));
    print.apply(model, painted_cube_config(0., { { "wall_generator", "arachne" },
                                                 { "paint_keep_within_part", "1" },
                                                 { "paint_unprintable_areas", "reverse_filament_order" },
                                                 { "paint_unprintable_areas_cross_parts", "1" } }, 3));
    print.set_status_silent();
    print.process();

    const Layer *layer = layer_at(*print.objects().front(), 1.);
    REQUIRE(layer != nullptr);
    CHECK_THAT(area(painted_area(*layer, 1)) * SCALING_FACTOR * SCALING_FACTOR, WithinAbs(0.04, 0.005));
    // The block's filament and its paint on the face x = 0 keep the block, and no more.
    CHECK_THAT(area(union_ex(painted_area(*layer, 2), painted_area(*layer, 3))) * SCALING_FACTOR * SCALING_FACTOR, WithinAbs(16., 0.05));
}

namespace {

// A part of filament 2 below the block of block_on_water, over y0 .. y1, with settings of its own.
struct Water
{
    double                                           y0, y1;
    std::vector<std::pair<std::string, std::string>> config;
};

// A 10 x 10 x 3 mm block in filament 1 at x 0 .. 10, z 1 .. 4, standing on 4 x (y1 - y0) x 1 mm parts of filament 2
// at x 8 .. 12, z 0 .. 1. The block's side x = 10 is painted with filament 2 and, with paint_far_side, its side
// x = 0 too. With a paint depth of 1 mm, that paint is a strip x 9 .. 10 over the block's height, whose lowest layer
// lies on the parts below: the strip is connected to them across layers only.
ModelObject *block_on_water(Model &model, const std::vector<Water> &waters, bool paint_far_side = false)
{
    ModelObject *object     = model.add_object();
    object->name            = "block_on_water";
    TriangleMesh block_mesh = make_cube(10., 10., 3.);
    block_mesh.translate(0.f, 0.f, 1.f);
    ModelVolume *block = object->add_volume(std::move(block_mesh));
    for (const Water &water : waters) {
        TriangleMesh mesh = make_cube(4., water.y1 - water.y0, 1.);
        mesh.translate(8.f, float(water.y0), 0.f);
        ModelVolume       *volume = object->add_volume(std::move(mesh));
        DynamicPrintConfig config;
        config.set_deserialize_strict("extruder", "2");
        for (const auto &[key, value] : water.config)
            config.set_deserialize_strict(key, value);
        volume->config.apply(config);
    }
    const indexed_triangle_set &its = block->mesh().its;
    TriangleSelector            selector(block->mesh());
    for (size_t facet_idx = 0; facet_idx < its.indices.size(); ++facet_idx) {
        const float nx = its_face_normal(its, int(facet_idx)).x();
        if (nx > 0.99f || (paint_far_side && nx < -0.99f))
            selector.set_facet(int(facet_idx), EnforcerBlockerType::Extruder2);
    }
    REQUIRE(block->mmu_segmentation_facets.set(selector));
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    return object;
}

// Area in mm2 of the filament's slices at x0 .. x1 from the layer's minimum x, in the regions that `pick` accepts.
double area_where(const Layer &layer, int filament, double x0, double x1, const std::function<bool(const PrintRegionConfig &)> &pick)
{
    const BoundingBox bbox = get_extents(layer.lslices);
    const Polygon     box({ { bbox.min.x() + scaled<coord_t>(x0), bbox.min.y() - scaled<coord_t>(1.) },
                            { bbox.min.x() + scaled<coord_t>(x1), bbox.min.y() - scaled<coord_t>(1.) },
                            { bbox.min.x() + scaled<coord_t>(x1), bbox.max.y() + scaled<coord_t>(1.) },
                            { bbox.min.x() + scaled<coord_t>(x0), bbox.max.y() + scaled<coord_t>(1.) } });
    ExPolygons        picked;
    for (const LayerRegion *region : layer.regions())
        if (region->region().config().outer_wall_filament_id.value == filament && pick(region->region().config()))
            for (const Surface &surface : region->slices.surfaces)
                picked.emplace_back(surface.expolygon);
    return area(intersection_ex(union_ex(picked), ExPolygon(box))) * SCALING_FACTOR * SCALING_FACTOR;
}

auto with_wall_loops(int loops)
{
    return [loops](const PrintRegionConfig &config) { return config.wall_loops.value == loops; };
}

auto with_wall_loops_and_density(int loops, double density)
{
    return [loops, density](const PrintRegionConfig &config) {
        return config.wall_loops.value == loops && std::abs(config.sparse_infill_density.value - density) < 0.5;
    };
}

const PrintObject &slice_take_over(Print &print, Model &model, bool take_over, const std::vector<std::pair<std::string, std::string>> &extra = {})
{
    std::vector<std::pair<std::string, std::string>> config = { { "paint_parts_take_over", take_over ? "1" : "0" } };
    append(config, extra);
    print.apply(model, painted_cube_config(1., config));
    print.set_status_silent();
    print.process();
    return *print.objects().front();
}

} // namespace

TEST_CASE("Paint connected to a part of its filament prints with that part's settings", "[MultiMaterialSegmentation]")
{
    // The strip on side x = 10 is connected to the part below it, with 5 walls against the block's 2; the strip on
    // side x = 0 is connected to nothing of filament 2.
    Print off_print, on_print;
    Model off_model, on_model;
    block_on_water(off_model, { { 0., 10., { { "wall_loops", "5" } } } }, true);
    block_on_water(on_model, { { 0., 10., { { "wall_loops", "5" } } } }, true);
    const PrintObject &off = slice_take_over(off_print, off_model, false);
    const PrintObject &on  = slice_take_over(on_print, on_model, true);
    REQUIRE(off.layers().size() == on.layers().size());

    size_t strip_layers = 0;
    for (size_t layer_idx = 0; layer_idx < on.layers().size(); ++layer_idx) {
        const Layer &off_layer = *off.layers()[layer_idx];
        const Layer &on_layer  = *on.layers()[layer_idx];
        CAPTURE(on_layer.print_z);
        // No area changes its filament.
        for (int filament = 1; filament <= 2; ++filament)
            CHECK_THAT(area(painted_area(on_layer, filament)) * SCALING_FACTOR * SCALING_FACTOR,
                       WithinAbs(area(painted_area(off_layer, filament)) * SCALING_FACTOR * SCALING_FACTOR, 0.01));
        if (on_layer.print_z < 1.1)
            continue; // The part below.
        // The premise: without the option the strip prints with the block's walls.
        if (off_layer.print_z > 1.3 && off_layer.print_z < 3.7) {
            ++strip_layers;
            CHECK(area_where(off_layer, 2, 8.5, 10., with_wall_loops(2)) > 5.);
        }
        CHECK(area_where(on_layer, 2, 8.5, 10., with_wall_loops(2)) < 0.01);
        CHECK(area_where(on_layer, 2, 8.5, 10., with_wall_loops(5)) >= area_where(off_layer, 2, 8.5, 10., with_wall_loops(2)) - 0.01);
        // The strip connected to nothing of its filament keeps the block's settings.
        CHECK_THAT(area_where(on_layer, 2, 0., 1.5, with_wall_loops(2)), WithinAbs(area_where(off_layer, 2, 0., 1.5, with_wall_loops(2)), 0.01));
    }
    CHECK(strip_layers > 5);
}

TEST_CASE("Paint connected to several parts of its filament goes whole to the part with the most contact", "[MultiMaterialSegmentation]")
{
    // Three parts below the strip, touching it over 4, 2 and 3 mm of its length. Different wall loops keep their
    // walls apart, and the first takes the strip. Parts whose walls go together count together: the last two, with
    // the same walls and a different infill density, have 5 mm together, and the last takes the strip.
    const bool compatible = GENERATE(false, true);
    CAPTURE(compatible);
    std::vector<Water> waters = { { 0., 4., { { "wall_loops", "5" } } },
                                  { 4.5, 6.5, { { "wall_loops", "4" }, { "sparse_infill_density", "50%" } } },
                                  { 7., 10., { { "wall_loops", compatible ? "4" : "3" } } } };
    Print              print;
    Model              model;
    block_on_water(model, waters);
    const PrintObject &object = slice_take_over(print, model, true);
    const Layer       *layer  = layer_at(object, 2.6);
    REQUIRE(layer != nullptr);
    const std::function<bool(const PrintRegionConfig &)> winner = compatible ? std::function<bool(const PrintRegionConfig &)>(with_wall_loops_and_density(4, 15.)) :
                                                                               std::function<bool(const PrintRegionConfig &)>(with_wall_loops(5));
    CHECK(area_where(*layer, 2, 8.5, 10., winner) > 5.);
    CHECK(area_where(*layer, 2, 8.5, 10., [&winner](const PrintRegionConfig &config) { return !winner(config); }) < 0.01);
}

TEST_CASE("Paint is never taken over by a part of another object", "[MultiMaterialSegmentation]")
{
    // The block's strip, and next to it a separate object of filament 2 with 5 walls.
    Print        print;
    Model        model;
    block_on_water(model, {});
    ModelObject *water = model.add_object();
    water->name        = "water";
    water->add_volume(make_cube(2., 10., 4.))->config.set("extruder", 2);
    water->config.set("wall_loops", 5);
    water->add_instance()->set_offset(Vec3d(110., 100., 0.));
    water->ensure_on_bed();
    slice_take_over(print, model, true);
    const PrintObject &object = *print.objects().front();
    REQUIRE(object.model_object()->name == "block_on_water");
    const Layer *layer = layer_at(object, 2.6);
    REQUIRE(layer != nullptr);
    CHECK(area_where(*layer, 2, 8.5, 10., with_wall_loops(2)) > 5.);
}

TEST_CASE("Paint taken over under a modifier takes the part's settings under that modifier where it has them", "[MultiMaterialSegmentation]")
{
    // A modifier with 40% infill over the strip. Reaching the part below, it gives the part a region under it, which
    // takes the strip; above the part only, the part has none, and its own region takes the strip.
    const bool reaches_part = GENERATE(false, true);
    CAPTURE(reaches_part);
    Print        print;
    Model        model;
    ModelObject *object   = block_on_water(model, { { 0., 10., { { "wall_loops", "5" } } } });
    TriangleMesh modifier = make_cube(5., 12., reaches_part ? 5. : 3.5);
    modifier.translate(7.f, -1.f, reaches_part ? 0.f : 1.5f);
    DynamicPrintConfig modifier_config;
    modifier_config.set_deserialize_strict("sparse_infill_density", "40%");
    object->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER)->config.apply(modifier_config);
    object->ensure_on_bed();
    slice_take_over(print, model, true);
    const Layer *layer = layer_at(*print.objects().front(), 2.6);
    REQUIRE(layer != nullptr);
    CHECK(area_where(*layer, 2, 8.5, 10., with_wall_loops_and_density(5, reaches_part ? 40. : 15.)) > 5.);
    CHECK(area_where(*layer, 2, 8.5, 10., with_wall_loops(2)) < 0.01);
}

TEST_CASE("Paint taken over in a height range takes the part's settings of that range", "[MultiMaterialSegmentation]")
{
    // A height range with 40% infill from z 0.6, which the part below reaches, or from z 2, which it doesn't: then
    // the part's region of the nearest range takes the strip in it.
    const double range_min = GENERATE(0.6, 2.);
    CAPTURE(range_min);
    Print              print;
    Model              model;
    ModelObject       *object = block_on_water(model, { { 0., 10., { { "wall_loops", "5" } } } });
    DynamicPrintConfig range;
    range.set_deserialize_strict("layer_height", "0.2");
    range.set_deserialize_strict("sparse_infill_density", "40%");
    object->layer_config_ranges[{ range_min, 4. }].assign_config(std::move(range));
    slice_take_over(print, model, true);
    const Layer *layer = layer_at(*print.objects().front(), 2.6);
    REQUIRE(layer != nullptr);
    CHECK(area_where(*layer, 2, 8.5, 10., with_wall_loops_and_density(5, range_min < 1. ? 40. : 15.)) > 5.);
    CHECK(area_where(*layer, 2, 8.5, 10., with_wall_loops(2)) < 0.01);
}

TEST_CASE("The depth of a part whose surface counts as painted is taken over by that part", "[MultiMaterialSegmentation]")
{
    // A 10 x 10 x 0.4 mm part of filament 2 with 5 walls on top of a 10 x 10 x 3 mm block. Its surface counts as
    // painted, so with a depth of 1 mm its filament reaches from its top 0.6 mm into the block below, z 2.4 .. 3,
    // printed with the block's settings unless taken over.
    const bool take_over = GENERATE(false, true);
    CAPTURE(take_over);
    Print        print;
    Model        model;
    ModelObject *object = model.add_object();
    object->name        = "water_on_block";
    object->add_volume(make_cube(10., 10., 3.));
    TriangleMesh water_mesh = make_cube(10., 10., 0.4);
    water_mesh.translate(0.f, 0.f, 3.f);
    DynamicPrintConfig water_config;
    water_config.set_deserialize_strict("extruder", "2");
    water_config.set_deserialize_strict("wall_loops", "5");
    water_config.set_deserialize_strict("paint_depth_part_surface", "1");
    object->add_volume(std::move(water_mesh))->config.apply(water_config);
    object->add_instance()->set_offset(Vec3d(100., 100., 0.));
    object->ensure_on_bed();
    slice_take_over(print, model, take_over);
    const Layer *layer = layer_at(*print.objects().front(), 2.8);
    REQUIRE(layer != nullptr);
    CHECK(area_where(*layer, 2, 0., 10., with_wall_loops(take_over ? 5 : 2)) > 30.);
    CHECK(area_where(*layer, 2, 0., 10., with_wall_loops(take_over ? 2 : 5)) < 0.01);
}
