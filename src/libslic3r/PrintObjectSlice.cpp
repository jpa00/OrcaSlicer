#include <algorithm>
#include <atomic>
#include <boost/log/trivial.hpp>
#include <limits>

#include <cstddef>
#include <functional>
#include <cassert>
#include <cstdlib>
#include <memory>
#include <math.h>
#include <cmath>
#include <iterator>
#include <tbb/parallel_for.h>
#include <vector>
#include <utility>
#include <map>
#include <numeric>
#include <set>

#include "BoundingBox.hpp"
#include "ClipperUtils.hpp"
#include "ElephantFootCompensation.hpp"
#include "ExPolygon.hpp"
#include "Exception.hpp"
#include "Flow.hpp"
#include "I18N.hpp"
#include "Layer.hpp"
#include "Model.hpp"
#include "MultiMaterialSegmentation.hpp"
#include "ObjectID.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Print.hpp"
#include "BeltTransform.hpp"
#include "BeltSliceStrategy.hpp"
#include "Geometry.hpp"
//BBS
#include "PrintConfig.hpp"
#include "PrintBase.hpp"
#include "ShortestPath.hpp"
#include "libslic3r.h"
#include "TriangleMeshSlicer.hpp"
#include "TriangleMesh.hpp"
#include "Slicing.hpp"
#include "Surface.hpp"
#include "Utils.hpp"
#include "libslic3r/Feature/Interlocking/InterlockingGenerator.hpp"
#include "Arachne/WallToolPaths.hpp"
#include "Config.hpp"
#include "SurfaceCollection.hpp"

//! macro used to mark string used at localization, return same string
#define L(s) Slic3r::I18N::translate(s)

namespace Slic3r {

bool PrintObject::clip_multipart_objects = true;
bool PrintObject::infill_only_where_needed = false;

static coordf_t compute_slice_z(PrintObject* print_object, size_t i_layer, coordf_t lo, coordf_t hi)
{
    bool zaa_active   = false;
    coordf_t z_offset = 0.0;

    size_t num_regions = print_object->num_printing_regions();
    for (size_t rid = 0; rid < num_regions; ++rid) {
        const auto& rcfg = print_object->printing_region(rid).config();
        // Raise mode slices at mid-layer like plain slicing; only classic Z contouring moves the plane.
        if (rcfg.zaa_enabled && rcfg.zaa_type == ZaaType::Classic) {
            if (!zaa_active || rcfg.zaa_min_z < z_offset)
                z_offset = rcfg.zaa_min_z;
            zaa_active = true;
        }
    }

    if (!zaa_active || i_layer == 0) {
        return 0.5 * (lo + hi);
    }

    coordf_t slice_z = lo + z_offset;
    if ((slice_z < lo && !is_approx(slice_z, lo)) || (slice_z > hi && !is_approx(slice_z, hi))) {
        throw RuntimeError("Bad min Z value");
    }
    return slice_z;
}

LayerPtrs new_layers(
    PrintObject                 *print_object,
    // Object layers (pairs of bottom/top Z coordinate), without the raft.
    const std::vector<coordf_t> &object_layers)
{
    LayerPtrs out;
    out.reserve(object_layers.size());
    auto     id   = int(print_object->slicing_parameters().raft_layers());
    coordf_t zmin = print_object->slicing_parameters().object_print_z_min;
    Layer   *prev = nullptr;
    for (size_t i_layer = 0; i_layer < object_layers.size(); i_layer += 2) {
        coordf_t lo = object_layers[i_layer];
        coordf_t hi = object_layers[i_layer + 1];
        coordf_t slice_z = compute_slice_z(print_object, i_layer, lo, hi);

        Layer *layer = new Layer(id ++, print_object, hi - lo, hi + zmin, slice_z);
        out.emplace_back(layer);
        if (prev != nullptr) {
            prev->upper_layer = layer;
            layer->lower_layer = prev;
        }
        prev = layer;
    }
    return out;
}

// Slice single triangle mesh.
static std::vector<ExPolygons> slice_volume(
    const ModelVolume             &volume,
    const std::vector<float>      &zs,
    const MeshSlicingParamsEx     &params,
    const std::function<void()>   &throw_on_cancel_callback)
{
    std::vector<ExPolygons> layers;
    if (! zs.empty()) {
        indexed_triangle_set its = volume.mesh().its;
        if (its.indices.size() > 0) {
            MeshSlicingParamsEx params2 { params };
            params2.trafo = params2.trafo * volume.get_matrix();
            if (params2.trafo.rotation().determinant() < 0.)
                its_flip_triangles(its);
            layers = slice_mesh_ex(its, zs, params2, throw_on_cancel_callback);
            throw_on_cancel_callback();
        }
    }
    return layers;
}

// Slice single triangle mesh.
// Filter the zs not inside the ranges. The ranges are closed at the bottom and open at the top, they are sorted lexicographically and non overlapping.
static std::vector<ExPolygons> slice_volume(
    const ModelVolume                           &volume,
    const std::vector<float>                    &z,
    const std::vector<t_layer_height_range>     &ranges,
    const MeshSlicingParamsEx                   &params,
    const std::function<void()>                 &throw_on_cancel_callback)
{
    std::vector<ExPolygons> out;
    if (! z.empty() && ! ranges.empty()) {
        if (ranges.size() == 1 && z.front() >= ranges.front().first && z.back() < ranges.front().second) {
            // All layers fit into a single range.
            out = slice_volume(volume, z, params, throw_on_cancel_callback);
        } else {
            std::vector<float>                     z_filtered;
            std::vector<std::pair<size_t, size_t>> n_filtered;
            z_filtered.reserve(z.size());
            n_filtered.reserve(2 * ranges.size());
            size_t i = 0;
            for (const t_layer_height_range &range : ranges) {
                for (; i < z.size() && z[i] < range.first; ++ i) ;
                size_t first = i;
                for (; i < z.size() && z[i] < range.second; ++ i)
                    z_filtered.emplace_back(z[i]);
                if (i > first)
                    n_filtered.emplace_back(std::make_pair(first, i));
            }
            if (! n_filtered.empty()) {
                std::vector<ExPolygons> layers = slice_volume(volume, z_filtered, params, throw_on_cancel_callback);
                out.assign(z.size(), ExPolygons());
                i = 0;
                for (const std::pair<size_t, size_t> &span : n_filtered)
                    for (size_t j = span.first; j < span.second; ++ j)
                        out[j] = std::move(layers[i ++]);
            }
        }
    }
    return out;
}
static inline bool model_volume_needs_slicing(const ModelVolume &mv)
{
    ModelVolumeType type = mv.type();
    return type == ModelVolumeType::MODEL_PART || type == ModelVolumeType::NEGATIVE_VOLUME || type == ModelVolumeType::PARAMETER_MODIFIER;
}

// Slice printable volumes, negative volumes and modifier volumes, sorted by ModelVolume::id().
// Apply closing radius.
// Apply positive XY compensation to ModelVolumeType::MODEL_PART and ModelVolumeType::PARAMETER_MODIFIER, not to ModelVolumeType::NEGATIVE_VOLUME.
// Apply contour simplification.
static std::vector<VolumeSlices> slice_volumes_inner(
    const PrintConfig                                        &print_config,
    const PrintObjectConfig                                  &print_object_config,
    const Transform3d                                        &object_trafo,
    ModelVolumePtrs                                           model_volumes,
    const std::vector<PrintObjectRegions::LayerRangeRegions> &layer_ranges,
    const std::vector<float>                                 &zs,
    const std::function<void()>                              &throw_on_cancel_callback,
    double                                                   *out_belt_min_z = nullptr)
{
    model_volumes_sort_by_id(model_volumes);

    std::vector<VolumeSlices> out;
    out.reserve(model_volumes.size());

    std::vector<t_layer_height_range> slicing_ranges;
    if (layer_ranges.size() > 1)
        slicing_ranges.reserve(layer_ranges.size());

    MeshSlicingParamsEx params_base;
    params_base.closing_radius = print_object_config.slice_closing_radius.value;
    params_base.extra_offset   = 0;
    params_base.trafo          = object_trafo;
    // Pre-slice mesh transforms: axis remap (standalone — works without belt
    // mode), belt rotation, and the per-object Z-shift.  Owned by BeltSliceStrategy
    // so this belt/remap-specific logic stays out of the generic slicing pipeline.
    BeltSliceStrategy::apply_preslice_transforms(params_base.trafo, print_config, model_volumes, out_belt_min_z);
    //BBS: 0.0025mm is safe enough to simplify the data to speed slicing up for high-resolution model.
    //Also has on influence on arc fitting which has default resolution 0.0125mm.
    params_base.resolution = print_config.resolution <= 0.001 ? 0.0f : 0.0025;
    switch (print_object_config.slicing_mode.value) {
    case SlicingMode::Regular:    params_base.mode = MeshSlicingParams::SlicingMode::Regular; break;
    case SlicingMode::EvenOdd:    params_base.mode = MeshSlicingParams::SlicingMode::EvenOdd; break;
    case SlicingMode::CloseHoles: params_base.mode = MeshSlicingParams::SlicingMode::Positive; break;
    }

    params_base.mode_below     = params_base.mode;

    // BBS
    const size_t num_extruders = print_config.filament_diameter.size();
    const bool   is_mm_painted = num_extruders > 1 && std::any_of(model_volumes.cbegin(), model_volumes.cend(), [](const ModelVolume *mv) { return mv->is_mm_painted(); });
    // BBS: don't do size compensation when slice volume.
    // Will handle contour and hole size compensation seperately later.
    //const auto   extra_offset  = is_mm_painted ? 0.f : std::max(0.f, float(print_object_config.xy_contour_compensation.value));
    const auto   extra_offset = 0.f;

    for (const ModelVolume *model_volume : model_volumes)
        if (model_volume_needs_slicing(*model_volume)) {
            MeshSlicingParamsEx params { params_base };
            if (! model_volume->is_negative_volume())
                params.extra_offset = extra_offset;
            if (model_volume->is_model_part() && print_config.spiral_mode) {
                if (const auto layer_range_it = std::find_if(layer_ranges.begin(), layer_ranges.end(),
                        [model_volume](const auto &layer_range) { return layer_range.has_volume(model_volume->id()); });
                    layer_range_it != layer_ranges.end()) {
                    if (const auto volume_region_it = std::find_if(layer_range_it->volume_regions.begin(), layer_range_it->volume_regions.end(),
                            [model_volume](const auto &slice) { return model_volume == slice.model_volume; });
                        volume_region_it != layer_range_it->volume_regions.end()) {
                        params.mode = MeshSlicingParams::SlicingMode::PositiveLargestContour;
                        // Slice the bottom layers with SlicingMode::Regular.
                        // This needs to be in sync with LayerRegion::make_perimeters() spiral_mode!
                        const PrintRegionConfig &region_config = volume_region_it->region->config();
                        params.slicing_mode_normal_below_layer = size_t(region_config.bottom_shell_layers.value);
                        for (; params.slicing_mode_normal_below_layer < zs.size() && zs[params.slicing_mode_normal_below_layer] < region_config.bottom_shell_thickness - EPSILON;
                            ++ params.slicing_mode_normal_below_layer);
                    }
                }
            }
            if (layer_ranges.size() == 1) {
                if (const PrintObjectRegions::LayerRangeRegions &layer_range = layer_ranges.front(); layer_range.has_volume(model_volume->id())) {
                    out.push_back({
                        model_volume->id(),
                        slice_volume(*model_volume, zs, params, throw_on_cancel_callback)
                    });
                }
            } else {
                slicing_ranges.clear();
                for (const PrintObjectRegions::LayerRangeRegions &layer_range : layer_ranges)
                    if (layer_range.has_volume(model_volume->id()))
                        slicing_ranges.emplace_back(layer_range.layer_height_range);
                if (! slicing_ranges.empty())
                    out.push_back({
                        model_volume->id(),
                        slice_volume(*model_volume, zs, slicing_ranges, params, throw_on_cancel_callback)
                    });
            }
            if (! out.empty() && out.back().slices.empty())
                out.pop_back();
        }

    return out;
}

static inline VolumeSlices& volume_slices_find_by_id(std::vector<VolumeSlices> &volume_slices, const ObjectID id)
{
    auto it = lower_bound_by_predicate(volume_slices.begin(), volume_slices.end(), [id](const VolumeSlices &vs) { return vs.volume_id < id; });
    assert(it != volume_slices.end() && it->volume_id == id);
    return *it;
}

static inline bool overlap_in_xy(const PrintObjectRegions::BoundingBox &l, const PrintObjectRegions::BoundingBox &r)
{
    return ! (l.max().x() < r.min().x() || l.min().x() > r.max().x() ||
              l.max().y() < r.min().y() || l.min().y() > r.max().y());
}

static std::vector<PrintObjectRegions::LayerRangeRegions>::const_iterator layer_range_first(const std::vector<PrintObjectRegions::LayerRangeRegions> &layer_ranges, double z)
{
    auto  it = lower_bound_by_predicate(layer_ranges.begin(), layer_ranges.end(),
        [z](const PrintObjectRegions::LayerRangeRegions &lr) {
            return lr.layer_height_range.second < z && abs(lr.layer_height_range.second - z) > EPSILON;
        });
    assert(it != layer_ranges.end() && it->layer_height_range.first <= z && z <= it->layer_height_range.second);
    if (z == it->layer_height_range.second)
        if (auto it_next = it; ++ it_next != layer_ranges.end() && it_next->layer_height_range.first == z)
            it = it_next;
    assert(it != layer_ranges.end() && it->layer_height_range.first <= z && z <= it->layer_height_range.second);
    return it;
}

static std::vector<PrintObjectRegions::LayerRangeRegions>::const_iterator layer_range_next(
    const std::vector<PrintObjectRegions::LayerRangeRegions>            &layer_ranges,
    std::vector<PrintObjectRegions::LayerRangeRegions>::const_iterator   it,
    double                                                               z)
{
    for (; it->layer_height_range.second <= z + EPSILON; ++ it)
        assert(it != layer_ranges.end());
    assert(it != layer_ranges.end() && it->layer_height_range.first <= z && z < it->layer_height_range.second);
    return it;
}

static std::vector<std::vector<ExPolygons>> slices_to_regions(
    const PrintConfig                                        &print_config,
    const PrintObject                                        &print_object,
    ModelVolumePtrs                                           model_volumes,
    const PrintObjectRegions                                 &print_object_regions,
    const std::vector<float>                                 &zs,
    std::vector<VolumeSlices>                               &&volume_slices,
    // If clipping is disabled, then ExPolygons produced by different volumes will never be merged, thus they will be allowed to overlap.
    // It is up to the model designer to handle these overlaps.
    const bool                                                clip_multipart_objects,
    const std::function<void()>                              &throw_on_cancel_callback)
{
    model_volumes_sort_by_id(model_volumes);

    std::vector<std::vector<ExPolygons>> slices_by_region(print_object_regions.all_regions.size(), std::vector<ExPolygons>(zs.size(), ExPolygons()));

    // First shuffle slices into regions if there is no overlap with another region possible, collect zs of the complex cases.
    std::vector<std::pair<size_t, float>> zs_complex;
    {
        size_t z_idx = 0;
        for (const PrintObjectRegions::LayerRangeRegions &layer_range : print_object_regions.layer_ranges) {
            for (; z_idx < zs.size() && zs[z_idx] < layer_range.layer_height_range.first; ++ z_idx) ;
            if (layer_range.volume_regions.empty()) {
            } else if (layer_range.volume_regions.size() == 1) {
                const ModelVolume *model_volume = layer_range.volume_regions.front().model_volume;
                assert(model_volume != nullptr);
                if (model_volume->is_model_part()) {
                    VolumeSlices &slices_src = volume_slices_find_by_id(volume_slices, model_volume->id());
                    auto         &slices_dst = slices_by_region[layer_range.volume_regions.front().region->print_object_region_id()];
                    for (; z_idx < zs.size() && zs[z_idx] < layer_range.layer_height_range.second; ++ z_idx)
                        slices_dst[z_idx] = std::move(slices_src.slices[z_idx]);
                }
            } else {
                zs_complex.reserve(zs.size());
                // region.bbox is computed in pre-belt-transform slicer space (see PrintApply.cpp::trafo_for_bbox).
                // When belt transforms are active, layer Z values are in post-rotation/shear/scale/remap space,
                // so the Z components of region.bbox aren't comparable to z. Skipping the Z filter here
                // pushes those layers into the parallel_for path below, which handles multi-volume
                // clipping per layer without relying on the bbox Z range.
                const bool bbox_z_in_layer_frame = !(print_config.belt_printer.value &&
                    BeltTransformPipeline::has_rotation(print_config));
                // Belt-transform addendum: with bbox-Z untrusted, the simple path's
                // "first model_part wins" logic drops subsequent volumes' slices unless
                // they XY-overlap with the first.  Assemblies whose volumes are stacked
                // or side-by-side in pre-transform Z (different bbox.z ranges) thus lose
                // the volumes that originally sat outside the first volume's Z range —
                // showing up as truncation at the top or bottom of the assembly.  Force
                // every layer in a multi-volume range through the parallel_for path,
                // which correctly merges all volumes per layer.
                int num_model_parts = 0;
                for (const PrintObjectRegions::VolumeRegion &vr : layer_range.volume_regions)
                    if (vr.model_volume->is_model_part())
                        ++num_model_parts;
                const bool force_complex_for_belt = !bbox_z_in_layer_frame && num_model_parts > 1;
                for (; z_idx < zs.size() && zs[z_idx] < layer_range.layer_height_range.second; ++ z_idx) {
                    float z                          = zs[z_idx];
                    if (force_complex_for_belt) {
                        zs_complex.push_back({ z_idx, z });
                        continue;
                    }
                    int   idx_first_printable_region = -1;
                    bool  complex                    = false;
                    std::vector<int> printable_region_ids;
                    for (int idx_region = 0; idx_region < int(layer_range.volume_regions.size()); ++ idx_region) {
                        const PrintObjectRegions::VolumeRegion &region = layer_range.volume_regions[idx_region];
                        if (!bbox_z_in_layer_frame || (region.bbox->min().z() <= z && region.bbox->max().z() >= z)) {
                            if (region.model_volume->is_model_part())
                                printable_region_ids.push_back(idx_region);

                            if (idx_first_printable_region == -1 && region.model_volume->is_model_part()) {
                                idx_first_printable_region = idx_region;
                            }
                            else if (idx_first_printable_region != -1) {
                                // Test for overlap with some other region.
                                for (int idx_region2 = idx_first_printable_region; idx_region2 < idx_region; ++ idx_region2) {
                                    const PrintObjectRegions::VolumeRegion &region2 = layer_range.volume_regions[idx_region2];
                                    const bool region2_in_z = !bbox_z_in_layer_frame
                                        || (region2.bbox->min().z() <= z && region2.bbox->max().z() >= z);
                                    if (region2_in_z && overlap_in_xy(*region.bbox, *region2.bbox)) {
                                        complex = true;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    if (complex)
                        zs_complex.push_back({ z_idx, z });
                    else if (idx_first_printable_region >= 0) {
                        for (int printable_region_id : printable_region_ids) {
                            const PrintObjectRegions::VolumeRegion &region = layer_range.volume_regions[printable_region_id];
                            append(slices_by_region[region.region->print_object_region_id()][z_idx], std::move(volume_slices_find_by_id(volume_slices, region.model_volume->id()).slices[z_idx]));
                        }
                    }
                }
            }
            throw_on_cancel_callback();
        }
    }

    // Second perform region clipping and assignment in parallel.
    if (! zs_complex.empty()) {
        std::vector<std::vector<VolumeSlices*>> layer_ranges_regions_to_slices(print_object_regions.layer_ranges.size(), std::vector<VolumeSlices*>());
        for (const PrintObjectRegions::LayerRangeRegions &layer_range : print_object_regions.layer_ranges) {
            std::vector<VolumeSlices*> &layer_range_regions_to_slices = layer_ranges_regions_to_slices[&layer_range - print_object_regions.layer_ranges.data()];
            layer_range_regions_to_slices.reserve(layer_range.volume_regions.size());
            for (const PrintObjectRegions::VolumeRegion &region : layer_range.volume_regions)
                layer_range_regions_to_slices.push_back(&volume_slices_find_by_id(volume_slices, region.model_volume->id()));
        }
        tbb::parallel_for(
            tbb::blocked_range<size_t>(0, zs_complex.size()),
            [&slices_by_region, &print_object_regions, &zs_complex, &layer_ranges_regions_to_slices, clip_multipart_objects, &throw_on_cancel_callback]
                (const tbb::blocked_range<size_t> &range) {
                float z              = zs_complex[range.begin()].second;
                auto  it_layer_range = layer_range_first(print_object_regions.layer_ranges, z);
                // Per volume_regions slices at this Z height.
                struct RegionSlice {
                    ExPolygons  expolygons;
                    // Identifier of this region in PrintObjectRegions::all_regions
                    int         region_id;
                    ObjectID    volume_id;
                    bool operator<(const RegionSlice &rhs) const {
                        bool this_empty = this->region_id < 0 || this->expolygons.empty();
                        bool rhs_empty  = rhs.region_id < 0 || rhs.expolygons.empty();
                        // Sort the empty items to the end of the list.
                        // Sort by region_id & volume_id lexicographically.
                        return ! this_empty && (rhs_empty || (this->region_id < rhs.region_id || (this->region_id == rhs.region_id && volume_id < rhs.volume_id)));
                    }
                };

                // BBS
                auto trim_overlap = [](ExPolygons& expolys_a, ExPolygons& expolys_b) {
                    ExPolygons trimming_a;
                    ExPolygons trimming_b;

                    for (ExPolygon& expoly_a : expolys_a) {
                        BoundingBox bbox_a = get_extents(expoly_a);
                        ExPolygons expolys_new;
                        for (ExPolygon& expoly_b : expolys_b) {
                            BoundingBox bbox_b = get_extents(expoly_b);
                            if (!bbox_a.overlap(bbox_b))
                                continue;

                            ExPolygons temp = intersection_ex(expoly_b, expoly_a, ApplySafetyOffset::Yes);
                            if (temp.empty())
                                continue;

                            if (expoly_a.contour.length() > expoly_b.contour.length())
                                trimming_a.insert(trimming_a.end(), temp.begin(), temp.end());
                            else
                                trimming_b.insert(trimming_b.end(), temp.begin(), temp.end());
                        }
                    }

                    expolys_a = diff_ex(expolys_a, trimming_a);
                    expolys_b = diff_ex(expolys_b, trimming_b);
                };

                std::vector<RegionSlice> temp_slices;
                for (size_t zs_complex_idx = range.begin(); zs_complex_idx < range.end(); ++ zs_complex_idx) {
                    auto [z_idx, z] = zs_complex[zs_complex_idx];
                    it_layer_range = layer_range_next(print_object_regions.layer_ranges, it_layer_range, z);
                    const PrintObjectRegions::LayerRangeRegions &layer_range = *it_layer_range;
                    {
                        std::vector<VolumeSlices*> &layer_range_regions_to_slices = layer_ranges_regions_to_slices[it_layer_range - print_object_regions.layer_ranges.begin()];
                        // Per volume_regions slices at thiz Z height.
                        temp_slices.clear();
                        temp_slices.reserve(layer_range.volume_regions.size());
                        for (VolumeSlices* &slices : layer_range_regions_to_slices) {
                            const PrintObjectRegions::VolumeRegion &volume_region = layer_range.volume_regions[&slices - layer_range_regions_to_slices.data()];
                            temp_slices.push_back({ std::move(slices->slices[z_idx]), volume_region.region ? volume_region.region->print_object_region_id() : -1, volume_region.model_volume->id() });
                        }
                    }
                    for (int idx_region = 0; idx_region < int(layer_range.volume_regions.size()); ++ idx_region)
                        if (! temp_slices[idx_region].expolygons.empty()) {
                            const PrintObjectRegions::VolumeRegion &region = layer_range.volume_regions[idx_region];
                            if (region.model_volume->is_modifier()) {
                                assert(region.parent > -1);
                                bool next_region_same_modifier = idx_region + 1 < int(temp_slices.size()) && layer_range.volume_regions[idx_region + 1].model_volume == region.model_volume;
                                RegionSlice &parent_slice = temp_slices[region.parent];
                                RegionSlice &this_slice   = temp_slices[idx_region];
                                ExPolygons   source       = std::move(this_slice.expolygons);
                                if (parent_slice.expolygons.empty()) {
                                    this_slice  .expolygons.clear();
                                } else {
                                    this_slice  .expolygons = intersection_ex(parent_slice.expolygons, source);
                                    parent_slice.expolygons = diff_ex        (parent_slice.expolygons, source);
                                }
                                if (next_region_same_modifier)
                                    // To be used in the following iteration.
                                    temp_slices[idx_region + 1].expolygons = std::move(source);
                            } else if ((region.model_volume->is_model_part() && clip_multipart_objects) || region.model_volume->is_negative_volume()) {
                                // Clip every non-zero region preceding it.
                                for (int idx_region2 = 0; idx_region2 < idx_region; ++ idx_region2)
                                    if (! temp_slices[idx_region2].expolygons.empty()) {
                                        // Skip trim_overlap for now, because it slow down the performace so much for some special cases
#if 1
                                        if (const PrintObjectRegions::VolumeRegion& region2 = layer_range.volume_regions[idx_region2];
                                            !region2.model_volume->is_negative_volume() && overlap_in_xy(*region.bbox, *region2.bbox))
                                            temp_slices[idx_region2].expolygons = diff_ex(temp_slices[idx_region2].expolygons, temp_slices[idx_region].expolygons);
#else
                                        const PrintObjectRegions::VolumeRegion& region2 = layer_range.volume_regions[idx_region2];
                                        if (!region2.model_volume->is_negative_volume() && overlap_in_xy(*region.bbox, *region2.bbox))
                                            //BBS: handle negative_volume seperately, always minus the negative volume and don't need to trim overlap
                                            if (!region.model_volume->is_negative_volume())
                                                trim_overlap(temp_slices[idx_region2].expolygons, temp_slices[idx_region].expolygons);
                                            else
                                                temp_slices[idx_region2].expolygons = diff_ex(temp_slices[idx_region2].expolygons, temp_slices[idx_region].expolygons);
#endif
                                    }
                            }
                        }
                    // Sort by region_id, push empty slices to the end.
                    std::sort(temp_slices.begin(), temp_slices.end());
                    // Remove the empty slices.
                    temp_slices.erase(std::find_if(temp_slices.begin(), temp_slices.end(), [](const auto &slice) { return slice.region_id == -1 || slice.expolygons.empty(); }), temp_slices.end());
                    // Merge slices and store them to the output.
                    for (int i = 0; i < int(temp_slices.size());) {
                        // Find a range of temp_slices with the same region_id.
                        int j = i;
                        bool merged = false;
                        ExPolygons &expolygons = temp_slices[i].expolygons;
                        for (++ j; j < int(temp_slices.size()) && temp_slices[i].region_id == temp_slices[j].region_id; ++ j)
                            if (ExPolygons &expolygons2 = temp_slices[j].expolygons; ! expolygons2.empty()) {
                                if (expolygons.empty()) {
                                    expolygons = std::move(expolygons2);
                                } else {
                                    append(expolygons, std::move(expolygons2));
                                    merged = true;
                                }
                            }
                        // Don't unite the regions if ! clip_multipart_objects. In that case it is user's responsibility
                        // to handle region overlaps. Indeed, one may intentionally let the regions overlap to produce crossing perimeters
                        // for example.
                        if (merged && clip_multipart_objects)
                            expolygons = closing_ex(expolygons, float(scale_(EPSILON)));
                        slices_by_region[temp_slices[i].region_id][z_idx] = std::move(expolygons);
                        i = j;
                    }
                    throw_on_cancel_callback();
                }
            });
    }

    return slices_by_region;
}

//BBS: justify whether a volume is connected to another one
// bboxes1 and bboxes2 hold the extents of each layer's slices. Slices whose boxes are disjoint cannot overlap, so
// the Clipper test runs only for slices that are close. The layers are scanned serially because this is called
// for every pair of volumes: a parallel_for per call costs far more in thread wake-ups than the scan itself.
static bool doesVolumeIntersect(const VolumeSlices& vs1, const std::vector<BoundingBox>& bboxes1,
                                const VolumeSlices& vs2, const std::vector<BoundingBox>& bboxes2)
{
    if (vs1.volume_id == vs2.volume_id) return true;
    // two volumes in the same object should have same number of layers, otherwise the slicing is incorrect.
    if (vs1.slices.size() != vs2.slices.size()) return false;

    auto& vs1s = vs1.slices;
    auto& vs2s = vs2.slices;
    auto layers_overlap = [&](size_t i, size_t j) {
        return bboxes1[i].defined && bboxes2[j].defined && bboxes1[i].overlap(bboxes2[j]) && overlaps(vs1s[i], vs2s[j]);
    };

    for (size_t i = 0; i < vs1s.size(); ++i) {
        if (layers_overlap(i, i) ||
            (i + 1 < vs2s.size() && layers_overlap(i, i + 1)) ||
            (i > 0 && layers_overlap(i, i - 1)))
            return true;
    }
    return false;
}

//BBS: grouping the volumes of an object according to their connection relationship
bool groupingVolumes(std::vector<VolumeSlices> objSliceByVolume, std::vector<groupedVolumeSlices>& groups, double resolution, int firstLayerReplacedBy)
{
    std::vector<int> groupIndex(objSliceByVolume.size(), -1);
    double offsetValue = 0.05 / SCALING_FACTOR;

    std::vector<std::vector<int>> osvIndex;
    // Extents of each volume's offset slices per layer, for the prefilter in doesVolumeIntersect().
    std::vector<std::vector<BoundingBox>> bboxes(objSliceByVolume.size());
    for (int i = 0; i != objSliceByVolume.size(); ++i) {
        bboxes[i].resize(objSliceByVolume[i].slices.size());
        for (int j = 0; j != objSliceByVolume[i].slices.size(); ++j) {
            osvIndex.push_back({ i,j });
        }
    }

    tbb::parallel_for(tbb::blocked_range<int>(0, osvIndex.size()),
        [&osvIndex, &objSliceByVolume, &resolution](const tbb::blocked_range<int>& range) {
            for (auto k = range.begin(); k != range.end(); ++k) {
                for (ExPolygon& poly_ex : objSliceByVolume[osvIndex[k][0]].slices[osvIndex[k][1]])
                    poly_ex.douglas_peucker(resolution);
            }
        });

    tbb::parallel_for(tbb::blocked_range<int>(0, osvIndex.size()),
        [&osvIndex, &objSliceByVolume,&offsetValue, &bboxes](const tbb::blocked_range<int>& range) {
            for (auto k = range.begin(); k != range.end(); ++k) {
                objSliceByVolume[osvIndex[k][0]].slices[osvIndex[k][1]] = offset_ex(objSliceByVolume[osvIndex[k][0]].slices[osvIndex[k][1]], offsetValue);
                bboxes[osvIndex[k][0]][osvIndex[k][1]] = get_extents(objSliceByVolume[osvIndex[k][0]].slices[osvIndex[k][1]]);
            }
        });

    for (int i = 0; i != objSliceByVolume.size(); ++i) {
        if (groupIndex[i] < 0) {
            groupIndex[i] = i;
        }
        for (int j = i + 1; j != objSliceByVolume.size(); ++j) {
            if (doesVolumeIntersect(objSliceByVolume[i], bboxes[i], objSliceByVolume[j], bboxes[j])) {
                if (groupIndex[j] < 0) groupIndex[j] = groupIndex[i];
                if (groupIndex[j] != groupIndex[i]) {
                    int retain = std::min(groupIndex[i], groupIndex[j]);
                    int cover = std::max(groupIndex[i], groupIndex[j]);
                    for (int k = 0; k != objSliceByVolume.size(); ++k) {
                        if (groupIndex[k] == cover) groupIndex[k] = retain;
                    }
                }
            }

        }
    }

    std::vector<int> groupVector{};
    for (int gi : groupIndex) {
        bool exist = false;
        for (int gv : groupVector) {
            if (gv == gi) {
                exist = true;
                break;
            }
        }
        if (!exist) groupVector.push_back(gi);
    }

    // group volumes and their slices according to the grouping Vector
    groups.clear();

    for (int gv : groupVector) {
        groupedVolumeSlices gvs;
        gvs.groupId = gv;
        for (int i = 0; i != objSliceByVolume.size(); ++i) {
            if (groupIndex[i] == gv) {
                gvs.volume_ids.push_back(objSliceByVolume[i].volume_id);
                append(gvs.slices, objSliceByVolume[i].slices[firstLayerReplacedBy]);
            }
        }

        // the slices of a group should be unioned
        gvs.slices = offset_ex(union_ex(gvs.slices), -offsetValue);
        for (ExPolygon& poly_ex : gvs.slices)
            poly_ex.douglas_peucker(resolution);

        groups.push_back(gvs);
    }
    return true;
}

//BBS: filter the members of "objSliceByVolume" such that only "model_part" are included
std::vector<VolumeSlices> findPartVolumes(const std::vector<VolumeSlices>& objSliceByVolume, ModelVolumePtrs model_volumes) {
    std::vector<VolumeSlices> outPut;
    for (const auto& vs : objSliceByVolume) {
        for (const auto& mv : model_volumes) {
            if (vs.volume_id == mv->id() && mv->is_model_part()) outPut.push_back(vs);
        }
    }
    return outPut;
}

void applyNegtiveVolumes(ModelVolumePtrs model_volumes, const std::vector<VolumeSlices>& objSliceByVolume, std::vector<groupedVolumeSlices>& groups, double resolution) {
    ExPolygons negTotal;
    for (const auto& vs : objSliceByVolume) {
        for (const auto& mv : model_volumes) {
            if (vs.volume_id == mv->id() && mv->is_negative_volume()) {
                if (vs.slices.size() > 0) {
                    append(negTotal, vs.slices.front());
                }
            }
        }
    }

    for (auto& g : groups) {
        g.slices = diff_ex(g.slices, negTotal);
        for (ExPolygon& poly_ex : g.slices)
            poly_ex.douglas_peucker(resolution);
    }
}

void reGroupingLayerPolygons(std::vector<groupedVolumeSlices>& gvss, ExPolygons &eps, double resolution)
{
    std::vector<int> epsIndex;
    epsIndex.resize(eps.size(), -1);

    auto gvssc = gvss;
    auto epsc = eps;

    for (ExPolygon& poly_ex : epsc)
        poly_ex.douglas_peucker(resolution);

    for (int i = 0; i != gvssc.size(); ++i) {
        for (ExPolygon& poly_ex : gvssc[i].slices)
            poly_ex.douglas_peucker(resolution);
    }

    tbb::parallel_for(tbb::blocked_range<int>(0, epsc.size()),
        [&epsc, &gvssc, &epsIndex](const tbb::blocked_range<int>& range) {
            for (auto ie = range.begin(); ie != range.end(); ++ie) {
                if (epsc[ie].area() <= 0)
                    continue;

                double minArea = epsc[ie].area();
                for (int iv = 0; iv != gvssc.size(); iv++) {
                    auto clipedExPolys = diff_ex(epsc[ie], gvssc[iv].slices);
                    double area = 0;
                    for (const auto& ce : clipedExPolys) {
                        area += ce.area();
                    }
                    if (area < minArea) {
                        minArea = area;
                        epsIndex[ie] = iv;
                    }
                }
            }
        });

    for (int iv = 0; iv != gvss.size(); iv++)
        gvss[iv].slices.clear();

    for (int ie = 0; ie != eps.size(); ie++) {
        if (epsIndex[ie] >= 0)
            gvss[epsIndex[ie]].slices.push_back(eps[ie]);
    }
}

/*
std::string fix_slicing_errors(PrintObject* object, LayerPtrs &layers, const std::function<void()> &throw_if_canceled, int &firstLayerReplacedBy)
{
    std::string error_msg;//BBS

    if (layers.size() == 0) return error_msg;

    // Collect layers with slicing errors.
    // These layers will be fixed in parallel.
    std::vector<size_t> buggy_layers;
    buggy_layers.reserve(layers.size());
    // BBS: get largest external perimenter width of all layers
    auto get_ext_peri_width = [](Layer* layer) {return layer->m_regions.empty() ? 0 : layer->m_regions[0]->flow(frExternalPerimeter).scaled_width(); };
    auto it = std::max_element(layers.begin(), layers.end(), [get_ext_peri_width](auto& a, auto& b) {return get_ext_peri_width(a) < get_ext_peri_width(b); });
    coord_t thresh = get_ext_peri_width(*it) * 0.5;// half of external perimeter width  // 0.5 * scale_(this->config().line_width);
    for (size_t idx_layer = 0; idx_layer < layers.size(); ++idx_layer) {
        // BBS: detect empty layers (layers with very small regions) and mark them as problematic, then these layers will copy the nearest good layer
        auto layer = layers[idx_layer];
        ExPolygons lslices;
        for (size_t region_id = 0; region_id < layer->m_regions.size(); ++region_id) {
            LayerRegion* layerm = layer->m_regions[region_id];
            for (auto& surface : layerm->slices.surfaces) {
                auto expoly = offset_ex(surface.expolygon, -thresh);
                lslices.insert(lslices.begin(), expoly.begin(), expoly.end());
            }
        }
        if (lslices.empty()) {
            layer->slicing_errors = true;
        }

        if (layers[idx_layer]->slicing_errors) {
            buggy_layers.push_back(idx_layer);
        }
        else
            break; // only detect empty layers near bed
    }

    BOOST_LOG_TRIVIAL(debug) << "Slicing objects - fixing slicing errors in parallel - begin";
    std::atomic<bool> is_replaced = false;
    tbb::parallel_for(
        tbb::blocked_range<size_t>(0, buggy_layers.size()),
        [&layers, &throw_if_canceled, &buggy_layers, &is_replaced](const tbb::blocked_range<size_t>& range) {
            for (size_t buggy_layer_idx = range.begin(); buggy_layer_idx < range.end(); ++ buggy_layer_idx) {
                throw_if_canceled();
                size_t idx_layer = buggy_layers[buggy_layer_idx];
                // BBS: only replace empty layers lower than 1mm
                const coordf_t thresh_empty_layer_height = 1;
                Layer* layer = layers[idx_layer];
                if (layer->print_z>= thresh_empty_layer_height)
                    continue;
                assert(layer->slicing_errors);
                // Try to repair the layer surfaces by merging all contours and all holes from neighbor layers.
                // BOOST_LOG_TRIVIAL(trace) << "Attempting to repair layer" << idx_layer;
                for (size_t region_id = 0; region_id < layer->region_count(); ++ region_id) {
                    LayerRegion *layerm = layer->get_region(region_id);
                    // Find the first valid layer below / above the current layer.
                    const Surfaces *upper_surfaces = nullptr;
                    const Surfaces *lower_surfaces = nullptr;
                    //BBS: only repair empty layers lowers than 1mm
                    for (size_t j = idx_layer + 1; j < layers.size(); ++j) {
                        if (!layers[j]->slicing_errors) {
                            upper_surfaces = &layers[j]->regions()[region_id]->slices.surfaces;
                            break;
                        }
                        if (layers[j]->print_z >= thresh_empty_layer_height) break;
                    }
                    for (int j = int(idx_layer) - 1; j >= 0; --j) {
                        if (layers[j]->print_z >= thresh_empty_layer_height) continue;
                        if (!layers[j]->slicing_errors) {
                            lower_surfaces = &layers[j]->regions()[region_id]->slices.surfaces;
                            break;
                        }
                    }
                    // Collect outer contours and holes from the valid layers above & below.
                    ExPolygons expolys;
                    expolys.reserve(
                        ((upper_surfaces == nullptr) ? 0 : upper_surfaces->size()) +
                        ((lower_surfaces == nullptr) ? 0 : lower_surfaces->size()));
                    if (upper_surfaces)
                        for (const auto &surface : *upper_surfaces) {
                            expolys.emplace_back(surface.expolygon);
                        }
                    if (lower_surfaces)
                        for (const auto &surface : *lower_surfaces) {
                            expolys.emplace_back(surface.expolygon);
                        }
                    if (!expolys.empty()) {
                        //BBS
                        is_replaced = true;
                        layerm->slices.set(union_ex(expolys), stInternal);
                    }
                }
                // Update layer slices after repairing the single regions.
                layer->make_slices();
            }
        });
    throw_if_canceled();
    BOOST_LOG_TRIVIAL(debug) << "Slicing objects - fixing slicing errors in parallel - end";

    if(is_replaced)
        error_msg = L("Empty layers around bottom are replaced by nearest normal layers.");

    // remove empty layers from bottom
    while (! layers.empty() && (layers.front()->lslices.empty() || layers.front()->empty())) {
        delete layers.front();
        layers.erase(layers.begin());
        layers.front()->lower_layer = nullptr;
        for (size_t i = 0; i < layers.size(); ++ i)
            layers[i]->set_id(layers[i]->id() - 1);
    }

    //BBS
    if(error_msg.empty() && !buggy_layers.empty())
        error_msg = L("The model has too many empty layers.");

    // BBS: first layer slices are sorted by volume group, if the first layer is empty and replaced by the 2nd layer
// the later will be stored in "object->firstLayerObjGroupsMod()"
    if (!buggy_layers.empty() && buggy_layers.front() == 0 && layers.size() > 1)
        firstLayerReplacedBy = 1;

    return error_msg;
}
*/

void groupingVolumesForBrim(PrintObject* object, LayerPtrs& layers, int firstLayerReplacedBy)
{
    if (layers.empty())
        return;

    const auto           scaled_resolution = scaled<double>(object->print()->config().resolution.value);
    auto partsObjSliceByVolume = findPartVolumes(object->firstLayerObjSliceMod(), object->model_object()->volumes);
    groupingVolumes(partsObjSliceByVolume, object->firstLayerObjGroupsMod(), scaled_resolution, firstLayerReplacedBy);
    applyNegtiveVolumes(object->model_object()->volumes, object->firstLayerObjSliceMod(), object->firstLayerObjGroupsMod(), scaled_resolution);

    // BBS: the actual first layer slices stored in layers are re-sorted by volume group and will be used to generate brim
    reGroupingLayerPolygons(object->firstLayerObjGroupsMod(), layers.front()->lslices, scaled_resolution);
}

// Called by make_perimeters()
// 1) Decides Z positions of the layers,
// 2) Initializes layers and their regions
// 3) Slices the object meshes
// 4) Slices the modifier meshes and reclassifies the slices of the object meshes by the slices of the modifier meshes
// 5) Applies size compensation (offsets the slices in XY plane)
// 6) Replaces bad slices by the slices reconstructed from the upper/lower layer
// Resulting expolygons of layer regions are marked as Internal.
void PrintObject::slice()
{
    if (! this->set_started(posSlice))
        return;
    //BBS: add flag to reload scene for shell rendering
    m_print->set_status(5, L("Slicing mesh"), PrintBase::SlicingStatus::RELOAD_SCENE);
    std::vector<coordf_t> layer_height_profile;
    this->update_layer_height_profile(*this->model_object(), m_slicing_params, layer_height_profile);
    m_print->throw_if_canceled();
    m_typed_slices = false;
    // The belt state below is only written while belt mode is on (and the min-Z
    // lift only when there is a rotation or remap). Start every slice from zero,
    // or a project switched from a belt printer to a normal one, or whose tilt
    // axis was set to None, keeps the previous offsets: the adaptive infill octree
    // and the organic support layers (PrintObject.cpp) would still be shifted by
    // them.
    m_belt_min_z              = 0.;
    m_belt_global_z_offset    = 0.;
    this->clear_layers();
    m_layers = new_layers(this, generate_object_layers(m_slicing_params, layer_height_profile, m_config.precise_z_height.value));
    this->slice_volumes();
    m_print->throw_if_canceled();

    // Belt floor Z-shift: where is the belt surface in final slicer space?
    //
    // The belt surface is the model's Z=0 plane.  After the belt rotation and the
    // Z-shift it is the plane Z_belt = shear_factor * from_axis + z_shift_val in
    // slicer space, with z_shift_val = max(0, -m_belt_min_z), the lift that starts
    // the slicing frame at the belt below the footprint.
    if (std::abs(m_slicing_params.belt_floor_shear_factor) > EPSILON) {
        double z_shift_val = (m_belt_min_z < 0.) ? -m_belt_min_z : 0.;
        // The belt surface is at Z=0 in centered slicer space and bb.min.z() is
        // already folded into m_belt_min_z.
        m_slicing_params.belt_floor_z_shift = z_shift_val;
    }

    int firstLayerReplacedBy = 0;

#if 0
    // Fix the model.
    //FIXME is this the right place to do? It is done repeateadly at the UI and now here at the backend.
    std::string warning = fix_slicing_errors(this, m_layers, [this](){ m_print->throw_if_canceled(); }, firstLayerReplacedBy);
    m_print->throw_if_canceled();
    //BBS: send warning message to slicing callback
    // This warning is inaccurate, because the empty layers may have been replaced, or the model has supports.
    //if (!warning.empty()) {
    //    BOOST_LOG_TRIVIAL(info) << warning;
    //    this->active_step_add_warning(PrintStateBase::WarningLevel::CRITICAL, warning, PrintStateBase::SlicingReplaceInitEmptyLayers);
    //}
#endif

    // Detect and process holes that should be converted to polyholes
    this->_transform_hole_to_polyholes();

    // BBS: the actual first layer slices stored in layers are re-sorted by volume group and will be used to generate brim
    groupingVolumesForBrim(this, m_layers, firstLayerReplacedBy);

    // Update bounding boxes, back up raw slices of complex models.
    tbb::parallel_for(
        tbb::blocked_range<size_t>(0, m_layers.size()),
        [this](const tbb::blocked_range<size_t>& range) {
            for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++ layer_idx) {
                m_print->throw_if_canceled();
                Layer &layer = *m_layers[layer_idx];
                layer.lslices_bboxes.clear();
                layer.lslices_bboxes.reserve(layer.lslices.size());
                for (const ExPolygon &expoly : layer.lslices)
                	layer.lslices_bboxes.emplace_back(get_extents(expoly));
                layer.backup_untyped_slices();
            }
        });
    if (m_layers.empty())
        throw Slic3r::SlicingError(L("No layers were detected. You might want to repair the model or check its size or thickness and retry.\n"));

    // Belt printer: offset all layer Z values so objects at different positions
    // along the belt print at different heights on the tilted belt.  This is a
    // post-slicing adjustment: the sliced geometry is the same, only the output Z
    // coordinates change.
    {
        const auto &pcfg = this->print()->config();
        BOOST_LOG_TRIVIAL(trace) << "Belt global check: belt_printer=" << pcfg.belt_printer.value
            << " belt_slice_rotation=" << int(pcfg.belt_slice_rotation.value)
            << " object=" << this->model_object()->name;
        if (pcfg.belt_printer.value) {

            Point inst_shift = this->instances().empty() ? Point(0, 0)
                : this->instances().front().shift - this->center_offset();
            BOOST_LOG_TRIVIAL(trace) << "Belt global: object " << this->model_object()->name
                << " instances=" << this->instances().size()
                << " shift=(" << unscale<double>(inst_shift.x()) << ", " << unscale<double>(inst_shift.y()) << ")";

            // Per-object Z-shift compensation, applied regardless of global mode.
            //
            // BeltSliceStrategy::apply_preslice_transforms lifts the mesh by max(0, -m_belt_min_z)
            // so the slicer can slice with slicer_z >= 0.  BeltBackTransform inverts
            // build_forward_transform() which DOES NOT include this per-object
            // Z-shift (it's not known until vertex scan time).  Result: G-code
            // coords emerge offset by the un-undone Z-shift — the inverse rotation
            // couples slicer_z back into both machine_y and machine_z.  Compensating
            // layer.print_z by belt_z_shift here makes the back-transform produce
            // correct machine-frame coordinates whether or not a global mode is active.
            // The compensation must mirror the Z-shift actually applied, which
            // is max(0, -m_belt_min_z): when the transformed mesh starts ABOVE
            // slicer Z=0 (m_belt_min_z > 0 — possible for counter-rotated or
            // asymmetric geometry whose centered-frame minimum lands positive)
            // no lift was applied, and an unclamped m_belt_min_z here would
            // leak straight into the layer Z values, floating the whole object
            // off the belt by exactly that amount.
            double belt_z_shift = std::min(m_belt_min_z, 0.);   // the belt surface is Z=0 in centered slicer space
            double global_z_offset = belt_z_shift;

            // Centering correction: trafo_centered pretranslates by
            // -m_center_offset.{x,y}.  Under the belt forward transform, the
            // Y component of that pretranslate couples into slicer-Z (shear:
            // tan*c.y, rotation: sin*c.y).  BeltBackTransform inverts the
            // rotation/shear but doesn't undo centering, so this Z component
            // leaks into machine output as a position offset whenever
            // m_center_offset != 0.  When a user moves a volume within an
            // assembly such that the combined bbox center shifts, this shows
            // up as a small Z translation in the print.  Compensate by adding
            // the Z component of the centering through the forward transform.
            {
                Transform3d T_fwd = BeltTransformPipeline::build_forward_transform(pcfg);
                Vec3d c_off(unscale<double>(m_center_offset.x()),
                            unscale<double>(m_center_offset.y()),
                            0.);
                double centering_z_corr = (T_fwd.linear() * c_off).z();
                global_z_offset += centering_z_corr;
            }

            {
                // Global pre-slice mode: compute full correction c = (T.linear() - I) * d
                // where T is the belt forward transform and d is the bed position, so
                // objects at different bed positions print at different machine Z values
                // along the inclined belt.
                Transform3d T = BeltTransformPipeline::build_forward_transform(pcfg);
                Vec3d d(unscale<double>(inst_shift.x()), unscale<double>(inst_shift.y()), 0.);
                Vec3d c = T.linear() * d - d;
                global_z_offset += c.z();

                BOOST_LOG_TRIVIAL(trace) << "Belt preslice_global: correction=("
                    << c.x() << ", " << c.y() << ", " << c.z() << ")"
                    << " belt_z_shift=" << belt_z_shift << " (m_belt_min_z=" << m_belt_min_z << ")";
            }

            BOOST_LOG_TRIVIAL(trace) << "Belt global: z_offset=" << global_z_offset
                << " (" << this->print()->objects().size() << " objects on the plate)";
            m_belt_global_z_offset = global_z_offset;
            if (std::abs(global_z_offset) > EPSILON) {
                for (Layer *layer : m_layers)
                    layer->print_z += global_z_offset;
                // Keep belt floor clipping in sync with the shifted print_z
                // values — the support generator sees globally-offset object
                // layer print_z, so belt_floor_z_shift must match.
                m_slicing_params.belt_floor_z_shift += global_z_offset;
            }
            if (!m_layers.empty()) {
                BOOST_LOG_TRIVIAL(trace) << "Belt global: first_layer_z=" << m_layers.front()->print_z
                    << " last_layer_z=" << m_layers.back()->print_z
                    << " num_layers=" << m_layers.size()
                    << " center_offset=(" << unscale<double>(m_center_offset.x())
                    << ", " << unscale<double>(m_center_offset.y()) << ")";
            }

            // Cache the final patched belt_floor_z_shift so a later support-only
            // invalidation can rebuild m_slicing_params without losing this exact
            // (vertex-scan-derived) value.  update_slicing_parameters() will
            // restore it after create_from_config() seeds the bbox approximation.
            m_belt_floor_z_shift_cached      = m_slicing_params.belt_floor_z_shift;
            m_belt_floor_z_shift_cache_valid = true;
        }
    }

    // BBS
    this->set_done(posSlice);
}


// Whether the Arachne wall generator prints nothing of an island, as PerimeterGenerator hands it to WallToolPaths:
// shrunk to the outer wall's spacing, that drops outlines smaller than half the spacing squared and prints the rest
// only where thicker than min_feature_size (scaled).
static bool prints_nothing(const ExPolygon &island, const Flow &flow, float min_feature)
{
    const coord_t spacing = flow.scaled_spacing();
    for (const ExPolygon &piece : offset_ex(island, -float(flow.scaled_width() - spacing) / 2.f))
        if (std::abs(piece.contour.area()) >= sqr(double(spacing) / 2.) && !offset_ex(piece, -min_feature / 2.f).empty())
            return false;
    return true;
}

// Whether the Arachne wall generator prints anything of an island, run as PerimeterGenerator::process_arachne runs it: the
// island simplified, shrunk for the outer wall (precise_outer_wall included), with the region's wall count and flows. Unlike
// prints_nothing, this also sees the single line of a small round island dropped for being shorter than the minimum wall
// length.
static bool arachne_prints(const ExPolygon &island, const Flow &outer, const Flow &inner, const PrintRegionConfig &config,
                           const PrintConfig &print_config, const Arachne::WallToolPathsParams &params, coordf_t layer_height)
{
    const double  resolution = scaled<double>(std::max(print_config.resolution.value, EPSILON)) *
                              (print_config.enable_arc_fitting.value == ArcFittingMode::Enabled ? 0.2 : 1.);
    const bool    precise    = config.precise_outer_wall && config.wall_sequence == WallSequence::InnerOuter;
    const coord_t inset      = (outer.scaled_width() - outer.scaled_spacing()) / 2;
    const Polygons outline   = to_polygons(offset_ex(island.simplify_p(resolution), -float(precise ? 2 * inset : inset)));
    if (outline.empty())
        return false;
    Arachne::WallToolPaths paths(outline, outer.scaled_spacing(), inner.scaled_spacing(), size_t(std::max(config.wall_loops.value, 1)),
                                 precise ? -inset : 0, layer_height, params);
    const std::vector<Arachne::VariableWidthLines> &toolpaths = paths.getToolPaths();
    return std::any_of(toolpaths.begin(), toolpaths.end(), [](const Arachne::VariableWidthLines &lines) { return !lines.empty(); });
}

// paint_unprintable_areas: color painting can cut an island of a layer into areas of different filaments that the wall
// generator prints nothing of, each on its own (see prints_nothing), though it would print the island as a whole. Such
// an area goes to another filament of its island: to one that prints and that it touches, directly or through other
// such areas, or where nothing of the island prints, the whole island to one of its own filaments. The mode decides
// among several. Regions with the same wall filament are printed together, so an area is all of one filament that
// touches. It moves to its part's region of the new filament; with paint_keep_within_part, only where that filament may
// take area from the part, unless cross_parts lets it go to the region of a neighbouring part that has the filament.
// Parts meet only within the precision of their meshes, so an area in a hole of what prints around it counts as touching
// what lies less than twice gap from it, and when it moves it takes the gap to its new region with it: a speck of one
// part in a hole of another, as a submerged peak's tip in a layer of the water over it, would otherwise be an island of
// its own, and the hole a wall loop around it. Outside, as a peak of land just above the water beside a shore, only
// what it touches counts: such a speck is land, not a tip under the water.
// regions are the layer's regions by print object region id.
template<typename MayTake>
static void capture_unprintable_paint(const Layer &layer, const PrintObjectRegions::LayerRangeRegions &layer_range,
                                      const std::vector<ExPolygons *> &regions, const PaintUnprintableAreas mode,
                                      const float min_feature, const MayTake &may_take, const bool cross_parts, const float gap)
{
    const float reach = float(SCALED_EPSILON) + 2.f * gap;
    const int           num_regions = int(regions.size());
    std::vector<int>    filament(num_regions, -1);
    std::map<int, Flow> flow_of;
    for (int region_id = 0; region_id < num_regions; ++region_id) {
        if (regions[region_id]->empty())
            continue;
        const LayerRegion &layerm = *layer.get_region(region_id);
        filament[region_id]       = int(layerm.region().config().outer_wall_filament_id.value);
        flow_of.emplace(filament[region_id], layerm.flow(frExternalPerimeter));
    }
    if (flow_of.size() < 2)
        return;
    // The region of each part for each filament: the part's own, and those of the filaments painted on it. Parts with
    // identical settings share a region, and a painted region can be the region of another part, or the painted
    // region of several parts for a filament: a region has all of those as parents.
    std::map<std::pair<int, int>, int> region_for;
    std::vector<std::vector<int>>      parents(num_regions);
    auto add_parent = [&parents](int region_id, int parent_id) {
        if (std::find(parents[region_id].begin(), parents[region_id].end(), parent_id) == parents[region_id].end())
            parents[region_id].emplace_back(parent_id);
    };
    for (const PrintObjectRegions::VolumeRegion &volume_region : layer_range.volume_regions)
        if (volume_region.region != nullptr && volume_region.region->print_object_region_id() < num_regions) {
            const int region_id = volume_region.region->print_object_region_id();
            add_parent(region_id, region_id);
            region_for.emplace(std::make_pair(region_id, int(volume_region.region->config().outer_wall_filament_id.value)), region_id);
        }
    for (const PrintObjectRegions::PaintedRegion &painted : layer_range.painted_regions) {
        const PrintRegion &parent_region = *layer_range.volume_regions[painted.parent].region;
        const int          region_id     = painted.region->print_object_region_id();
        const int          parent_id     = parent_region.print_object_region_id();
        if (region_id == parent_id || region_id >= num_regions || parent_id >= num_regions)
            continue;
        add_parent(region_id, parent_id);
        if (may_take(int(painted.extruder_id), parent_region))
            region_for.emplace(std::make_pair(parent_id, int(painted.region->config().outer_wall_filament_id.value)), region_id);
    }

    struct Area { ExPolygon expolygon; BoundingBox box; int filament; bool prints; };
    std::vector<Area> areas;
    {
        std::map<int, ExPolygons> by_filament;
        for (int region_id = 0; region_id < num_regions; ++region_id)
            if (filament[region_id] >= 0)
                append(by_filament[filament[region_id]], *regions[region_id]);
        for (auto &[filament_id, expolygons] : by_filament)
            for (ExPolygon &expolygon : union_ex(expolygons)) {
                const bool        prints = !prints_nothing(expolygon, flow_of.at(filament_id), min_feature);
                const BoundingBox box    = get_extents(expolygon.contour);
                areas.push_back({ std::move(expolygon), box, filament_id, prints });
            }
    }
    if (std::all_of(areas.begin(), areas.end(), [](const Area &area) { return area.prints; }))
        return;

    std::vector<int> target(areas.size(), -1); // The filament an area goes to.
    Polygons         all;
    for (const Area &area : areas)
        append(all, to_polygons(area.expolygon));
    for (const ExPolygon &island : gap > 0.f ? closing_ex(all, gap) : union_ex(all)) {
        const BoundingBox   island_box = get_extents(island.contour);
        std::vector<size_t> in;
        bool                any_lost = false;
        for (size_t i = 0; i < areas.size(); ++i)
            if (island_box.overlap(areas[i].box) && island.contains(areas[i].expolygon.contour.front())) {
                in.emplace_back(i);
                any_lost = any_lost || !areas[i].prints;
            }
        if (!any_lost || in.size() < 2)
            continue;
        // What each area that prints nothing touches: directly, or across the meshes' gap where it lies in a hole of
        // what prints around it.
        Polygons printing;
        for (size_t i : in)
            if (areas[i].prints)
                append(printing, to_polygons(areas[i].expolygon));
        const ExPolygons                 around = gap > 0.f ? closing_ex(printing, gap) : union_ex(printing);
        std::vector<std::vector<size_t>> touching(in.size());
        for (size_t a = 0; a < in.size(); ++a) {
            const Area &area = areas[in[a]];
            if (area.prints)
                continue;
            const Point      &inside   = area.expolygon.contour.front();
            const bool        enclosed = std::any_of(around.begin(), around.end(), [&inside](const ExPolygon &e) { return e.contour.contains(inside); });
            const float       within   = enclosed ? reach : float(SCALED_EPSILON);
            const BoundingBox box      = area.box.inflated(coord_t(2.f * within));
            const ExPolygons  grown    = offset_ex(area.expolygon, within);
            for (size_t b = 0; b < in.size(); ++b)
                if (b != a && areas[in[b]].box.overlap(box) &&
                    !intersection_ex(ClipperUtils::clip_clipper_polygons_with_subject_bbox(areas[in[b]].expolygon, box), grown).empty())
                    touching[a].emplace_back(b);
        }
        // Groups of such areas that touch each other, and the filaments each group may go to.
        std::vector<char> grouped(in.size(), 0);
        for (size_t seed = 0; seed < in.size(); ++seed) {
            if (areas[in[seed]].prints || grouped[seed])
                continue;
            std::vector<size_t> group{ seed };
            grouped[seed] = 1;
            for (size_t k = 0; k < group.size(); ++k)
                for (size_t b : touching[group[k]])
                    if (!areas[in[b]].prints && !grouped[b]) {
                        grouped[b] = 1;
                        group.emplace_back(b);
                    }
            std::map<int, double> candidates; // filament -> area
            std::vector<char>     counted(in.size(), 0);
            for (size_t a : group)
                for (size_t b : touching[a])
                    if (areas[in[b]].prints && !counted[b]) {
                        counted[b] = 1;
                        candidates[areas[in[b]].filament] += areas[in[b]].expolygon.area();
                    }
            if (candidates.empty()) {
                // Nothing of the island prints: the group is the whole island.
                if (prints_nothing(island, flow_of.at(areas[in[seed]].filament), min_feature))
                    continue;
                for (size_t a : group)
                    candidates[areas[in[a]].filament] += areas[in[a]].expolygon.area();
            }
            int chosen = -1;
            switch (mode) {
            case PaintUnprintableAreas::LargestArea:
                chosen = std::max_element(candidates.begin(), candidates.end(),
                                          [](const auto &l, const auto &r) { return l.second < r.second; })->first;
                break;
            case PaintUnprintableAreas::FilamentOrder: chosen = candidates.begin()->first; break;
            default: chosen = candidates.rbegin()->first; break;
            }
            for (size_t a : group)
                if (areas[in[a]].filament != chosen)
                    target[in[a]] = chosen;
        }
    }

    std::vector<ExPolygons> removed(num_regions), added(num_regions);
    for (size_t i = 0; i < areas.size(); ++i) {
        if (target[i] < 0)
            continue;
        const Area &area = areas[i];
        for (int region_id = 0; region_id < num_regions; ++region_id) {
            if (filament[region_id] != area.filament)
                continue;
            ExPolygons part = intersection_ex(ClipperUtils::clip_clipper_polygons_with_subject_bbox(*regions[region_id], area.box.inflated(SCALED_EPSILON)),
                                              ExPolygons{ area.expolygon });
            if (part.empty())
                continue;
            int target_id = -1;
            for (int parent_id : parents[region_id])
                if (auto it = region_for.find({ parent_id, target[i] }); it != region_for.end()) {
                    target_id = it->second;
                    break;
                }
            // Otherwise the area crosses into the part next to it that has the filament.
            if (target_id < 0 && cross_parts) {
                const BoundingBox box     = area.box.inflated(coord_t(2.f * reach));
                const ExPolygons  touched = offset_ex(part, reach);
                for (int other = 0; other < num_regions && target_id < 0; ++other)
                    if (filament[other] == target[i] &&
                        !intersection_ex(ClipperUtils::clip_clipper_polygons_with_subject_bbox(*regions[other], box), touched).empty())
                        target_id = other;
                // In a whole island, the filament may touch the area only through other areas that move.
                for (int other = 0; other < num_regions && target_id < 0; ++other)
                    if (filament[other] == target[i])
                        target_id = other;
            }
            if (target_id < 0)
                continue;
            append(removed[region_id], part);
            append(added[target_id], std::move(part));
        }
    }
    for (int region_id = 0; region_id < num_regions; ++region_id) {
        if (!removed[region_id].empty())
            *regions[region_id] = diff_ex(*regions[region_id], removed[region_id]);
        if (!added[region_id].empty()) {
            append(*regions[region_id], added[region_id]);
            *regions[region_id] = union_ex(*regions[region_id]);
        }
    }
    if (gap <= 0.f)
        return;
    // The gaps around what moved, between it and its neighbours, go to the region it joined.
    Polygons occupied;
    for (const ExPolygons *region : regions)
        append(occupied, to_polygons(*region));
    occupied = union_(occupied);
    for (int region_id = 0; region_id < num_regions; ++region_id) {
        if (added[region_id].empty())
            continue;
        const Polygons    near = offset(added[region_id], reach);
        const BoundingBox box  = get_extents(near).inflated(coord_t(gap) + SCALED_EPSILON);
        ExPolygons        fill = diff_ex(intersection_ex(closing_ex(ClipperUtils::clip_clipper_polygons_with_subject_bbox(occupied, box), gap), near),
                                         occupied);
        if (fill.empty())
            continue;
        append(occupied, to_polygons(fill));
        append(*regions[region_id], std::move(fill));
        *regions[region_id] = union_ex(*regions[region_id]);
    }
}

// Slicing closes gaps narrower than twice slice_closing_radius within a part, but painted areas and the slices of
// neighbouring parts are cut from one another along lines that their meshes give only within their precision, and on a
// shallow slope a height difference of micrometres moves such a line by tens of them. The cuts leave zero-width slits,
// spikes and pinched holes in the regions. The wall generator shrinks a region by half the outer wall's spacing first,
// which opens each slit into a gap that splits the region, in places into pieces too narrow to print, as along a low
// island just above the water around it. So each region loses its zero-width spikes, as a slit's other side is often
// one of the region beside it, and is then closed as within a part, where no other region lies and nothing was dropped
// for Z contouring.
template<typename ThrowOnCancel>
static void close_region_slits(PrintObject &print_object, ThrowOnCancel throw_on_cancel)
{
    const float radius = scaled<float>(print_object.config().slice_closing_radius.value);
    if (radius <= 0.f)
        return;
    tbb::parallel_for(tbb::blocked_range<size_t>(0, print_object.layer_count()), [&print_object, radius, throw_on_cancel](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++layer_id) {
            throw_on_cancel();
            Layer &layer = *print_object.get_layer(int(layer_id));
            if (layer.region_count() < 2)
                continue;
            const size_t             num_regions = size_t(layer.region_count());
            std::vector<ExPolygons>  slices(num_regions);
            std::vector<BoundingBox> boxes(num_regions);
            Polygons                 dropped;
            for (size_t region_id = 0; region_id < num_regions; ++region_id) {
                const LayerRegion &layerm = *layer.get_region(int(region_id));
                append(dropped, to_polygons(layerm.zaa_dropped));
                if (layerm.slices.empty())
                    continue;
                slices[region_id] = opening_ex(to_expolygons(layerm.slices.surfaces), scaled<float>(10. * EPSILON));
                if (!slices[region_id].empty())
                    boxes[region_id] = get_extents(slices[region_id]);
            }
            for (size_t region_id = 0; region_id < num_regions; ++region_id) {
                if (slices[region_id].empty())
                    continue;
                ExPolygons        closed = closing_ex(slices[region_id], radius);
                const BoundingBox box    = get_extents(closed).inflated(coord_t(radius));
                Polygons          others = ClipperUtils::clip_clipper_polygons_with_subject_bbox(dropped, box);
                for (size_t other_id = 0; other_id < num_regions; ++other_id)
                    if (other_id != region_id && boxes[other_id].defined && boxes[other_id].overlap(box))
                        append(others, ClipperUtils::clip_clipper_polygons_with_subject_bbox(to_polygons(slices[other_id]), box));
                slices[region_id] = others.empty() ? std::move(closed) : diff_ex(closed, others);
                boxes[region_id]  = slices[region_id].empty() ? BoundingBox() : get_extents(slices[region_id]);
            }
            for (size_t region_id = 0; region_id < num_regions; ++region_id)
                if (!layer.get_region(int(region_id))->slices.empty() || !slices[region_id].empty())
                    layer.get_region(int(region_id))->slices.set(std::move(slices[region_id]), stInternal);
        }
    });
}

// paint_parts_take_over: paint of a filament that is connected to a part of that filament, within a layer where they
// touch and between layers where they overlap, moves to that part's region and prints with its settings. A connected
// set goes as a whole to the part with the most contact; parts whose walls are generated together anyway count
// together. Only regions change, never a filament. See "Parts taking over paint of their filament" in
// docs/HLSD/minimum-paint-depth.md.
template<typename ThrowOnCancel>
static void take_over_painted_areas(PrintObject &print_object, ThrowOnCancel throw_on_cancel)
{
    using Chain               = std::vector<const ModelVolume *>;
    const auto &layer_ranges  = print_object.shared_regions()->layer_ranges;
    const int   num_regions   = int(print_object.num_printing_regions());
    const int   num_layers    = int(print_object.layer_count());
    auto        filament_of   = [&print_object](int region_id) {
        return print_object.printing_region(size_t(region_id)).config().outer_wall_filament_id.value;
    };

    // Per layer range: the part (index into parts) whose region each region is, the painted regions that are no
    // part's, the modifiers over each of those, and the part's region under given modifiers.
    struct RangeRegions
    {
        std::vector<int>                  owner;
        std::vector<std::vector<Chain>>   chains;
        std::map<std::pair<int, Chain>, int> target;
    };
    std::vector<const ModelVolume *> parts;
    std::vector<RangeRegions>        ranges(layer_ranges.size());
    std::set<int>                    filaments;
    for (size_t range_idx = 0; range_idx < layer_ranges.size(); ++range_idx) {
        const PrintObjectRegions::LayerRangeRegions &layer_range = layer_ranges[range_idx];
        RangeRegions                                &out         = ranges[range_idx];
        out.owner.assign(num_regions, -1);
        out.chains.assign(num_regions, {});
        // The part a volume region belongs to, and the modifiers between them.
        auto part_of = [&layer_range](int idx, Chain &chain) -> const ModelVolume * {
            chain.clear();
            for (; idx >= 0; idx = layer_range.volume_regions[idx].parent) {
                const ModelVolume *volume = layer_range.volume_regions[idx].model_volume;
                if (volume == nullptr)
                    return nullptr;
                if (volume->is_model_part())
                    return volume;
                chain.emplace_back(volume);
            }
            return nullptr;
        };
        Chain chain;
        for (int idx = 0; idx < int(layer_range.volume_regions.size()); ++idx) {
            const PrintObjectRegions::VolumeRegion &volume_region = layer_range.volume_regions[idx];
            const ModelVolume                      *part          = volume_region.region ? part_of(idx, chain) : nullptr;
            if (part == nullptr)
                continue;
            const int owner     = int(std::find(parts.begin(), parts.end(), part) - parts.begin());
            if (owner == int(parts.size()))
                parts.emplace_back(part);
            const int region_id = volume_region.region->print_object_region_id();
            if (out.owner[region_id] < 0)
                out.owner[region_id] = owner;
            out.target.emplace(std::make_pair(owner, chain), region_id);
        }
        std::set<int> owned_filaments;
        for (int region_id = 0; region_id < num_regions; ++region_id)
            if (out.owner[region_id] >= 0)
                owned_filaments.insert(filament_of(region_id));
        for (const PrintObjectRegions::PaintedRegion &painted : layer_range.painted_regions) {
            const int region_id = painted.region->print_object_region_id();
            // A painted region shared with a part's region already has that part's settings.
            if (out.owner[region_id] >= 0 || part_of(painted.parent, chain) == nullptr)
                continue;
            if (std::find(out.chains[region_id].begin(), out.chains[region_id].end(), chain) == out.chains[region_id].end())
                out.chains[region_id].emplace_back(chain);
            if (owned_filaments.count(filament_of(region_id)))
                filaments.insert(filament_of(region_id));
        }
    }
    if (filaments.empty())
        return;

    std::vector<size_t> range_of_layer(num_layers);
    {
        auto it = layer_range_first(layer_ranges, print_object.get_layer(0)->slice_z);
        for (int layer_id = 0; layer_id < num_layers; ++layer_id) {
            it                       = layer_range_next(layer_ranges, it, print_object.get_layer(layer_id)->slice_z);
            range_of_layer[layer_id] = size_t(it - layer_ranges.begin());
        }
    }
    auto is_candidate = [&](int layer_id, int region_id) {
        const RangeRegions &range = ranges[range_of_layer[layer_id]];
        return range.owner[region_id] < 0 && !range.chains[region_id].empty();
    };

    // The islands of each filament per layer: what touches of all its regions.
    struct Island
    {
        int                                 filament;
        ExPolygon                           shape;
        BoundingBox                         bbox;
        std::vector<std::pair<int, size_t>> candidates; // region, surface
        ExPolygons                          candidate;
        std::vector<std::pair<int, ExPolygons>> owners;  // part, its area
        std::vector<std::pair<int, double>> borders;     // part, length of its border with the candidate area in mm
    };
    std::vector<std::vector<Island>> islands(num_layers);
    tbb::parallel_for(tbb::blocked_range<int>(0, num_layers), [&](const tbb::blocked_range<int> &range) {
        for (int layer_id = range.begin(); layer_id < range.end(); ++layer_id) {
            throw_on_cancel();
            const Layer        &layer  = *print_object.get_layer(layer_id);
            const RangeRegions &ranges_here = ranges[range_of_layer[layer_id]];
            for (const int filament : filaments) {
                std::vector<std::pair<int, size_t>> pieces;
                Polygons                            all;
                for (int region_id = 0; region_id < num_regions; ++region_id) {
                    const bool candidate = is_candidate(layer_id, region_id);
                    if (filament_of(region_id) != filament || (!candidate && ranges_here.owner[region_id] < 0))
                        continue;
                    const Surfaces &surfaces = layer.get_region(region_id)->slices.surfaces;
                    for (size_t i = 0; i < surfaces.size(); ++i) {
                        pieces.emplace_back(region_id, i);
                        append(all, to_polygons(surfaces[i].expolygon));
                    }
                }
                if (pieces.empty())
                    continue;
                const size_t first = islands[layer_id].size();
                for (ExPolygon &shape : union_safety_offset_ex(all)) {
                    Island island;
                    island.filament = filament;
                    island.bbox     = get_extents(shape);
                    island.shape    = std::move(shape);
                    islands[layer_id].emplace_back(std::move(island));
                }
                for (const auto &[region_id, surface_idx] : pieces) {
                    const ExPolygon  &piece = layer.get_region(region_id)->slices.surfaces[surface_idx].expolygon;
                    const BoundingBox box   = get_extents(piece);
                    // Each piece lies within one island. Its box picks it, unless the boxes of several islands hold it.
                    Island *home    = nullptr;
                    int     holders = 0;
                    for (size_t i = first; i < islands[layer_id].size(); ++i)
                        if (islands[layer_id][i].bbox.inflated(SCALED_EPSILON).contains(box) && holders++ == 0)
                            home = &islands[layer_id][i];
                    if (holders > 1) {
                        home = nullptr;
                        for (size_t i = first; i < islands[layer_id].size() && home == nullptr; ++i)
                            if (islands[layer_id][i].bbox.inflated(SCALED_EPSILON).contains(box) &&
                                !intersection_ex(piece, to_polygons(islands[layer_id][i].shape)).empty())
                                home = &islands[layer_id][i];
                    }
                    if (home == nullptr)
                        continue;
                    if (is_candidate(layer_id, region_id)) {
                        home->candidates.emplace_back(region_id, surface_idx);
                        home->candidate.emplace_back(piece);
                    } else {
                        const int owner = ranges_here.owner[region_id];
                        auto      it    = std::find_if(home->owners.begin(), home->owners.end(), [owner](const auto &o) { return o.first == owner; });
                        if (it == home->owners.end())
                            home->owners.emplace_back(owner, ExPolygons{ piece });
                        else
                            it->second.emplace_back(piece);
                    }
                }
                const float probe = scaled<float>(0.01);
                for (size_t i = first; i < islands[layer_id].size(); ++i) {
                    Island &island   = islands[layer_id][i];
                    island.candidate = union_ex(island.candidate);
                    for (auto &[owner, area] : island.owners) {
                        area = union_ex(area);
                        if (!island.candidate.empty()) {
                            const double touching = Slic3r::area(intersection_ex(offset_ex(area, probe), island.candidate));
                            if (touching > 0.)
                                island.borders.emplace_back(owner, touching / probe * SCALING_FACTOR);
                        }
                    }
                }
            }
        }
    });

    // Islands are numbered across all layers; links join them between consecutive layers where they overlap, and
    // carry the contact of a part's area in one with the candidate area in the other.
    std::vector<size_t> first_island(num_layers + 1, 0);
    for (int layer_id = 0; layer_id < num_layers; ++layer_id)
        first_island[layer_id + 1] = first_island[layer_id] + islands[layer_id].size();
    struct Contact { size_t island; int owner; double mm2; int layer; double border; };
    std::vector<std::vector<std::pair<size_t, size_t>>> links(num_layers);
    std::vector<std::vector<Contact>>                   contacts(num_layers);
    tbb::parallel_for(tbb::blocked_range<int>(0, num_layers), [&](const tbb::blocked_range<int> &range) {
        for (int layer_id = range.begin(); layer_id < range.end(); ++layer_id) {
            throw_on_cancel();
            const double height = print_object.get_layer(layer_id)->height;
            for (size_t i = 0; i < islands[layer_id].size(); ++i) {
                const Island &island = islands[layer_id][i];
                for (const auto &[owner, border] : island.borders)
                    contacts[layer_id].push_back({ first_island[layer_id] + i, owner, border * height, layer_id, border });
            }
            if (layer_id + 1 == num_layers)
                continue;
            for (size_t i = 0; i < islands[layer_id].size(); ++i) {
                const Island &below = islands[layer_id][i];
                for (size_t j = 0; j < islands[layer_id + 1].size(); ++j) {
                    const Island &above = islands[layer_id + 1][j];
                    if (below.filament != above.filament || !below.bbox.overlap(above.bbox) ||
                        intersection_ex(below.shape, to_polygons(above.shape)).empty())
                        continue;
                    const size_t a = first_island[layer_id] + i;
                    links[layer_id].emplace_back(a, first_island[layer_id + 1] + j);
                    auto overlap = [&](const ExPolygons &candidate, const std::vector<std::pair<int, ExPolygons>> &owners) {
                        if (!candidate.empty())
                            for (const auto &[owner, area] : owners) {
                                const double mm2 = Slic3r::area(intersection_ex(candidate, area)) * SCALING_FACTOR * SCALING_FACTOR;
                                if (mm2 > 0.)
                                    contacts[layer_id].push_back({ a, owner, mm2, layer_id, 0. });
                            }
                    };
                    overlap(below.candidate, above.owners);
                    overlap(above.candidate, below.owners);
                }
            }
        }
    });

    std::vector<size_t> set_of(first_island.back());
    std::iota(set_of.begin(), set_of.end(), size_t(0));
    auto find = [&set_of](size_t i) {
        while (set_of[i] != i)
            i = set_of[i] = set_of[set_of[i]];
        return i;
    };
    for (const auto &layer_links : links)
        for (const auto &[a, b] : layer_links)
            set_of[find(a)] = find(b);

    // Each connected set's parts by contact, ties to the part that reaches the set lowest, then with the longer
    // border there, then the lower region number.
    struct Score { double contact { 0. }; int lowest { std::numeric_limits<int>::max() }; double border { 0. }; };
    std::map<size_t, std::map<int, Score>> scores;
    std::set<size_t>                       with_candidate;
    for (int layer_id = 0; layer_id < num_layers; ++layer_id)
        for (size_t i = 0; i < islands[layer_id].size(); ++i)
            if (!islands[layer_id][i].candidates.empty())
                with_candidate.insert(find(first_island[layer_id] + i));
    for (int layer_id = 0; layer_id < num_layers; ++layer_id)
        for (const Contact &contact : contacts[layer_id]) {
            const size_t set = find(contact.island);
            if (!with_candidate.count(set))
                continue;
            Score &score = scores[set][contact.owner];
            score.contact += contact.mm2;
            if (contact.layer < score.lowest) {
                score.lowest = contact.layer;
                score.border = contact.border;
            } else if (contact.layer == score.lowest)
                score.border += contact.border;
        }
    // A part's own region in the first layer range that has it: what decides whether parts' walls go together.
    std::vector<int> base_region(parts.size(), -1);
    for (const RangeRegions &range : ranges)
        for (int owner = 0; owner < int(parts.size()); ++owner)
            if (auto it = range.target.find({ owner, Chain() }); base_region[owner] < 0 && it != range.target.end())
                base_region[owner] = it->second;
    const Print &print = *print_object.print();
    auto better = [&base_region](const std::pair<int, Score> &a, const std::pair<int, Score> &b) {
        if (a.second.contact != b.second.contact)
            return a.second.contact > b.second.contact;
        if (a.second.lowest != b.second.lowest)
            return a.second.lowest < b.second.lowest;
        if (a.second.border != b.second.border)
            return a.second.border > b.second.border;
        return base_region[a.first] < base_region[b.first];
    };
    std::map<size_t, int> winner;
    for (const auto &[set, by_owner] : scores) {
        std::vector<std::pair<int, Score>> owners(by_owner.begin(), by_owner.end());
        std::vector<int>                   group(owners.size());
        std::vector<double>                group_contact(owners.size(), 0.);
        for (size_t i = 0; i < owners.size(); ++i) {
            group[i] = int(i);
            for (size_t j = 0; j < i; ++j)
                if (base_region[owners[i].first] >= 0 && base_region[owners[j].first] >= 0 &&
                    Layer::is_perimeter_compatible(print, print_object.printing_region(base_region[owners[i].first]),
                                                   print_object.printing_region(base_region[owners[j].first]))) {
                    group[i] = group[j];
                    break;
                }
            group_contact[group[i]] += owners[i].second.contact;
        }
        size_t best = 0;
        for (size_t i = 1; i < owners.size(); ++i) {
            const double a = group_contact[group[i]], b = group_contact[group[best]];
            if (a > b || (a == b && better(owners[i], owners[best])))
                best = i;
        }
        for (size_t i = 0; i < owners.size(); ++i)
            if (group[i] == group[best] && better(owners[i], owners[best]))
                best = i;
        winner[set] = owners[best].first;
    }
    if (winner.empty())
        return;

    // A candidate piece goes to the winning part's region under the same modifiers, or else to its own region. A
    // height range the part doesn't reach has no region of it; then its region in the nearest range that has one.
    auto target_region = [&ranges](size_t range_idx, int owner, const std::vector<Chain> &chains) {
        auto in = [owner, &chains](const RangeRegions &range) {
            for (const Chain &chain : chains)
                if (auto it = range.target.find({ owner, chain }); it != range.target.end())
                    return it->second;
            auto it = range.target.find({ owner, Chain() });
            return it == range.target.end() ? -1 : it->second;
        };
        for (size_t dist = 0; dist < ranges.size(); ++dist) {
            if (dist <= range_idx)
                if (const int region_id = in(ranges[range_idx - dist]); region_id >= 0)
                    return region_id;
            if (range_idx + dist < ranges.size())
                if (const int region_id = in(ranges[range_idx + dist]); region_id >= 0)
                    return region_id;
        }
        return -1;
    };
    tbb::parallel_for(tbb::blocked_range<int>(0, num_layers), [&](const tbb::blocked_range<int> &range) {
        for (int layer_id = range.begin(); layer_id < range.end(); ++layer_id) {
            throw_on_cancel();
            Layer                  &layer = *print_object.get_layer(layer_id);
            const RangeRegions     &here  = ranges[range_of_layer[layer_id]];
            std::vector<std::vector<size_t>> removed(num_regions);
            std::vector<ExPolygons>          added(num_regions);
            for (size_t i = 0; i < islands[layer_id].size(); ++i) {
                const Island &island = islands[layer_id][i];
                if (island.candidates.empty())
                    continue;
                auto it = winner.find(find(first_island[layer_id] + i));
                if (it == winner.end())
                    continue;
                for (const auto &[region_id, surface_idx] : island.candidates) {
                    const int target = target_region(range_of_layer[layer_id], it->second, here.chains[region_id]);
                    if (target < 0)
                        continue;
                    removed[region_id].emplace_back(surface_idx);
                    added[target].emplace_back(layer.get_region(region_id)->slices.surfaces[surface_idx].expolygon);
                }
            }
            for (int region_id = 0; region_id < num_regions; ++region_id) {
                if (removed[region_id].empty() && added[region_id].empty())
                    continue;
                LayerRegion &layerm = *layer.get_region(region_id);
                std::sort(removed[region_id].begin(), removed[region_id].end());
                ExPolygons kept;
                for (size_t i = 0; i < layerm.slices.surfaces.size(); ++i)
                    if (!std::binary_search(removed[region_id].begin(), removed[region_id].end(), i))
                        kept.emplace_back(std::move(layerm.slices.surfaces[i].expolygon));
                if (!added[region_id].empty()) {
                    append(kept, std::move(added[region_id]));
                    kept = closing_ex(kept, scaled<float>(10. * EPSILON));
                }
                layerm.slices.set(std::move(kept), stInternal);
            }
        }
    });
}

template<typename ThrowOnCancel>
static inline void apply_mm_segmentation(PrintObject &print_object, ThrowOnCancel throw_on_cancel)
{
    // Returns MM segmentation based on painting in MM segmentation gizmo
    std::vector<std::vector<ExPolygons>> segmentation = multi_material_segmentation_by_painting(print_object, throw_on_cancel);
    assert(segmentation.size() == print_object.layer_count());

    // paint_keep_within_part: a painted filament may only take area from the regions of parts that carry it, painted
    // or as the filament of a part whose surface counts as painted. The filament of a part whose surface counts as
    // painted crosses into other parts. Regions are shared by parts with identical configs, so such parts count as one.
    const bool                   keep_within_part = print_object.config().paint_keep_within_part.value;
    // paint_unprintable_areas follows the Arachne wall generator's limits.
    const PaintUnprintableAreas  unprintable_mode = print_object.config().wall_generator.value == PerimeterGeneratorType::Arachne ?
                                                        print_object.config().paint_unprintable_areas.value : PaintUnprintableAreas::Off;
    const bool                   unprintable_cross_parts = !keep_within_part || print_object.config().paint_unprintable_areas_cross_parts.value;
    const PrintRegionConfig     &default_region_config = print_object.print()->default_region_config();
    const auto                  &all_layer_ranges = print_object.shared_regions()->layer_ranges;
    std::vector<bool>            crosses_parts(size_t(EnforcerBlockerType::ExtruderMax) + 1, false);
    std::vector<std::map<const PrintRegion *, std::vector<bool>>> carried_by_region(all_layer_ranges.size());
    if (keep_within_part)
        for (size_t range_idx = 0; range_idx < all_layer_ranges.size(); ++range_idx) {
            const PrintObjectRegions::LayerRangeRegions &layer_range = all_layer_ranges[range_idx];
            for (const PrintObjectRegions::VolumeRegion &volume_region : layer_range.volume_regions) {
                if (volume_region.region == nullptr)
                    continue;
                // A modifier's region belongs to the part it modifies.
                const ModelVolume *part   = volume_region.model_volume;
                int                parent = volume_region.parent;
                while (part != nullptr && !part->is_model_part() && parent >= 0) {
                    part   = layer_range.volume_regions[parent].model_volume;
                    parent = layer_range.volume_regions[parent].parent;
                }
                if (part == nullptr || !part->is_model_part())
                    continue;
                std::vector<bool> &carried = carried_by_region[range_idx][volume_region.region];
                carried.resize(crosses_parts.size(), false);
                const std::vector<bool> &used = part->mmu_segmentation_facets.get_data().used_states;
                for (size_t state = 1; state < std::min(used.size(), carried.size()); ++state)
                    carried[state] = carried[state] || used[state];
                if (volume_surface_counts_as_paint(*part, default_region_config) && part->extruder_id() > 0 &&
                    size_t(part->extruder_id()) < carried.size()) {
                    carried[part->extruder_id()]       = true;
                    crosses_parts[part->extruder_id()] = true;
                }
            }
        }

    // The regions of parts whose surface counts as painted, per layer range, and the slits they close (see below):
    // those slice_closing_radius closes within one part's slices, narrower than twice it.
    const float                                   slit_radius = scaled<float>(print_object.config().slice_closing_radius.value);
    std::vector<std::vector<const PrintRegion *>> surface_painted_regions(all_layer_ranges.size());
    for (size_t range_idx = 0; range_idx < all_layer_ranges.size() && slit_radius > 0.f; ++range_idx) {
        const PrintObjectRegions::LayerRangeRegions &layer_range = all_layer_ranges[range_idx];
        for (const PrintObjectRegions::VolumeRegion &volume_region : layer_range.volume_regions) {
            const ModelVolume *part   = volume_region.model_volume;
            int                parent = volume_region.parent;
            while (part != nullptr && !part->is_model_part() && parent >= 0) {
                part   = layer_range.volume_regions[parent].model_volume;
                parent = layer_range.volume_regions[parent].parent;
            }
            std::vector<const PrintRegion *> &regions = surface_painted_regions[range_idx];
            if (volume_region.region != nullptr && part != nullptr && volume_surface_counts_as_paint(*part, default_region_config) &&
                std::find(regions.begin(), regions.end(), volume_region.region) == regions.end())
                regions.push_back(volume_region.region);
        }
    }

    tbb::parallel_for(
        tbb::blocked_range<size_t>(0, segmentation.size(), std::max(segmentation.size() / 128, size_t(1))),
        [&print_object, &segmentation, throw_on_cancel, keep_within_part, &crosses_parts, &carried_by_region,
         &surface_painted_regions, slit_radius, unprintable_mode, unprintable_cross_parts](const tbb::blocked_range<size_t> &range) {
            const auto  &layer_ranges   = print_object.shared_regions()->layer_ranges;
            double       z              = print_object.get_layer(int(range.begin()))->slice_z;
            auto         it_layer_range = layer_range_first(layer_ranges, z);
            // BBS
            const size_t num_extruders = print_object.print()->config().filament_diameter.size();

            struct ByExtruder {
                ExPolygons  expolygons;
                BoundingBox bbox;
            };

            struct ByRegion {
                ExPolygons expolygons;
                bool       needs_merge { false };
            };

            std::vector<ByExtruder> by_extruder;
            std::vector<ByRegion>   by_region;
            for (size_t layer_id = range.begin(); layer_id < range.end(); ++layer_id) {
                throw_on_cancel();
                Layer &layer = *print_object.get_layer(int(layer_id));
                it_layer_range = layer_range_next(layer_ranges, it_layer_range, layer.slice_z);
                const PrintObjectRegions::LayerRangeRegions &layer_range = *it_layer_range;
                const auto &carried = carried_by_region[it_layer_range - layer_ranges.begin()];
                // Whether the painted filament (1-based) may take area from a region (see paint_keep_within_part).
                auto may_take = [keep_within_part, &crosses_parts, &carried](int extruder_id, const PrintRegion &region) {
                    if (!keep_within_part || (size_t(extruder_id) < crosses_parts.size() && crosses_parts[extruder_id]))
                        return true;
                    auto it = carried.find(&region);
                    return it != carried.end() && size_t(extruder_id) < it->second.size() && it->second[extruder_id];
                };
                // Gather per extruder expolygons.
                by_extruder.assign(num_extruders, ByExtruder());
                by_region.assign(layer.region_count(), ByRegion());
                bool layer_split = false;
                for (size_t extruder_id = 0; extruder_id < num_extruders; ++ extruder_id) {
                    ByExtruder &region = by_extruder[extruder_id];
                    append(region.expolygons, std::move(segmentation[layer_id][extruder_id]));
                    if (! region.expolygons.empty()) {
                        region.bbox = get_extents(region.expolygons);
                        layer_split = true;
                    }
                }

                if (!layer_split)
                    continue;

                // Split LayerRegions by by_extruder regions.
                // layer_range.painted_regions are sorted by extruder ID and parent PrintObject region ID.
                auto it_painted_region_begin = layer_range.painted_regions.cbegin();
                for (int parent_layer_region_idx = 0; parent_layer_region_idx < layer.region_count(); ++parent_layer_region_idx) {
                    if (it_painted_region_begin == layer_range.painted_regions.cend())
                        continue;

                    const LayerRegion &parent_layer_region = *layer.get_region(parent_layer_region_idx);
                    const PrintRegion &parent_print_region = parent_layer_region.region();
                    assert(parent_print_region.print_object_region_id() == parent_layer_region_idx);
                    if (parent_layer_region.slices.empty())
                        continue;

                    // Find the first PaintedRegion, which overrides the parent PrintRegion.
                    auto it_first_painted_region = std::find_if(it_painted_region_begin, layer_range.painted_regions.cend(), [&layer_range, &parent_print_region](const auto &painted_region) {
                        return layer_range.volume_regions[painted_region.parent].region->print_object_region_id() == parent_print_region.print_object_region_id();
                    });

                    if (it_first_painted_region == layer_range.painted_regions.cend())
                        continue; // This LayerRegion isn't overrides by any PaintedRegion.

                    assert(&parent_print_region == layer_range.volume_regions[it_first_painted_region->parent].region);

                    // Update the beginning PaintedRegion iterator for the next iteration.
                    it_painted_region_begin = it_first_painted_region;

                    const BoundingBox parent_layer_region_bbox = get_extents(parent_layer_region.slices.surfaces);
                    bool              self_trimmed             = false;
                    int               self_extruder_id         = -1; // 1-based extruder ID
                    for (int extruder_id = 1; extruder_id <= int(by_extruder.size()); ++extruder_id) {
                        const ByExtruder &segmented = by_extruder[extruder_id - 1];
                        if (!segmented.bbox.defined || !parent_layer_region_bbox.overlap(segmented.bbox) || !may_take(extruder_id, parent_print_region))
                            continue;

                        // Find the first target region iterator.
                        auto it_target_region = std::find_if(it_painted_region_begin, layer_range.painted_regions.cend(), [extruder_id](const auto &painted_region) {
                            return int(painted_region.extruder_id) >= extruder_id;
                        });

                        // Every painting extruder has a painted region for every parent region. Should the regions ever be
                        // out of date with the segmentation, skip the area rather than follow an invalid region.
                        if (it_target_region == layer_range.painted_regions.cend() || int(it_target_region->extruder_id) != extruder_id ||
                            layer_range.volume_regions[it_target_region->parent].region != &parent_print_region) {
                            BOOST_LOG_TRIVIAL(error) << "MM segmentation: no painted region for extruder " << extruder_id << " in object "
                                                     << print_object.model_object()->name << ", layer " << layer_id;
                            continue;
                        }

                        // Update the beginning PaintedRegion iterator for the next iteration.
                        it_painted_region_begin = it_target_region;

                        // FIXME: Don't trim by self, it is not reliable.
                        if (it_target_region->region == &parent_print_region) {
                            self_extruder_id = extruder_id;
                            continue;
                        }

                        // Steal from this region.
                        int        target_region_id = it_target_region->region->print_object_region_id();
                        ExPolygons stolen           = intersection_ex(parent_layer_region.slices.surfaces, segmented.expolygons);
                        if (!stolen.empty()) {
                            ByRegion &dst = by_region[target_region_id];
                            if (dst.expolygons.empty()) {
                                dst.expolygons = std::move(stolen);
                            } else {
                                append(dst.expolygons, std::move(stolen));
                                dst.needs_merge = true;
                            }
                        }
                    }

                    if (!self_trimmed) {
                        // Trim slices of this LayerRegion with all the MM regions.
                        Polygons mine = to_polygons(parent_layer_region.slices.surfaces);
                        for (auto &segmented : by_extruder) {
                            const int extruder_id = int(&segmented - by_extruder.data()) + 1;
                            if (extruder_id != self_extruder_id && segmented.bbox.defined && parent_layer_region_bbox.overlap(segmented.bbox) &&
                                may_take(extruder_id, parent_print_region)) {
                                mine = diff(mine, segmented.expolygons);
                                if (mine.empty())
                                    break;
                            }
                        }

                        // Filter out unprintable polygons produced by subtraction multi-material painted regions from layerm.region().
                        // ExPolygon returned from multi-material segmentation does not precisely match ExPolygons in layerm.region()
                        // (because of preprocessing of the input regions in multi-material segmentation). Therefore, subtraction from
                        // layerm.region() could produce a huge number of small unprintable regions for the model's base extruder.
                        // This could, on some models, produce bulges with the model's base color (#7109).
                        if (!mine.empty()) {
                            mine = opening(union_ex(mine), scaled<float>(5. * EPSILON), scaled<float>(5. * EPSILON));
                        }

                        if (!mine.empty()) {
                            ByRegion &dst = by_region[parent_print_region.print_object_region_id()];
                            if (dst.expolygons.empty()) {
                                dst.expolygons = union_ex(mine);
                            } else {
                                append(dst.expolygons, union_ex(mine));
                                dst.needs_merge = true;
                            }
                        }
                    }
                }

                for (ByRegion &src : by_region)
                    if (src.needs_merge) {
                        // Multiple regions were merged into one.
                        src.expolygons = closing_ex(src.expolygons, scaled<float>(10. * EPSILON));
                        src.needs_merge = false;
                    }

                // A part whose surface counts as painted fills an area of its filament next to another part, painted
                // there or of that filament, and the slices of the two parts meet only within the precision of their
                // meshes: in places micrometres apart. The wall generator merges the regions of a filament only where
                // they touch, so such a slit leaves the part a piece of its own beside the other's area, and a piece
                // that small or narrow prints nothing. The part's region takes the slits to the regions of its filament
                // that slice_closing_radius would close within one part.
                const std::vector<const PrintRegion *> &surface_painted = surface_painted_regions[it_layer_range - layer_ranges.begin()];
                if (!surface_painted.empty()) {
                    Polygons    occupied;
                    for (const ByRegion &src : by_region)
                        append(occupied, to_polygons(src.expolygons));
                    for (const PrintRegion *region : surface_painted) {
                        ByRegion &part = by_region[region->print_object_region_id()];
                        if (part.expolygons.empty())
                            continue;
                        ExPolygons same_filament;
                        for (int region_id = 0; region_id < layer.region_count(); ++region_id)
                            if (region_id != region->print_object_region_id() &&
                                layer.get_region(region_id)->region().config().outer_wall_filament_id.value ==
                                    region->config().outer_wall_filament_id.value)
                                append(same_filament, by_region[region_id].expolygons);
                        if (same_filament.empty())
                            continue;
                        const Polygons near_part  = offset(part.expolygons, slit_radius);
                        const Polygons near_other = offset(same_filament, slit_radius);
                        ExPolygons     slits;
                        for (ExPolygon &gap : diff_ex(closing_ex(union_ex(part.expolygons, same_filament), slit_radius), occupied))
                            if (!intersection(to_polygons(gap), near_part).empty() && !intersection(to_polygons(gap), near_other).empty())
                                slits.emplace_back(std::move(gap));
                        if (slits.empty())
                            continue;
                        append(occupied, to_polygons(slits));
                        append(part.expolygons, std::move(slits));
                        part.expolygons = union_ex(part.expolygons);
                    }
                }

                if (unprintable_mode != PaintUnprintableAreas::Off) {
                    std::vector<ExPolygons *> regions;
                    for (ByRegion &region : by_region)
                        regions.emplace_back(&region.expolygons);
                    const float min_feature = scaled<float>(
                        Arachne::make_paths_params(int(layer_id), print_object.config(), print_object.print()->config()).min_feature_size);
                    capture_unprintable_paint(layer, layer_range, regions, unprintable_mode, min_feature, may_take, unprintable_cross_parts,
                                              slit_radius);
                }

                // Re-create Surfaces of LayerRegions.
                for (int region_id = 0; region_id < layer.region_count(); ++region_id)
                    layer.get_region(region_id)->slices.set(std::move(by_region[region_id].expolygons), stInternal);
            }
        });

    if (print_object.config().paint_parts_take_over.value)
        take_over_painted_areas(print_object, throw_on_cancel);
    close_region_slits(print_object, throw_on_cancel);
}

// Returns whether any geometry moved to a fuzzy skin region, which is what makes an object print
// painted fuzzy skin.
template<typename ThrowOnCancel>
bool apply_fuzzy_skin_segmentation(PrintObject &print_object, ThrowOnCancel throw_on_cancel)
{
    // Returns fuzzy skin segmentation based on painting in the fuzzy skin painting gizmo.
    std::vector<std::vector<ExPolygons>> segmentation = fuzzy_skin_segmentation_by_painting(print_object, throw_on_cancel);
    assert(segmentation.size() == print_object.layer_count());

    struct ByRegion
    {
        ExPolygons expolygons;
        bool       needs_merge { false };
    };

    std::atomic<bool> any_geometry_moved { false };

    tbb::parallel_for(tbb::blocked_range<size_t>(0, segmentation.size(), std::max(segmentation.size() / 128, size_t(1))), [&print_object, &segmentation, &any_geometry_moved, throw_on_cancel](const tbb::blocked_range<size_t> &range) {
        const auto &layer_ranges   = print_object.shared_regions()->layer_ranges;
        auto        it_layer_range = layer_range_first(layer_ranges, print_object.get_layer(int(range.begin()))->slice_z);

        for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++layer_idx) {
            throw_on_cancel();

            Layer &layer = *print_object.get_layer(int(layer_idx));
            it_layer_range = layer_range_next(layer_ranges, it_layer_range, layer.slice_z);
            const PrintObjectRegions::LayerRangeRegions &layer_range = *it_layer_range;

            assert(segmentation[layer_idx].size() == 1);
            const ExPolygons &fuzzy_skin_segmentation      = segmentation[layer_idx][0];
            const BoundingBox fuzzy_skin_segmentation_bbox = get_extents(fuzzy_skin_segmentation);
            if (fuzzy_skin_segmentation.empty())
                continue;

            // Split LayerRegions by painted fuzzy skin regions.
            // layer_range.fuzzy_skin_painted_regions are sorted by parent PrintObject region ID.
            std::vector<ByRegion> by_region(layer.region_count());
            auto                  it_fuzzy_skin_region_begin = layer_range.fuzzy_skin_painted_regions.cbegin();
            for (int parent_layer_region_idx = 0; parent_layer_region_idx < layer.region_count(); ++parent_layer_region_idx) {
                if (it_fuzzy_skin_region_begin == layer_range.fuzzy_skin_painted_regions.cend())
                    continue;

                const LayerRegion &parent_layer_region = *layer.get_region(parent_layer_region_idx);
                const PrintRegion &parent_print_region = parent_layer_region.region();
                assert(parent_print_region.print_object_region_id() == parent_layer_region_idx);
                if (parent_layer_region.slices.empty())
                    continue;

                // Find the first FuzzySkinPaintedRegion, which overrides the parent PrintRegion.
                auto it_fuzzy_skin_region = std::find_if(it_fuzzy_skin_region_begin, layer_range.fuzzy_skin_painted_regions.cend(), [&layer_range, &parent_print_region](const auto &fuzzy_skin_region) {
                    return fuzzy_skin_region.parent_print_object_region_id(layer_range) == parent_print_region.print_object_region_id();
                });

                if (it_fuzzy_skin_region == layer_range.fuzzy_skin_painted_regions.cend())
                    continue; // This LayerRegion isn't overrides by any FuzzySkinPaintedRegion.

                assert(it_fuzzy_skin_region->parent_print_object_region(layer_range) == &parent_print_region);

                // Update the beginning FuzzySkinPaintedRegion iterator for the next iteration.
                it_fuzzy_skin_region_begin = std::next(it_fuzzy_skin_region);

                const BoundingBox parent_layer_region_bbox        = get_extents(parent_layer_region.slices.surfaces);
                Polygons          layer_region_remaining_polygons = to_polygons(parent_layer_region.slices.surfaces);
                // Don't trim by self, it is not reliable.
                if (parent_layer_region_bbox.overlap(fuzzy_skin_segmentation_bbox) && it_fuzzy_skin_region->region != &parent_print_region) {
                    // Steal from this region.
                    const int  target_region_id = it_fuzzy_skin_region->region->print_object_region_id();
                    ExPolygons stolen           = intersection_ex(parent_layer_region.slices.surfaces, fuzzy_skin_segmentation);
                    if (!stolen.empty()) {
                        any_geometry_moved.store(true, std::memory_order_relaxed);
                        ByRegion &dst = by_region[target_region_id];
                        if (dst.expolygons.empty()) {
                            dst.expolygons = std::move(stolen);
                        } else {
                            append(dst.expolygons, std::move(stolen));
                            dst.needs_merge = true;
                        }
                    }

                    // Trim slices of this LayerRegion by the fuzzy skin region.
                    layer_region_remaining_polygons = diff(layer_region_remaining_polygons, fuzzy_skin_segmentation);

                    // Filter out unprintable polygons. Detailed explanation is inside apply_mm_segmentation.
                    if (!layer_region_remaining_polygons.empty()) {
                        layer_region_remaining_polygons = opening(union_ex(layer_region_remaining_polygons), scaled<float>(5. * EPSILON), scaled<float>(5. * EPSILON));
                    }
                }

                if (!layer_region_remaining_polygons.empty()) {
                    ByRegion &dst = by_region[parent_print_region.print_object_region_id()];
                    if (dst.expolygons.empty()) {
                        dst.expolygons = union_ex(layer_region_remaining_polygons);
                    } else {
                        append(dst.expolygons, union_ex(layer_region_remaining_polygons));
                        dst.needs_merge = true;
                    }
                }
            }

            // Re-create Surfaces of LayerRegions.
            for (int region_id = 0; region_id < layer.region_count(); ++region_id) {
                ByRegion &src = by_region[region_id];
                if (src.needs_merge) {
                    // Multiple regions were merged into one.
                    src.expolygons = closing_ex(src.expolygons, scaled<float>(10. * EPSILON));
                }

                layer.get_region(region_id)->slices.set(std::move(src.expolygons), stInternal);
            }
        }
    }); // end of parallel_for

    return any_geometry_moved.load(std::memory_order_relaxed);
}


// small_feature_clustering: the Arachne wall generator prints nothing of an island of a layer that is smaller in area
// than a quarter of its outer wall spacing squared, or thinner than min_feature_size everywhere. On the peaks of a terrain
// such islands come in clumps that together would fill a line of min_bead_width. This closes the gaps narrower than the
// clustering distance between such islands and the model around them, and keeps what that makes printable, in the region
// of the island it grows from. An island takes part only where it stands on what prints of the layer below, so that no
// clump starts in the air above a stem or a peak that does not print. The rest of the layer is left as it is.
// small_feature_lone_tips: a standing island that this leaves unprintable, such as the tip of a lone spike, is grown just
// enough to print, so the spike rises to its full height at the minimum wall width.
// What is added is returned by layer, not applied: see apply_small_feature_additions.
struct SmallFeatureAddition
{
    size_t     region_idx; // The region of the island it grows from.
    ExPolygon  source;     // That island.
    ExPolygons added;
};
static std::vector<std::vector<SmallFeatureAddition>> cluster_small_features(PrintObject &print_object, const std::function<void()> &throw_on_cancel)
{
    const PrintObjectConfig                         &object_config = print_object.config();
    const PrintConfig                               &print_config  = print_object.print()->config();
    const std::vector<std::unique_ptr<PrintRegion>> &all_regions   = print_object.shared_regions()->all_regions;
    if (object_config.wall_generator.value != PerimeterGeneratorType::Arachne ||
        std::none_of(all_regions.begin(), all_regions.end(),
                     [](const std::unique_ptr<PrintRegion> &region) {
                         return region->config().small_feature_clustering.value > 0. || region->config().small_feature_lone_tips.value;
                     }))
        return {};
    const double nozzle = *std::min_element(print_config.nozzle_diameter.values.begin(), print_config.nozzle_diameter.values.end());

    struct Piece { const ExPolygon *expolygon; BoundingBox box; size_t region_idx; bool prints; };
    struct LayerPieces {
        float                   min_feature;
        std::vector<Flow>       flows;
        std::vector<Flow>       inner_flows; // Of each region's inner walls.
        std::vector<float>      radii; // Of each region's clustering, 0 where it is off.
        std::vector<char>       lone_tips; // Of each region.
        std::vector<Piece>      pieces;
        std::vector<size_t>     lost;      // The pieces that print nothing, where clustering or lone tips are on, and that no piece of another region touches.
        std::vector<ExPolygons> additions; // Of each region.
        std::vector<SmallFeatureAddition> placed; // The same, with the island each grows from.
    };
    std::vector<LayerPieces> layers(print_object.layer_count());
    // What prints of an island is where it is thicker than min_feature_size once shrunk to the outer wall spacing:
    // what an opening by this much leaves.
    auto thin = [](const LayerPieces &layer, size_t region_idx) {
        const Flow &flow = layer.flows[region_idx];
        return (layer.min_feature + float(flow.scaled_width() - flow.scaled_spacing())) / 2.f;
    };

    tbb::parallel_for(tbb::blocked_range<size_t>(0, layers.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++layer_idx) {
            throw_on_cancel();
            const Layer &layer = *print_object.get_layer(int(layer_idx));
            LayerPieces &out   = layers[layer_idx];
            out.min_feature    = scaled<float>(Arachne::make_paths_params(int(layer_idx), object_config, print_config).min_feature_size);
            out.additions.resize(layer.regions().size());
            for (size_t region_idx = 0; region_idx < layer.regions().size(); ++region_idx) {
                const LayerRegion *layerm = layer.regions()[region_idx];
                out.flows.emplace_back(layerm->flow(frExternalPerimeter));
                out.inner_flows.emplace_back(layerm->flow(frPerimeter));
                out.radii.emplace_back(scaled<float>(layerm->region().config().small_feature_clustering.value * 0.01 * nozzle) / 2.f);
                out.lone_tips.emplace_back(layerm->region().config().small_feature_lone_tips.value);
                for (const Surface &surface : layerm->slices.surfaces)
                    out.pieces.push_back({ &surface.expolygon, get_extents(surface.expolygon.contour), region_idx, true });
            }
            for (size_t i = 0; i < out.pieces.size(); ++i) {
                Piece &piece = out.pieces[i];
                if ((out.radii[piece.region_idx] <= 0.f && !out.lone_tips[piece.region_idx]) ||
                    !prints_nothing(*piece.expolygon, out.flows[piece.region_idx], out.min_feature))
                    continue;
                // The other pieces cut to the box first: the island is tiny, the terrain around it may not be.
                const BoundingBox box     = piece.box.inflated(2 * SCALED_EPSILON);
                const ExPolygons  touched = offset_ex(*piece.expolygon, float(SCALED_EPSILON));
                if (std::none_of(out.pieces.begin(), out.pieces.end(), [&](const Piece &other) {
                        return &other != &piece && other.box.overlap(box) &&
                               !intersection_ex(ClipperUtils::clip_clipper_polygons_with_subject_bbox(*other.expolygon, box), touched).empty();
                    })) {
                    out.lost.emplace_back(i);
                    piece.prints = false;
                }
            }
        }
    });

    // Bottom up: what an island stands on depends on what clustering made printable below it. Within a layer, the
    // lost pieces, and then their neighbourhoods, are independent of each other.
    for (size_t layer_idx = 0; layer_idx < layers.size(); ++layer_idx) {
        throw_on_cancel();
        LayerPieces &cur = layers[layer_idx];
        if (cur.lost.empty())
            continue;
        // A lost piece stands when at least half of it is within 45 degrees of what prints below. The first layer stands on
        // the bed. A thin tip of a printable piece prints nothing, and holds nothing up.
        const float       overhang = scaled<float>(print_object.get_layer(int(layer_idx))->height);
        std::vector<char> stands(cur.lost.size(), layer_idx == 0);
        if (layer_idx > 0)
            tbb::parallel_for(tbb::blocked_range<size_t>(0, cur.lost.size()), [&](const tbb::blocked_range<size_t> &range) {
                const LayerPieces &below = layers[layer_idx - 1];
                for (size_t k = range.begin(); k < range.end(); ++k) {
                    const Piece      &piece = cur.pieces[cur.lost[k]];
                    const float       open  = thin(below, piece.region_idx);
                    const BoundingBox box   = piece.box.inflated(coord_t(2.f * (overhang + open)) + SCALED_EPSILON);
                    Polygons          under;
                    for (const Piece &other : below.pieces)
                        if (other.prints && other.box.overlap(box))
                            append(under, ClipperUtils::clip_clipper_polygons_with_subject_bbox(*other.expolygon, box));
                    for (const ExPolygons &added : below.additions)
                        for (const ExPolygon &expolygon : added)
                            if (get_extents(expolygon.contour).overlap(box))
                                append(under, to_polygons(expolygon));
                    if (under.empty())
                        continue;
                    const ExPolygons prints = opening_ex(union_ex(under), open);
                    stands[k] = ! prints.empty() &&
                                area(intersection_ex(*piece.expolygon, offset(prints, overhang))) >= 0.5 * piece.expolygon->area();
                }
            });
        std::vector<size_t> standing;
        std::vector<char>   is_hanging(cur.pieces.size(), 0);
        for (size_t k = 0; k < cur.lost.size(); ++k)
            if (stands[k])
                standing.emplace_back(cur.lost[k]);
            else
                is_hanging[cur.lost[k]] = 1;
        if (standing.empty())
            continue;

        std::vector<float> distinct_radii;
        for (size_t i : standing)
            if (cur.radii[cur.pieces[i].region_idx] > 0.f &&
                std::find(distinct_radii.begin(), distinct_radii.end(), cur.radii[cur.pieces[i].region_idx]) == distinct_radii.end())
                distinct_radii.emplace_back(cur.radii[cur.pieces[i].region_idx]);
        for (const float radius : distinct_radii) {
            std::vector<size_t> grown;
            for (size_t i : standing)
                if (cur.radii[cur.pieces[i].region_idx] == radius)
                    grown.emplace_back(i);
            Polygons neighbourhood;
            for (size_t i : grown)
                append(neighbourhood, offset(*cur.pieces[i].expolygon, 4.f * radius));
            // Closing at a point depends on the model within twice the radius of it, all within the neighbourhood.
            // The hanging pieces are left out of it, and kept apart from what is added.
            const ExPolygons nears = union_ex(neighbourhood);
            struct Found { std::vector<size_t> revived; std::vector<SmallFeatureAddition> additions; };
            std::vector<Found> found(nears.size());
            tbb::parallel_for(tbb::blocked_range<size_t>(0, nears.size()), [&](const tbb::blocked_range<size_t> &range) {
                for (size_t near_idx = range.begin(); near_idx < range.end(); ++near_idx) {
                    const ExPolygon  &near     = nears[near_idx];
                    const BoundingBox near_box = get_extents(near.contour);
                    Polygons          model, apart;
                    for (size_t i = 0; i < cur.pieces.size(); ++i) {
                        const Piece &piece = cur.pieces[i];
                        if (! piece.box.overlap(near_box))
                            continue;
                        if (is_hanging[i])
                            append(apart, offset(*piece.expolygon, float(2 * SCALED_EPSILON)));
                        else
                            append(model, ClipperUtils::clip_clipper_polygons_with_subject_bbox(*piece.expolygon, near_box.inflated(SCALED_EPSILON)));
                    }
                    const ExPolygons    local = intersection_ex(model, ExPolygons{ near });
                    std::vector<size_t> here;
                    Polygons            reach;
                    for (size_t i : grown)
                        if (near.contains(cur.pieces[i].expolygon->contour.front())) {
                            here.emplace_back(i);
                            // The whole width of a gap to the model, which does not grow towards the piece.
                            append(reach, offset(*cur.pieces[i].expolygon, 2.f * radius));
                        }
                    ExPolygons added = intersection_ex(diff_ex(closing_ex(local, radius), local), reach);
                    if (! apart.empty())
                        added = diff_ex(added, apart);
                    if (added.empty())
                        continue;
                    for (const ExPolygon &island : union_ex(local, added)) {
                        // The addition goes to the region of the largest lost piece it joins.
                        const Piece *largest = nullptr;
                        for (size_t i : here)
                            if (island.contains(cur.pieces[i].expolygon->contour.front()) &&
                                (largest == nullptr || cur.pieces[i].expolygon->area() > largest->expolygon->area()))
                                largest = &cur.pieces[i];
                        if (largest == nullptr || island.area() < sqr(double(cur.flows[largest->region_idx].scaled_spacing()) / 2.))
                            continue;
                        // Kept only where a lost piece then prints itself, judged on the island around it: joined to a
                        // wall by a spur too thin to print, it would not.
                        const float open = thin(cur, largest->region_idx);
                        bool        any  = false;
                        for (size_t i : here) {
                            const Piece &piece = cur.pieces[i];
                            if (! island.contains(piece.expolygon->contour.front()))
                                continue;
                            const BoundingBox box    = piece.box.inflated(coord_t(2.f * open) + SCALED_EPSILON);
                            const ExPolygons  prints = opening_ex(union_ex(ClipperUtils::clip_clipper_polygons_with_subject_bbox(island, box)), open);
                            if (area(intersection_ex(*piece.expolygon, to_polygons(prints))) >= 0.5 * piece.expolygon->area()) {
                                found[near_idx].revived.emplace_back(i);
                                any = true;
                            }
                        }
                        if (any)
                            found[near_idx].additions.push_back({ largest->region_idx, *largest->expolygon, intersection_ex(added, ExPolygons{ island }) });
                    }
                }
            });
            for (Found &f : found) {
                for (size_t i : f.revived)
                    cur.pieces[i].prints = true;
                for (SmallFeatureAddition &addition : f.additions) {
                    append(cur.additions[addition.region_idx], addition.added);
                    cur.placed.push_back(std::move(addition));
                }
            }
        }

        // Lone tips: a standing piece still printing nothing grows in steps until the wall generator prints it, kept off the
        // other regions' pieces and additions and off the hanging pieces. A round one grows until it holds a loop, as the
        // single line along its middle would be shorter than the minimum wall length; a line around it is enough for any
        // piece. On the first layer nothing is a tip.
        if (layer_idx == 0)
            continue;
        const Arachne::WallToolPathsParams params = Arachne::make_paths_params(int(layer_idx), object_config, print_config);
        const coordf_t                     height = print_object.get_layer(int(layer_idx))->height;
        std::vector<ExPolygons>            tips(standing.size());
        tbb::parallel_for(tbb::blocked_range<size_t>(0, standing.size()), [&](const tbb::blocked_range<size_t> &range) {
            for (size_t k = range.begin(); k < range.end(); ++k) {
                const Piece &piece = cur.pieces[standing[k]];
                if (piece.prints || !cur.lone_tips[piece.region_idx])
                    continue;
                const Flow       &flow     = cur.flows[piece.region_idx];
                const float       max_grow = float(flow.scaled_width());
                const BoundingBox box      = piece.box.inflated(coord_t(max_grow) + SCALED_EPSILON);
                Polygons          others;
                for (const Piece &other : cur.pieces)
                    if (&other != &piece && (other.region_idx != piece.region_idx || is_hanging[&other - cur.pieces.data()]) &&
                        other.box.overlap(box))
                        append(others, ClipperUtils::clip_clipper_polygons_with_subject_bbox(*other.expolygon, box));
                for (size_t region_idx = 0; region_idx < cur.additions.size(); ++region_idx)
                    if (region_idx != piece.region_idx)
                        for (const ExPolygon &added : cur.additions[region_idx])
                            if (get_extents(added.contour).overlap(box))
                                append(others, to_polygons(added));
                const float step = scaled<float>(0.01);
                for (float grow = step; grow < max_grow + step; grow += step) {
                    ExPolygons grown = diff_ex(offset_ex(*piece.expolygon, grow, jtRound), others);
                    if (std::any_of(grown.begin(), grown.end(),
                                    [&](const ExPolygon &tip) {
                                        return !prints_nothing(tip, flow, cur.min_feature) &&
                                               arachne_prints(tip, flow, cur.inner_flows[piece.region_idx],
                                                              print_object.get_layer(int(layer_idx))->regions()[piece.region_idx]->region().config(),
                                                              print_config, params, height);
                                    })) {
                        tips[k] = std::move(grown);
                        break;
                    }
                }
            }
        });
        for (size_t k = 0; k < standing.size(); ++k)
            if (!tips[k].empty()) {
                Piece &piece = cur.pieces[standing[k]];
                piece.prints = true;
                append(cur.additions[piece.region_idx], tips[k]);
                cur.placed.push_back({ piece.region_idx, *piece.expolygon, std::move(tips[k]) });
            }
    }

    std::vector<std::vector<SmallFeatureAddition>> out(layers.size());
    for (size_t layer_idx = 0; layer_idx < layers.size(); ++layer_idx)
        out[layer_idx] = std::move(layers[layer_idx].placed);
    return out;
}

// Applies what small feature clustering adds, after color painting and fuzzy skin painting have split the regions. Painting
// colors a layer from the model's outlines, and what is added lies off them, so before it any addition kept the filament
// of its part. Now the island an addition grows from goes whole to one region, and the addition with it, kept off the
// other regions. The island printed nothing, so where painting split it, it is an island that prints nothing in several
// filaments, and like such an island in capture_unprintable_paint, it goes to the filament paint_unprintable_areas picks
// among its own; where that is off, to the one with the largest area, as it has to print in one. Of the regions of that
// filament, to the one with most of the island.
static void apply_small_feature_additions(PrintObject &print_object, std::vector<std::vector<SmallFeatureAddition>> &&additions,
                                          const std::function<void()> &throw_on_cancel)
{
    const PaintUnprintableAreas mode = print_object.config().paint_unprintable_areas.value;
    tbb::parallel_for(tbb::blocked_range<size_t>(0, additions.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_idx = range.begin(); layer_idx < range.end(); ++layer_idx) {
            throw_on_cancel();
            if (additions[layer_idx].empty())
                continue;
            Layer                &layer = *print_object.get_layer(int(layer_idx));
            std::vector<Polygons> regions(layer.regions().size());
            for (size_t region_idx = 0; region_idx < regions.size(); ++region_idx)
                regions[region_idx] = to_polygons(layer.regions()[region_idx]->slices.surfaces);
            for (SmallFeatureAddition &addition : additions[layer_idx]) {
                const BoundingBox       source_box = get_extents(addition.source.contour).inflated(SCALED_EPSILON);
                std::vector<ExPolygons> shares(regions.size());
                std::map<int, double>   by_filament;
                for (size_t region_idx = 0; region_idx < regions.size(); ++region_idx) {
                    shares[region_idx] = intersection_ex(ClipperUtils::clip_clipper_polygons_with_subject_bbox(regions[region_idx], source_box),
                                                         ExPolygons{ addition.source });
                    if (!shares[region_idx].empty())
                        by_filament[layer.regions()[region_idx]->region().config().outer_wall_filament_id.value] += area(shares[region_idx]);
                }
                size_t target = addition.region_idx;
                if (!by_filament.empty()) {
                    int filament = by_filament.begin()->first;
                    switch (mode) {
                    case PaintUnprintableAreas::FilamentOrder: break;
                    case PaintUnprintableAreas::ReverseFilamentOrder: filament = by_filament.rbegin()->first; break;
                    default:
                        filament = std::max_element(by_filament.begin(), by_filament.end(),
                                                    [](const auto &l, const auto &r) { return l.second < r.second; })->first;
                        break;
                    }
                    double most = -1.;
                    for (size_t region_idx = 0; region_idx < regions.size(); ++region_idx)
                        if (!shares[region_idx].empty() &&
                            layer.regions()[region_idx]->region().config().outer_wall_filament_id.value == filament &&
                            area(shares[region_idx]) > most) {
                            most   = area(shares[region_idx]);
                            target = region_idx;
                        }
                    // The rest of the island moves to it.
                    for (size_t region_idx = 0; region_idx < regions.size(); ++region_idx)
                        if (region_idx != target && !shares[region_idx].empty()) {
                            SurfaceCollection &slices = layer.regions()[region_idx]->slices;
                            slices.set(diff_ex(regions[region_idx], shares[region_idx]), stInternal);
                            regions[region_idx] = to_polygons(slices.surfaces);
                            append(addition.added, std::move(shares[region_idx]));
                        }
                }
                const BoundingBox box = get_extents(addition.added).inflated(SCALED_EPSILON);
                Polygons          others;
                for (size_t region_idx = 0; region_idx < regions.size(); ++region_idx)
                    if (region_idx != target)
                        append(others, ClipperUtils::clip_clipper_polygons_with_subject_bbox(regions[region_idx], box));
                const ExPolygons added = diff_ex(addition.added, others);
                if (added.empty())
                    continue;
                SurfaceCollection &slices = layer.regions()[target]->slices;
                slices.set(union_ex(added, regions[target]), stInternal);
                regions[target] = to_polygons(slices.surfaces);
            }
        }
    });
}

// 1) Decides Z positions of the layers,
// 2) Initializes layers and their regions
// 3) Slices the object meshes
// 4) Slices the modifier meshes and reclassifies the slices of the object meshes by the slices of the modifier meshes
// 5) Applies size compensation (offsets the slices in XY plane)
// 6) Replaces bad slices by the slices reconstructed from the upper/lower layer
// Resulting expolygons of layer regions are marked as Internal.
//
// this should be idempotent
// Raise-mode Z contouring: where an upward-facing surface leaves a layer only a thin line to print,
// drop that spot from the layer so that the layer below, whose lines rise by up to raise height
// (Layer::zaa_raise_height), meets the surface instead. A spot is thin when the surface over it is
// lower than the raise height above the layer's bottom, which is what a second slice at that height
// tells apart. It is dropped only where the layer below has room for a full-width line to rise, as a
// line that cannot rise would leave the surface lower than plain slicing does.
// Where a slope eases through the steepest one that leaves that room, the step below is about a line
// wide all along a contour, and the mesh's unevenness alone would tip the choice every few tenths of
// a millimetre, leaving a ragged edge. So the choice is made in runs along the contour: dropped pieces
// shorter than a run are kept, unless all of the thin spot is that small, and once a thin spot has a
// run dropped, the rest of it goes too wherever the layer below has room for half a line. Half a line
// is enough there: the lower layer's outer wall then lies wholly outside this layer's new edge, where
// it rises all the way (see raise_mode_offset in ContourZ.cpp). Where the room hovers about half a line,
// a gap shorter than a run between dropped pieces goes too where there is room for a quarter of a line:
// kept, it would be a spike of the layer out to its edge, which the outer wall traces as a tooth.
// The lines that rise into a dropped spot are the layer below's, so a region's spot is dropped only where the layer
// below is of the region's filament and has room for a line: elsewhere the other filament would show in its place, as
// where a shallow lake's water lies one layer deep on the ground along its shore. Nor is it dropped next to where it
// would leave the region too narrow for a line over another filament.
// What each region loses goes to region_dropped, by region and layer like region_slices.
static void drop_thin_top_zones(const PrintObject &print_object, const std::vector<std::vector<ExPolygons>> &top_slices,
                                std::vector<std::vector<ExPolygons>> &region_slices, const std::vector<char> &raises,
                                std::vector<std::vector<ExPolygons>> &region_dropped, const std::function<void()> &throw_on_cancel)
{
    const auto   layers     = print_object.layers();
    const size_t num_layers = layers.size();
    // Slices of different slicing planes that differ by less than this are taken as the same.
    const float  same       = float(scale_(0.005));
    // The shortest run along a contour that is dropped or kept, and the share of a line's width the
    // layer below must have room for to drop the rest of a thin spot with a run dropped, and a gap
    // shorter than a run between dropped pieces.
    const double min_run     = scale_(2.);
    const double gap_room    = 0.5;
    const double bridge_room = 0.25;

    // The object's outline at each layer's slicing plane and at its raise plane.
    std::vector<ExPolygons> mid(num_layers), top(num_layers);
    tbb::parallel_for(tbb::blocked_range<size_t>(0, num_layers), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id) {
            throw_on_cancel();
            ExPolygons all_mid, all_top;
            for (size_t region_id = 0; region_id < region_slices.size(); ++ region_id) {
                append(all_mid, region_slices[region_id][layer_id]);
                append(all_top, top_slices[region_id][layer_id]);
            }
            mid[layer_id] = union_ex(all_mid);
            top[layer_id] = union_ex(all_top);
        }
    });

    // The widest line that may have to rise into a dropped spot.
    double line_width = 0.;
    for (size_t region_id = 0; region_id < raises.size(); ++ region_id)
        if (raises[region_id]) {
            const PrintRegion &region = print_object.printing_region(region_id);
            for (FlowRole role : { frExternalPerimeter, frPerimeter, frTopSolidInfill })
                line_width = std::max(line_width, double(region.flow(print_object, role, layers.back()->height).width()));
        }

    // The first layer is never contoured (PrintObject::contour_z), so nothing is dropped from the second:
    // the first layer's lines could not rise into the spot.
    std::vector<ExPolygons> dropped(num_layers);
    tbb::parallel_for(tbb::blocked_range<size_t>(std::min<size_t>(2, num_layers), num_layers), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id) {
            throw_on_cancel();
            const ExPolygons thin = diff_ex(mid[layer_id], offset_ex(top[layer_id], same));
            if (thin.empty())
                continue;
            // What the layer below leaves exposed once this layer's thin spots are gone, taking its own
            // thin spots as gone too.
            const ExPolygons below   = layer_id == 2 ? mid[1] : intersection_ex(mid[layer_id - 1], offset_ex(top[layer_id - 1], same));
            const ExPolygons exposed = diff_ex(below, top[layer_id]);
            ExPolygons       drop    = intersection_ex(thin, opening_ex(exposed, float(scale_(0.5 * line_width))));
            if (drop.empty())
                continue;
            drop = intersection_ex(intersection_ex(thin, closing_ex(drop, float(0.5 * min_run))),
                                   opening_ex(exposed, float(scale_(0.5 * gap_room * line_width))));
            // A piece's outline runs along it and back.
            const auto short_piece = [min_run](const ExPolygon &piece) { return piece.contour.length() < 2. * min_run; };
            ExPolygons small_thin;
            for (const ExPolygon &spot : thin)
                if (short_piece(spot))
                    small_thin.push_back(spot);
            drop.erase(std::remove_if(drop.begin(), drop.end(), [&](const ExPolygon &piece) {
                           return short_piece(piece) && intersection_ex(ExPolygons{ piece }, small_thin).empty();
                       }), drop.end());
            if (! drop.empty()) {
                // The rest of each thin spot that keeps a run, however long the gaps.
                std::vector<BoundingBox> drop_boxes;
                for (const ExPolygon &piece : drop)
                    drop_boxes.push_back(get_extents(piece));
                ExPolygons with_run;
                for (const ExPolygon &spot : thin) {
                    const BoundingBox box = get_extents(spot);
                    ExPolygons        near;
                    for (size_t i = 0; i < drop.size(); ++ i)
                        if (box.overlap(drop_boxes[i]))
                            near.push_back(drop[i]);
                    if (! near.empty() && ! intersection_ex(ExPolygons{ spot }, near).empty())
                        with_run.push_back(spot);
                }
                drop = union_ex(drop, intersection_ex(with_run, opening_ex(exposed, float(scale_(0.5 * gap_room * line_width)))));
                // Where the room hovers about half a line, the rest breaks into pieces, and each gap between them
                // leaves a spike of the layer out to its edge, which the outer wall traces as a tooth. A gap shorter
                // than a run goes too where the layer below has room for a quarter of a line.
                drop = union_ex(drop, intersection_ex(intersection_ex(with_run, closing_ex(drop, float(0.5 * min_run))),
                                                      opening_ex(exposed, float(scale_(0.5 * bridge_room * line_width)))));
            }
            // A sliver of the layer that the drop cuts off and that is all thin spot goes with it. Left in,
            // it prints nothing, or small feature clustering grows it back onto the layer, and the specks of
            // the layers above onto that in turn.
            if (! drop.empty()) {
                const ExPolygons thin_grown = offset_ex(thin, float(SCALED_EPSILON));
                const double     thin_area  = area(thin_grown);
                ExPolygons       slivers;
                for (ExPolygon &rest : diff_ex(mid[layer_id], drop))
                    if (rest.area() <= thin_area && diff_ex(ExPolygons{ rest }, thin_grown).empty() &&
                        ! intersection_ex(offset_ex(rest, float(2 * SCALED_EPSILON)), drop).empty())
                        slivers.emplace_back(std::move(rest));
                if (! slivers.empty())
                    drop = union_ex(drop, slivers);
            }
            dropped[layer_id] = std::move(drop);
        }
    });

    // Each layer's area by filament, for the layer above to drop onto: where it has room for a line that can rise, so
    // not in its own thin spots, which it drops, nor in parts too narrow for a line, which may print nothing.
    std::vector<int> filament(region_slices.size());
    for (size_t region_id = 0; region_id < region_slices.size(); ++ region_id)
        filament[region_id] = print_object.printing_region(region_id).config().outer_wall_filament_id.value;
    std::vector<std::map<int, ExPolygons>> by_filament(num_layers);
    tbb::parallel_for(tbb::blocked_range<size_t>(1, num_layers), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id)
            if (! dropped[layer_id].empty()) {
                std::map<int, ExPolygons> &below = by_filament[layer_id - 1];
                for (size_t region_id = 0; region_id < region_slices.size(); ++ region_id)
                    append(below[filament[region_id]], region_slices[region_id][layer_id - 1]);
                for (auto &[filament_id, expolygons] : below)
                    expolygons = opening_ex(diff_ex(union_ex(expolygons), dropped[layer_id - 1]), float(scale_(0.5 * line_width)));
            }
    });

    region_dropped.assign(region_slices.size(), std::vector<ExPolygons>(num_layers));
    for (size_t region_id = 0; region_id < region_slices.size(); ++ region_id)
        if (raises[region_id])
            tbb::parallel_for(tbb::blocked_range<size_t>(1, num_layers), [&](const tbb::blocked_range<size_t> &range) {
                for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id)
                    if (! dropped[layer_id].empty() && ! region_slices[region_id][layer_id].empty()) {
                        const auto below = by_filament[layer_id - 1].find(filament[region_id]);
                        if (below == by_filament[layer_id - 1].end())
                            continue;
                        ExPolygons drop = intersection_ex(dropped[layer_id], below->second);
                        if (drop.empty())
                            continue;
                        // A drop along a narrow part leaves it narrower, in places too narrow for a line, as where a
                        // strip of water between the shore and the layer's edge narrows to a tip: what lies under it
                        // then shows. Under the drop that is the region's filament, but beside it, it may be another.
                        // There the part keeps its width, for a run along it.
                        const ExPolygons &slice      = region_slices[region_id][layer_id];
                        const ExPolygons  rest       = diff_ex(slice, drop);
                        const ExPolygons  narrowed   = intersection_ex(diff_ex(rest, opening_ex(rest, float(scale_(0.5 * line_width)))),
                                                                       offset_ex(drop, float(scale_(line_width))));
                        const ExPolygons  bare_other = opening_ex(diff_ex(narrowed, below->second), float(scale_(0.05)));
                        if (! bare_other.empty()) {
                            drop = diff_ex(drop, offset_ex(bare_other, float(0.5 * min_run)));
                            if (drop.empty())
                                continue;
                        }
                        ExPolygons kept = diff_ex(slice, drop);
                        // Where a dropped spot runs along the outline, the cut leaves slivers next to nothing wide.
                        const ExPolygons near_drop = offset_ex(drop, float(2 * SCALED_EPSILON));
                        kept.erase(std::remove_if(kept.begin(), kept.end(), [&near_drop](const ExPolygon &piece) {
                                       return piece.area() < sqr(scale_(0.05)) &&
                                              std::any_of(near_drop.begin(), near_drop.end(), [&piece](const ExPolygon &near) {
                                                  return near.contains(piece.contour.points.front()); });
                                   }), kept.end());
                        region_dropped[region_id][layer_id] = diff_ex(region_slices[region_id][layer_id], kept);
                        region_slices[region_id][layer_id]  = std::move(kept);
                    }
            });
}

void PrintObject::slice_volumes()
{
    BOOST_LOG_TRIVIAL(info) << "Slicing volumes..." << log_memory_info();
    const Print *print                      = this->print();
    const auto   throw_on_cancel_callback   = std::function<void()>([print](){ print->throw_if_canceled(); });

    // Clear old LayerRegions, allocate for new PrintRegions.
    for (Layer* layer : m_layers) {
        //BBS: should delete all LayerRegionPtr to avoid memory leak
        while (!layer->m_regions.empty()) {
            if (layer->m_regions.back())
                delete layer->m_regions.back();
            layer->m_regions.pop_back();
        }
        layer->m_regions.reserve(m_shared_regions->all_regions.size());
        for (const std::unique_ptr<PrintRegion> &pr : m_shared_regions->all_regions)
            layer->m_regions.emplace_back(new LayerRegion(layer, pr.get()));
    }

    std::vector<float>                   slice_zs      = zs_from_layers(m_layers);
    std::vector<VolumeSlices> objSliceByVolume;
    if (!slice_zs.empty()) {
        objSliceByVolume = slice_volumes_inner(
            print->config(), this->config(), this->trafo_centered(),
            this->model_object()->volumes, m_shared_regions->layer_ranges, slice_zs, throw_on_cancel_callback,
            &m_belt_min_z);
    }

    //BBS: "model_part" volumes are grouded according to their connections
    //const auto           scaled_resolution = scaled<double>(print->config().resolution.value);
    //firstLayerObjSliceByVolume = findPartVolumes(objSliceByVolume, this->model_object()->volumes);
    //groupingVolumes(objSliceByVolumeParts, firstLayerObjSliceByGroups, scaled_resolution);
    //applyNegtiveVolumes(this->model_object()->volumes, objSliceByVolume, firstLayerObjSliceByGroups, scaled_resolution);
    firstLayerObjSliceByVolume = objSliceByVolume;

    std::vector<std::vector<ExPolygons>> region_slices =
        slices_to_regions(print->config(), *this, this->model_object()->volumes, *m_shared_regions, slice_zs,
                          std::move(objSliceByVolume), PrintObject::clip_multipart_objects, throw_on_cancel_callback);

    // Raise-mode Z contouring also slices each layer at its raise plane, to find its thin spots.
    std::vector<char> zaa_raises(m_shared_regions->all_regions.size(), 0);
    for (size_t region_id = 0; region_id < zaa_raises.size(); ++ region_id) {
        const PrintRegionConfig &config = m_shared_regions->all_regions[region_id]->config();
        zaa_raises[region_id] = config.zaa_enabled && config.zaa_type == ZaaType::Raise;
    }
    std::vector<std::vector<ExPolygons>> zaa_dropped;
    if (m_layers.size() > 1 && std::find(zaa_raises.begin(), zaa_raises.end(), 1) != zaa_raises.end()) {
        // A hair under the raise plane, so that a flat top exactly at it counts as reaching it.
        static constexpr double below_plane = 0.001;
        const coordf_t     z_min  = this->slicing_parameters().object_print_z_min;
        std::vector<float> top_zs { slice_zs.front() };
        for (size_t layer_id = 1; layer_id < m_layers.size(); ++ layer_id) {
            const Layer &lower = *m_layers[layer_id - 1];
            const double raise = Layer::zaa_raise_height(print->config(), lower.height, m_layers[layer_id]->height);
            top_zs.push_back(float(lower.print_z - z_min + raise - below_plane));
        }
        std::vector<std::vector<ExPolygons>> top_slices =
            slices_to_regions(print->config(), *this, this->model_object()->volumes, *m_shared_regions, top_zs,
                              slice_volumes_inner(print->config(), this->config(), this->trafo_centered(), this->model_object()->volumes,
                                                  m_shared_regions->layer_ranges, top_zs, throw_on_cancel_callback),
                              PrintObject::clip_multipart_objects, throw_on_cancel_callback);
        drop_thin_top_zones(*this, top_slices, region_slices, zaa_raises, zaa_dropped, throw_on_cancel_callback);
    }

    for (size_t region_id = 0; region_id < region_slices.size(); ++ region_id) {
        std::vector<ExPolygons> &by_layer = region_slices[region_id];
        for (size_t layer_id = 0; layer_id < by_layer.size(); ++ layer_id)
            m_layers[layer_id]->regions()[region_id]->slices.append(std::move(by_layer[layer_id]), stInternal);
    }
    region_slices.clear();
    for (size_t region_id = 0; region_id < zaa_dropped.size(); ++ region_id)
        for (size_t layer_id = 0; layer_id < zaa_dropped[region_id].size(); ++ layer_id)
            m_layers[layer_id]->regions()[region_id]->zaa_dropped = std::move(zaa_dropped[region_id][layer_id]);
    zaa_dropped.clear();

    BOOST_LOG_TRIVIAL(debug) << "Slicing volumes - removing top empty layers";
    while (! m_layers.empty()) {
        const Layer *layer = m_layers.back();
        if (! layer->empty())
            break;
        delete layer;
        m_layers.pop_back();
    }
    if (! m_layers.empty())
        m_layers.back()->upper_layer = nullptr;
    m_print->throw_if_canceled();

    this->apply_conical_overhang();
    std::vector<std::vector<SmallFeatureAddition>> small_feature_additions = cluster_small_features(*this, throw_on_cancel_callback);
    m_print->throw_if_canceled();

    // Painting splits its regions from the uncompensated slices, so XY size compensation is
    // dropped where painting applies.
    const bool mm_painting_applies    = print->config().filament_diameter.size() > 1 && this->is_mm_painted();
    const bool has_xy_compensation    = m_config.xy_hole_compensation.value != 0.f || m_config.xy_contour_compensation.value != 0.f;
    bool       fuzzy_painting_applies = false;

    if (mm_painting_applies) {
        if (has_xy_compensation) {
            this->active_step_add_warning(
                PrintStateBase::WarningLevel::CRITICAL,
                L("An object's XY size compensation will not be used because it is also color-painted.\nXY Size "
                  "compensation cannot be combined with color-painting."));
            BOOST_LOG_TRIVIAL(info) << "xy compensation will not work for object " << this->model_object()->name << " for multi filament.";
        }

        BOOST_LOG_TRIVIAL(debug) << "Slicing volumes - MMU segmentation";
        apply_mm_segmentation(*this, [print]() { print->throw_if_canceled(); });
    }

    if (this->is_fuzzy_skin_painted()) {
        BOOST_LOG_TRIVIAL(debug) << "Slicing volumes - Fuzzy skin segmentation";
        fuzzy_painting_applies = apply_fuzzy_skin_segmentation(*this, [print]() { print->throw_if_canceled(); });

        if (fuzzy_painting_applies && has_xy_compensation) {
            this->active_step_add_warning(
                PrintStateBase::WarningLevel::CRITICAL,
                _u8L("An object has enabled XY Size compensation which will not be used because it is also fuzzy skin painted.\nXY Size "
                     "compensation cannot be combined with fuzzy skin painting.") +
                    "\n" + (_u8L("Object name")) + ": " + this->model_object()->name);
        }
    }
    for (Layer *layer : m_layers)
        for (LayerRegion *layerm : layer->regions())
            layerm->zaa_dropped.clear();

    apply_small_feature_additions(*this, std::move(small_feature_additions), throw_on_cancel_callback);
    m_print->throw_if_canceled();

    InterlockingGenerator::generate_interlocking_structure(this, [print]() { print->throw_if_canceled(); });
    m_print->throw_if_canceled();

    BOOST_LOG_TRIVIAL(debug) << "Slicing volumes - make_slices in parallel - begin";
    {
        const bool drop_xy_compensation = mm_painting_applies || fuzzy_painting_applies;
        const auto xy_hole_scaled       = drop_xy_compensation ? scaled<float>(0.f) : scaled<float>(m_config.xy_hole_compensation.value);
        const auto xy_contour_scaled    = drop_xy_compensation ? scaled<float>(0.f) : scaled<float>(m_config.xy_contour_compensation.value);
        const float  elephant_foot_compensation_scaled = (m_config.raft_layers == 0) ?
        	// Only enable Elephant foot compensation if printing directly on the print bed.
            float(scale_(m_config.elefant_foot_compensation.value)) :
        	0.f;
        // Uncompensated slices for the layers in case the Elephant foot compensation is applied.
        std::vector<ExPolygons> lslices_elfoot_uncompensated;
        lslices_elfoot_uncompensated.resize(elephant_foot_compensation_scaled > 0 ? std::min(m_config.elefant_foot_compensation_layers.value, (int)m_layers.size()) : 0);
        //BBS: this part has been changed a lot to support seperated contour and hole size compensation
	    tbb::parallel_for(
	        tbb::blocked_range<size_t>(0, m_layers.size()),
			[this, xy_hole_scaled, xy_contour_scaled, elephant_foot_compensation_scaled, &lslices_elfoot_uncompensated](const tbb::blocked_range<size_t>& range) {
	            for (size_t layer_id = range.begin(); layer_id < range.end(); ++ layer_id) {
	                m_print->throw_if_canceled();
	                Layer *layer = m_layers[layer_id];
	                // Apply size compensation and perform clipping of multi-part objects.
	                float elfoot = elephant_foot_compensation_scaled > 0 && layer_id < m_config.elefant_foot_compensation_layers.value ? 
                        elephant_foot_compensation_scaled - (elephant_foot_compensation_scaled / m_config.elefant_foot_compensation_layers.value) * layer_id : 
                        0.f;
	                if (layer->m_regions.size() == 1) {
	                    // Optimized version for a single region layer.
	                    // Single region, growing or shrinking.
	                    LayerRegion *layerm = layer->m_regions.front();
                        if (elfoot > 0) {
		                    // Apply the elephant foot compensation and store the original layer slices without the Elephant foot compensation applied.
                            ExPolygons expolygons_to_compensate = to_expolygons(std::move(layerm->slices.surfaces));
                            if (xy_contour_scaled > 0 || xy_hole_scaled > 0) {
                                expolygons_to_compensate = _shrink_contour_holes(std::max(0.f, xy_contour_scaled),
                                                                   std::max(0.f, xy_hole_scaled),
                                                                   expolygons_to_compensate);
                            }
                            if (xy_contour_scaled < 0 || xy_hole_scaled < 0) {
                                expolygons_to_compensate = _shrink_contour_holes(std::min(0.f, xy_contour_scaled),
                                                                   std::min(0.f, xy_hole_scaled),
                                                                   expolygons_to_compensate);
                            }
                            lslices_elfoot_uncompensated[layer_id] = expolygons_to_compensate;
							layerm->slices.set(
								union_ex(
									Slic3r::elephant_foot_compensation(expolygons_to_compensate,
	                            		layerm->flow(frExternalPerimeter), unscale<double>(elfoot))),
								stInternal);
	                    } else {
	                        // Apply the XY contour and hole size compensation.
                            if (xy_contour_scaled != 0.0f || xy_hole_scaled != 0.0f) {
                                ExPolygons expolygons = to_expolygons(std::move(layerm->slices.surfaces));
                                if (xy_contour_scaled > 0 || xy_hole_scaled > 0) {
                                    expolygons = _shrink_contour_holes(std::max(0.f, xy_contour_scaled),
                                                                       std::max(0.f, xy_hole_scaled),
                                                                       expolygons);
                                }
                                if (xy_contour_scaled < 0 || xy_hole_scaled < 0) {
                                    expolygons = _shrink_contour_holes(std::min(0.f, xy_contour_scaled),
                                                                       std::min(0.f, xy_hole_scaled),
                                                                       expolygons);
                                }
                                layerm->slices.set(std::move(expolygons), stInternal);
                            }
	                    }
	                } else {
                        float max_growth = std::max(xy_hole_scaled, xy_contour_scaled);
                        float min_growth = std::min(xy_hole_scaled, xy_contour_scaled);
                        ExPolygons merged_poly_for_holes_growing;
                        if (max_growth > 0) {
                            //BBS: merge polygons because region can cut "holes".
                            //Then, cut them to give them again later to their region
                            merged_poly_for_holes_growing = layer->merged(float(SCALED_EPSILON));
                            merged_poly_for_holes_growing = _shrink_contour_holes(std::max(0.f, xy_contour_scaled),
                                                                                  std::max(0.f, xy_hole_scaled),
                                                                                  union_ex(merged_poly_for_holes_growing));

                            // BBS: clipping regions, priority is given to the first regions.
                            Polygons processed;
                            for (size_t region_id = 0; region_id < layer->regions().size(); ++region_id) {
                                ExPolygons slices = to_expolygons(std::move(layer->m_regions[region_id]->slices.surfaces));
                                if (max_growth > 0.f) {
                                    slices = intersection_ex(offset_ex(slices, max_growth), merged_poly_for_holes_growing);
                                }

                                //BBS: Trim by the slices of already processed regions.
                                if (region_id > 0)
                                    slices = diff_ex(to_polygons(std::move(slices)), processed);
                                if (region_id + 1 < layer->regions().size())
                                    // Collect the already processed regions to trim the to be processed regions.
                                    polygons_append(processed, slices);
                                layer->m_regions[region_id]->slices.set(std::move(slices), stInternal);
                            }
                        }
                        if (min_growth < 0.f || elfoot > 0.f) {
                            // Apply the negative XY compensation. (the ones that is <0)
                            ExPolygons trimming;
                            const float eps = float(scale_(m_config.slice_closing_radius.value) * 1.5);
                            if (elfoot > 0.f) {
                                ExPolygons expolygons_to_compensate = offset_ex(layer->merged(eps), -eps);
                                lslices_elfoot_uncompensated[layer_id] = expolygons_to_compensate;
                                trimming = Slic3r::elephant_foot_compensation(expolygons_to_compensate,
                                    layer->m_regions.front()->flow(frExternalPerimeter), unscale<double>(elfoot));
                            } else {
                                trimming = layer->merged(float(SCALED_EPSILON));
                            }
                            if (min_growth < 0.0f)
                                trimming = _shrink_contour_holes(std::min(0.f, xy_contour_scaled),
                                                                 std::min(0.f, xy_hole_scaled),
                                                                 trimming);
                            //BBS: trim surfaces
                            for (size_t region_id = 0; region_id < layer->regions().size(); ++region_id) {
                                // BBS: split trimming result by region
                                ExPolygons contour_exp = to_expolygons(std::move(layer->regions()[region_id]->slices.surfaces));

                                layer->regions()[region_id]->slices.set(intersection_ex(contour_exp, to_polygons(trimming)), stInternal);
                            }
                        }
	                }
	                // Merge all regions' slices to get islands, chain them by a shortest path.
	                layer->make_slices();
	            }
	        });
	    if (elephant_foot_compensation_scaled > 0.f && ! m_layers.empty()) {
	    	// The Elephant foot has been compensated, therefore the elefant_foot_compensation_layers layer's lslices are shrank with the Elephant foot compensation value.
	    	// Store the uncompensated value there.
	    	assert(m_layers.front()->id() == 0);
            //BBS: sort the lslices_elfoot_uncompensated according to shortest path before saving
            //Otherwise the travel of the layer layer would be mess.
            for (int i = 0; i < lslices_elfoot_uncompensated.size(); i++) {
                ExPolygons &expolygons_uncompensated = lslices_elfoot_uncompensated[i];
                Points ordering_points;
                ordering_points.reserve(expolygons_uncompensated.size());
                for (const ExPolygon &ex : expolygons_uncompensated)
                    ordering_points.push_back(ex.contour.first_point());
                std::vector<Points::size_type> order = chain_points(ordering_points);
                ExPolygons lslices_sorted;
                lslices_sorted.reserve(expolygons_uncompensated.size());
                for (size_t i : order)
                    lslices_sorted.emplace_back(std::move(expolygons_uncompensated[i]));
                m_layers[i]->lslices = std::move(lslices_sorted);
            }
		}
	}

    m_print->throw_if_canceled();
    BOOST_LOG_TRIVIAL(debug) << "Slicing volumes - make_slices in parallel - end";
}

void PrintObject::apply_conical_overhang() {
    BOOST_LOG_TRIVIAL(info) << "Make overhang printable...";

    if (m_layers.empty()) {
        return;
    }
    
    const double conical_overhang_angle = this->config().make_overhang_printable_angle;
    if (conical_overhang_angle == 90.0) {
        return;
    }
    const double angle_radians = conical_overhang_angle * M_PI / 180.;
    const double max_hole_area = this->config().make_overhang_printable_hole_size; // in MM^2
    const double tan_angle = tan(angle_radians); // the XY-component of the angle
    BOOST_LOG_TRIVIAL(info) << "angle " << angle_radians << " maxHoleArea " << max_hole_area << " tan_angle "
                            << tan_angle;
    const coordf_t layer_thickness = m_config.layer_height.value;
    const coordf_t max_dist_from_lower_layer = tan_angle * layer_thickness; // max dist which can be bridged, in MM
    BOOST_LOG_TRIVIAL(info) << "layer_thickness " << layer_thickness << " max_dist_from_lower_layer "
                            << max_dist_from_lower_layer;

    // Pre-scale config
    const coordf_t scaled_max_dist_from_lower_layer = -float(scale_(max_dist_from_lower_layer));
    const coordf_t scaled_max_hole_area = float(scale_(scale_(max_hole_area)));


    for (auto i = m_layers.rbegin() + 1; i != m_layers.rend(); ++i) {
        m_print->throw_if_canceled();
        Layer *layer = *i;
        Layer *upper_layer = layer->upper_layer;

        if (upper_layer->empty()) {
          continue;
        }

        // Skip if entire layer has this disabled
        if (std::all_of(layer->m_regions.begin(), layer->m_regions.end(),
                        [](const LayerRegion *r) { return  r->slices.empty() || !r->region().config().make_overhang_printable; })) {
            continue;
        }

        //layer->export_region_slices_to_svg_debug("layer_before_conical_overhang");
        //upper_layer->export_region_slices_to_svg_debug("upper_layer_before_conical_overhang");


        // Merge the upper layer because we want to offset the entire layer uniformly, otherwise
        // the model could break at the region boundary.
        auto upper_poly = upper_layer->merged(float(SCALED_EPSILON));
        upper_poly = union_ex(upper_poly);

        // Merge layer for the same reason
        auto current_poly = layer->merged(float(SCALED_EPSILON));
        current_poly = union_ex(current_poly);

        // Avoid closing up of recessed holes in the base of a model.
        // Detects when a hole is completely covered by the layer above and removes the hole from the layer above before
        // adding it in.
        // This should have no effect any time a hole in a layer interacts with any polygon in the layer above
        if (scaled_max_hole_area > 0.0) {

            // Now go through all the holes in the current layer and check if they intersect anything in the layer above
            // If not, then they're the top of a hole and should be cut from the layer above before the union
            for (auto layer_polygon : current_poly) {
                for (auto hole : layer_polygon.holes) {
                    if (std::abs(hole.area()) < scaled_max_hole_area) {
                        ExPolygon hole_poly(hole);
                        auto hole_with_above = intersection_ex(upper_poly, hole_poly);
                        if (!hole_with_above.empty()) {
                            // The hole had some intersection with the above layer, check if it's a complete overlap
                            auto hole_difference = xor_ex(hole_with_above, hole_poly);
                            if (hole_difference.empty()) {
                                // The layer above completely cover it, remove it from the layer above
                                upper_poly = diff_ex(upper_poly, hole_poly);
                            }
                        }
                    }
                }
            }
        }

        // Now offset the upper layer to be added into current layer
        upper_poly = offset_ex(upper_poly, scaled_max_dist_from_lower_layer);

        for (size_t region_id = 0; region_id < this->num_printing_regions(); ++region_id) {
            // export_to_svg(debug_out_path("Surface-obj-%d-layer-%d-region-%d.svg", id().id, layer->id(), region_id).c_str(),
            //               layer->m_regions[region_id]->slices.surfaces);

            // Disable on given region
            if (!upper_layer->m_regions[region_id]->region().config().make_overhang_printable) {
                continue;
            }

            // Calculate the scaled upper poly that belongs to current region
            auto p = union_ex(intersection_ex(upper_layer->m_regions[region_id]->slices.surfaces, upper_poly));

            // Remove all islands that have already been fully covered by current layer
            p.erase(std::remove_if(p.begin(), p.end(), [&current_poly](const ExPolygon& ex) {
                return diff_ex(ex, current_poly).empty();
            }), p.end());

            // And now union it with current region
            ExPolygons layer_polygons = to_expolygons(layer->m_regions[region_id]->slices.surfaces);
            layer->m_regions[region_id]->slices.set(union_ex(layer_polygons, p), stInternal);

            // Then remove it from all other regions, to avoid overlapping regions
            for (size_t other_region = 0; other_region < this->num_printing_regions(); ++other_region) {
                if (other_region == region_id) {
                    continue;
                }
                ExPolygons s = to_expolygons(layer->m_regions[other_region]->slices.surfaces);
                layer->m_regions[other_region]->slices.set(diff_ex(s, p, ApplySafetyOffset::Yes), stInternal);
            }
        }
        //layer->export_region_slices_to_svg_debug("layer_after_conical_overhang");
    }
}

//BBS: this function is used to offset contour and holes of expolygons seperately by different value
ExPolygons PrintObject::_shrink_contour_holes(double contour_delta, double hole_delta, const ExPolygons& polys) const
{
    ExPolygons new_ex_polys;
    for (const ExPolygon& ex_poly : polys) {
        Polygons contours;
        Polygons holes;
        //BBS: modify hole
        for (const Polygon& hole : ex_poly.holes) {
            if (hole_delta != 0) {
                for (Polygon& newHole : offset(hole, -hole_delta)) {
                    newHole.make_counter_clockwise();
                    holes.emplace_back(std::move(newHole));
                }
            } else {
                holes.push_back(hole);
                holes.back().make_counter_clockwise();
            }
        }
        //BBS: modify contour
        if (contour_delta != 0) {
            Polygons new_contours = offset(ex_poly.contour, contour_delta);
            if (new_contours.size() == 0)
                continue;
            contours.insert(contours.end(), std::make_move_iterator(new_contours.begin()), std::make_move_iterator(new_contours.end()));
        } else {
            contours.push_back(ex_poly.contour);
        }
        ExPolygons temp = diff_ex(union_(contours), union_(holes));
        new_ex_polys.insert(new_ex_polys.end(), std::make_move_iterator(temp.begin()), std::make_move_iterator(temp.end()));
    }
    return union_ex(new_ex_polys);
}

Transform3d PrintObject::trafo_sliced() const
{
    Transform3d trafo = this->trafo_centered();
    BeltSliceStrategy::apply_preslice_transforms(trafo, this->print()->config(), this->model_object()->volumes);
    return trafo;
}

std::vector<Polygons> PrintObject::slice_support_volumes(const ModelVolumeType model_volume_type) const
{
    auto it_volume     = this->model_object()->volumes.begin();
    auto it_volume_end = this->model_object()->volumes.end();
    for (; it_volume != it_volume_end && (*it_volume)->type() != model_volume_type; ++ it_volume) ;
    std::vector<Polygons> slices;
    if (it_volume != it_volume_end) {
        // Found at least a single support volume of model_volume_type.
        std::vector<float> zs = zs_from_layers(this->layers());
        std::vector<char>  merge_layers;
        bool               merge = false;
        const Print       *print = this->print();
        auto               throw_on_cancel_callback = std::function<void()>([print](){ print->throw_if_canceled(); });
        MeshSlicingParamsEx params;
        params.trafo = this->trafo_sliced();
        for (; it_volume != it_volume_end; ++ it_volume)
            if ((*it_volume)->type() == model_volume_type) {
                std::vector<ExPolygons> slices2 = slice_volume(*(*it_volume), zs, params, throw_on_cancel_callback);
                if (slices.empty()) {
                    slices.reserve(slices2.size());
                    for (ExPolygons &src : slices2)
                        slices.emplace_back(to_polygons(std::move(src)));
                } else if (!slices2.empty()) {
                    if (merge_layers.empty())
                        merge_layers.assign(zs.size(), false);
                    for (size_t i = 0; i < zs.size(); ++ i) {
                        if (slices[i].empty())
                            slices[i] = to_polygons(std::move(slices2[i]));
                        else if (! slices2[i].empty()) {
                            append(slices[i], to_polygons(std::move(slices2[i])));
                            merge_layers[i] = true;
                            merge = true;
                        }
                    }
                }
            }
        if (merge) {
            std::vector<Polygons*> to_merge;
            to_merge.reserve(zs.size());
            for (size_t i = 0; i < zs.size(); ++ i)
                if (merge_layers[i])
                    to_merge.emplace_back(&slices[i]);
            tbb::parallel_for(
                tbb::blocked_range<size_t>(0, to_merge.size()),
                [&to_merge](const tbb::blocked_range<size_t> &range) {
                    for (size_t i = range.begin(); i < range.end(); ++ i)
                        *to_merge[i] = union_(*to_merge[i]);
            });
        }
    }
    return slices;
}

std::vector<ExPolygons> PrintObject::slice_single_volume_regions(const ModelVolume* volume) const
{
    if (volume == nullptr)
        return {};
    // Match the existing slicing heights and the frame the layers were sliced in (belt
    // pre-slice transforms included) without flattening holes.
    const std::vector<float> zs = zs_from_layers(this->layers());
    MeshSlicingParamsEx params;
    params.trafo = this->trafo_sliced();
    const Print *print = this->print();
    return slice_volume(*volume, zs, params, [print]() { print->throw_if_canceled(); });
}

} // namespace Slic3r
