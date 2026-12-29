#include "AABBTreeLines.hpp"
#include "Exception.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "Layer.hpp"
#include "Line.hpp"
#include "Point.hpp"
#include "Print.hpp"
#include "SLA/IndexedMesh.hpp"
#include "libslic3r.h"
#include <Eigen/Core>
#include <cfloat>
#include <cmath>
#include <initializer_list>
#include <algorithm>
#include <limits>
#include <optional>
#include <vector>
#include <math.h>
#include <string>
#include <utility>
#include "Config.hpp"
#include "Polyline.hpp"
#include "PrintConfig.hpp"

namespace Slic3r {

// What raise-mode contouring needs to know about the layer it contours.
struct RaiseContext
{
    // Distance to the outline of the layer above, negative inside it; empty on the topmost layer.
    std::optional<AABBTreeLines::LinesDistancer<Line>> upper;
    // How far a line may rise into the layer above, mm.
    double raise = 0.;
    // How far a line may drop below the layer's top, mm.
    double lower = 0.;
    // The share of a line's width that must show beside the layer above for the line to rise fully.
    double full_rise_share = 0.5;
};

static void contour_extrusion_entity(LayerRegion *region, const sla::IndexedMesh &mesh, const RaiseContext *raise, ExtrusionEntity *extr);

double Layer::zaa_raise_height(const PrintConfig &print_config, double lower_height, double upper_height)
{
    // The tallest line the printer takes, from its maximum layer height, else three quarters of the nozzle.
    // With every extruder's limit given, the lowest one holds.
    double max_line = std::numeric_limits<double>::max();
    for (double v : print_config.max_layer_height.values)
        if (v > 0.)
            max_line = std::min(max_line, v);
    if (max_line == std::numeric_limits<double>::max()) {
        max_line = 0.;
        for (double d : print_config.nozzle_diameter.values)
            max_line = std::max(max_line, 0.75 * d);
    }
    return std::clamp(max_line - lower_height, 0., upper_height);
}

double Layer::zaa_lowering_depth(const PrintConfig &print_config, double height)
{
    // The thinnest line the printer takes, from its minimum layer height; the highest one holds.
    double min_line = 0.;
    for (double v : print_config.min_layer_height.values)
        min_line = std::max(min_line, v);
    // Below half the layer the layer above takes over the surface, so a line never needs to drop further.
    return std::clamp(height - min_line, 0., 0.5 * height);
}

// Distance (mm) from origin up to the model's top surface over it: the first exit from the union of
// the object's parts that has air above it, so that a part resting on or sunk into another is measured
// at its own top. Empty when the origin is outside every part.
struct SurfaceHit
{
    double   distance;
    Vec3d    normal;
};

static std::optional<SurfaceHit> top_surface_above(const sla::IndexedMesh &mesh, const Vec3d &origin)
{
    // Parts closer than this are taken as touching, the way slicing closes such gaps.
    static constexpr double touching = 0.02;
    const std::vector<sla::IndexedMesh::hit_result> hits = mesh.query_ray_hits(origin, Vec3d::UnitZ());
    std::optional<SurfaceHit> exit;
    for (size_t i = 0; i < hits.size(); ++i) {
        const sla::IndexedMesh::hit_result &hit = hits[i];
        if (!hit.is_hit())
            continue;
        const double t = hit.distance();
        if (hit.normal().z() > 0.) {
            exit = SurfaceHit{ t, hit.normal() };
        } else if (hit.normal().z() < 0.) {
            if (!exit) {
                // Entering a part before leaving one: the origin is outside, unless another part is
                // left at the same height.
                bool left_here = false;
                for (size_t j = i + 1; j < hits.size() && hits[j].distance() <= t + touching; ++j)
                    left_here |= hits[j].is_hit() && hits[j].normal().z() > 0.;
                if (!left_here)
                    return std::nullopt;
            } else if (t > exit->distance + touching) {
                // Air between the last exit and the next part: the last exit is the top.
                return exit;
            }
        }
    }
    return exit;
}

static double follow_slope_down(double angle_rad, double dist)
{
	return -dist * std::sin(angle_rad);
}

static double slope_from_normal(const Eigen::Vector3d& normal)
{
    // Ensure the normal is normalized
    Eigen::Vector3d n = normal.normalized();

    // Compute angle between normal and z-axis
    double angle_rad = std::acos(std::abs(n.z()));  // angle between normal and vertical
	return angle_rad;
}

// Raise mode: how far (mm) to move a point of a line of the given width from the layer's top, up toward
// the model surface over it or down to it.
static double raise_mode_offset(const Layer &layer, const sla::IndexedMesh &mesh, const RaiseContext &raise, double half_width, const Vec2d &p)
{
    // How far the point lies outside the layer above, mm, negative under it. A line just outside rises
    // even where part of its width lies under the layer above: that layer's outer wall, raised to about
    // the same height, prints over the overlap, and a line kept low would leave a groove along each step.
    // Under the layer above, the offset fades out until the line no longer shows, so that a line running along
    // that layer's outline doesn't jump between raised and level with each wobble of the outline. By default
    // it fades from half the line showing; zaa_raise_full_share lets a line further under rise fully, where the
    // layer above then prints onto it.
    const double clearance = raise.upper ?
        unscale<double>(raise.upper->distance_from_lines<true>(Point(scaled<coord_t>(p.x()), scaled<coord_t>(p.y())))) :
        std::numeric_limits<double>::max();
    if (clearance <= -half_width)
        return 0.;
    const std::optional<SurfaceHit> hit = top_surface_above(mesh, Vec3d(p.x(), p.y(), layer.slice_z + mesh.ground_level()));
    if (!hit)
        return 0.;
    // The surface's height over this layer's top.
    double d = hit->distance - (layer.print_z - layer.slice_z);
    const double h     = layer.height;
    const double slope = std::tan(slope_from_normal(hit->normal));
    // Too far from the surface: not a top surface here. Under the layer above, the surface over the
    // line's centre lies higher than over the outline by the slope.
    if (d < -h || d > raise.raise + 0.03 + std::max(0., -clearance) * slope)
        return 0.;
    if (clearance < half_width)
        // The layer above covers the uphill part of the line, so only the part from its outline to the
        // line's downhill edge shows. Meet the surface in the middle of that part, which lies downhill of
        // the line's centre by half the covered width. On slopes steeper than a layer per line width,
        // where each layer's step is narrower than a line, this is most of a sloped top.
        d -= 0.5 * (half_width - clearance) * slope;
    d = std::clamp(d, -raise.lower, raise.raise);
    // Fading from half the line showing, a line under the layer above pushes about as much under it as one
    // centred on its outline.
    const double shown = (half_width + clearance) / (2. * half_width);
    return shown < raise.full_rise_share ? d * shown / raise.full_rise_share : d;
}

static bool contour_extrusion_path(LayerRegion *region, const sla::IndexedMesh &mesh, const RaiseContext *raise, ExtrusionPath &path)
{
    // Raise mode also contours solid infill and gap fill: where nothing covers them, they are the top.
    const bool raise_mode = raise != nullptr && path.role() != erIroning;
    if (path.role() != erTopSolidInfill && path.role() != erIroning && path.role() != erExternalPerimeter && path.role() != erPerimeter &&
        !(raise_mode && (path.role() == erSolidInfill || path.role() == erGapFill))) {
		return false;
	}
	
	Layer *layer = region->layer();
	coordf_t mesh_slice_z = layer->slice_z + mesh.ground_level();
	coordf_t min_z = region->region().config().zaa_min_z;

	const Points3 &points = path.polyline.points;
	double resolution_mm = 0.1;

	coordf_t height = layer->height;

	double minimize_perimeter_height_angle = region->region().config().zaa_minimize_perimeter_height;

	Pointf3s contoured_points;
	bool was_contoured = false;

    if (points.size() < 2) {
        // Safety check. The loop below does not handle paths with less than two points correctly.
        return false;
    }

    for (Points3::const_iterator it = points.begin(); it != points.end()-1; ++it) {
		Vec2d p1d(unscale_(it->x()), unscale_(it->y()));
		Vec2d p2d(unscale_((it+1)->x()), unscale_((it+1)->y()));
		Linef line(p1d, p2d);

		double length_mm = line.length();
		int num_segments = int(std::ceil(length_mm / resolution_mm));
		Vec2d delta = line.vector();

        if (num_segments == 0) {
            continue;
        }

        for (int i = 0; i < num_segments + 1; i++) {
            Vec2d p = p1d + delta * i / num_segments;

            coordf_t x = p.x();
			coordf_t y = p.y();

            double d;
            if (raise_mode) {
                d = raise_mode_offset(*layer, mesh, *raise, path.width / 2.0, p);
            } else {
                sla::IndexedMesh::hit_result hit_up = mesh.query_ray_hit({x, y, mesh_slice_z}, {0.0, 0.0, 1.0});

                d = hit_up.distance() - (layer->print_z - layer->slice_z);

                double max_up = min_z;
                double min_down = -(height - min_z);
                double half_width = path.width / 2.0;
                if (path.role() == erIroning) {
                    max_up = height;
                    min_down = -(height + 0.1);
                }

                if (is_perimeter(path.role()) && hit_up.is_hit()) {
                    const Vec3d &normal = hit_up.normal();
                    double slope_rad     = slope_from_normal(normal);
                    double slope_degrees = slope_rad * 180.0 / M_PI;

                    if (d > min_down && minimize_perimeter_height_angle > 0 && minimize_perimeter_height_angle < slope_degrees) {
                        double adjustment = follow_slope_down(slope_rad, half_width);
                        if (adjustment > 0) {
                            throw RuntimeError("ContourZ: got positive adjustment");
                        }
                        d += adjustment;
                        if (d < min_down) {
                            d = min_down;
                        }
                    }
                }

                if (d < -height || d > max_up + 0.03) {
                    // this point is too far from the mesh edge, probably because this is not a top surface. Do not contour it.
                    d = 0;
                }

                if (d < min_down) {
                    d = min_down;
                } else if (d > max_up) {
                    d = max_up;
                }

                if (is_perimeter(path.role()) && d > 0) {
                    // do not increase height of perimeters as this may create an appearance of a seam
                    d = 0;
                }
            }

            if (std::abs(d) > EPSILON) {
				was_contoured = true;
			}

            Vec3d new_point = {p.x(), p.y(), d};

            if (contoured_points.size() >= 2 && i != 0) {
                // Normally, if the new point is collinear with the last two points, we do not add
                // it to the list of contoured points. Instead we update the last point to be the
                // new point. This is to avoid creating a large number of very short segments.
                //
                // However, if the new point corresponds to a point in the original path (i == 0),
                // even if it is collinear, we add it anyway. This is to avoid creating a degenerate
                // polygon with only two points, which may cause issues in downstream code.
                double dist = Linef3::distance_to_infinite_squared(new_point, contoured_points[contoured_points.size() - 2],
                                                                   contoured_points[contoured_points.size() - 1]);
                if (dist < EPSILON * EPSILON) {
                    contoured_points[contoured_points.size() - 1] = new_point;
                    continue;
                }
            }

            contoured_points.push_back(new_point);
        }
    }

    if (!was_contoured) {
		return false;
	}

	Polyline3 polyline;
	for (const Vec3d &point : contoured_points) {
		polyline.append(Point3(scale_(point.x()), scale_(point.y()), scale_(point.z())));
	}

	path.polyline = std::move(polyline);
	path.z_contoured = true;
	return true;
}

static void contour_extrusion_multipath(LayerRegion *region, const sla::IndexedMesh &mesh, const RaiseContext *raise, ExtrusionMultiPath &multipath) 
{
	for (ExtrusionPath &path : multipath.paths) {
		contour_extrusion_path(region, mesh, raise, path);
	}
}

static void contour_extrusion_loop(LayerRegion *region, const sla::IndexedMesh &mesh, const RaiseContext *raise, ExtrusionLoop &loop) 
{
	for (ExtrusionPath &path : loop.paths) {
		contour_extrusion_path(region, mesh, raise, path);
	}
}

static void contour_extrusion_entitiy_collection(LayerRegion *region, const sla::IndexedMesh &mesh, const RaiseContext *raise, ExtrusionEntityCollection &collection)
{
	for (ExtrusionEntity *entity : collection.entities) {
		contour_extrusion_entity(region, mesh, raise, entity);
	}
}

static void contour_extrusion_entity(LayerRegion *region, const sla::IndexedMesh &mesh, const RaiseContext *raise, ExtrusionEntity *extr)
{
	const ExtrusionPathSloped *sloped = dynamic_cast<const ExtrusionPathSloped*>(extr);
	if (sloped != nullptr) {
		throw RuntimeError("ExtrusionPathSloped not implemented");
		return;
	}

	ExtrusionMultiPath *multipath = dynamic_cast<ExtrusionMultiPath*>(extr);
	if (multipath != nullptr) {
		contour_extrusion_multipath(region, mesh, raise, *multipath);
		return;
	}

	ExtrusionPath *path = dynamic_cast<ExtrusionPath*>(extr);
	if (path != nullptr) {
		contour_extrusion_path(region, mesh, raise, *path);
		return;
	}

	ExtrusionLoop *loop = dynamic_cast<ExtrusionLoop*>(extr);
	if (loop != nullptr) {
		contour_extrusion_loop(region, mesh, raise, *loop);
		return;
	}

	const ExtrusionLoopSloped *loop_sloped = dynamic_cast<const ExtrusionLoopSloped*>(extr);
	if (loop_sloped != nullptr) {
		throw RuntimeError("ExtrusionLoopSloped not implemented");
		return;
	}

	ExtrusionEntityCollection *collection = dynamic_cast<ExtrusionEntityCollection*>(extr);
	if (collection != nullptr) {
		contour_extrusion_entitiy_collection(region, mesh, raise, *collection);
		return;
	}

	throw RuntimeError("ContourZ: ExtrusionEntity type not implemented: " + std::string(typeid(*extr).name()));
	return;
}

static void handle_extrusion_collection(LayerRegion *region, const sla::IndexedMesh &mesh, const RaiseContext *raise, ExtrusionEntityCollection &collection, std::initializer_list<ExtrusionRole> roles) {
    for (ExtrusionEntity* extr : collection.entities) {
        if (!contains(roles, extr->role())) {
			continue;
		}

		contour_extrusion_entity(region, mesh, raise, extr);
    }
}

void Layer::make_contour_z(const sla::IndexedMesh &mesh)
{
    // Raise mode works against the outline of the layer above, built once for all regions that use it.
    std::optional<RaiseContext> raise;
	for (LayerRegion *region : this->regions()) {
        const PrintRegionConfig &config = region->region().config();
        if (!config.zaa_enabled)
            continue;

        if (config.zaa_type == ZaaType::Raise) {
            if (!raise) {
                raise.emplace();
                if (this->upper_layer != nullptr)
                    raise->upper.emplace(to_lines(this->upper_layer->lslices));
                const PrintConfig &print_config = this->object()->print()->config();
                raise->raise = Layer::zaa_raise_height(print_config, this->height,
                                                       this->upper_layer != nullptr ? this->upper_layer->height : this->height);
                raise->lower = Layer::zaa_lowering_depth(print_config, this->height);
            }
            raise->full_rise_share = std::clamp(config.zaa_raise_full_share.get_abs_value(1.), 0.01, 0.5);
            handle_extrusion_collection(region, mesh, &*raise, region->fills,
                                        {erTopSolidInfill, erSolidInfill, erGapFill, erIroning, erPerimeter, erExternalPerimeter, erMixed});
            handle_extrusion_collection(region, mesh, &*raise, region->perimeters, {erPerimeter, erExternalPerimeter, erGapFill, erMixed});
            continue;
        }

        handle_extrusion_collection(region, mesh, nullptr, region->fills, {erTopSolidInfill, erIroning, erPerimeter, erExternalPerimeter, erMixed});
        handle_extrusion_collection(region, mesh, nullptr, region->perimeters, {erPerimeter, erExternalPerimeter, erMixed});
    }
}
} // namespace Slic3r
