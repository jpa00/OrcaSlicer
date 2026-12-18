"""Expected paint depth along a ray, from the painted mesh itself.

The rule minimum_paint_depth implements, in exact 3D distances:
  * a point inside the object belongs to the filament of its nearest surface, where the distance to
    unpainted surfaces (the object's own filament) counts `bias` (minimum_paint_depth_bias) times;
  * a color only reaches its own depth (the object's, or the project's override for its filament);
  * but the skin keeps the usual colors: within SKIN (1.5 outer wall widths) horizontally of the contour at the
    point's height, the point takes the color of the nearest contour, as the layer's Voronoi split does.
So the expected depth of a probe with filament c, from a surface point along the inward direction, is
the distance to the first point that another filament's surface claims, capped at d and at the far
side of the object.
"""
import math
from collections import defaultdict

# The skin in paint_depth_regions(): 1.5 outer wall widths behind the surface keep the surface's own colors,
# decided by the nearest surface as in the usual segmentation.
SKIN = 0.63
CELL = 1.0


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def closest_on_triangle(p, a, b, c):
    """Closest point to p on triangle abc (Ericson, Real-Time Collision Detection 5.1.5)."""
    ab, ac, ap = _sub(b, a), _sub(c, a), _sub(p, a)
    d1, d2 = _dot(ab, ap), _dot(ac, ap)
    if d1 <= 0 and d2 <= 0:
        return a
    bp = _sub(p, b)
    d3, d4 = _dot(ab, bp), _dot(ac, bp)
    if d3 >= 0 and d4 <= d3:
        return b
    vc = d1 * d4 - d3 * d2
    if vc <= 0 and d1 >= 0 and d3 <= 0:
        v = d1 / (d1 - d3)
        return (a[0] + v * ab[0], a[1] + v * ab[1], a[2] + v * ab[2])
    cp = _sub(p, c)
    d5, d6 = _dot(ab, cp), _dot(ac, cp)
    if d6 >= 0 and d5 <= d6:
        return c
    vb = d5 * d2 - d1 * d6
    if vb <= 0 and d2 >= 0 and d6 <= 0:
        w = d2 / (d2 - d6)
        return (a[0] + w * ac[0], a[1] + w * ac[1], a[2] + w * ac[2])
    va = d3 * d6 - d5 * d4
    if va <= 0 and (d4 - d3) >= 0 and (d5 - d6) >= 0:
        w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        return (b[0] + w * (c[0] - b[0]), b[1] + w * (c[1] - b[1]), b[2] + w * (c[2] - b[2]))
    denom = 1.0 / (va + vb + vc)
    v, w = vb * denom, vc * denom
    return (a[0] + ab[0] * v + ac[0] * w, a[1] + ab[1] * v + ac[1] * w, a[2] + ab[2] * v + ac[2] * w)


class PaintedMesh:
    def __init__(self, verts, tris, colors):
        self.tris = [(verts[i], verts[j], verts[k]) for i, j, k in tris]
        self.colors = colors
        self.normals = []
        self.grid = defaultdict(list)
        for idx, (a, b, c) in enumerate(self.tris):
            e1, e2 = _sub(b, a), _sub(c, a)
            n = (e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0])
            ln = math.sqrt(_dot(n, n)) or 1.0
            self.normals.append((n[0] / ln, n[1] / ln, n[2] / ln))
            lo = [int(math.floor(min(a[d], b[d], c[d]) / CELL)) for d in range(3)]
            hi = [int(math.floor(max(a[d], b[d], c[d]) / CELL)) for d in range(3)]
            for gx in range(lo[0], hi[0] + 1):
                for gy in range(lo[1], hi[1] + 1):
                    for gz in range(lo[2], hi[2] + 1):
                        self.grid[(gx, gy, gz)].append(idx)

    def nearest(self, p, radius):
        """{color: distance} of the nearest triangle of each color within radius, and whether p is inside."""
        best = {}
        closest = (radius, None, None)
        r = int(math.ceil(radius / CELL))
        cx, cy, cz = (int(math.floor(p[d] / CELL)) for d in range(3))
        seen = set()
        for gx in range(cx - r, cx + r + 1):
            for gy in range(cy - r, cy + r + 1):
                for gz in range(cz - r, cz + r + 1):
                    for idx in self.grid.get((gx, gy, gz), ()):
                        if idx in seen:
                            continue
                        seen.add(idx)
                        q = closest_on_triangle(p, *self.tris[idx])
                        dist = math.sqrt(_dot(_sub(p, q), _sub(p, q)))
                        col = self.colors[idx]
                        if dist < best.get(col, radius):
                            best[col] = dist
                        if dist < closest[0]:
                            closest = (dist, idx, q)
        inside = closest[1] is None or _dot(_sub(p, closest[2]), self.normals[closest[1]]) <= 1e-9
        return best, inside

    def contour_color(self, p, reach):
        """The color of the nearest contour at p's height, horizontally within reach, or None."""
        x, y, z = p
        best, best_d = None, reach
        r = int(math.ceil(reach / CELL))
        cx, cy, cz = (int(math.floor(v / CELL)) for v in p)
        seen = set()
        for gx in range(cx - r, cx + r + 1):
            for gy in range(cy - r, cy + r + 1):
                for idx in self.grid.get((gx, gy, cz), ()):
                    if idx in seen:
                        continue
                    seen.add(idx)
                    a, b, c = self.tris[idx]
                    pts = []
                    for u, v in ((a, b), (b, c), (c, a)):
                        if (u[2] - z) * (v[2] - z) < 0:
                            t = (z - u[2]) / (v[2] - u[2])
                            pts.append((u[0] + t * (v[0] - u[0]), u[1] + t * (v[1] - u[1])))
                    if len(pts) != 2:
                        continue
                    (ax, ay), (bx, by) = pts
                    dx, dy = bx - ax, by - ay
                    ll = dx * dx + dy * dy
                    t = 0.0 if ll == 0 else max(0.0, min(1.0, ((x - ax) * dx + (y - ay) * dy) / ll))
                    d = math.hypot(ax + t * dx - x, ay + t * dy - y)
                    if d < best_d:
                        best, best_d = self.colors[idx], d
        return best

    def owner(self, p, radius, depths, bias):
        """depths: {color: depth}, default for missing colors under key None."""
        best, inside = self.nearest(p, radius)
        if not inside:
            return None
        skin_color = self.contour_color(p, SKIN)
        if skin_color is not None:
            return skin_color
        weighted = {c: d * (bias if c == 0 else 1.0) for c, d in best.items() if d <= depths.get(c, depths[None])}
        return min(weighted, key=weighted.get) if weighted else None

    def depth_along(self, origin, direction, color, depths, bias, step=0.01):
        """Expected paint depth of `color` (0 = the object's filament) from origin along direction."""
        ln = math.sqrt(_dot(direction, direction))
        n = tuple(x / ln for x in direction)
        depth = depths.get(color, depths[None])
        radius = max(bias, 1.0) * max(depths.values()) + 0.5
        t = step
        while t < depth:
            q = (origin[0] + n[0] * t, origin[1] + n[1] * t, origin[2] + n[2] * t)
            if self.owner(q, radius, depths, bias) != color:
                return round(t - step, 3)
            t += step
        return depth


def probe_rays(probe, layer_height):
    """(origin, direction) 3D rays a probe measures, in object-local mm."""
    if probe['type'] == 'normal':
        return [(tuple(probe['origin']), tuple(probe['dir']))]
    if probe['type'] == 'z_top':
        return [((probe['xy'][0], probe['xy'][1], probe['surface_z']), (0, 0, -1))]
    if probe['type'] == 'z_bottom':
        return [((probe['xy'][0], probe['xy'][1], probe['surface_z']), (0, 0, 1))]
    # xy: horizontal rays over the Z range, at the middle of the layers the analyzer checks.
    z0, z1 = probe['z']
    n = max(1, int(round((z1 - z0) / max(layer_height, 0.25))))
    rays = []
    for i in range(n + 1):
        z = z0 + (z1 - z0) * i / n - layer_height / 2
        x, y = probe['origin']
        if 'surface_x_per_z' in probe:
            x = probe['surface_x0'] + probe['surface_x_per_z'] * z
        rays.append(((x, y, z), (probe['dir'][0], probe['dir'][1], 0)))
    return rays


def expected(mesh, probe, depths, bias, layer_height):
    """The minimum over the probe's rays of the expected depth. depths: {color: depth, None: default}."""
    color = 0 if probe['filament'] == 1 else probe['filament']   # filament 1 is the object's own, unpainted
    if max(depths.values()) <= 0:
        return 0.0
    return min(mesh.depth_along(o, d, color, depths, bias) for o, d in probe_rays(probe, layer_height))
