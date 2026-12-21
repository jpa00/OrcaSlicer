#!/usr/bin/env python3
"""Builds the minimum_paint_depth test fixtures.

For every fixture this writes, into fixtures/:
  <name>.3mf   an Orca project: Bambu Lab A1, 0.4 mm nozzle, 2-4 x Bambu PLA Basic @BBL A1,
               a painted mesh, and the fixture's process settings. It is produced by the built
               orca-slicer CLI from a raw 3MF, so it is a genuine Orca project file.
  <name>.json  the probes the test runner measures, with the expected depths derived from the
               geometry below, and whether the shell-thickness warning must fire.

Coordinates in the probes are object-local mm (the object's bounding box starts at 0,0,0).
Only the Python standard library is used.

Usage: make_fixtures.py [--orca PATH] [--only NAME ...] [--spec-only]
"""
import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import expected_depth  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.abspath(os.path.join(HERE, '..', '..'))
FIXTURES = os.path.join(HERE, 'fixtures')
BBL = os.path.join(CODE, 'resources', 'profiles', 'BBL')
MACHINE = os.path.join(BBL, 'machine', 'Bambu Lab A1 0.4 nozzle.json')
PROCESS_BASE = '0.20mm Standard @BBL A1'
FILAMENT = os.path.join(BBL, 'filament', 'Bambu PLA Basic @BBL A1.json')
BED_CENTER = (128.0, 128.0)
# User presets without a version are skipped by the preset loader.
USER_PRESET_VERSION = '2.5.0.0'
FILAMENT_COLOURS = ['#F2F2F2', '#E0301E', '#1E6FE0', '#2EAD3B']

# Line widths of the 0.20mm Standard @BBL A1 process with a 0.4 mm nozzle.
OUTER_WALL_W = 0.42
INNER_WALL_W = 0.45
# TriangleSelector encoding of a whole, unsplit triangle painted with filament N (Model.cpp CONST_FILAMENTS).
PAINT_CODE = {1: '4', 2: '8', 3: '0C', 4: '1C'}

# ----------------------------------------------------------------------------------------------
# Meshes


def ear_clip(poly):
    """Triangulates a simple CCW polygon, returns index triples."""
    idx = list(range(len(poly)))
    tris = []

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    def inside(p, a, b, c):
        return cross(a, b, p) >= 0 and cross(b, c, p) >= 0 and cross(c, a, p) >= 0

    guard = 0
    while len(idx) > 3 and guard < 10000:
        guard += 1
        for k in range(len(idx)):
            i0, i1, i2 = idx[k - 1], idx[k], idx[(k + 1) % len(idx)]
            a, b, c = poly[i0], poly[i1], poly[i2]
            if cross(a, b, c) <= 1e-12:
                continue
            if any(inside(poly[j], a, b, c) for j in idx if j not in (i0, i1, i2)):
                continue
            tris.append((i0, i1, i2))
            idx.pop(k)
            break
    tris.append(tuple(idx))
    return tris


def prism(profile, length, frame):
    """Extrudes a CCW (u, v) polygon by length along w = u x v. frame maps (u, v, w) to xyz."""
    n = len(profile)
    verts, tris = [], []
    for w in (0.0, length):
        for (u, v) in profile:
            verts.append(frame(u, v, w))
    for (a, b, c) in ear_clip(profile):
        tris.append((n + a, n + b, n + c))   # top cap, normal +w
        tris.append((c, b, a))               # bottom cap, normal -w
    for i in range(n):
        j = (i + 1) % n
        tris.append((i, j, n + j))
        tris.append((i, n + j, n + i))
    return verts, tris


def box(sx, sy, sz):
    return prism([(0, 0), (sx, 0), (sx, sy), (0, sy)], sz, lambda u, v, w: (u, v, w))


def xz_prism(profile, sy):
    # u = x, v = z, so w = u x v = -y; shifted so that y runs from 0 to sy.
    return prism(profile, sy, lambda u, v, w: (u, sy - w, v))


def dome(radius, n_lat=40, n_lon=160):
    """Hemisphere of `radius` on a flat base at z = 0, apex up; bounding box starts at the origin."""
    c = radius
    verts = [(c, c, 0.0)]                                   # 0: base centre
    for i in range(n_lat):                                  # rings from the equator up
        lat = math.pi / 2 * i / n_lat
        for j in range(n_lon):
            lon = 2 * math.pi * j / n_lon
            verts.append((c + radius * math.cos(lat) * math.cos(lon), c + radius * math.cos(lat) * math.sin(lon), radius * math.sin(lat)))
    apex = len(verts)
    verts.append((c, c, radius))

    def v(i, j):
        return 1 + i * n_lon + j % n_lon
    tris = []
    for j in range(n_lon):
        tris.append((0, v(0, j + 1), v(0, j)))              # base, normal -z
        for i in range(n_lat - 1):
            tris.append((v(i, j), v(i, j + 1), v(i + 1, j + 1)))
            tris.append((v(i, j), v(i + 1, j + 1), v(i + 1, j)))
        tris.append((v(n_lat - 1, j), v(n_lat - 1, j + 1), apex))
    return verts, tris


def sphere_sheet(radius, lat0, lat1, lon0, lon1, thickness, below=0.05, n_lat=40, n_lon=80):
    """A closed sheet on the dome(radius) surface between two latitudes and longitudes (degrees): its outer side
    lies thickness(u, v) above the dome (u, v in 0..1 across the sheet), its inner side `below` inside it."""
    def point(i, j, r_off):
        la = math.radians(lat0 + (lat1 - lat0) * i / n_lat)
        lo = math.radians(lon0 + (lon1 - lon0) * j / n_lon)
        r = radius + r_off
        return (radius + r * math.cos(la) * math.cos(lo), radius + r * math.cos(la) * math.sin(lo), r * math.sin(la))
    verts = []
    for i in range(n_lat + 1):
        for j in range(n_lon + 1):
            verts.append(point(i, j, thickness(i / n_lat, j / n_lon)))
    inner0 = len(verts)
    for i in range(n_lat + 1):
        for j in range(n_lon + 1):
            verts.append(point(i, j, -below))

    def o(i, j): return i * (n_lon + 1) + j
    def n(i, j): return inner0 + o(i, j)
    tris = []
    for i in range(n_lat):
        for j in range(n_lon):
            tris += [(o(i, j), o(i, j + 1), o(i + 1, j + 1)), (o(i, j), o(i + 1, j + 1), o(i + 1, j))]   # outer, outward
            tris += [(n(i, j), n(i + 1, j + 1), n(i, j + 1)), (n(i, j), n(i + 1, j), n(i + 1, j + 1))]   # inner, inward
    for j in range(n_lon):                                                                              # lat0 and lat1 sides
        tris += [(o(0, j), n(0, j), n(0, j + 1)), (o(0, j), n(0, j + 1), o(0, j + 1))]
        tris += [(o(n_lat, j), o(n_lat, j + 1), n(n_lat, j + 1)), (o(n_lat, j), n(n_lat, j + 1), n(n_lat, j))]
    for i in range(n_lat):                                                                              # lon0 and lon1 sides
        tris += [(o(i, 0), o(i + 1, 0), n(i + 1, 0)), (o(i, 0), n(i + 1, 0), n(i, 0))]
        tris += [(o(i, n_lon), n(i, n_lon), n(i + 1, n_lon)), (o(i, n_lon), n(i + 1, n_lon), o(i + 1, n_lon))]
    return verts, tris


def merge_meshes(*meshes):
    verts, tris = [], []
    for v, t in meshes:
        base = len(verts)
        verts += v
        tris += [(a + base, b + base, c + base) for a, b, c in t]
    return verts, tris


def sphere_point(radius, lat_deg, lon_deg):
    """Surface point and inward normal of dome(radius) at a latitude/longitude."""
    la, lo = math.radians(lat_deg), math.radians(lon_deg)
    n = (math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la))
    return [radius + radius * n[0], radius + radius * n[1], radius * n[2]], [-n[0], -n[1], -n[2]]


def cylinder(radius, height, segments=32):
    ring = [(radius + radius * math.cos(2 * math.pi * i / segments), radius + radius * math.sin(2 * math.pi * i / segments))
            for i in range(segments)]
    return prism(ring, height, lambda u, v, w: (u, v, w))


def subdivide(verts, tris, cell):
    """Splits every triangle into k^2 triangles on a lattice. k is global, so shared edges split
    identically and the mesh stays watertight after merging equal vertices."""
    def dist(a, b):
        return math.dist(verts[a], verts[b])
    longest = max(max(dist(a, b), dist(b, c), dist(c, a)) for a, b, c in tris)
    k = max(1, int(math.ceil(longest / cell)))
    out_v, out_t, lookup = [], [], {}

    def vid(p):
        key = tuple(round(x, 5) for x in p)
        if key not in lookup:
            lookup[key] = len(out_v)
            out_v.append(p)
        return lookup[key]

    for a, b, c in tris:
        pa, pb, pc = verts[a], verts[b], verts[c]

        def lat(i, j):
            return tuple(pa[d] + (pb[d] - pa[d]) * i / k + (pc[d] - pa[d]) * j / k for d in range(3))
        for i in range(k):
            for j in range(k - i):
                out_t.append((vid(lat(i, j)), vid(lat(i + 1, j)), vid(lat(i, j + 1))))
                if i + j < k - 1:
                    out_t.append((vid(lat(i + 1, j)), vid(lat(i + 1, j + 1)), vid(lat(i, j + 1))))
    return out_v, out_t


def tri_frame(verts, t):
    a, b, c = (verts[i] for i in t)
    centroid = tuple((a[d] + b[d] + c[d]) / 3 for d in range(3))
    e1 = [b[d] - a[d] for d in range(3)]
    e2 = [c[d] - a[d] for d in range(3)]
    n = (e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0])
    ln = math.sqrt(sum(x * x for x in n)) or 1.0
    return centroid, tuple(x / ln for x in n)


# ----------------------------------------------------------------------------------------------
# Paint predicates. Each returns a filament id (2..4) or 0 for unpainted.


def face(normal_axis, sign, color, box_min=None, box_max=None, tol=0.9):
    """Paints triangles whose normal points along +/- axis, optionally within a centroid box."""
    def f(c, n):
        if n[normal_axis] * sign < tol:
            return 0
        if box_min and any(c[d] < box_min[d] - 1e-6 for d in range(3)):
            return 0
        if box_max and any(c[d] > box_max[d] + 1e-6 for d in range(3)):
            return 0
        return color
    return f


def normal_face(normal, color, tol=0.99):
    ln = math.sqrt(sum(x * x for x in normal))
    normal = [x / ln for x in normal]

    def f(c, n):
        return color if sum(a * b for a, b in zip(n, normal)) >= tol else 0
    return f


def first_of(*preds):
    def f(c, n):
        for p in preds:
            col = p(c, n)
            if col:
                return col
        return 0
    return f


BIG = 1e9
X, Y, Z = 0, 1, 2

# ----------------------------------------------------------------------------------------------
# Fixture definitions


def xy(tool, origin, direction, z, expect, note=''):
    return {'type': 'xy', 'filament': tool, 'origin': origin, 'dir': direction, 'z': z, 'expect': expect, 'note': note}


def ztop(tool, at, surface_z, expect, note=''):
    return {'type': 'z_top', 'filament': tool, 'xy': at, 'surface_z': surface_z, 'expect': expect, 'note': note}


def zbottom(tool, at, surface_z, expect, note=''):
    return {'type': 'z_bottom', 'filament': tool, 'xy': at, 'surface_z': surface_z, 'expect': expect, 'note': note}


def normal(tool, origin, direction, note='', check_max=False):
    """3D ray from a surface point along its inward normal. check_max: also check that the paint
    does not reach much deeper than minimum_paint_depth."""
    return {'type': 'normal', 'filament': tool, 'origin': origin, 'dir': direction, 'note': note, 'check_max': check_max}


def keep(tool, origin, direction, z, note=''):
    """An unpainted surface: the object's filament is protected to the depth as well."""
    return xy(tool, origin, direction, z, None, note)




def fixtures():
    F = []

    # Painted side patch touching the left corner: near the corner the Voronoi split alone gives
    # only the distance to the left face (0.8 mm at x = 0.8).
    F.append(dict(
        name='side_wall', filaments=2, depth=1.5,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=4, bottom_shell_layers=3),
        mesh=box(20, 20, 12), paint=face(Y, -1, 2, (0, -BIG, 3), (10, BIG, 9)),
        probes=[xy(2, [5, 0], [0, 1], [4, 8], 1.5, 'patch centre'),
                xy(2, [0.8, 0], [0, 1], [4, 8], 1.5, '0.8 mm from the unpainted left face'),
                keep(1, [0, 5], [1, 0], [4, 8], note='unpainted left face keeps its outer wall'),
                keep(1, [15, 0], [0, 1], [4, 8], note='unpainted part of the front face')]))

    F.append(dict(
        name='top_lh008', filaments=2, depth=1.2,
        settings=dict(layer_height=0.08, wall_loops=3, top_shell_layers=5, bottom_shell_layers=4),
        mesh=box(20, 20, 8), paint=face(Z, 1, 2, (4, 4, -BIG), (16, 16, BIG)),
        probes=[ztop(2, [10, 10], 8, 1.2, 'top patch centre'), ztop(2, [5, 5], 8, 1.2, '1 mm inside the patch corner')]))

    F.append(dict(
        name='bottom_lh028', filaments=2, depth=1.4,
        settings=dict(layer_height=0.28, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(20, 20, 10), paint=face(Z, -1, 2, (4, 4, -BIG), (16, 16, BIG)),
        probes=[zbottom(2, [10, 10], 0, 1.4, 'bottom patch centre'), zbottom(2, [5, 5], 0, 1.4, '1 mm inside the patch corner')]))

    F.append(dict(
        name='adjacent_colours', filaments=3, depth=2.0,
        settings=dict(layer_height=0.2, wall_loops=3, top_shell_layers=4, bottom_shell_layers=4),
        mesh=box(24, 20, 12),
        paint=first_of(face(Y, -1, 2, (2, -BIG, 2), (12, BIG, 10)), face(Y, -1, 3, (12, -BIG, 2), (22, BIG, 10)),
                       face(Z, 1, 2, (4, 4, -BIG), (20, 16, BIG))),
        probes=[xy(2, [7, 0], [0, 1], [3, 9], 2.0, 'left patch'), xy(3, [17, 0], [0, 1], [3, 9], 2.0, 'right patch'),
                xy(2, [11.5, 0], [0, 1], [3, 9], 2.0, '0.5 mm left of the colour boundary'),
                xy(3, [12.5, 0], [0, 1], [3, 9], 2.0, '0.5 mm right of the colour boundary'),
                ztop(2, [12, 10], 12, 2.0, 'top patch')]))

    # Project override for filament 3 (0.5 mm) next to filament 2 at the object's 2 mm.
    F.append(dict(
        name='filament_override', filaments=3, depth=2.0, filament_depths=[-1, -1, 0.5],
        settings=dict(layer_height=0.2, wall_loops=3, top_shell_layers=4, bottom_shell_layers=4),
        mesh=box(24, 20, 12),
        paint=first_of(face(Y, -1, 2, (2, -BIG, 2), (12, BIG, 10)), face(Y, -1, 3, (12, -BIG, 2), (22, BIG, 10))),
        probes=[xy(2, [7, 0], [0, 1], [3, 9], None, 'object depth 2 mm'),
                xy(3, [17, 0], [0, 1], [3, 9], None, 'filament override 0.5 mm'),
                normal(3, [17, 0, 6], [0, 1, 0], 'override is also the most', check_max=True)]))

    F.append(dict(
        name='depth_zero', filaments=2, depth=0.0,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(20, 20, 10), paint=first_of(face(Y, -1, 2, (4, -BIG, 2), (16, BIG, 8)), face(Z, 1, 2, (4, 4, -BIG), (16, 16, BIG))),
        probes=[xy(2, [10, 0], [0, 1], [3, 7], 0.0, 'side patch, depth as today'), ztop(2, [10, 10], 10, 0.0, 'top patch, depth as today')]))

    F.append(dict(
        name='depth_gt_shell', filaments=2, depth=3.0,
        settings=dict(layer_height=0.28, wall_loops=2, top_shell_layers=2, bottom_shell_layers=2),
        mesh=box(20, 20, 10), paint=first_of(face(Y, -1, 2, (5, -BIG, 3), (15, BIG, 7)), face(Z, 1, 2, (6, 6, -BIG), (14, 14, BIG))),
        probes=[xy(2, [10, 0], [0, 1], [3.5, 6.5], 3.0, 'side patch'), ztop(2, [10, 10], 10, 3.0, 'top patch')]))

    # 3 mm plate: d = 2.5 is beyond half the thickness. Paint may take the object's filament up to
    # the protected outer wall of the opposite, unpainted face: 3 - 0.42 = 2.58 >= 2.5.
    F.append(dict(
        name='depth_gt_half', filaments=2, depth=2.5,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(3, 20, 12), paint=face(X, -1, 2, (-BIG, 4, 2), (BIG, 16, 10)),
        probes=[xy(2, [0, 10], [1, 0], [3, 9], 2.5, 'beyond half of the 3 mm plate'),
                keep(1, [3, 10], [-1, 0], [3, 9], note='opposite unpainted face')]))

    # The bias moves the split between paint and the object's filament: paint takes 3b / (1 + b) of the 3 mm.
    for bias in (0.5, 1.5):
        F.append(dict(
            name=f'depth_gt_half_bias{int(bias * 10):02d}', filaments=2, depth=2.5,
            settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3, minimum_paint_depth_bias=bias),
            mesh=box(3, 20, 12), paint=face(X, -1, 2, (-BIG, 4, 2), (BIG, 16, 10)),
            probes=[xy(2, [0, 10], [1, 0], [3, 9], None, f'bias {bias}: paint share of the 3 mm plate'),
                    keep(1, [3, 10], [-1, 0], [3, 9], note=f'bias {bias}: the unpainted share')]))

    # Both faces of the plate painted in different colours: the Voronoi split at the middle stays.
    F.append(dict(
        name='depth_gt_half_2c', filaments=3, depth=2.5,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(3, 20, 12), paint=first_of(face(X, -1, 2, (-BIG, 4, 2), (BIG, 16, 10)), face(X, 1, 3, (-BIG, 4, 2), (BIG, 16, 10))),
        probes=[xy(2, [0, 10], [1, 0], [3, 9], 1.5, 'split at the middle'), xy(3, [3, 10], [-1, 0], [3, 9], 1.5, 'split at the middle')]))

    thin = 1.2
    F.append(dict(
        name='thin_wall', filaments=2, depth=2.0,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(thin, 20, 10), paint=face(X, -1, 2, (-BIG, 3, 2), (BIG, 17, 8)),
        probes=[xy(2, [0, 10], [1, 0], [3, 7], None, '1.2 mm wall, up to the protected opposite wall'),
                keep(1, [thin, 10], [-1, 0], [3, 7], note='opposite unpainted face')]))

    # XZ profile: 75 deg steep face from (0,0) to (sx,6), 45 deg up slope to (sx+8,14), flat top,
    # vertical right face, 45 deg overhang down to (sx+14,0). Horizontal depth is probed on each slope.
    cot75 = 1 / math.tan(math.radians(75))
    sx = 6 * cot75
    profile = [(0, 0), (sx + 14, 0), (sx + 22, 8), (sx + 22, 14), (sx + 8, 14), (sx, 6)]
    s2 = math.sqrt(0.5)
    st = (-math.sin(math.radians(75)), 0, math.cos(math.radians(75)))
    F.append(dict(
        name='slopes', filaments=2, depth=1.0,
        settings=dict(layer_height=0.12, wall_loops=3, top_shell_layers=4, bottom_shell_layers=4),
        mesh=xz_prism(profile, 12),
        paint=first_of(normal_face((-s2, 0, s2), 2), normal_face((s2, 0, -s2), 2), normal_face(st, 2)),
        # surface x at height z = surface_x0 + surface_x_per_z * z; origin[0] is ignored for these probes.
        probes=[xy(2, [0, 6], [1, 0], [7, 12], 1.0, '45 deg up slope, horizontal depth') | {'surface_x0': sx - 6, 'surface_x_per_z': 1.0},
                xy(2, [0, 6], [-1, 0], [1.5, 6.5], 1.0, '45 deg overhang, horizontal depth') | {'surface_x0': sx + 14, 'surface_x_per_z': 1.0},
                xy(2, [0, 6], [1, 0], [1, 5], 1.0, '75 deg steep face, horizontal depth') | {'surface_x0': 0.0, 'surface_x_per_z': cot75}]))

    # Three faces meeting at a corner, one colour each, on top of the object's own filament.
    F.append(dict(
        name='corner_4c', filaments=4, depth=2.0,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=4, bottom_shell_layers=4),
        mesh=box(20, 20, 12), paint=first_of(face(Z, 1, 2), face(Y, -1, 3), face(X, -1, 4)),
        probes=[xy(3, [10, 0], [0, 1], [3, 8], 2.0, 'front face'), xy(4, [0, 10], [1, 0], [3, 8], 2.0, 'left face'),
                ztop(2, [10, 10], 12, 2.0, 'top face'),
                xy(3, [1.0, 0], [0, 1], [3, 8], 1.0, '1 mm from the left face: nearest painted face wins'),
                xy(3, [10, 0], [0, 1], [11, 11], 1.0, '1 mm below the top: 45 deg split with the top'),
                ztop(2, [10, 1.5], 12, 1.5, '1.5 mm from the front face: 45 deg split with the front')]))

    F.append(dict(
        name='small_feature', filaments=2, depth=2.0,
        settings=dict(layer_height=0.08, wall_loops=2, top_shell_layers=5, bottom_shell_layers=4),
        mesh=cylinder(1.5, 10), paint=lambda c, n: 2 if n[X] < -0.3 and abs(n[Z]) < 0.5 and 2 <= c[Z] <= 8 else 0,
        probes=[xy(2, [0, 1.5], [1, 0], [3, 7], 2.0, '3 mm peg, deeper than its radius'),
                keep(1, [3, 1.5], [-1, 0], [3, 7], note='unpainted opposite side')]))

    F.append(dict(
        name='variable_lh', filaments=2, depth=1.0,
        settings=dict(layer_height=0.2, wall_loops=3, top_shell_layers=4, bottom_shell_layers=4),
        layer_height_profile=[0.0, 0.08, 2.0, 0.08, 4.0, 0.28, 7.0, 0.28, 8.0, 0.12, 10.0, 0.12],
        mesh=box(20, 20, 10), paint=first_of(face(Z, 1, 2, (4, 4, -BIG), (16, 16, BIG)), face(Z, -1, 2, (4, 4, -BIG), (16, 16, BIG))),
        probes=[ztop(2, [10, 10], 10, 1.0, 'top under 0.12 layers'), zbottom(2, [10, 10], 0, 1.0, 'bottom under 0.08 layers')]))

    F.append(dict(
        name='max_width', filaments=2, depth=1.6,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3, mmu_segmented_region_max_width=0.8),
        mesh=box(20, 20, 10), paint=face(Y, -1, 2, (4, -BIG, 2), (16, BIG, 8)),
        probes=[xy(2, [10, 0], [0, 1], [3, 7], 1.6, 'd = 1.6 beyond mmu_segmented_region_max_width = 0.8')]))

    F.append(dict(
        name='warn_ok', filaments=2, depth=1.0,
        settings=dict(layer_height=0.2, wall_loops=4, top_shell_layers=6, bottom_shell_layers=6),
        mesh=box(20, 20, 10), paint=face(Y, -1, 2, (0, -BIG, 2), (10, BIG, 8)),
        probes=[xy(2, [0.8, 0], [0, 1], [3, 7], 1.0, 'near the left corner')]))

    F.append(dict(
        name='per_object', filaments=2, depth=0.0, object_depth=1.5,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(20, 20, 10), paint=face(Y, -1, 2, (0, -BIG, 2), (10, BIG, 8)),
        probes=[xy(2, [0.8, 0], [0, 1], [3, 7], 1.5, 'depth set only on the object')]))

    # A globe section printed ground side up: a hemisphere painted in three colours by longitude, with an
    # unpainted "ocean" patch, at 0.08 mm layers. The domed top is where each layer's painted top is
    # only a thin strip along the layer's edge. Depth is probed along the surface normal at many latitudes.
    R = 15.0

    def globe_paint(c, n):
        if n[Z] < -0.9:
            return 0                                          # flat cut face at the bottom
        lat = math.degrees(math.atan2(c[Z], math.hypot(c[X] - R, c[Y] - R)))
        lon = math.degrees(math.atan2(c[Y] - R, c[X] - R)) % 360
        if 30 <= lat <= 45 and 60 <= lon <= 100:
            return 0                                          # unpainted patch
        return 2 if lon < 120 else 3 if lon < 240 else 4

    def globe_probes():
        P = []
        for lat in (3, 8, 15, 25, 50, 65, 75, 85):
            for lon, col in ((30, 2), (150, 3), (270, 4)):
                P.append(normal(col, *sphere_point(R, lat, lon), f'lat {lat} lon {lon}', check_max=True))
        # Longitude columns are 2.25 deg wide, and the one across 120 deg is split between colours 2 and 3 by
        # triangle, so the probes next to the boundary sit in the whole columns on either side.
        P += [normal(2, *sphere_point(R, 40, 118), 'lat 40, next to the colour 2|3 boundary'),
              normal(3, *sphere_point(R, 40, 123), 'lat 40, next to the colour 2|3 boundary'),
              normal(1, *sphere_point(R, 37.5, 80), 'centre of the unpainted patch'),
              normal(2, *sphere_point(R, 37.5, 56), 'lat 37.5, 4 deg beside the unpainted patch'),
              normal(1, [R, R, 0], [0, 0, 1], 'unpainted flat base')]
        return P

    for name, width, interlock in (('dome_limited', 0.2, 0.2), ('dome_free', 0, 0)):
        F.append(dict(
            name=name, filaments=4, depth=0.8, cell=None,
            settings=dict(layer_height=0.08, wall_loops=2, top_shell_layers=5, bottom_shell_layers=4, interface_shells=1,
                          mmu_segmented_region_max_width=width, mmu_segmented_region_interlocking_depth=interlock),
            mesh=dome(R), paint=globe_paint, probes=globe_probes(),
            surface_check={'sphere': [R, R, 0, R], 'z': [1.0, 14.0], 'lon': [0, 359.5, 0.5]}))

    # "Eyes": an unpainted hemisphere with an oval of filament 2 at 60 deg latitude and a "pupil" of filament 3
    # inside it. Checks both depths, and that no unprinted space opens between the oval and the pupil.
    def eye_paint(c, n):
        if n[Z] < -0.9:
            return 0
        lat = math.degrees(math.atan2(c[Z], math.hypot(c[X] - R, c[Y] - R)))
        lon = (math.degrees(math.atan2(c[Y] - R, c[X] - R)) + 180) % 360 - 180
        if ((lat - 60) / 5) ** 2 + (lon / 7) ** 2 <= 1:
            return 3
        if ((lat - 60) / 13) ** 2 + (lon / 22) ** 2 <= 1:
            return 2
        return 0

    F.append(dict(
        name='eyes', filaments=3, depth=0.8, cell=None,
        settings=dict(layer_height=0.08, wall_loops=2, top_shell_layers=5, bottom_shell_layers=4),
        mesh=dome(R, n_lat=80, n_lon=320), paint=eye_paint,
        probes=[normal(3, *sphere_point(R, 60, 0), 'pupil centre', check_max=True),
                normal(3, *sphere_point(R, 57, 0), 'pupil, below its centre', check_max=True),
                normal(2, *sphere_point(R, 51, 0), 'oval, below the pupil', check_max=True),
                normal(2, *sphere_point(R, 60, 14), 'oval, beside the pupil', check_max=True),
                normal(1, *sphere_point(R, 40, 0), 'unpainted, below the oval')],
        # Around the pupil, down to beyond the depth below it.
        gap_box={'min': [19.0, 10.5, 10.5], 'max': [25.5, 19.5, 14.5], 'inside_sphere': [R, R, 0, R - 0.5]},
        surface_check={'sphere': [R, R, 0, R], 'z': [10.6, 14.8], 'lon': [-40, 40, 0.25]}))

    # "Water" as a separate part whose surface counts as painted (paint_depth_part_surface), on an unpainted land
    # dome: a sloped lake 0.02 mm thick at its edges and 0.22 mm in the middle, and a nearly flat pool 0.03-0.08 mm
    # thick near the top, thinner than a layer. Both sink 0.05 mm into the land.
    def lake_t(u, v):
        return 0.02 + 0.2 * max(0.0, 1 - ((u - 0.5) / 0.5) ** 2 - ((v - 0.5) / 0.5) ** 2)

    def pool_t(u, v):
        return 0.03 + 0.05 * max(0.0, 1 - ((u - 0.5) / 0.5) ** 2 - ((v - 0.5) / 0.5) ** 2)
    LAKE, POOL = (25, 55, -30, 30), (78, 86, -40, 40)
    water = merge_meshes(sphere_sheet(R, *LAKE, lake_t), sphere_sheet(R, *POOL, pool_t, n_lat=16, n_lon=80))

    def surface_points():
        pts = []
        for (la0, la1, lo0, lo1), t_of in ((LAKE, lake_t), (POOL, pool_t)):
            for i in range(1, 8):
                for j in range(1, 8):
                    u, v = i / 8, j / 8
                    lat, lon = la0 + (la1 - la0) * u, lo0 + (lo1 - lo0) * v
                    t = t_of(u, v)
                    top, n_in = sphere_point(R + t, lat, lon)
                    top = [top[0] - t, top[1] - t, top[2]]  # sphere_point(R + t) centres at (R + t, R + t, 0)
                    for depth in (0.03, 0.08):
                        p = [top[k] + n_in[k] * depth for k in range(3)]
                        pts.append(p + [2, f'water at lat {lat:.0f} lon {lon:.0f}, {depth} mm below its {t:.2f} mm surface'])
        for lat in (10, 20, 62, 70, 89.5):
            for lon in range(-150, 181, 30):
                q, n_in = sphere_point(R, lat, lon)
                pts.append([q[k] + n_in[k] * 0.05 for k in range(3)] + [1, f'land at lat {lat} lon {lon}'])
        return pts

    F.append(dict(
        name='water_part', filaments=2, depth=0.1, cell=None,
        settings=dict(layer_height=0.08, wall_loops=2, top_shell_layers=5, bottom_shell_layers=4),
        mesh=dome(R, n_lat=80, n_lon=320), paint=lambda c, n: 0,
        parts=[dict(mesh=water, extruder=2, surface_counts_as_paint=True)],
        probes=[], surface_points=surface_points()))

    # A 1 mm plate (part A, the object's filament) painted on its outer face x = 0, on a block behind it (part B,
    # filament 2). paint_keep_within_part (on by default) stops the paint at the boundary x = 1 instead of 0.5 mm
    # into B at this depth (1.4 mm without a depth).
    block = prism([(1, 0), (20, 0), (20, 20), (1, 20)], 10, lambda u, v, w: (u, v, w))
    F.append(dict(
        name='paint_within_part', filaments=3, depth=1.5, cell=0.5,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(1, 20, 10), paint=face(X, -1, 3),
        parts=[dict(mesh=subdivide(*block, cell=0.5), extruder=2)],
        probes=[],
        surface_points=[[x, y, z, 3, f'plate at x {x}'] for x in (0.3, 0.7) for y in (5, 10, 15) for z in (3, 7)]
                     + [[x, y, z, 2, f'block {x - 1:.2f} mm behind the plate'] for x in (1.15, 1.3, 1.45) for y in (5, 10, 15) for z in (3, 7)]))

    # A block half covered by a water part (filament 2, surface counts as painted) sunk 0.1 mm into it: z 4.9..5.5 over
    # x 10..20. The block's top is painted with 3 at x 8..10.5, across the water's edge, and with 4 at x 14..15 under the
    # water. The water reaches its depth (1 mm, down to z 4.5); behind it, the block keeps the colors it is painted
    # with, straight down from where they are painted, and its own filament elsewhere.
    def water_edge_paint(c, n):
        if n[Z] > 0.9 and 8 <= c[X] <= 10.5:
            return 3
        if n[Z] > 0.9 and 14 <= c[X] <= 15:
            return 4
        return 0
    F.append(dict(
        name='water_edge', filaments=4, depth=1.0, cell=0.25,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3, sparse_infill_density='100%'),
        mesh=box(20, 10, 5), paint=water_edge_paint,
        parts=[dict(mesh=prism([(10, 0), (20, 0), (20, 10), (10, 10)], 0.6, lambda u, v, w: (u, v, w + 4.9)), extruder=2, surface_counts_as_paint=True)],
        probes=[],
        surface_points=[[14.5, 5, z, 4, f'patch under the water at z {z}'] for z in (4.1, 4.3)]
                     + [[x, 5, 4.3, 1, f'block {abs(x - (14 if x < 14 else 15)):.2f} mm beside the patch'] for x in (13.75, 15.25)]
                     + [[10.2, 5, 4.3, 3, 'edge color under the water, where it is painted'],
                        [11.0, 5, 4.3, 1, 'block 0.5 mm past the edge color'],
                        [12.0, 5, 4.7, 2, 'water to its depth, into the block']]))

    # A trough (x 6..14, floor at z 3) filled with water (filament 2, surface counts as painted, z 2.95..5.8, sunk
    # 0.05 mm into the walls and the floor). Its wall x = 6 is painted with ice (3) below z 5, beyond the water's depth
    # of 0.8 mm; its floor has a strip of 4 at x 9..11. Behind the water, both keep their colors to the depth, measured
    # from the part's own surface.
    def water_trough_paint(c, n):
        if n[X] > 0.9 and abs(c[X] - 6) < 0.01 and c[Z] < 5:
            return 3
        if n[Z] > 0.9 and abs(c[Z] - 3) < 0.01 and 9 <= c[X] <= 11:
            return 4
        return 0
    F.append(dict(
        name='water_trough', filaments=4, depth=0.8, cell=0.25,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3, sparse_infill_density='100%'),
        mesh=xz_prism([(0, 0), (20, 0), (20, 6), (14, 6), (14, 3), (6, 3), (6, 6), (0, 6)], 12), paint=water_trough_paint,
        parts=[dict(mesh=prism([(5.95, 0), (14.05, 0), (14.05, 12), (5.95, 12)], 2.85, lambda u, v, w: (u, v, w + 2.95)), extruder=2,
                    surface_counts_as_paint=True)],
        probes=[],
        surface_points=[[x, 6, z, 3, f'ice {6 - x:.2f} mm behind the wall at z {z}'] for x, z in ((5.75, 4.0), (5.5, 4.0), (5.5, 3.6))]
                     + [[14.25, 6, 4.0, 1, 'block behind the unpainted wall']]
                     + [[10, 6, z, 4, f'floor strip at z {z}'] for z in (2.3, 2.6)]
                     + [[x, 6, 2.6, 1, f'block {abs(x - (9 if x < 9 else 11)):.2f} mm beside the floor strip'] for x in (8.75, 11.25)]
                     + [[10, 6, 5.5, 2, 'water']]))

    # A block painted with water (2) on its face x = 10, and beside that face a water part (filament 2, surface counts
    # as painted) 0.08 mm thick, 5 micrometres away: the two parts' slices meet only within the precision of their
    # meshes. Thinner than any wall, the part prints only as part of the painted water beside it, whose outer wall
    # then reaches to the part's face.
    F.append(dict(
        name='water_slit', filaments=2, depth=0.5, cell=0.5,
        settings=dict(layer_height=0.2, wall_loops=2, top_shell_layers=3, bottom_shell_layers=3),
        mesh=box(10, 10, 4), paint=face(X, 1, 2),
        parts=[dict(mesh=prism([(10.005, 0), (10.085, 0), (10.085, 10), (10.005, 10)], 4, lambda u, v, w: (u, v, w)), extruder=2,
                    surface_counts_as_paint=True)],
        probes=[],
        surface_points=[[10.07, y, z, 2, f'water part at y {y}, z {z}'] for y in (3, 5, 7) for z in (1.1, 2.1, 3.1)]
                     + [[9.85, 5, 2.1, 2, 'painted face']]))

    # Tops sloping at 10, 20 and 30 degrees, rising along +x, probed along their normals.
    zs = [3.0]
    for a in (10, 20, 30):
        zs.append(zs[-1] + 15 * math.tan(math.radians(a)))
    F.append(dict(
        name='slope_planes', filaments=2, depth=0.8,
        settings=dict(layer_height=0.08, wall_loops=2, top_shell_layers=5, bottom_shell_layers=4),
        mesh=xz_prism([(0, 0), (45, 0), (45, zs[3]), (30, zs[2]), (15, zs[1]), (0, zs[0])], 12),
        paint=lambda c, n: 2 if n[Z] > 0.5 else 0,
        probes=[normal(2, [7.5 + 15 * i, 6, (zs[i] + zs[i + 1]) / 2], [math.sin(math.radians(a)), 0, -math.cos(math.radians(a))],
                       f'{a} deg slope', check_max=True) for i, a in enumerate((10, 20, 30))]))

    for f in F:
        f['settings'].setdefault('top_shell_thickness', 0)
        f['settings'].setdefault('bottom_shell_thickness', 0)
    return F


def color_depths(f):
    """{color: depth} of a fixture: the object's depth (under None, and for color 0, the object's filament),
    overridden per painted filament by the project's filament_minimum_paint_depth."""
    depth = f.get('object_depth') or f['depth']
    depths = {None: depth, 0: depth}
    for filament, override in enumerate(f.get('filament_depths', []), start=1):
        if override >= 0 and filament > 1:
            depths[filament] = override
    return depths


def expected_warning(f):
    """Mirrors min_outer_shell_thickness() for these settings (walls 0.42 + n x 0.45)."""
    depth = max(color_depths(f).values())
    if depth <= 0:
        return False
    s = f['settings']
    heights = f.get('layer_height_profile', [0, s['layer_height']])[1::2]
    min_lh = min(heights)
    wall = OUTER_WALL_W + (s['wall_loops'] - 1) * INNER_WALL_W if s['wall_loops'] > 0 else 0

    def shell(n, t):
        return max(n * min_lh, t) if n > 0 else 0
    return depth > min(wall, shell(s['top_shell_layers'], s['top_shell_thickness']),
                       shell(s['bottom_shell_layers'], s['bottom_shell_thickness'])) + 1e-6


# ----------------------------------------------------------------------------------------------
# Writing


def raw_3mf(path, name, verts, tris, colors, placement, parts=()):
    """parts: further (verts, tris) meshes, written as further parts of the same object."""
    lines = ['<?xml version="1.0" encoding="UTF-8"?>',
             '<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">',
             ' <resources>']
    meshes = [(verts, tris, colors)] + [(v, t, [0] * len(t)) for v, t in parts]
    for obj_id, (m_verts, m_tris, m_colors) in enumerate(meshes, start=1):
        lines += [f'  <object id="{obj_id}" type="model" name="{name}{"" if obj_id == 1 else f"_part{obj_id}"}">', '   <mesh>', '    <vertices>']
        lines += [f'     <vertex x="{v[0]:.5f}" y="{v[1]:.5f}" z="{v[2]:.5f}"/>' for v in m_verts]
        lines += ['    </vertices>', '    <triangles>']
        for t, col in zip(m_tris, m_colors):
            paint = f' paint_color="{PAINT_CODE[col]}"' if col else ''
            lines.append(f'     <triangle v1="{t[0]}" v2="{t[1]}" v3="{t[2]}"{paint}/>')
        lines += ['    </triangles>', '   </mesh>', '  </object>']
    item = 1
    if parts:
        item = len(meshes) + 1
        lines += [f'  <object id="{item}" type="model" name="{name}">', '   <components>']
        lines += [f'    <component objectid="{i}"/>' for i in range(1, len(meshes) + 1)]
        lines += ['   </components>', '  </object>']
    lines += [' </resources>',
              f' <build><item objectid="{item}" transform="1 0 0 0 1 0 0 0 1 {placement[0]:.4f} {placement[1]:.4f} 0" printable="1"/></build>',
              '</model>']
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml',
                   '<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>')
        z.writestr('_rels/.rels',
                   '<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Target="/3D/3dmodel.model" Id="rel0" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>')
        z.writestr('3D/3dmodel.model', '\n'.join(lines))


def process_json(path, f):
    cfg = {'type': 'process', 'name': f'paint_depth {f["name"]}', 'inherits': PROCESS_BASE, 'from': 'User', 'instantiation': 'true',
           'version': USER_PRESET_VERSION,
           'minimum_paint_depth': str(f['depth'])}
    cfg.update({k: str(v) for k, v in f['settings'].items()})
    # Keep other filaments out of the object: probes classify by the filament that prints each area.
    cfg.update({'flush_into_infill': '0', 'flush_into_objects': '0', 'flush_into_support': '0', 'enable_support': '0'})
    with open(path, 'w') as fh:
        json.dump(cfg, fh, indent=1)


def user_preset_dir(datadir, kind):
    """User presets must live where the CLI's preset bundle loads them from to resolve their "inherits"."""
    path = os.path.join(datadir, 'user', 'default', kind)
    os.makedirs(path, exist_ok=True)
    return path


def filament_jsons(datadir, count):
    paths = []
    for i in range(count):
        p = os.path.join(user_preset_dir(datadir, 'filament'), f'paint_depth PLA {i + 1}.json')
        with open(p, 'w') as fh:
            json.dump({'type': 'filament', 'name': f'paint_depth PLA {i + 1}', 'inherits': 'Bambu PLA Basic @BBL A1', 'from': 'User',
                       'instantiation': 'true', 'version': USER_PRESET_VERSION, 'filament_colour': [FILAMENT_COLOURS[i]]}, fh, indent=1)
        paths.append(p)
    return paths


def rewrite_zip(path, edits):
    """edits: {member name: function(old bytes or None) -> new bytes}"""
    tmp = path + '.tmp'
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED) as zout:
        names = zin.namelist()
        for n in names:
            data = zin.read(n)
            if n in edits:
                data = edits.pop(n)(data)
            zout.writestr(n, data)
        for n, fn in edits.items():
            zout.writestr(n, fn(None))
    os.replace(tmp, path)


def post_process(path, f):
    # The prime tower grows with the filament count; at the A1 default (y 220) a 4-filament tower leaves
    # the bed. Its position is a project setting, which a process preset does not carry.
    def move_prime_tower(old):
        cfg = json.loads(old)
        cfg['wipe_tower_x'], cfg['wipe_tower_y'] = ['15'], ['140']
        return json.dumps(cfg, indent=4).encode()
    def project_edits(old):
        cfg = json.loads(move_prime_tower(old))
        # Per-filament paint depth overrides are project settings, as the GUI stores them.
        cfg['filament_minimum_paint_depth'] = [str(v) for v in f.get('filament_depths', [-1] * f['filaments'])]
        return json.dumps(cfg, indent=4).encode()
    edits = {'Metadata/project_settings.config': project_edits}
    if 'layer_height_profile' in f:
        prof = ';'.join(f'{v:f}' for v in f['layer_height_profile'])
        edits['Metadata/layer_heights_profile.txt'] = lambda old: f'object_id=1|{prof}\n'.encode()
    if 'parts' in f:
        def set_parts(old):
            s = old.decode()
            # Parts 2.. are the fixture's extra parts, in order: their filament, and whether their surface counts as painted.
            for idx, part in enumerate(f['parts'], start=2):
                keys = f'      <metadata key="extruder" value="{part["extruder"]}"/>\n'
                if part.get('surface_counts_as_paint'):
                    keys += '      <metadata key="paint_depth_part_surface" value="1"/>\n'
                s, n = re.subn(r'(<part id="%d" subtype="normal_part">\s*\n)' % idx, lambda m: m.group(1) + keys, s, count=1)
                assert n == 1, f'part {idx} not found in model_settings.config'
            return s.encode()
        edits['Metadata/model_settings.config'] = set_parts
    if 'object_depth' in f:
        def add_object_depth(old):
            s = re.sub(r'\n\s*<metadata key="minimum_paint_depth" value="[^"]*"/>', '', old.decode())
            s, n = re.subn(r'(<object id="\d+">\s*\n)', r'\1    <metadata key="minimum_paint_depth" value="%s"/>\n' % f['object_depth'], s, count=1)
            assert n == 1, 'object entry not found in model_settings.config'
            return s.encode()
        edits['Metadata/model_settings.config'] = add_object_depth
    rewrite_zip(path, edits)


def make_datadir(path):
    """A CLI data directory whose system presets are the repo's BBL profiles, as the GUI would install them.
    The CLI resolves the "inherits" of user presets against <datadir>/system."""
    system = os.path.join(path, 'system')
    os.makedirs(system, exist_ok=True)
    profiles = os.path.join(CODE, 'resources', 'profiles')
    for vendor in ('BBL', 'OrcaFilamentLibrary'):
        for entry in (vendor, vendor + '.json'):
            dst = os.path.join(system, entry)
            if not os.path.lexists(dst):
                os.symlink(os.path.join(profiles, entry), dst)
    return path


def object_to_plate(path):
    """Object-local mm -> plate mm as stored in the project: the mesh is centred on source_offset,
    then placed by the build item's 3MF transform (row-vector convention, 12 numbers)."""
    with zipfile.ZipFile(path) as z:
        item = re.search(r'<item [^>]*transform="([^"]+)"', z.read('3D/3dmodel.model').decode()).group(1)
        settings = z.read('Metadata/model_settings.config').decode()
    # The first part: object coordinates = part matrix x (local - source offset). The fixtures' part matrices only
    # translate, so local -> object is a shift by (translation - source offset).
    offset = [float(re.search(r'key="source_offset_%s" value="([^"]+)"' % a, settings).group(1)) for a in 'xyz']
    matrix = [float(v) for v in re.search(r'key="matrix" value="([^"]+)"', settings).group(1).split()]
    shift = [offset[0] - matrix[3], offset[1] - matrix[7], offset[2] - matrix[11]]
    return {'matrix': [float(v) for v in item.split()], 'source_offset': shift}


def write_spec(f, verts, tris, colors, project):
    """Writes the probe spec. Every probe's expected depth is computed from the painted mesh
    (expected_depth.py), so the expectations follow the rule rather than hand-set numbers."""
    hi = [max(v[d] for v in verts) for d in range(3)]
    mesh = expected_depth.PaintedMesh(verts, tris, colors)
    depths = color_depths(f)
    bias = f['settings'].get('minimum_paint_depth_bias', 1.0)
    for p in f['probes']:
        p['expect'] = expected_depth.expected(mesh, p, depths, bias, f['settings']['layer_height'])
    spec = {'name': f['name'], 'filaments': f['filaments'], 'minimum_paint_depth': f['depth'], 'settings': f['settings'],
            'object_depth': f.get('object_depth'), 'size': hi, 'to_plate': object_to_plate(project),
            'painted_triangles': {str(c): colors.count(c) for c in sorted(set(colors)) if c},
            'expect_warning': expected_warning(f), 'probes': f['probes']}
    if 'layer_height_profile' in f:
        spec['layer_height_profile'] = f['layer_height_profile']
    if f.get('parts'):
        spec['multi_part'] = True
    for key in ('gap_box', 'surface_check', 'surface_points'):
        if key in f:
            spec[key] = f[key]
    with open(os.path.join(FIXTURES, f['name'] + '.json'), 'w') as fh:
        json.dump(spec, fh, indent=1)
    return spec


def build(f, orca, tmp, spec_only=False):
    verts, tris = f['mesh'] if f.get('cell', 0.5) is None else subdivide(*f['mesh'], cell=f.get('cell', 0.5))
    colors = [f['paint'](*tri_frame(verts, t)) for t in tris]
    if spec_only:
        spec = write_spec(f, verts, tris, colors, os.path.join(FIXTURES, f['name'] + '.3mf'))
        print(f'{f["name"]}: spec rewritten, warning expected: {spec["expect_warning"]}')
        return
    lo = [min(v[d] for v in verts) for d in range(3)]
    hi = [max(v[d] for v in verts) for d in range(3)]
    assert all(abs(x) < 1e-6 for x in lo), f'{f["name"]}: mesh must start at the origin'
    placement = (BED_CENTER[0] - hi[0] / 2, BED_CENTER[1] - hi[1] / 2)
    raw = os.path.join(tmp, f['name'] + '_raw.3mf')
    raw_3mf(raw, f['name'], verts, tris, colors, placement, [p['mesh'] for p in f.get('parts', [])])
    datadir = make_datadir(os.path.join(tmp, 'datadir'))
    proc = os.path.join(user_preset_dir(datadir, 'process'), f'paint_depth {f["name"]}.json')
    process_json(proc, f)
    out_dir = os.path.join(tmp, f['name'])
    os.makedirs(out_dir, exist_ok=True)
    # The slicer's thread pool follows the CPUs it may run on; at most MAX_JOBS (default 7) of them.
    cmd = ['taskset', '-c', f"0-{int(os.environ.get('MAX_JOBS', '7')) - 1}", orca, '--datadir', datadir, '--load-settings', f'{MACHINE};{proc}',
           '--load-filaments', ';'.join(filament_jsons(datadir, f['filaments'])),
           # The project's filament count follows filament_colour, which --load-filaments leaves at one entry.
           '--filament-colour', ';'.join(FILAMENT_COLOURS[:f['filaments']]),
           '--outputdir', out_dir, '--export-3mf', f['name'] + '.3mf', raw]
    r = subprocess.run(cmd, capture_output=True, text=True)
    produced = os.path.join(out_dir, f['name'] + '.3mf')
    if r.returncode != 0 or not os.path.exists(produced):
        sys.exit(f'{f["name"]}: orca-slicer failed ({r.returncode})\n{" ".join(cmd)}\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}')
    post_process(produced, f)
    shutil.copy(produced, os.path.join(FIXTURES, f['name'] + '.3mf'))
    spec = write_spec(f, verts, tris, colors, produced)
    print(f'{f["name"]}: {len(tris)} triangles, painted {spec["painted_triangles"]}, warning expected: {spec["expect_warning"]}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--orca', default=os.path.join(os.environ.get('ORCA_BUILD_ROOT', '/home/agent/orca-build'), 'build', 'src', 'Release', 'orca-slicer'))
    ap.add_argument('--only', nargs='*')
    ap.add_argument('--spec-only', action='store_true', help='only rewrite the .json specs of existing fixtures')
    ap.add_argument('--post-only', action='store_true', help='only re-apply the project edits (post_process) to existing fixtures')
    args = ap.parse_args()
    os.makedirs(FIXTURES, exist_ok=True)
    build_root = os.environ.get('ORCA_BUILD_ROOT', '/home/agent/orca-build')
    os.makedirs(build_root, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='paint_depth_fixtures_', dir=build_root) as tmp:
        for f in fixtures():
            if not args.only or f['name'] in args.only:
                if args.post_only:
                    post_process(os.path.join(FIXTURES, f['name'] + '.3mf'), f)
                    print(f'{f["name"]}: project edits re-applied')
                else:
                    build(f, args.orca, tmp, args.spec_only)


if __name__ == '__main__':
    main()
