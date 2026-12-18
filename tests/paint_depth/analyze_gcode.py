#!/usr/bin/env python3
"""Measures how deep each painted filament reaches in an Orca G-code file.

A point of a layer belongs to the filament whose region contains it. Each region's outermost
perimeters ("Outer wall") are closed loops around it, so a point inside a filament's outer-wall
loops (even-odd) belongs to that filament. Points between regions (within a line width of the
boundary) go to the filament of the nearest extrusion.

Probes (object-local mm, see make_fixtures.py):
  xy        march from a surface point along the inward direction on every layer in a Z range;
            the depth is the first distance at which the point stops belonging to the filament.
  z_top     at (x, y), walk down from the painted top layer; the depth is the Z span of the
            consecutive layers that belong to the filament.
  z_bottom  the same, walking up from the painted bottom layer.
  keep      the filament at an unpainted surface must stay the object's filament down to a depth.

Usage as a script: analyze_gcode.py fixture.json plate_1.gcode
"""
import json
import math
import re
import sys
from collections import defaultdict

STEP = 0.05          # ray marching step, mm
START = 0.1          # first sample inside the surface, mm
CELL = 1.0           # spatial hash cell for nearest-segment queries, mm


class Layer:
    def __init__(self, z, height):
        self.z = z                 # print_z (top of the layer)
        self.height = height
        self.segs = []             # (x1, y1, x2, y2, width, tool, feature)
        self._loops = None
        self._grid = None

    @property
    def bottom(self):
        return self.z - self.height

    def loops(self):
        """Closed outer-wall chains per tool."""
        if self._loops is None:
            self._loops = defaultdict(list)
            chain, prev = [], None
            for s in self.segs:
                if s[6] == 'Outer wall' and prev is not None and prev[5] == s[5] and prev[6] == s[6] \
                        and abs(prev[2] - s[0]) < 1e-3 and abs(prev[3] - s[1]) < 1e-3:
                    chain.append((s[2], s[3]))
                else:
                    if len(chain) >= 3:
                        self._loops[prev[5]].append(chain)
                    chain = [(s[0], s[1]), (s[2], s[3])] if s[6] == 'Outer wall' else []
                prev = s
            if len(chain) >= 3:
                self._loops[prev[5]].append(chain)
        return self._loops

    def grid(self):
        if self._grid is None:
            self._grid = defaultdict(list)
            for s in self.segs:
                x0, x1 = sorted((s[0], s[2]))
                y0, y1 = sorted((s[1], s[3]))
                for gx in range(int(math.floor(x0 / CELL)), int(math.floor(x1 / CELL)) + 1):
                    for gy in range(int(math.floor(y0 / CELL)), int(math.floor(y1 / CELL)) + 1):
                        self._grid[(gx, gy)].append(s)
        return self._grid

    def nearest(self, x, y, radius=2.0):
        best, best_d = None, radius
        g = self.grid()
        r = int(math.ceil(radius / CELL))
        cx, cy = int(math.floor(x / CELL)), int(math.floor(y / CELL))
        for gx in range(cx - r, cx + r + 1):
            for gy in range(cy - r, cy + r + 1):
                for s in g.get((gx, gy), ()):
                    d = seg_dist(x, y, s)
                    if d < best_d:
                        best, best_d = s, d
        return best, best_d

    def covering(self, x, y, slack=0.05, radius=0.6):
        """The extrusion that covers (x, y) within slack, the one reaching furthest past it if several do: the
        nearest segment can be a thin gap fill beside a wall that covers the point."""
        best, best_margin = None, -slack
        g = self.grid()
        r = int(math.ceil(radius / CELL))
        cx, cy = int(math.floor(x / CELL)), int(math.floor(y / CELL))
        for gx in range(cx - r, cx + r + 1):
            for gy in range(cy - r, cy + r + 1):
                for s in g.get((gx, gy), ()):
                    margin = s[4] / 2 - seg_dist(x, y, s)
                    if margin >= best_margin:
                        best, best_margin = s, margin
        return best

    def owner(self, x, y):
        inside = [tool for tool, loops in self.loops().items() if sum(point_in(x, y, l) for l in loops) % 2 == 1]
        if len(inside) == 1:
            return inside[0]
        seg, _ = self.nearest(x, y)
        if seg is None:
            return None
        return seg[5]


def seg_dist(x, y, s):
    ax, ay, bx, by = s[0], s[1], s[2], s[3]
    dx, dy = bx - ax, by - ay
    ll = dx * dx + dy * dy
    t = 0.0 if ll == 0 else max(0.0, min(1.0, ((x - ax) * dx + (y - ay) * dy) / ll))
    return math.hypot(ax + t * dx - x, ay + t * dy - y)


def point_in(x, y, poly):
    c = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            c = not c
    return c


NUM = r'(-?\d*\.?\d+)'


def parse_gcode(path):
    """Returns (layers, config) where config holds the CONFIG_BLOCK key/values."""
    layers, config = [], {}
    tool, feature, width = 0, '', 0.4
    x = y = 0.0
    relative_e = True
    in_config = False
    cur = None
    word = re.compile(r'([XYZEIJ])' + NUM)
    with open(path, errors='replace') as fh:
        for raw in fh:
            line = raw.strip()
            if line.startswith(';'):
                c = line[1:].strip()
                if c.startswith('CONFIG_BLOCK_START'):
                    in_config = True
                elif c.startswith('CONFIG_BLOCK_END'):
                    in_config = False
                elif in_config and ' = ' in c:
                    k, v = c.split(' = ', 1)
                    config[k.strip()] = v.strip()
                elif c == 'CHANGE_LAYER':
                    # ; CHANGE_LAYER is followed by ; Z_HEIGHT and ; LAYER_HEIGHT. Other features (the
                    # prime tower) repeat ; LAYER_HEIGHT within a layer, so only these two count.
                    cur = Layer(None, None)
                    layers.append(cur)
                elif c.startswith('Z_HEIGHT:') and cur is not None and cur.z is None:
                    cur.z = float(c.split(':')[1])
                elif c.startswith('LAYER_HEIGHT:') and cur is not None and cur.height is None:
                    cur.height = float(c.split(':')[1])
                elif c.startswith('FEATURE:'):
                    feature = c.split(':', 1)[1].strip()
                elif c.startswith('LINE_WIDTH:'):
                    width = float(c.split(':')[1])
                continue
            code = line.split(';', 1)[0].strip()
            if not code:
                continue
            m = re.match(r'T(\d+)$', code)
            if m:
                t = int(m.group(1))
                if t < 64:          # T255 / T1000 are machine-specific commands, not tool changes
                    tool = t
                continue
            if code.startswith('M82'):
                relative_e = False
            elif code.startswith('M83'):
                relative_e = True
            op = code.split()[0]
            if op not in ('G0', 'G1', 'G2', 'G3'):
                continue
            w = {k: float(v) for k, v in word.findall(code)}
            nx, ny = w.get('X', x), w.get('Y', y)
            e = w.get('E', 0.0)
            extruding = op != 'G0' and e > 0 and relative_e and cur is not None and (nx != x or ny != y)
            if extruding:
                if op == 'G1':
                    cur.segs.append((x, y, nx, ny, width, tool, feature))
                else:
                    for (ax, ay, bx, by) in arc_segments(x, y, nx, ny, w.get('I', 0.0), w.get('J', 0.0), op == 'G2'):
                        cur.segs.append((ax, ay, bx, by, width, tool, feature))
            x, y = nx, ny
    return [l for l in layers if l.segs], config


def arc_segments(x0, y0, x1, y1, i, j, clockwise):
    cx, cy = x0 + i, y0 + j
    r = math.hypot(i, j)
    a0 = math.atan2(y0 - cy, x0 - cx)
    a1 = math.atan2(y1 - cy, x1 - cx)
    if clockwise:
        while a1 >= a0:
            a1 -= 2 * math.pi
    else:
        while a1 <= a0:
            a1 += 2 * math.pi
    n = max(2, int(abs(a1 - a0) * r / 0.2))
    pts = [(cx + r * math.cos(a0 + (a1 - a0) * k / n), cy + r * math.sin(a0 + (a1 - a0) * k / n)) for k in range(n + 1)]
    pts[0], pts[-1] = (x0, y0), (x1, y1)
    return [(pts[k][0], pts[k][1], pts[k + 1][0], pts[k + 1][1]) for k in range(n)]


# ----------------------------------------------------------------------------------------------


class ToPlate:
    """Object-local mm (as in the probes) -> plate mm, from the spec's 'to_plate'."""
    def __init__(self, t):
        self.m, self.o = t['matrix'], t['source_offset']

    def point(self, x, y):
        x, y = x - self.o[0], y - self.o[1]
        return x * self.m[0] + y * self.m[3] + self.m[9], x * self.m[1] + y * self.m[4] + self.m[10]

    def direction(self, dx, dy):
        return dx * self.m[0] + dy * self.m[3], dx * self.m[1] + dy * self.m[4]


def measure_xy(layers, probe, placement, limit):
    tool = probe['filament'] - 1
    z0, z1 = probe['z']
    dx, dy = placement.direction(*probe['dir'])
    worst = None
    for l in layers:
        if not (z0 - 1e-6 <= l.z <= z1 + 1e-6):
            continue
        ox, oy = probe['origin']
        if 'surface_x_per_z' in probe:
            ox = probe['surface_x0'] + probe['surface_x_per_z'] * (l.z - l.height / 2)
        ox, oy = placement.point(ox, oy)
        t = START
        while t <= limit and l.owner(ox + dx * t, oy + dy * t) == tool:
            t += STEP
        depth = 0.0 if t == START else t - STEP / 2
        if worst is None or depth < worst[0]:
            worst = (depth, l.z)
    return worst


def measure_normal(layers, probe, placement, limit):
    """Depth along a 3D ray: sample points along it, each checked in the layer that contains its Z."""
    tool = probe['filament'] - 1
    ox, oy, oz = probe['origin']
    n = probe['dir']
    ln = math.sqrt(sum(c * c for c in n))
    n = [c / ln for c in n]
    by_z = sorted(layers, key=lambda l: l.z)

    def layer_at(z):
        for l in by_z:
            if l.bottom < z <= l.z + 1e-9:
                return l
        return None
    t, last = STEP / 2, None
    while t <= limit:
        z = oz + n[2] * t
        l = layer_at(z)
        if l is None or l.owner(*placement.point(ox + n[0] * t, oy + n[1] * t)) != tool:
            break
        last = l
        t += STEP
    depth = 0.0 if t == STEP / 2 else t - STEP / 2
    height = (last or layer_at(oz - 1e-6) or by_z[0]).height
    return depth, math.hypot(n[0], n[1]), abs(n[2]), height


def _closest_on_seg(x, y, s):
    ax, ay, bx, by = s[0], s[1], s[2], s[3]
    dx, dy = bx - ax, by - ay
    ll = dx * dx + dy * dy
    t = 0.0 if ll == 0 else max(0.0, min(1.0, ((x - ax) * dx + (y - ay) * dy) / ll))
    return ax + t * dx, ay + t * dy


def unprinted_gaps(layers, box, placement, step=0.1, margin=0.1, reach=0.7):
    """Points inside `box` (object-local, {'min': [x,y,z], 'max': [x,y,z]}) that no extrusion covers
    (nearest centerline further than half its width + margin) and that lie between extrusions of two
    different filaments: their nearest extrusions of those filaments are on opposite sides of the point.
    Such a point is unprinted space inside the object, between two colours. With box['inside_sphere']
    ([cx, cy, cz, r], object-local), only points inside that sphere count, so that corners where two
    regions' outer walls meet the outer surface (which also appear without minimum_paint_depth) and
    points just outside the surface are left out. Returns [(z, count, largest connected cluster)]."""
    (x0, y0, z0), (x1, y1, z1) = box['min'], box['max']
    sphere = box.get('inside_sphere')
    out = []
    for l in layers:
        if not (z0 <= l.z <= z1):
            continue
        grid, points = l.grid(), set()
        nx, ny = int(round((x1 - x0) / step)), int(round((y1 - y0) / step))
        for i in range(nx + 1):
            for j in range(ny + 1):
                x, y = x0 + i * step, y0 + j * step
                if sphere and math.dist((x, y, l.z - l.height / 2), sphere[:3]) > sphere[3]:
                    continue
                X, Y = placement.point(x, y)
                seg, d = l.nearest(X, Y, radius=reach)
                if seg is None or d <= seg[4] / 2 + margin:
                    continue
                nearest_by_tool = {}
                for gx in range(int(math.floor((X - reach) / CELL)), int(math.floor((X + reach) / CELL)) + 1):
                    for gy in range(int(math.floor((Y - reach) / CELL)), int(math.floor((Y + reach) / CELL)) + 1):
                        for sg in grid.get((gx, gy), ()):
                            dd = seg_dist(X, Y, sg)
                            if dd < reach and dd < nearest_by_tool.get(sg[5], (reach, None))[0]:
                                nearest_by_tool[sg[5]] = (dd, sg)
                tools = list(nearest_by_tool)
                between = False
                for a_i in range(len(tools)):
                    for b_i in range(a_i + 1, len(tools)):
                        ax, ay = _closest_on_seg(X, Y, nearest_by_tool[tools[a_i]][1])
                        bx, by = _closest_on_seg(X, Y, nearest_by_tool[tools[b_i]][1])
                        va, vb = (ax - X, ay - Y), (bx - X, by - Y)
                        la, lb = math.hypot(*va), math.hypot(*vb)
                        if la > 0 and lb > 0 and (va[0] * vb[0] + va[1] * vb[1]) / (la * lb) < -0.5:
                            between = True
                if between:
                    points.add((i, j))
        if points:
            largest, seen = 0, set()
            for p in points:
                if p in seen:
                    continue
                stack, size = [p], 0
                seen.add(p)
                while stack:
                    q = stack.pop()
                    size += 1
                    for n in ((q[0] + 1, q[1]), (q[0] - 1, q[1]), (q[0], q[1] + 1), (q[0], q[1] - 1)):
                        if n in points and n not in seen:
                            seen.add(n)
                            stack.append(n)
                largest = max(largest, size)
            out.append((round(l.z, 3), len(points), largest))
    return out


def surface_colours(layers, placement, check, truth, inset=0.12):
    """Walks the outer surface of a sphere-shaped part layer by layer, `inset` inside it (within the outer wall
    line), and compares the printed filament with the painted one. check: {'sphere': [cx, cy, cz, r],
    'z': [z0, z1], 'lon': [a0, a1, step]} (object-local, degrees). truth(point3d) gives the painted filament
    (1 = the object's own). Returns (longest wrong-colour run along the surface in mm, unprinted samples)."""
    cx, cy, cz, r0 = check['sphere']
    a0, a1, step = check['lon']
    longest, unprinted = 0.0, 0
    for l in layers:
        zm = l.z - l.height / 2
        if not (check['z'][0] <= zm <= check['z'][1]) or abs(zm - cz) >= r0:
            continue
        r = math.sqrt(r0 * r0 - (zm - cz) ** 2)
        run, run_key = 0.0, None
        k = 0
        while a0 + k * step <= a1 + 1e-9:
            th = math.radians(a0 + k * step)
            k += 1
            seg = l.covering(*placement.point(cx + (r - inset) * math.cos(th), cy + (r - inset) * math.sin(th)))
            if seg is None:
                unprinted += 1
                run, run_key = 0.0, None
                continue
            painted = truth((cx + r * math.cos(th), cy + r * math.sin(th), zm))
            if seg[5] + 1 != painted:
                key = (painted, seg[5] + 1)
                run = run + math.radians(step) * r if key == run_key else math.radians(step) * r
                run_key = key
                longest = max(longest, run)
            else:
                run, run_key = 0.0, None
    return round(longest, 3), unprinted


# Longest wrong-colour stretch allowed along the surface, mm: without minimum_paint_depth, the usual segmentation
# already lands up to about 0.23 mm off a painted edge from layer to layer.
MAX_WRONG_SURFACE_RUN = 0.3

# Largest connected unprinted gap allowed per layer, in grid points (0.1 mm): corners where walls meet at an
# angle leave small voids in any print; a gap along a colour boundary connects into a larger cluster.
MAX_GAP_CLUSTER = 5


def measure_keep(layers, probe, placement):
    tool = probe['filament'] - 1
    z0, z1 = probe['z']
    dx, dy = placement.direction(*probe['dir'])
    bad = []
    for l in layers:
        if not (z0 - 1e-6 <= l.z <= z1 + 1e-6):
            continue
        ox, oy = placement.point(*probe['origin'])
        t = STEP
        while t <= probe['depth'] + 1e-9:
            o = l.owner(ox + dx * t, oy + dy * t)
            if o != tool:
                bad.append((l.z, round(t, 3), o))
                break
            t += STEP
    return bad


def measure_z(layers, probe, placement):
    tool = probe['filament'] - 1
    px, py = placement.point(*probe['xy'])
    s = probe['surface_z']
    if probe['type'] == 'z_top':
        stack = sorted([l for l in layers if l.z <= s + 1e-3], key=lambda l: -l.z)
    else:
        stack = sorted([l for l in layers if l.bottom >= s - 1e-3], key=lambda l: l.z)
    depth, heights = 0.0, []
    for l in stack:
        if l.owner(px, py) != tool:
            heights.append(l.height)
            break
        depth = (s - l.bottom) if probe['type'] == 'z_top' else (l.z - s)
        heights.append(l.height)
    return depth, (max(heights[-2:]) if heights else 0.0)


def analyze(spec, gcode_path):
    layers, config = parse_gcode(gcode_path)
    placement = ToPlate(spec['to_plate'])
    widths = [float(v) for v in re.split('[,;]', config.get('outer_wall_line_width', '0.42')) if v]
    line_width = max(widths) if widths else 0.42
    results = []
    for p in spec['probes']:
        r = {'probe': p['type'], 'filament': p['filament'], 'note': p.get('note', '')}
        if p['type'] == 'xy':
            limit = max(p['expect'], 0.5) + 3.0
            m = measure_xy(layers, p, placement, limit)
            if m is None:
                r.update(expected=p['expect'], measured=None, ok=False, detail='no layer in the probe Z range')
            else:
                r.update(expected=p['expect'], measured=round(m[0], 3), at_z=round(m[1], 3), tolerance=line_width,
                         ok=m[0] >= p['expect'] - line_width - 1e-6)
        elif p['type'] == 'normal':
            depth, horizontal, vertical, h = measure_normal(layers, p, placement, max(p['expect'], 0.5) + 3.0)
            tol = math.hypot(line_width * horizontal, h * vertical)
            ok = depth >= p['expect'] - tol - 1e-6
            r.update(expected=p['expect'], measured=round(depth, 3), tolerance=round(tol, 3))
            if p.get('check_max') and ok:
                # Not much deeper than the minimum: one growth step (half a line width) beyond the tolerance.
                ok = depth <= p['expect'] + tol + line_width / 2 + 1e-6
                r['detail'] = f'max {round(p["expect"] + tol + line_width / 2, 3)}'
            r['ok'] = ok
        elif p['type'] in ('z_top', 'z_bottom'):
            depth, h = measure_z(layers, p, placement)
            r.update(expected=p['expect'], measured=round(depth, 3), tolerance=h, ok=depth >= p['expect'] - h - 1e-6)
        elif p['type'] == 'keep':
            bad = measure_keep(layers, p, placement)
            r.update(expected=f'filament {p["filament"]} to {p["depth"]} mm', measured='ok' if not bad else f'{len(bad)} layers differ, first {bad[0]}',
                     ok=not bad)
        results.append(r)
    if 'surface_points' in spec:
        wrong, unprinted, samples = 0, 0, []
        by_z = sorted(layers, key=lambda l: l.z)
        for x, y, z, filament, note in spec['surface_points']:
            idx = next((i for i, l in enumerate(by_z) if l.bottom < z <= l.z + 1e-9), None)
            if idx is None:
                continue
            # Within one layer in Z, like the depth probes: the point's own layer or the one above or below
            # (near a sloped surface the point can lie just outside its own layer's slice).
            printed_near = []
            for layer in by_z[max(0, idx - 1):idx + 2]:
                seg = layer.covering(*placement.point(x, y))
                printed_near.append(seg[5] + 1 if seg is not None else None)
            if filament in printed_near:
                continue
            own = printed_near[min(idx, 1)]
            if own is None:
                unprinted += 1
                samples.append(f'{note}: nothing printed (z {by_z[idx].z})')
            else:
                wrong += 1
                samples.append(f'{note}: filament {own} (z {by_z[idx].z})')
        results.append({'probe': 'points', 'filament': 0, 'note': f'{len(spec["surface_points"])} points just below the surface have their filament',
                        'expected': 0, 'measured': wrong + unprinted, 'ok': wrong + unprinted == 0,
                        'detail': f'{wrong} wrong, {unprinted} unprinted; ' + '; '.join(samples[:3])})
    if 'gap_box' in spec:
        gaps = unprinted_gaps(layers, spec['gap_box'], placement)
        largest = max((g[2] for g in gaps), default=0)
        results.append({'probe': 'gaps', 'filament': 0,
                        'note': 'largest connected unprinted gap between colours per layer, in 0.1 mm grid points',
                        'expected': f'<= {MAX_GAP_CLUSTER}', 'measured': largest, 'ok': largest <= MAX_GAP_CLUSTER,
                        'detail': f'{sum(g[1] for g in gaps)} points over {len(gaps)} layers'})
    return results, config


def main():
    spec = json.load(open(sys.argv[1]))
    results, config = analyze(spec, sys.argv[2])
    print(f'minimum_paint_depth in G-code config: {config.get("minimum_paint_depth")}')
    for r in results:
        print(json.dumps(r))
    sys.exit(0 if all(r['ok'] for r in results) else 1)


if __name__ == '__main__':
    main()
