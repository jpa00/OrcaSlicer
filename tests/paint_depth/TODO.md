# minimum_paint_depth: plan and status

`[x]` done, `[ ]` open, `[-]` dropped (reason given).

## What already happens today (research)

- [x] **R1. Entry point.** `PrintObjectSlice.cpp:884` calls `multi_material_segmentation_by_painting()` (`MultiMaterialSegmentation.cpp:2208`).
  - That calls `segmentation_by_painting()` (`:1966`), which fuzzy skin shares (`:2222`, with its own max width).
  - It returns `[layer][extruder-1] -> ExPolygons`.
  - `apply_mm_segmentation` gives every painted area to a painted PrintRegion. That region is a copy of the parent config with all six `*_filament_id` keys set to the paint filament (`PrintApply.cpp:1138-1157`). So walls, solid infill and sparse infill of a segmented area are all printed with the paint filament.
- [x] **R2. Side (X/Y) segmentation is a Voronoi split of the whole slice.** Per layer:
  - Painted triangles are cut by the slice plane into `PaintedLine`s on the slice contour (`:2042-2132`).
  - `colorize_contours` colours every contour segment; unpainted segments get colour 0 (`:894-955`).
  - `build_graph` + `extract_colored_segments` (`:1538`, `:411`) build a Voronoi diagram of the coloured contour segments. Each Voronoi cell (the interior points nearest to one segment) goes to that segment's colour.
  - The result: X/Y paint is **not** limited to a shell. A painted patch on a flat wall reaches straight in to the bisector with the nearest other-coloured contour: across the part, the opposite wall's medial axis. For a patch on a straight wall, the bisector with the unpainted neighbouring segments is the perpendicular at the patch end, so there is no sideways taper.
  - The paint is shallow only where another-coloured contour is near:
    - near convex/concave corners with an unpainted neighbouring face (the 45° bisector: a painted point at distance s from the corner reaches only ~s deep);
    - in thin parts (half the thickness);
    - on small features (the radius).
- [x] **R3. `mmu_segmented_region_max_width` is an upper bound, and `..._interlocking_depth` is an alternating upper bound.**
  - `cut_segmented_layers` (`:1144`) removes from *every* colour everything deeper than the max width: `diff(region, offset(slice, -max_width))`.
  - On even layers it uses `interlocking_depth` instead.
  - What is removed falls back to the object's own filament.
  - It is skipped when `interlocking_beam` is on. Both default to 0 (off).
- [x] **R4. Top/bottom (Z) come from the painted triangles, not from surface types.** `segmentation_top_and_bottom_layers` (`:1193`):
  - slices the painted facets with `slice_mesh_slabs`: up-facing triangles land in `top_raw[layer]`, down-facing in `bottom_raw[layer]` (`:1224-1276`);
  - removes occluded parts (`:1315`);
  - then projects each painted top **down** through layers `L-1 … L-(top_shell_layers-1)` (`:1398`), and each bottom up the same way (`:1418`).
  - Each projected layer is `top ∩ offset(∩ slices, -k·(spacing+width))`, so it shrinks by about 2 line widths per layer from the part outline and keeps the side walls in their own colour. Very thin slivers are removed by `opening_ex(small_region_threshold)`.
  - The projection uses the `top_shell_layers` **count** only. It ignores `top_shell_thickness`, so with thin layers the paint depth in Z is `top_shell_layers × layer_height`, which is less than the shell Orca actually prints.
  - Steep slopes produce only thin slivers, which the opening removes. Paint on steep slopes is therefore carried by the X/Y Voronoi path.
- [x] **R5. How the pieces are merged** (`:1434-1478` and `merge_segmented_layers` `:1836`):
  - top/bottom regions of a colour win over side-segmented regions of other colours (sides are `diff`ed by all top/bottom regions);
  - between top/bottom of different colours, the lower colour index wins;
  - projected shells never overwrite directly painted top/bottom areas (`painted_exploys`).
- [x] **R6. Perimeters.** `PerimeterGenerator` / `LayerRegion` have no MM-specific code. `Layer::make_perimeters` merges only regions with equal wall filament and settings (`Layer.cpp:139-224`). A deeper segmented area therefore gets its own walls and infill automatically.
- [x] **R7. Config plumbing.**
  - The mmu options are in `PrintObjectConfig` (`PrintConfig.hpp:1127`).
  - They invalidate `posSlice` (`PrintObject.cpp:1272`), are in the print preset key list (`Preset.cpp:1335`), and appear in the Tab under Multimaterial → Advanced (`Tab.cpp:3099`).
  - The object-settings menu offers every `PrintObjectConfig` key by category automatically (`GUI_Factories.cpp:170-300`).
  - The 3MF stores project config as JSON and object config as `<metadata key value>`. Both are generic, so there is no per-key serialization code.
- [x] **R8. Validation.**
  - `Print::validate(std::vector<StringObjectException>* warnings, …)` (`Print.cpp:1727`) has the helper `warn(msg, opt_key, object)`.
  - The GUI shows these as ValidateWarning notifications with a jump-to-option link (`Plater.cpp:10712`).
  - The CLI only logs them at `--debug 2+`, as "got warnings: …" (`OrcaSlicer.cpp:6791-6830`).
- [x] **R9. CLI.**
  - `orca-slicer --slice 0 --outputdir D [--export-3mf f] [--debug N] [--logfile f] in.3mf` runs headless: the GUI is skipped when actions are given, and thumbnails are skipped if GL fails.
  - Any config key can be overridden globally with `--key value`.
  - The G-code goes to `D/plate_1.gcode`.
- [x] **R10. 3MF paint.**
  - Paint is stored as the `paint_color` attribute on `<triangle>`, as the TriangleSelector hex bitstream.
  - A whole unsplit triangle in extruder N is `CONST_FILAMENTS[N]`: 1→`4`, 2→`8`, 3→`0C`, 4→`1C`.
  - Unpainted triangles have no attribute.
  - A file counts as Orca/BBL when `3dmodel.model` has `<metadata name="Application">OrcaSlicer-…`.
- [x] **R11. Existing tests.**
  - `tests/libslic3r/test_multimaterial_segmentation.cpp` has a single `resolve_outer_wall_line_width` test.
  - `tests/libslic3r/test_3mf.cpp:741` shows how to paint facets in a test.
  - `tests/fff_print/test_helpers.hpp` has `init_print`, `gcode(print)` and `slice(...)`.
  - There is no end-to-end painted-slice test.

## Draft corrections

1. **"Step 2.4.1 has the offset backwards."**
   - **Confirmed, and the X/Y step is mostly unnecessary.** Deflating the painted polygons shrinks the paint.
   - More importantly, there are no "painted polygons" to deflate in X/Y. Paint is a colour on the contour segments, and the interior is already assigned by the Voronoi split (R2).
   - What is needed is the band `slice ∩ offset(painted contour segments, +d)`. It is added only where the Voronoi gave the area to the **object's own filament** and the band is still shallower than `d`:
     - near corners, where another colour's Voronoi cell takes over;
     - behind the max-width cut, which removed the depth (R3).
   - The band ends are butt-capped (`etOpenButt`), which matches the straight-wall Voronoi boundary. A strip of one external wall width is kept along unpainted contour segments, so no unpainted outer surface changes colour.
2. **"stTop/stBottom do not exist yet during segmentation."**
   - **Confirmed.** Segmentation runs in `posSlice`; surface classification comes later in `posPrepareInfill`.
   - Top/bottom are taken from the painted triangles' orientation, and they are **already** projected through the shell. The projection uses the `top_shell_layers`/`bottom_shell_layers` count only, ignores `*_shell_thickness`, and shrinks about 2 line widths per layer from the outline (R4).
   - The feature therefore extends this existing loop. It projects for as long as `z_top − print_z(k) < d` (by Z distance, not by count, so variable layer height is handled), with a constant one-step inset instead of an accumulating one.
3. **"Voronoi and the mmu_segmented_* options already exist."**
   - **Confirmed** (R2, R3). `mmu_segmented_region_max_width` is a *maximum* X/Y depth and interlocking is an alternating maximum. By default neither is set, and X/Y paint already extends to the Voronoi bisector.
   - Definition used: `minimum_paint_depth` is a **lower bound** applied after `cut_segmented_layers`:
     - if `d ≥ max_width` (or `≥ interlocking_depth`), the paint reaches `d` on every layer and the cut no longer shortens it;
     - if `d < max_width`, the cut still limits depth to `max_width`, and `d` only fills the corners.
   - It never changes those two options. The tooltip says so.
4. **"A medial axis is not a straight skeleton; pairwise bbox bisection does not generalise."**
   - **Confirmed.** Boost's segment Voronoi (used here) gives a medial-axis-like bisector of segments, not a straight skeleton. Pairwise bounding-box tests fail when 3–4 colours meet.
   - The design needs no new pairwise step. Between two painted colours, the existing Voronoi assignment is kept as is: the band only takes area from the object's own filament.
   - Where the bands of two painted colours both claim such an area (for example 3 faces meeting at a corner), it is split by a wavefront. Grow all bands together in steps of `Δ ≤ ½ line width`, and give each ring only area not yet claimed. This is an approximate nearest-edge rule with error ≤ Δ, and it handles any number of colours.
   - In Z, the projected top/bottom of colour A is trimmed by `offset(other painted colours' contour segments, δ)`, where `δ` is the layer's distance below A's surface. That gives a 45° split between a painted top and a differently painted side, instead of "top always wins", which would leave the side only about 2 line widths deep under the top.
5. **"Validation."**
   - **Confirmed, with an adjustment.** Orca's names are `wall_loops`, `outer_wall_line_width`/`inner_wall_line_width` (0 means `line_width`, which in turn may be 0 = auto), `top_shell_layers` + `top_shell_thickness`, and `bottom_shell_layers` + `bottom_shell_thickness`. The option is in `PrintObjectConfig`.
   - The check runs per object in `Print::validate` through `warn(…, "minimum_paint_depth", object)`. It uses:
     - `wall = outer_w + (wall_loops−1)·inner_w`;
     - `top = top_shell_layers>0 ? max(top_shell_layers·h_min, top_shell_thickness) : 0` (bottom likewise);
     - `h_min` is the smallest layer height of the object's layer-height profile, so variable layer height is covered.
   - It warns only for objects that are actually MM-painted.
6. **"PerimeterGenerator probably needs no change."** **Confirmed** (R6): it is not touched.
7. **"Linux builds install system packages via apt."**
   - **Confirmed.** The human approved the apt packages. cmake and ninja went into `tools/`.
   - The build trees live in `$ORCA_BUILD_ROOT` (`/home/agent/orca-build`), because the project mount has no symlinks (GMP needs them).

Other draft errors found:
- 2.2 targets "the multi-material gizmo" for the input field. That is the wrong place: the option belongs to the print/object settings (Tab + object settings). The gizmo only paints.
- 2.2.2 uses `top_shell_layers * layer_height`. That ignores `top_shell_thickness` and variable layer height (see 5).
- 2.4.2 assumes one layer height (`N = ⌈d/h⌉`). The implementation goes by Z distance instead.
- 2.4 "vertical/steep walls: X/Y only" matches today's behaviour, but the depth guarantee on a slope is horizontal (X/Y) or vertical (Z). The depth measured along the surface normal is `d·sin α` for a surface at angle α to the horizontal, so it is smaller. This is documented as a limitation of the 2.5D approach.
- 2.6 "pass polygons back to the perimeter generator" needs nothing extra: the segmentation output is already consumed per region.

## Implementation

- [x] **I1.** Add `minimum_paint_depth` (coFloat, min 0, default 0, mm, category Advanced, comAdvanced) to `PrintObjectConfig`, next to the mmu options, with a tooltip.
- [x] **I2.** Register it: invalidate `posSlice` in `PrintObject.cpp`, add it to the `Preset.cpp` print options and `Tab.cpp` (Multimaterial → Advanced), and to `OBJECT_CATEGORY_SETTINGS` so it shows in the object settings menu.
- [x] **I3.** Pass `minimum_paint_depth` into `segmentation_by_painting`. Fuzzy skin passes 0.
- [x] **I4 (X/Y).** When `d > 0`, keep per layer, per colour ≥1, the painted contour segments as polylines (from `color_poly`). After `cut_segmented_layers`, per layer:
  1. `free = slice − ∪ painted regions` (object filament plus whatever the cut removed);
  2. `protect = offset(unpainted segments, w_ext)`;
  3. wavefront-grow the bands `offset(painted_c, k·Δ, butt) ∩ free − protect` for k up to `⌈d/Δ⌉`, with first-come ownership;
  4. `opening(small_region_threshold)`;
  5. add the result to colour c.
- [x] **I5 (Z).** In `segmentation_top_and_bottom_layers`, when `d > 0`, project the top (bottom) down (up) while `z_top − print_z(k) < d` (bottom: `bottom_z(k) − z_bottom < d`). Use a constant inset of one `(spacing+width)` step, and subtract `offset(other colours' painted segments at k, δ_k)`. Layers past `d` but within the shell count keep the existing logic. The existing `layer_idx − top_shell_layers` bound also stops projection into layer 0; with `d > 0` layer 0 is allowed.
- [x] **I6.** Warning in `Print::validate` (see correction 5), as a small free function `paint_depth_exceeds_shell(...)` that can be unit tested.
- [x] **I7.** Unit tests (`tests/libslic3r` or `tests/fff_print`):
  - the config default, min and 3MF round trip;
  - the warning function, with and without `top_shell_thickness`, variable layer height and `top_shell_layers = 0`;
  - an end-to-end painted cube, checking that the painted region area grows with `d` and that `d = 0` gives identical segmentation.
- [x] **I8.** Docs: the tooltip, and `docs/HLSD/minimum-paint-depth.md` (the interplay with the Voronoi split, the max-width cut and the top/bottom projection is not evident from the code).

## Test fixtures

All fixtures use the Bambu Lab A1, 0.4 mm nozzle, 0.20mm Standard @BBL A1 as the base process, and Bambu PLA Basic @BBL A1 × 2–4 filaments.

- [x] **F1.** Write `make_fixtures.py` (stdlib only):
  - meshes are built from subdivided boxes, prisms and cylinders, so paint boundaries fall on triangle edges;
  - `paint_color` is set per triangle;
  - the script writes a minimal 3mf plus a process override JSON per fixture;
  - the built CLI turns that into a full Orca project with `--load-settings/--load-filaments --export-3mf`, so the fixtures are real Orca files;
  - a sidecar `<name>.json` holds the probes (below) and the expected depths, derived from the geometry.
- [x] **F2.** Fixture set (layer height / wall loops / top-bottom shells vary across the set):

  | fixture | covers | lh | walls | top/bot | filaments | d |
  |---|---|---|---|---|---|---|
  | side_wall | painted side patch | 0.20 | 2 | 4/3 | 2 | 1.5 |
  | top_lh008 | painted top | 0.08 | 3 | 5/4 | 2 | 1.2 |
  | bottom_lh028 | painted bottom | 0.28 | 2 | 3/3 | 2 | 1.4 |
  | adjacent_colours | 2 colours side by side on one face + top | 0.20 | 3 | 4/4 | 3 | 2.0 |
  | depth_zero | side + top painted, d = 0 | 0.20 | 2 | 3/3 | 2 | 0 |
  | depth_gt_shell | d > wall and > shells | 0.28 | 2 | 2/2 | 2 | 3.0 |
  | depth_gt_half | 3 mm plate, one face painted (and a variant with both faces in different colours) | 0.20 | 2 | 3/3 | 3 | 2.5 |
  | thin_wall | 1.2 mm fin painted on one side | 0.20 | 2 | 3/3 | 2 | 2.0 |
  | slopes | 45° up slope, 45° overhang, 75° steep face | 0.12 | 3 | 4/4 | 2 | 1.0 |
  | corner_4c | 3 faces meeting at a corner in 3 colours (+ base) | 0.20 | 2 | 4/4 | 4 | 2.0 |
  | small_feature | 3 mm peg painted, d > radius | 0.08 | 2 | 5/4 | 2 | 2.0 |
  | variable_lh | painted top + bottom with a 0.08–0.28 layer height profile | var | 3 | 4/4 | 2 | 1.0 |
  | max_width | side patch with `mmu_segmented_region_max_width` 0.8 < d | 0.20 | 2 | 3/3 | 2 | 1.6 |
  | warn_ok | d ≤ min(shells): the warning must not fire | 0.20 | 4 | 6/6 | 2 | 1.0 |
  | per_object | d set only in the object config | 0.20 | 2 | 3/3 | 2 | 1.5 |

- [x] **F3.** Add a fixture whenever a new failure mode turns up (logged under "Found during testing").

## Test runner

- [x] **T1.** `analyze_gcode.py` (stdlib):
  - parse the G-code into layers (`; CHANGE_LAYER` / `; Z_HEIGHT` / `; LAYER_HEIGHT`), with the active tool (`T<n>`), feature (`; FEATURE:`) and width (`; LINE_WIDTH:`) per extrusion;
  - build per-layer, per-tool membership: inside a closed outer-wall loop of that tool (even-odd), or within half a line width of any of its extrusions;
  - **XY probe**: from a surface point, march along the inward normal in 0.05 mm steps and report the first distance where the probed tool stops owning the point;
  - **Z probe**: at (x, y), walk down (top) or up (bottom) through the layers from the painted surface and report the depth in mm over the consecutive layers owned by the tool;
  - **surface probe**: check that an unpainted face keeps the object's filament at its outer wall.
- [x] **T2.** `run_tests.py`:
  - slice every fixture with the feature build and check every probe against its expectation. XY passes at `measured ≥ expected − one line width`, Z at `measured ≥ expected − one layer height` (at the probe's layer);
  - slice every fixture with `--minimum-paint-depth 0` using the feature build, and without the option using the baseline build. Diff the two outputs, ignoring the timestamp/header lines and the `; minimum_paint_depth` config line;
  - check the warning: `--debug 2 --logfile`, grep "got warnings" for the paint depth text. It is expected for the fixtures whose d exceeds the shells, and forbidden for `warn_ok`;
  - check the round trip: `--export-3mf` from a fixture, reload and reslice, and confirm the exported project/object config still holds the value;
  - print a table (fixture, probe, expected, measured, pass), and exit 0 only if everything passes.
- [x] **T3.** README: from a clean shell, how to build (`build.sh`), make fixtures, run the unit tests, and run `run_tests.py`.

## Found during testing

- Unmodified Orca is not deterministic when multithreaded: the same binary and project give G-code that differs by a micron or in extrusion order between runs. Every G-code comparison (d = 0 against the baseline, the round trip) is therefore sliced single-threaded (`taskset -c 0`), where the output is reproducible (3 of 3 runs identical).
- The CLI rotates some objects when it arranges them (the 3 mm peg by about 68°). The analyzer maps probes through the exported item transform instead of assuming a translation.
- With 4 filaments, the prime tower at the A1 default (y = 220) leaves the bed. The fixtures place it at (15, 140).
- The `2 lines differ` against the baseline were only the `different_settings_to_system` header line: the baseline drops the unknown key and leaves an empty entry. That line is normalized.
- Converting a fixture takes about 2 minutes, because the CLI loads the whole BBL preset tree. `make_fixtures.py --spec-only` rewrites the probe specs without converting.

- `wipe_tower_x/y` are project settings, and a process preset does not carry them. The fixture step writes them into `project_settings.config`. `make_fixtures.py --post-only` re-applies the project edits to existing fixtures.
- F3: every failure mode found was in the test setup (the rotation, the prime tower, nondeterminism), not in the feature. Each is covered by an existing fixture (`small_feature`, `corner_4c`, the `d=0 vs baseline` check on every fixture), so no new fixture was needed.

## 3D depth (second round)

Reported on a 4-colour globe section at 0.08 mm layers: with max width and interlocking at 0.2, the domed top
got only 1–2 layers of paint; with both at 0, the paint was unbounded and still not guaranteed.

- [x] **D1. Reproduced.** Fixtures `dome_limited`, `dome_free` and `slope_planes`, with `normal` probes and
  expectations computed from the mesh (`expected_depth.py`). On the old build, `dome_limited` got
  0.1–0.4 mm at lat 65–85°, `dome_free` ran 3.8 mm deep, and one colour got 0 mm at a boundary.
- [x] **D2. Causes** (in the first design):
  - thin top strips were removed by the opening before they were projected;
  - the constant inset from the outline erased the strips that lie at a sloped layer's edge;
  - the X/Y band was horizontal only;
  - with max width 0, the side Voronoi split ran through the whole object.
- [x] **D3. Redesign** (`paint_depth_regions()`, see `docs/HLSD/minimum-paint-depth.md`):
  - one ball-swept band per colour from contour runs and raw top/bottom strips;
  - unpainted surfaces compete as colour 0, with weight 1.5, as the user asked;
  - a skin of one outer wall width per surface;
  - growth in quarter-line-width steps, with ties resolved by the exact Voronoi split between painted colours;
  - beyond d, the side split is kept only up to max width.
- [x] **D4. Failure modes found and covered:**
  - ties by colour index cut a colour short next to a boundary on a wall (`adjacent_colours`, fixed with the
    Voronoi tie-break);
  - without a skin, the unpainted side of a thin wall got 0.4 mm and was not printed at all (`thin_wall`,
    fixed with the skin);
  - a dome probe sat in a longitude column split between two colours (the probe moved).
- [x] **D5.** 176/176 end-to-end checks and 1301/1301 unit tests pass. Cost: +7 s on a 30 mm dome at 0.08 mm, d = 0.8.
- [x] **D6.** Per-filament depth override, as the user decided: an override of the object's value, stored per
  project only (`filament_minimum_paint_depth`, like `filament_map`). It is never saved in a filament preset,
  the app config or the cloud. It is set from the sidebar filament menu and listed in the paint gizmo.
  Covered by fixture `filament_override`.

## Third round

- [x] **E1.** `minimum_paint_depth_bias` (0.5–1.5, default 1 = no bias) replaces the fixed 1.5, next to
  "Minimum paint depth". Ties within a step follow the bias. Fixtures `depth_gt_half_bias05` and
  `depth_gt_half_bias15` check the 3 mm plate split for both.
- [x] **E2.** "Eyes" gap (reported: empty space about one line width between oval and pupil, deep down).
  Reproduced with fixture `eyes` and the new `gap_box` check: 569 gap points over 38 layers.
  - Cause: layers cut the 3D regions at a slant, which leaves slivers narrower than one outer wall. The
    perimeter generator does not print them, and they are not part of any neighbour.
  - Fix: `absorb_unprintable_slivers()` gives such parts of every colour to the nearest neighbouring colour.
  - Result: the largest connected gap per layer dropped from 40 grid points (a band about 4 mm long) to 4
    (an isolated corner void). The check allows at most 5.
- [x] **E4. Surface colour and dents** (reported: paint colour a little outside the pupil, dents and bumps
  in the painted surfaces, and a 0.8 × 0.8 mm patch of eye colour outside the eye on one layer).
  - Measured on `eyes` against d = 0, for classic and Arachne:
    - the layer-to-layer wander of painted edges is Orca's own (d = 0: mean 0.08 mm, max 0.23 mm);
    - the feature added wrong-colour stretches of up to 1.56 mm at the tips of the oval and pupil, and 3–6×
      more unprinted surface samples.
  - Cause: next to a tip, the nearest-surface rule gives the neighbouring colour everything behind the
    surface's skin. That skin was exactly one wall wide, so the sliver cleanup took it and put the tip colour
    on the surface. At the pupil's tip, its own skin was too small to print.
  - Fix:
    - the skin is the usual Voronoi colours, 1.5 walls deep;
    - a skin piece at a tip that is too small keeps its Voronoi area to its depth;
    - the sliver cleanup never touches the skin, and also takes interior pieces smaller than 2 × 2 walls.
  - Result: longest wrong-colour stretch 0.23 mm (as at d = 0) on both generators. Unprinted surface samples:
    classic 0 (d = 0: 33), Arachne 27 (d = 0: 10). Arachne also drops one thin sunk patch (0.12 mm², one layer).
  - Tried and reverted: an interior threshold of 1.5 walls fixes that Arachne patch, but removes real
    pupil depth (0.45 of 0.8 mm) and moves gaps elsewhere on classic.
  - New checks `surface colour` / `surface dents` on the domes; they fail on the previous build.
- [x] **E3.** 205/205 end-to-end checks over 25 fixtures, and 1302/1302 unit tests (211/211 after E4).

## Fourth round: parts whose surface counts as painted

- [x] **P1.** Shallow water parts on a terrain disappear or leave dents. The water is thinner than a layer
  (not cut by the slicing plane) or cut into strips narrower than a line.
- [x] **P2.** `paint_depth_part_surface` (region setting, per part). The part's unpainted facets count as painted
  with its filament, in the side and in the top/bottom segmentation, and in the painted regions of PrintApply,
  `PrintObject::is_mm_painted`, and the shell warning. Where a painted top and an unpainted top fall into the
  same layer, the painted one is the outer surface (a thin part lying on another). It is shown in the part and
  object settings menus and in the Tab.
- [x] **P3.** Fixture `water_part`:
  - an unpainted land dome;
  - a water part (filament 2, flag on) with a sloped lake 0.02–0.22 mm thick and a nearly flat pool 0.03–0.08 mm
    thick, both sunk 0.05 mm into the land;
  - d = 0.1 mm at 0.08 mm layers;
  - 256 surface points.
  - Result: without the flag 98 points fail (86 unprinted); with it 0 fail.
  - Unit test: a 0.05 mm water part in a cube's top layer is printed only with the flag.
- [x] **P4.** The CLI's `--export-3mf` doubles part placements of multi-part objects (baseline too), so the round
  trip G-code check is skipped for multi-part fixtures.
- [x] **P5.** Performance, measured with timers on the depth pass. It was 70–95% of the slicing time.
  - Offsets were about 35% and intersections 60% of it.
  - Simplifying the sources, a coarser arc tolerance, skipping unreachable sources and bbox-clipping before
    the intersection: `dome_limited` 5.8 → 2.3 s, `eyes` 4.6 → 0.58 s.
  - Offset caching was left out (reuse ≤ 2 layers, memory).
- [x] **P6.** `expected_depth.py` now models the skin the way the implementation does (the nearest contour at
  the point's height within 1.5 walls), not as 3D nearest-surface. The latter over-predicted the pupil's depth
  near its lower edge.

- [x] **P7. Crash in the GUI** (the user's report: access violation in `apply_mm_segmentation`, `PrintObjectSlice.cpp:980`).
  - Turning on `paint_depth_part_surface` for a part (or changing a flagged part's filament) adds a painting
    extruder with no change to the paint data. When its regions were otherwise valid, `PrintApply` kept them,
    so there was no painted region for that filament. The segmentation produced areas for it anyway, and the
    lookup ended at an invalid region; its `assert` is compiled out in release.
  - The CLI always builds regions from scratch, so the end-to-end tests could not see this.
  - Fix: regenerate the regions when their painting extruders differ from the current ones, and skip (with an
    error in the log) instead of dereferencing if they are ever out of date.
  - Regression test: slice, turn the option on in the same print, slice again. It fails without the fix.

## Fifth round: keeping paint within its part

- [x] **K1.** The segmentation splits the union slice of all parts, so paint on one part reaches into the parts
  next to it. That is unmodified Orca's behaviour: paint on the face of a 1 mm plate reaches 1.4 mm into the
  block behind it (0.5 mm at d = 1.5 mm). It matters most for partially translucent assemblies.
- [x] **K2.** `paint_keep_within_part` (object setting, on by default). In `apply_mm_segmentation`, a painted
  filament takes area only from the regions of parts that carry it: painted with it, or as the filament of a
  part whose surface counts as painted. That filament crosses parts, since that is what the flag is for.
  The check applies to both the stealing and the trimming of the parent region, so the part keeps its own
  filament with no gap. Parts with identical settings share a region and count as one part.
- [x] **K3.** On by default, so a multi-part painted object slices differently from unmodified Orca even at d = 0.
  `run_tests.py` turns the option off for the comparison with the baseline.
- [x] **K4.** Tests: fixture `paint_within_part` (plate points in the paint filament, block points 0.15–0.45 mm
  behind the plate in the block's), and a unit test over d = 0 / 1.5 × option on / off.

## Sixth round: the surface below a covering part

- [x] **I1.** Under a water part (surface counts as painted), the covered terrain's own surface was not a surface of the
  segmentation (it works on the union of the parts). Paint at the water's edge spread under the water, and under water
  deep enough to be sliced, the terrain's paint was dropped entirely, as occluded (plain Orca does that too).
- [x] **I2.** Interfaces (tops, bottoms and side runs of the covered parts along a covering part) are surfaces with the
  covered part's own colours. They compete within the covered part, beyond the full depth of the covering parts'
  filaments, so the water keeps its depth. The side runs come from colouring each covered part's own outline; its
  painted facets are matched up to an outer wall width away, since the water clips the terrain where they overlap.
- [x] **I3.** Ties within a growth step: each colour now grows on from what it reached at the steps before (the union
  of its candidates; and from its surfaces that first reach the layer), in steps of 1/8 line width, instead of the
  layer's Voronoi split deciding. Needed for the interface: a patch and the terrain around it
  reach a layer below at the same step, with rings of several tenths of a mm, and the Voronoi split (of the side
  contours) knows nothing of them; the first version of the interface widened the patch by up to 0.5 mm. On side runs
  it gives the Voronoi split, as before. A first try that flattened all tops into the layer failed 3 checks; growing
  from the previous step's raw reach (hundreds of overlapping offsets) made the depth pass up to 9x slower; growing from
  what a colour claimed instead cost depth on `eyes`. Now: `dome_limited` 2.24 s (2.3 before), `eyes` 0.62 s (0.58).
- [x] **I4.** Fixtures `water_edge` (thick water over half a block, paint across its edge and under it) and
  `water_trough` (a trough full of water, ice painted on a vertical wall below the water's depth, a strip on the
  floor). The build before this round fails both (2 and 5 wrong points). Unit tests: a patch under water, and a strip
  on an exposed flat top (which the previous build already got right).

## Status

- End-to-end: `run_tests.py` passes 231/231 checks over 30 fixtures (probes, warning, round trip of config and G-code, `d = 0` identical to the baseline build).
- Unit tests: all 1308 pass (`ctest -LE RequiresApp`), including the new `[MultiMaterialSegmentation]` tests (11 in fff_print, 3 in libslic3r).
- Verified from a clean shell (`env -i`) exactly as the README says.
