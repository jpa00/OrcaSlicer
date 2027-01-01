# Minimum paint depth — High Level Design

## Purpose and scope

Multi-material painting colours triangles of a model's surface. The slicer has to
turn that surface colour into volumes, because each painted area is printed as its
own region: walls, solid infill and sparse infill in the paint filament.
`minimum_paint_depth` guarantees how far those volumes reach into the object. The
guarantee holds inward from painted walls (X/Y), downward from painted top surfaces
and upward from painted bottom surfaces (Z). It exists for translucent or thin
filaments, where a shallow paint region lets the object's own filament show
through, and for sanded or post-processed prints that remove surface material.

The option is a per-object length in mm (`PrintObjectConfig`), with a minimum and
default of 0. At 0 the segmentation is exactly what it would be without the
option. The depth is measured in 3D, along the surface normal, and holds on slopes
as well as on walls, tops and bottoms. It is a minimum: the paint does not reach
much beyond it.

## How segmentation already assigns interior colour

The feature is built on top of `MultiMaterialSegmentation.cpp`, so its behaviour
follows from what that code does without it.

- **Sides.** Painted triangles are cut by each slice plane, and the resulting lines
  colour the slice contour. Unpainted contour segments get colour 0, the object's
  own filament. A Voronoi diagram of the coloured segments splits the whole slice:
  each interior point takes the colour of its nearest contour segment. A patch
  painted on a flat wall therefore already reaches straight in, up to the bisector
  with the nearest segment of another colour. It is shallow only where such a
  segment is close: near corners shared with an unpainted face (the 45° bisector),
  in thin walls, and on small features.
- **Max width and interlocking.** `mmu_segmented_region_max_width` and
  `mmu_segmented_region_interlocking_depth` cut every colour back to a band behind
  the contour. The interlocking depth applies on alternating layers. What they cut
  away falls back to the object's filament, so both options are upper bounds.
- **Tops and bottoms.** Surface types (top, bottom) do not exist yet when
  segmentation runs, so up- and down-facing painted triangles are sliced into
  per-layer top and bottom areas directly. Each one is projected through
  `top_color_penetration_layers` / `bottom_color_penetration_layers` layers, or
  `top_shell_layers` / `bottom_shell_layers` where those are 0. The projection is inset from
  the part outline a little further on every layer, which keeps the side walls in
  their own colour. Projected tops and bottoms take precedence over side colours.

## Paint penetration layers

Upstream OrcaSlicer added `top_color_penetration_layers` and `bottom_color_penetration_layers`: a layer count
for the top and bottom projection above, in Z only, with no guarantee on slopes or walls. Bambu's base process
profile sets both to 3, so every Bambu profile uses them. They keep their upstream names and meaning, as aliases
of that simpler mechanism: with `minimum_paint_depth` at 0 the segmentation is exactly upstream's, and with a
depth set they are the baseline beyond it. `minimum_paint_depth` measures in 3D and covers walls and slopes as
well, so it replaces them wherever it is set.

## Assignment within the depth

When d > 0, segmentation keeps the surfaces of every layer, by colour:

- the contour runs of one colour (unpainted runs are colour 0, the object's own filament);
- the up- and down-facing areas of the top/bottom stage, taken **before** thin areas are cleaned up. On a gently
  sloping top, a layer's top is only a thin strip along its edge, and it is still the surface to measure from.

Within d of any surface, a point of the object takes the filament of its nearest surface:

- **3D distance.** A surface at height difference Δz from a layer reaches √(r² − Δz²) into it. Offsetting the
  surfaces of all layers within d by that radius and uniting them sweeps a ball of radius r over the surface.
  The depth therefore holds along the surface normal, on slopes as well as on walls, tops and bottoms.
- **Unpainted surfaces compete too.** Their distance counts `minimum_paint_depth_bias` times (0.5–1.5,
  default 1). Above 1, paint wins where the two are close and extends under the unpainted surface next to
  it, which keeps painted edges opaque. Below 1, the object's filament wins instead. The visible colour
  boundary stays where it is painted either way, and unpainted surfaces are protected to the depth.
- **Skin.** Before the growth starts, the area within 1.5 outer wall widths of the layer's contour takes the
  colour of the contour run square to it: each colour's runs are offset with flat ends, and where two such
  strips overlap, the nearest run takes the area. Every wall therefore has exactly its painted colours, and a
  skin wide enough for the classic and the Arachne generator to print a full outer wall of it, whatever the
  distances decide deeper in. At the tip of a painted area the skin can be smaller than a square of two outer
  walls, which Arachne does not print; there the colour keeps the strip square to its run down to its depth.
  - Next to a corner of the contour where a colour ends, the area beyond the normals of both sides of the
    corner is nobody's skin, and the growth gives it to the nearest surface, the ones above and below
    included. This matters at the tip of a hole on a gentle slope (a lake in a hollow): the area around the
    tip lies under the next layers, and should not take the colour of the tip.
  - The skin does not use Orca's Voronoi split of the layer. Where its graph breaks, the split can give one
    colour a face closed by a straight chord between two colour changes, far larger than its nearest area,
    and the skin would carry that colour millimetres along a wall painted otherwise.
- **Growth.** All colours grow together in steps of a quarter line width, the object's filament at 1 / bias of
  their rate. A ring only takes area no colour reached at an earlier step, so an area goes to the nearest
  surface, up to one step. Within a step, the favoured side wins between paint and the object's filament.
  Otherwise, where several colours reach the same area in one step, each grows on sideways from what it reached
  at the steps before (and from its surfaces that first reach the layer in this step), in steps of an eighth of
  a line width, and the first to reach a point takes it. One step of 3D distance could be a large error in position in two cases, and this settles both:
  - Next to a colour boundary on a wall, the two distances grow almost in parallel. Growing from the layer's
    contour runs gives the layer's Voronoi split.
  - Below the common edge of two flat tops at the same height, the rings (√(r² − Δz²)) jump from nothing to
    several tenths of a mm in one step. Growing from where they are gives their common edge.
- **Per-filament depth.** Each painted colour grows to its own depth. That is `minimum_paint_depth`, unless
  the project overrides it for the colour's filament in `filament_minimum_paint_depth`. The object's filament
  always uses the object's value.
- **Slivers.** A layer cuts these 3D regions at a slant, which leaves slivers along their edges. A sliver
  the wall generator does not print would stay empty, since it is not part of its neighbours either. After
  the assignment, every such part of any colour (the object's filament included) behind the skin goes to the
  nearest neighbouring colour instead. The skin never changes. What counts as a sliver follows the generator:
  - Classic prints nothing narrower than one outer wall; a piece smaller than a square of two walls goes too.
  - Arachne prints a feature down to `min_feature_size`, widened to `min_bead_width`, the narrowest line it
    plans for. Inside the object, a part narrower than `min_bead_width` goes to its neighbours: printed, it
    would spill into them where nobody sees it, and could add a filament change to the layer. On the layer's
    top or bottom surface, which is visible, a part only goes where it is narrower than `min_feature_size`.
    Arachne drops a piece smaller than a square of half an outer wall, and so does this step.

This assignment replaces the rest of the segmentation within the depth. Beyond it, the rest stays:

- The top/bottom projection still applies, so flat tops keep their colour through the paint penetration
  layers (or `top_shell_layers`) if that is deeper than d.
- The side Voronoi split stays only up to `mmu_segmented_region_max_width`, when that is set. Without it, the
  split would carry the paint through the whole object. A max width below d therefore has no effect, and a
  larger one (with its interlocking) applies beyond d.

The work is per layer, in parallel, and only on layers with painted surfaces within d. It grows with the
number of layers within d (2d / layer height) and the number of steps (4d / line width, times the bias above 1).
Most of the cost is in offsetting the surfaces and intersecting them with the area left to claim, so:

- the surfaces are simplified (0.01 mm) once;
- round joins use a 0.025 mm arc tolerance (both far below a growth step);
- sources whose extents cannot reach the area left to claim are skipped;
- the offsets are clipped to that area's bounding box before the intersection.

On a 30 mm dome at 0.08 mm layers with d = 0.8 mm, the depth pass takes about 2.3 s on 7 CPUs; at d = 0.1 mm
it is a fraction of a second. Caching offsets between layers was considered and left out: each offset is
reused by at most two layers, and keeping them all would cost too much memory on large models.

## Parts whose surface counts as painted

`paint_depth_part_surface` (a region setting, so it is set per part and defaults to off) makes the outer
surface of a model part count as painted with the part's filament. The segmentation then treats the part's
unpainted facets as painted with its filament, and not as the object's filament. That is the path the colour
painting tool takes, so everything above applies: the part's filament reaches the minimum paint depth (its
filament's override, or the object's value) into whatever lies below it, including other parts.

The part is also printed where it is thinner than a layer or a line, for example water on a terrain:

- A part thinner than a layer is not cut by the layer's slicing plane, so the slices do not contain it.
  Its surface still does, as the up-facing area of the layer it lies in, from which the depth is measured.
- A part cut at a slant into strips narrower than one extrusion gets the depth along its normal instead.

Such a part is usually modelled to fill an area next to another part that is painted with its filament (a
lake's end in a terrain painted as water), and the two meshes meet only within their precision: in places a
few micrometres apart. The wall generator merges the regions of a filament only where they touch, so such a
slit would leave the part a piece of its own, too small or narrow to print, beside the painted area. After the
segmentation, the part's region therefore takes the slits between it and the regions of its filament that
`slice_closing_radius` closes within one part's slices (narrower than twice its value), and the two print as one
area. With the radius at 0, nothing is closed.

Two surfaces of different parts can fall into the same layer: a thin part lying on another one. The slices
cannot show that one covers the other, so where a painted (or flagged) top and an unpainted top of the same
layer overlap, the painted one is the outer surface. The same holds for bottoms.

Other parts can be protected the same way, by the object's `minimum_paint_depth`: their unpainted surfaces
compete to the same depth, and `minimum_paint_depth_bias` decides between them.

### The surface below a covering part

The segmentation works on the union of all parts' slices, so where such a part covers another one (water over
a terrain), the covered part's own surface is not a surface there. Without more, whatever colour is nearest
to a visible surface would fill the terrain under the water: paint at the water's edge would spread under it,
and a patch painted under the water would spread sideways. So, when the depth is on, the covered part's
surface below a covering part (the interface) is a surface too, with the colours it is painted with:

- **Tops and bottoms.** A covered part's top is an interface where a covering part lies above it, in the same
  layer (a covering part thinner than a layer is not sliced, only its surface is) or in the next one. The
  same holds for bottoms below. An interface is no longer an outer surface.
- **Sides.** Where a covered part's slice outline runs along a covering part's slice (a steep bank), it is
  an interface. The outline is coloured by the covered part's painted facets in the usual way. Where the
  parts overlap, the covering part is sliced over the overlap (the later part in the list wins), and the
  facets then lie up to an outer wall width inside it.
- **Order.** The covering part's filament reaches its depth from its own outer surface first. The interface
  only competes, with its own colours, within the covered part and beyond that reach, by the same growth as
  every other surface. So the water keeps its depth, and behind it the terrain keeps the colours painted on
  it: a patch goes straight in from where it is painted, and the terrain's own filament holds beside it.
  Near the water's edge, the terrain's visible surface next to it can be nearer than the water's surface,
  and the nearest-surface rule applies there as anywhere.

Paint under a covering part shows only where the part is deeper than its filament's depth. Under water thinner
than that, it is inside the water's reach and does not print.

## Keeping paint within its part

The segmentation splits the union of all parts' slices, so a painted area reaches into the parts next to it, by
the Voronoi split and by the depth alike. `paint_keep_within_part` (an object setting, on by default) confines
it: in `apply_mm_segmentation`, a painted filament only takes area from the region of a part that carries it,
either painted with it or as the filament of a part whose surface counts as painted. Elsewhere the part keeps its
own filament, with its walls at the boundary. The filament of a part whose surface counts as painted crosses into
other parts, since reaching below its surface is the point of that flag.

Parts with identical settings share one region and so count as one part. With the option on, a multi-part painted
object slices differently from unmodified Orca even at d = 0; with it off, exactly as before.

## Unprintable color areas

The wall generator prints the regions of each filament on their own, so paint can cut an island of a layer that
would print as a whole into areas that each print nothing: the tip of a terrain peak split two or three ways, or
specks of color along the surface. The sliver step above leaves the skin alone, and a part's walls never reach
into another filament's area, so such an area stays empty. On the Globe test project these are about a dozen peak
tips per piece, and some 100 mm2 of specks per plate.

`paint_unprintable_areas` (an object setting, off by default; Arachne only) gives such an area to another filament
of its island, in `capture_unprintable_paint`, called from `apply_mm_segmentation` once each layer's regions are
split. An area is everything of one filament that touches; it prints nothing when `prints_nothing` says so, the
same test small feature clustering uses. Areas that print nothing and touch each other go together:

- to a filament that prints and that they touch;
- where nothing of the island prints but the island as a whole would, the whole island to one of its own
  filaments.

The setting picks among several: the largest area, the lowest filament number or the highest. An area moves to
its part's region of that filament, a painted region or the part's own; with `paint_keep_within_part`, only where
that filament may take area from the part. Where it may not, the area stays, unless
`paint_unprintable_areas_cross_parts` (off by default) lets it go to the region of a neighbouring part that has
the filament: a speck of a part's filament at its boundary with another part, say water along a coastline, then
prints in the other part's filament and settings. Neither choice suits every model, hence the setting. Only areas
that would print nothing move, so the colors of everything that prints stay as they are.

Parts meet only within the precision of their meshes, so their slices can be micrometres apart: the tip of a
submerged peak stands in a hole of the water over it, a hair wider than the tip. An area in a hole of what prints around it
therefore counts as touching what lies less than twice `slice_closing_radius` from it, and an area that moves takes the gap
around it to its new region. Otherwise the tip would be an island of its own that keeps its filament and prints
nothing, and the water would wall the hole around it in a loop too small to print cleanly. Outside the other area
only areas that touch count: a speck of land just above the water beside a shore is no tip under it, and given to
the water it would print water on land.

## Parts taking over paint of their filament

A painted area prints with its part's settings; only its filament changes. Where a part of that filament has
other settings, the two print apart. Orca generates walls together only for regions whose wall settings match
(`Layer::is_perimeter_compatible`: wall loops, wall speeds, line widths and so on). On the Globe test project's
assemblies, the water parts have 500 walls at 25 mm/s, flow 1.15 and a surface that counts as painted. Water
painted on the land parts, and the water's depth into the land, print with the land's settings. Wherever the two
meet they get separate walls, and the printer travels between small pieces of water.

`paint_parts_take_over` (an object setting, off by default) gives such paint to the part. A painted area of
filament E that is connected to a part of filament E prints in that part's region, with all its settings
(walls, speeds, flow, infill, shells). No area changes its filament. On the Globe's plate 10 (all Corners), the
water walls printed with land settings go from 868 mm to none, and the separate water outer walls from 7780 to
5998.

### What is connected

Connections are counted in 3D, per filament:

- **Islands:** in each layer, the islands of E are the union of all regions whose wall filament is E.
- **Links:** an island is linked to the islands of E that it overlaps in the layers directly above and below.
- **Taken over:** a set of linked islands that holds area of a part of E is taken over by that part, on every
  layer, including layers where the part has no slice of its own.

If the take-over were decided per layer, an area's settings would change from layer to layer in complex shapes.
With `interface_shells` (on in the Globe project), each change would also add solid shells, since a region's top
and bottom surfaces are then found against the same region in the next layer. A whole connected set changes
region at once, so the take-over adds no such boundaries and removes those between the painted area and the part.

Not affected:

- areas of another object;
- paint of E connected to no part of E;
- paint already in a part's region: a part painted with E whose settings match the part of E shares its region.
  Parts with identical settings share one region and count as one part.

### Several parts of the filament

A connected set can reach several parts of E with different settings, such as water parts with different flows.
The set is not split; it goes to one part:

1. **Groups:** parts whose regions `Layer::is_perimeter_compatible` accepts with each other have their walls
   generated together anyway, so they form one group, and their contact counts together.
2. **Contact:** each part's contact with the painted area of the set is approximated in 3D, in mm². It is the
   border they share within each layer times the layer height, plus their overlap between consecutive layers.
3. **Owner:** the group with the most contact takes the set, and within the group, the part with the most contact.
   Its walls merge with those of the group's other parts.
4. **Ties:** ties go to the part that reaches the set at the lowest layer, then the longer border there, then the
   lower region number, so the result is reproducible.

### Modifiers and height ranges

Orca makes a region for each part a modifier overlaps, with the part's settings plus the modifier's. A painted
area under a modifier goes to the part's region under the same modifiers where that exists. Where the modifier
doesn't reach the part, the area goes to the part's own region, so the modifier no longer applies there: the
take-over makes the area the part's.

Height ranges have a region set each, and a part has regions only in the ranges it reaches. The part's region is
looked up in the area's range, and else in the nearest range that has one.

### The pass

`take_over_painted_areas` runs at the end of `apply_mm_segmentation`, after the per-layer loop has written the
layers' region slices. By then, `paint_keep_within_part`, the depth of parts whose surface counts as painted, the
slit closing for those parts and `paint_unprintable_areas` have settled every area's filament; this pass only
changes regions.

1. **Regions:** for each layer range, the part each region belongs to, and the painted regions that belong to no
   part. Only filaments with both kinds of region take part, so most objects return here.
2. **Islands (parallel per layer):** for each such filament, its islands with their bounding boxes, the painted
   pieces in each, each part's area in it, and the length of each part's border with the painted area.
3. **Links (parallel per layer):** overlap tests between the islands of consecutive layers with a bounding box
   prefilter, with the overlap between one island's painted area and the other's part areas as contact. A
   union-find over all layers then gives the connected sets.
4. **Owners:** the owner of each set with painted area, by the rules above.
5. **Move (parallel per layer):** each painted piece of such a set moves to the owner's region.

On the Globe's plate 10, its cost is lost in the run-to-run variation of the slicing time (about 90 s).

### Interactions

- **`paint_keep_within_part`:** this decides which filament prints where; the take-over then only gives a part's
  settings to paint of its filament next to it.
- **Parts whose surface counts as painted:** the depth of a water part's filament into the land below is taken
  over as well, so it prints with the water's settings.
- **`paint_unprintable_areas`:** areas it gave to a filament are taken over like any other paint of it.
- **Small feature clustering:** runs on the object's slices before segmentation, and is unaffected.
- **Printing:** the area prints with the part's settings, which for the Globe water means concentric 500-wall
  fill at 25 mm/s.

### Setting

`paint_parts_take_over`, "Parts take over connected paint of their color", is a `PrintObjectConfig` bool, off by
default. It is in the Multimaterial tab's Advanced group and in the object list, and changing it invalidates
`posSlice`. It works with either wall generator. A per-part setting would let only some parts of a filament take
over, but the object setting covers the cases seen so far.

### Tests

Unit tests in `test_multimaterial_segmentation.cpp` use a block in filament 1 standing on parts of filament 2
with other settings. The block's side above the parts is painted with filament 2, so the strip it paints is
connected to them across layers only. The tests cover:

- **Connected and unconnected paint:** the strip takes the part's settings on every layer. A strip on the far side,
  connected to nothing of its filament, keeps the block's settings. No filament's area changes on any layer.
- **Several parts:** the part with the most contact takes the whole strip, and compatible parts count together.
- **Separate objects:** a part of another object takes nothing.
- **Modifiers:** a modifier that reaches the part, and one that doesn't.
- **Height ranges:** one that the part reaches, and one that it doesn't.
- **Surface counts as painted:** the depth of a covering part into the block below is taken over.

## Slits between regions

Slicing closes gaps narrower than twice `slice_closing_radius` within a part, but painted areas and the slices of
neighbouring parts are cut from one another along lines that their meshes give only within their precision. On a
shallow slope a height difference of micrometres moves such a line by tens of them, and the cuts leave zero-width
slits, spikes and pinched holes in the regions. The wall generator shrinks a region by half the outer wall's spacing
first, which opens each slit into a gap that splits the region, in places into pieces too narrow to print. On the
Globe this cut Gotland, a low island just above the water around it, into strips along such slits.

So `close_region_slits` runs at the end of `apply_mm_segmentation`, after the take-over, on every layer with more
than one region, when `slice_closing_radius` is positive. Each region first loses its zero-width spikes (an opening
by ten times `EPSILON`), as a slit's other side is often a spike of the region beside it. Then it is closed by
`slice_closing_radius`, as within a part, where no other region lies and nothing was dropped for Z contouring
(`zaa_dropped`). On the Globe's plate 9 it changes the top colour seen from above on about 100 mm² of 17,000,
with as many of those cells matching the paint as before.

## Per-filament overrides

`filament_minimum_paint_depth` holds one value per filament; a negative value means no override. It is a
project setting like `filament_map`: it is saved in the project's 3MF and loaded from it, reset for a new
project, and kept in step when filaments are added, deleted or reordered. It is never part of a filament
preset, the app config or the cloud, because an override that followed a filament into later projects would
silently change them. It is set from the filament's menu in the sidebar ("Minimum paint depth for this
project"), and the colour painting gizmo lists the overrides in effect.

## Validation

`Print::validate` warns, with a jump to `minimum_paint_depth`, when an object is
multi-material painted and its deepest paint (its `minimum_paint_depth`, or the override of a filament it
is painted with) exceeds the thinnest outer shell of any of its regions. `min_outer_shell_thickness()` computes that shell:

- **Walls:** outer wall line width + (`wall_loops` − 1) × inner wall line width.
  Line widths of 0 fall back to `line_width`, and then to auto.
- **Top and bottom:** `max(shell_layers × h_min, shell_thickness)`, or 0 without
  shell layers. `h_min` is the smallest layer height of the object's layer height
  profile.

The warning is informational: the depth is applied either way, and then reaches
into the infill or the opposite walls.

## Limits

- The depth holds to within one layer height vertically and one growth step horizontally.
- Where the geometry is thinner than d, the surfaces split it by the weighted nearest-surface rule. Paint
  never takes the skin of another surface.
- The skin keeps the usual colours, so the visible colour edges wander from layer to layer exactly as much as
  without the option (Orca turns painted triangles into per-layer boundaries; on a hemisphere up to about
  0.23 mm).
- Just past the tip of a painted area, where the painted surface continues just above or below the layer, the
  nearest-surface rule gives the paint colour a small patch behind the skin of the neighbouring surface. It
  is printed as such (behind a full wall of the surface's colour) with the classic generator; Arachne drops
  some of these small, thin patches and leaves them unprinted.
