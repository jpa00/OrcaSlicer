# Small feature clustering

`small_feature_clustering` (a region setting, so parts and modifiers can set it; 0, off, by default) lets clumps of
islands that the Arachne wall generator would drop print as one feature.

## Why

Arachne (`WallToolPaths`) decides every island of a layer on its own:

- `removeSmallAreas` drops outlines smaller than a quarter of the outer wall spacing squared, about 0.04 mm² with a
  0.4 mm nozzle, before anything else;
- the beading prints only where the outline is at least `min_feature_size` thick, and widens what it prints to
  `min_bead_width`.

The top layers of a terrain, a sculpt or other organic shapes slice into many such islands: the tips of peaks. Each
on its own prints nothing, even where a clump of them is a few tenths of a millimeter across and would fill a line of
the minimum wall width. Only gaps that `slice_closing_radius` closes within one part's slices join them, and that
setting applies to the whole object.

## What it does

`cluster_small_features` in `PrintObjectSlice.cpp` runs in `PrintObject::slice_volumes`, once the region slices
exist and before color and fuzzy skin segmentation. It decides on the regions of the parts; what it adds is applied
after segmentation (see "Filaments" below). It:

1. finds, on every layer, the region pieces that print nothing as `PerimeterGenerator` hands them to `WallToolPaths`
   (shrunk to the outer wall spacing, then too small in area or thinner than `min_feature_size` everywhere), in
   regions with clustering on, and that no piece of another region touches;
2. going up from the first layer, keeps of those only the ones that stand on what prints of the layer below: at
   least half of the piece within 45 degrees (one layer height) of what prints there. What prints of the printing
   pieces and additions below is taken as Arachne sees it, where they are thicker than `min_feature_size`, so the
   thin tip of a printable piece holds nothing up. The others are left out of the model and kept apart from what is
   added;
3. closes the model around the standing pieces by half the clustering distance, so gaps narrower than the distance
   fill, and keeps only what lies within the distance of such a piece: a gap between two dropped pieces fills from
   both sides, a gap to the rest of the model from the piece's side only, so a lone peak next to a wall joins it
   across the same width as it would join another peak;
4. keeps an addition only where a dropped piece in the island it makes would then print itself (at least half of it
   in what prints of the island, as in step 2: a peak joined to a wall by a spur too thin to print gains nothing),
   and gives it to the region of the largest dropped piece it joins. Those pieces then count as printing for the
   layer above.

Step 2 is what keeps it from printing in the air. Without it, a clump on top of a stem too thin to print, or a peak
that joins a clump only higher up, would start printing where nothing is below it. With it, a clump prints from where
its base still prints (as a whole island, or joined on the layer below) and stops for good where it no longer does.

Everything else in the layer is unchanged: notches and holes away from dropped islands stay open, and a lone island
with nothing within reach stays as it is (and still prints nothing). The distance is a percentage of the nozzle
diameter, like `min_feature_size` and `min_bead_width`; the minimum wall width is a natural value, since what it joins
prints at least that wide.

The work is local: each neighborhood of dropped islands meets only the model cut to its bounding box, so on a plate
of many pieces in one object the cost stays with the islands rather than the size of the layer. Step 1, the bulk of
it, runs on all layers in parallel; the rest depends on the layer below and runs in order, on the layers with
dropped pieces only.

## Lone tips

`small_feature_lone_tips` (a region setting, off by default) handles what clustering leaves: a standing piece that is
still unprintable after step 4, such as the tip of a lone spike with nothing within the clustering distance. It runs in
the same pass, after the clustering of each layer, and also when clustering is off (pieces of regions with either
setting take part in steps 1 and 2).

Such a piece grows outward in steps of 0.01 mm, with round joins, until the wall generator prints it, up to the outer
wall width. "Prints" is decided by running `WallToolPaths` on the grown island the way `PerimeterGenerator` does
(simplified to the G-code resolution, shrunk for the outer wall including `precise_outer_wall`, with the region's wall
count and flows), not by the area and thickness test of step 1: Arachne drops a single line shorter than the minimum
wall length, which is the line along the middle of any small round island, so a round tip prints only once it holds a
loop, about 0.35 mm across with a 0.4 mm nozzle. The growth is kept off the other regions' pieces and additions and off
the hanging pieces. It goes to the piece's region and counts as printing for the layer above, so a spike continues as a
pillar up to where the mesh ends. Step 2 still applies: a tip that does not stand on what prints below is left out, and
on the first layer nothing is a tip.

The trade-off is width for height. A needle-sharp spike rises to its full height, but its top layers print as that
small loop, wider than the spike there, where without this the spike stops short. Clustering a ridge of spikes with a
wide distance instead fills the notches between them, which lone tips leave open. Each tip layer adds a tiny loop and
the travel to it.

## Filaments

Color segmentation colors a layer from its outlines, by the painted triangles of the model that the outlines cut. What
clustering and lone tips add lies off the model, up to a line width from it, where no painted triangle reaches, so
segmented with the rest of the layer it took the object's own filament: a white or green peak got a tip of the base
filament. So `cluster_small_features` returns its additions with the piece each grows from, and
`apply_small_feature_additions` adds them once color and fuzzy skin segmentation have split the regions.

The piece printed nothing, so where painting split it, it is an island that prints nothing in several filaments. Like
such an island under `paint_unprintable_areas`, it goes whole to one of its filaments, the one that setting picks
(largest area, lowest or highest filament); where the setting is off, the one with the largest area, as a tip has to
print in one. Of the regions of that filament, the one with most of the piece takes it, its other parts and the
addition, kept off the other regions. Moving the whole piece matters: the growth would otherwise go around a speck of
the other filament inside it, and a thin piece split along its length would not print at all.

For that the pieces must be colored, and segmentation leaves out islands smaller than 0.01 mm2, which most tips are.
Where an object uses clustering or lone tips (Arachne, either setting on in a region), segmentation keeps them. An
island that small with several colors along its outline is split without a Voronoi diagram, which is what leaving them
out protected: each line of its outline takes the triangle it makes with the island's centroid. Only how much of the
island each color has matters, since it moves whole. On the Globe's Edge 01 and 03, the share of new tip prints in the
filament painted there went from about half to 95%, the rest at color boundaries.

## Trade-offs

- It prints material in the gaps between the islands it joins. Those gaps are narrower than one line of the minimum
  wall width, which the nozzle could not reproduce anyway.
- Where a clump mixes filaments, what joins it goes to a filament of its largest dropped piece, as above.
- Only the Arachne wall generator is covered; with the classic generator the setting does nothing.
