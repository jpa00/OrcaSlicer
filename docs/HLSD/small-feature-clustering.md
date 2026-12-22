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
exist and before color and fuzzy skin segmentation, so what it adds takes colors like the rest of the layer. It:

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

## Trade-offs

- It prints material in the gaps between the islands it joins. Those gaps are narrower than one line of the minimum
  wall width, which the nozzle could not reproduce anyway.
- Where a clump mixes filaments, the joined island is one piece for color segmentation, and color slivers in it go to
  their neighbors like any other.
- Only the Arachne wall generator is covered; with the classic generator the setting does nothing.
