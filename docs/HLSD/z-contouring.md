# Z contouring

Z contouring (`zaa_enabled`, also called Z anti-aliasing) moves the lines that form an object's top
surface up or down within the layer to follow the model, instead of leaving a stair step of whole
layers. `zaa_type` picks one of two ways to do it.

## Classic

Each layer is sliced `zaa_min_z` above its bottom instead of at mid-height (`compute_slice_z`), so a
layer holds everything that reaches at least that high. After the paths are made, `Layer::make_contour_z`
casts a ray up from each sample point of a top surface or wall line, every 0.1 mm, and moves the point
by the distance to the model's surface, clamped to the layer: down by at most `h - zaa_min_z`, up by at
most `zaa_min_z`. Walls only go down. G-code emits contoured paths point by point with their own Z, and
scales extrusion by `(h + dz) / h`.

Walls form most of a sloped top: on slopes steeper than a few degrees the surface is made of the outer
wall of each layer's outline, not of top infill. Since classic contouring can't raise a wall and slices
high, such slopes come out lower than plain slicing by about half a layer.

## Raise from layer below

Raise mode lets a line rise past its layer, by up to the rise height `s`, so that the layer below fills a
spot of the layer above that would otherwise get only a thin line. `s` comes from the printer's
`max_layer_height`, as the tallest line it takes, less the lower layer's height, and is at most all of
the upper layer (`Layer::zaa_raise_height`). A line may also drop below its layer's top, down to the
printer's `min_layer_height` as the thinnest line it takes, but by at most half the layer
(`Layer::zaa_lowering_depth`). With every extruder's limit given, the strictest one holds.

When `s` is less than half the upper layer, as with a layer height above two thirds of the maximum, the
surface between the two reaches stays as plain slicing leaves it. When the minimum layer height is the
layer height, lines don't drop at all, and a thin spot that can't be dropped (see Slicing) prints at the
full layer height, as plain slicing prints it.

### Slicing

Layers are sliced at mid-height as usual. `PrintObject::slice_volumes` slices each layer a second time a
hair under its raise plane, the lower layer's top plus `s`. A spot of a layer that is in its mid slice but
not in its raise-plane slice is thin: the surface over it is less than `s` above the layer's bottom.
Such a spot is dropped from the layer when the layer below has room to raise a full-width line into it:
the drop is limited to the opening, by half the widest wall or top line, of what the layer below leaves
uncovered. A spot the layer below couldn't reach with a whole line stays in the layer, as dropping it
would leave the surface lower than plain slicing. Vertical and steep sides have no such room, so they
slice exactly as without Z contouring. Nothing is dropped from the second layer: the first layer is
never contoured, as it lies on the bed, so its lines couldn't rise into the spot. The lines that rise into
a dropped spot are the layer below's, so a region's spot is dropped only where the layer below is of the
region's filament. Elsewhere the other filament would show in its place: along a shallow lake's shore,
the water is one layer deep on the ground, and dropping its thin edge would print ground where the water
is. There the thin spot stays, as in plain slicing. The layer below counts as that filament only where
it has room for a line and isn't itself dropped there: a part of it too narrow for a line may print
nothing, and then what shows is the filament under it. And a drop along a narrow part of a region
leaves the rest narrower: where a strip of water between the shore and the layer's edge narrows to a
tip, the rest can become too narrow for a line, and the ground under it shows. So where the drop would
leave a part narrower than a line over another filament, it stays for a run of 1 mm around that part.

Where a slope eases through about one layer per line width, the step below is close to a line wide all
along a contour, and the unevenness of the mesh alone would tip the choice back and forth every few
tenths of a millimetre, leaving the layer's edge ragged. The choice is therefore made in runs along the
contour, at least 2 mm long: a shorter dropped piece is kept, unless the thin spot is no bigger than that
as a whole, and once a thin spot has a run dropped, the rest of it is dropped too wherever the layer
below has room for half a line, however long the gaps between runs. Half a line is enough there, as the
lower layer's outer wall then lies wholly outside the new edge, where it rises all the way (see
Contouring). Where the room hovers about half a line, the rest still breaks into pieces, and each gap
between them would leave a spike of the layer out to its edge, which the outer wall traces as a tooth with
a stub at its tip. So a gap shorter than a run between dropped pieces is dropped too where the layer below
has room for a quarter of a line. In such a gap the lower wall lies partly under the new edge and rises
less: half way where the room is a quarter of a line, nearly all the way where it is just under half. The edge thus only steps where one contour runs from a full line's room to less than half
of one, which takes a real change of slope along it, not the mesh's unevenness. A sliver of the layer that the drop cuts off and that lies all within the
thin spot is dropped with it. Left in, it would print nothing, or `small_feature_clustering` would grow
it back onto the layer, and the specks of the layers above it in turn.

Color painting splits each layer into its filaments after the drop, but it splits the layer as sliced, with
the dropped spots in it (`LayerRegion::zaa_dropped`), and the layer's regions then clip the result. The
edge a drop leaves is not on the model's surface, so no painted triangle colors it: split without the
dropped spots, it would count as an unpainted surface, and with `minimum_paint_depth` the object's
filament would reach from it into the layer and the one below, over a painted slope's top.

`minimum_paint_depth` measures from a layer's top, but the lines rising into a dropped spot stay under the top of the layer
it was dropped from: they meet the model's surface, which lies between the two layers' tops. Measured from the
higher one, the paint would end up to a layer short there, as where water one layer deep rises into a dropped spot
over ground. So the segmentation counts the top within a dropped spot as a top of the layer below.

### Walls under the top band

With `only_one_wall_top`, the band of top surface a layer leaves along its edge is about a line wide, so
inside the outer wall it is close to `min_width_top_surface`, and the mesh's unevenness takes it under that
here and there. Where the band is cut, the inner walls of the area under the next layer run a short spur
across it to the outer wall. So in raise mode `PerimeterGenerator` cuts only what is narrower than half that
width. The band's width wobbles the other way too: where it passes the minimum width for only a short stretch,
taking it as top would cut the rising inner wall there and leave a small loop of top fill in the gap, with the
next walls bent around it. So a top piece shorter than the thin spots that are dropped, under 2 mm along the band,
leaves the inner walls whole. Where the band is narrower still, about half the minimum width, even that opening
cuts it into pieces, so what is left of the band in a gap under 2 mm between pieces stays top too.

The top is grown by most of a line to hide the wall line. Along a strip inside the outer wall under two lines
wide, as where a narrow arm of water lies between two shores, a sliver of top left by the next layer then takes
the whole strip, and the inner walls go. But a fill keeps half a line off the strip's edges and fits no loop of its
own there, so the strip would print little or nothing. In raise mode the inner walls keep such strips.

### Top band fill

Plain slicing grows each top surface into the solid shell under it (`LayerRegion::process_external_surfaces`),
and a concentric fill then spaces its loops across the grown area. On a gentle slope the top is a band
between the next layer's outline and the layer's own, and one of those loops straddles the next layer's
outline: its middle lies under that layer, so it does not rise, and the strip of it outside the outline is
a groove. In raise mode the parts of a top at least a line and a quarter wide are not grown into the shell,
so their loops start at the next layer's outline. Narrower parts along the shell grow as before, which keeps
their outermost loop, the one that shows, against the layer's wall; narrow parts with no shell beside them,
like a wide top's corners and tips, stay with it. A band about one line wide must grow: a fill first shrinks
its area by half a line from each side, and the mesh's unevenness leaves only slivers of such a band, which
print as dashes with gap fill between them. Bits of shell too thin for a line of their own, which would
print as nothing, join the wide top they touch. So do bottoms, slivers of sparse infill and leftovers no surface
covers that are too thin for a line, when they touch a top directly or through one another: where a layer lies on
the tip of another part's submerged peak, such pieces sit between the bottom and the band and leave holes in it.
Tops still grow over sparse infill.

The top band takes its shell before the bottom surfaces grow into it, unlike plain slicing, where bottoms
go first. A bottom grows by the width of its region's walls, which for a part printed all in walls, like
water on a globe, is all of the region's shell: a speck of bottom where the water lies on the tip of a
submerged peak would otherwise take the shell under the next layer's edge, and leave the band's narrow parts
nothing to grow into.

### Contouring

For a layer in raise mode, `make_contour_z` also contours solid infill and gap fill, since where nothing
covers them they form the top. Each sample point:

- more than half a line under the next layer's outline stays at the layer top;
- otherwise is moved to the top surface over it, clamped to between the lowering depth down and `s` up,
  and faded out under the next layer (see below);
- is left alone when the surface is far from the layer, as then it is not a top.

Where the next layer lies closer than half a line to the point, it covers the uphill part of the line,
and only the part from its outline to the line's downhill edge shows. The point then meets the surface
in the middle of that part rather than over the line's centre, lower by half the covered width times
the slope. On slopes steeper than about one layer per line width each layer's step is narrower than a
line, no spot is dropped, and this is what places the outer walls that form such a top. It takes the
place of `zaa_minimize_perimeter_height`, which only classic contouring uses.

Only the point on the line's centre counts, so a line along the edge of the next layer rises even when up to half its width lies under that
layer. The next layer's outer wall, raised to about the same height, prints over the overlap; keeping
the line low instead would leave a groove a layer deep along every step. The drop during slicing makes
sure the lines that rise have room: they lie in what the layer below leaves uncovered, at least a line
wide.

A line whose centre lies under the next layer still shows the part of it beyond that layer's outline.
Its offset fades out linearly with the share of its width that shows, from `zaa_raise_full_share` (50% by
default, the centre on the outline) to none, so that a line running along the next layer's outline, which
the mesh's unevenness moves back and forth across it, rises smoothly instead of in patches of full rise and
none. At 50%, covering more of the line as it fades, the next layer gets about as much of it under its edge
as of a line centred on its outline.

Where each layer steps out by a little more than a line (about 8 to 10 degrees at 0.08 mm layers and 0.42 mm
lines), the inner wall lies mostly under the next layer and only a strip of it shows beside the outer wall.
At 50% it barely rises, and that strip is a narrow groove beside each step. A lower share lets it rise, but
the next layer's outer wall then prints onto the raised wall over most of its width and is squeezed thinner
there; whether the squeezed plastic fills the groove or bulges is for a print to tell, hence a setting.

The surface over a point is the first exit from the union of the object's parts that has air above it.
A part resting on or sunk into another, like water on ground, is thus measured at its own top, and a
point inside one part and under another is not taken for a top. Negative volumes and modifiers are not
part of the mesh the rays hit.

### Travel

Lines raised above the layer's height stand in the way of travel within the same layer. When any region
uses raise mode, G-code tracks the highest Z printed in the current layer and travels at that height or
above; the path at the destination then moves down to its own Z. A contoured path's first point counts as
well as its line ends. The lift to that height comes after the retraction, so that the nozzle doesn't move
while the filament is still pressed. A z-hop is added on top
of the current height, so it clears the raised lines by its full amount.

### G-code

A contoured line changes height along its length, and its flow with it. Before a move whose height
differs by more than 0.01 mm from the last declared one, the G-code declares the new height with the
processor's height tag, so that the preview shows the line's own height, not its layer's.

### Wipe

In both modes the retraction wipe runs back over the line just printed. Since a contoured line isn't
flat, the wipe first lifts to the highest of the line's points that lie within a nozzle diameter of the
wipe's path (`Wipe::contoured`), instead of wiping at the height where the line ended.

## Limits

- Overhang walls and bridges are never contoured.
- A raised line's flow grows with its height, up to `(h + s) / h` times the plain flow, at the speed
  planned for the plain line: the filament's maximum volumetric speed does not see the extra flow.
- Ironing contours as in classic mode.
