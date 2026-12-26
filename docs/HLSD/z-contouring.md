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
slice exactly as without Z contouring.

### Contouring

For a layer in raise mode, `make_contour_z` also contours solid infill and gap fill, since where nothing
covers them they form the top. Each sample point:

- under the next layer's outline stays at the layer top;
- otherwise is moved to the top surface over it, clamped to between the lowering depth down and `s` up;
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

The surface over a point is the first exit from the union of the object's parts that has air above it.
A part resting on or sunk into another, like water on ground, is thus measured at its own top, and a
point inside one part and under another is not taken for a top. Negative volumes and modifiers are not
part of the mesh the rays hit.

### Travel

Lines raised above the layer's height stand in the way of travel within the same layer. When any region
uses raise mode, G-code tracks the highest Z printed in the current layer and travels at that height or
above; the path at the destination then moves down to its own Z. The lift to that height comes after the
retraction, so that the nozzle doesn't move while the filament is still pressed. A z-hop is added on top
of the current height, so it clears the raised lines by its full amount.

In both modes the retraction wipe runs back over the line just printed. Since a contoured line isn't
flat, the wipe first lifts to the highest of the line's points that lie within a nozzle diameter of the
wipe's path (`Wipe::contoured`), instead of wiping at the height where the line ended.

## Limits

- Overhang walls and bridges are never contoured.
- A raised line's flow grows with its height, up to `(h + s) / h` times the plain flow, at the speed
  planned for the plain line: the filament's maximum volumetric speed does not see the extra flow.
- Ironing contours as in classic mode.
