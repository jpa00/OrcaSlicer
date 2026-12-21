# minimum_paint_depth tests

End-to-end tests for the `minimum_paint_depth` option. The fixtures are sliced with the built
`orca-slicer` CLI, and the G-code is analyzed for how far each painted filament reaches.
`TODO.md` has the design, the research behind it and the status.

| file | purpose |
|---|---|
| `build.sh` | builds the dependencies, the feature build (with unit tests) and an unmodified baseline build |
| `make_fixtures.py` | generates `fixtures/*.3mf` (Orca projects) and `fixtures/*.json` (probes and expectations) |
| `expected_depth.py` | expected depth of every probe, computed from the painted mesh |
| `analyze_gcode.py` | measures paint depth in one G-code file against one fixture's probes |
| `run_tests.py` | slices every fixture and runs all checks; exits 0 only if all pass |

Everything uses only the Python 3 standard library.

## Prerequisites

- Ubuntu 26.04 with the packages from `scripts/linux.d/debian` installed through apt:
  `autoconf automake build-essential eglexternalplatform-dev extra-cmake-modules file g++ gettext gstreamer1.0-gtk3 libcurl4-openssl-dev libdbus-1-dev libglew-dev libgstreamerd-3-dev libgtk-3-dev libmspack-dev libsecret-1-dev libspnav-dev libssl-dev libtool libudev-dev libwebkit2gtk-4.1-dev m4 nasm pkgconf texinfo wget yasm`
  (`cmake`, `ninja-build`, `clang` and `lld` from that list are not used).
- cmake 4.3.0 and ninja in `../../../tools/` (`tools/cmake/bin/cmake`, `tools/ninja/ninja`, next to `code/`). `build.sh` puts them on `PATH`.
- `python3`.
- `upstream` remote fetched with its tags: the baseline build is made from the upstream release the branch is
  built on, its newest `v*` tag (`git describe --tags --abbrev=0 --match 'v[0-9]*' HEAD`).

The build trees live in `$ORCA_BUILD_ROOT` (default `/home/agent/orca-build`), outside the source
tree. The source checkout sits on a mount without symlinks, and GMP's configure needs them.

## Build

From a clean shell, in `code/`:

```bash
tests/paint_depth/build.sh deps        # once: dependencies (about 45 min; 1 GB installed + 0.5 GB downloads kept)
tests/paint_depth/build.sh orca tests  # the feature build and the unit tests
tests/paint_depth/build.sh baseline    # unmodified build at the merge base, for the d = 0 comparison
```

`build.sh` with no arguments runs all four steps. Resource use is capped at 7 concurrent jobs: every step runs
pinned to 7 CPUs (`taskset`) with `-j 7`; set `JOBS=<n>` to change it. The test scripts likewise pin each
slicer run to at most `MAX_JOBS` (default 7) CPUs and run one slicer at a time. The binaries end up at:

- `$ORCA_BUILD_ROOT/build/src/Release/orca-slicer` (feature)
- `$ORCA_BUILD_ROOT/build-baseline/src/Release/orca-slicer` (baseline)

The dependency build keeps only its install tree. After `deps`, the intermediates in
`$ORCA_BUILD_ROOT/deps-build/dep_*-prefix` can be deleted (`rm -rf $ORCA_BUILD_ROOT/deps-build/dep_*-prefix`).

## Unit tests

```bash
export ORCA_BUILD_ROOT=${ORCA_BUILD_ROOT:-/home/agent/orca-build}
../tools/cmake/bin/ctest --test-dir $ORCA_BUILD_ROOT/build/tests -C Release -LE RequiresApp -j 7 --output-on-failure   # all suites
$ORCA_BUILD_ROOT/build/tests/fff_print/Release/fff_print_tests "[MultiMaterialSegmentation]"                     # the new ones
$ORCA_BUILD_ROOT/build/tests/libslic3r/Release/libslic3r_tests "[MultiMaterialSegmentation]"
```

## Fixtures

The committed `fixtures/` are produced by:

```bash
tests/paint_depth/make_fixtures.py                    # all fixtures, needs the feature build
tests/paint_depth/make_fixtures.py --only side_wall   # one fixture
tests/paint_depth/make_fixtures.py --spec-only        # rewrite the .json specs from the existing projects
tests/paint_depth/make_fixtures.py --post-only        # re-apply the project edits (prime tower, layer heights, object depth)
```

Each fixture is a Bambu Lab A1 (0.4 mm nozzle) project with 2–4 Bambu PLA Basic @BBL A1
filaments, based on 0.20mm Standard @BBL A1 with the fixture's layer height, walls, shells and
`minimum_paint_depth`. See `TODO.md` (F2) for the table of cases. The `.json` beside each project
lists its probes and expected depths, and whether the shell-thickness warning must fire.

## End-to-end tests

```bash
tests/paint_depth/run_tests.py                     # everything
tests/paint_depth/run_tests.py --only thin_wall    # one fixture
tests/paint_depth/run_tests.py --keep /tmp/pd      # keep the sliced G-code for inspection
tests/paint_depth/run_tests.py --skip-baseline     # without the baseline comparison
```

Checks per fixture:

- **probes**: the measured paint depth per probe, against an expectation that `make_fixtures.py` computes
  from the painted mesh with `expected_depth.py`. That is an independent implementation of the rule, in exact
  3D distances: nearest surface wins, unpainted distances weigh `minimum_paint_depth_bias`×, each colour capped
  at its depth (the project's per-filament override if set). Within the skin (1.5 outer walls horizontally of
  the contour at the point's height), the nearest contour's colour, as Orca's usual Voronoi split gives it.
  - `normal`: along the surface normal in 3D. It passes if the depth is at least the expectation minus the
    tolerance (one line width horizontally and one layer vertically, projected onto the ray). With
    `check_max`, it must also be at most the expectation plus the tolerance plus half a line width.
  - `xy`: horizontal, over a Z range (tolerance one line width). `z_top`/`z_bottom`: vertical below a top or
    above a bottom (tolerance one layer). Probes with filament 1 measure how far an unpainted surface keeps
    the object's filament.
- **gaps** (fixtures with a `gap_box`): no band of unprinted space between two filaments inside the box. A
  point (0.1 mm grid, at least 0.5 mm inside the surface) counts when no extrusion covers it (gap wider than
  0.2 mm) and the nearest extrusions of two filaments lie on opposite sides of it. The largest connected
  cluster per layer may be at most 5 points: isolated corner voids where walls meet at an angle are normal,
  but a gap along a colour boundary connects into a larger cluster (40 points before the fix).
- **surface colour / surface dents** (fixtures with a `surface_check`, the domes): walks the outer surface
  of every layer just inside the outer wall and compares the printed filament with the painted triangles.
  The longest wrong-colour stretch along the surface may be at most 0.3 mm, since the usual segmentation
  already lands up to 0.23 mm off a painted edge. With the baseline comparison, the number of unprinted
  surface samples may be at most 1.5 × that of the same project at d = 0, plus 5.
- **points** (fixtures with `surface_points`: `water_part`, `paint_within_part`, `water_edge`, `water_trough`, `water_slit`): 3D points just below the surface (water below
  the water part's surface, land below the land's), each with its expected filament. Within one layer in Z,
  like the depth probes: the point's own layer or the one above or below must print it.
- **warning**: `Requested paint depth exceeds outer shell thickness…` is in the `--debug 2` log exactly when expected.
- **roundtrip config / gcode**: the project saved again by the CLI (`--export-3mf`) keeps `minimum_paint_depth` (project and per-object), and slices to the same G-code. For multi-part fixtures only the config is compared: the CLI's `--export-3mf` doubles the placement of the parts of a multi-part object (unmodified Orca too).
- **d=0 vs baseline**: with `minimum_paint_depth` set to 0 and `paint_keep_within_part` off (unmodified Orca lets paint cross parts), the feature build's G-code equals the baseline build's. Only header/timestamp lines and the `; minimum_paint_depth` config line are ignored.

`analyze_gcode.py fixtures/<name>.json <plate_1.gcode>` runs the probes of one fixture on any G-code.

## Windows

The scripts run unchanged on Windows with Python 3, given two things:

- `taskset` on `PATH`: `tools/win/taskset/taskset.exe` (next to `code/`) is a minimal stand-in that pins a
  program to N CPUs. Build it with `tools/win/taskset/build.bat` if it is missing.
- explicit binaries, since the defaults are the Linux paths. Build the feature with `build_win.bat -ds --tests`,
  and the baseline from a worktree at the release tag with `build_win.bat -s --deps-dir <feature>\deps\build`.

From Git Bash, in `code/`:

```bash
export PATH="$PWD/../tools/win/taskset:$PATH" ORCA_BUILD_ROOT="$PWD/../win-test"
python tests/paint_depth/run_tests.py --orca build/src/Release/orca-slicer.exe \
    --baseline ../baseline/build/src/Release/orca-slicer.exe
```

Unit tests: `ctest --test-dir build/tests -C Release -LE RequiresApp --output-on-failure`.
