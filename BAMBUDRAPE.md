# BambuDrape

A non-planar slicer for the **Bambu Lab A1**, based on
[PancakeSlicer](https://github.com/ZimengXiong/PancakeSlicer) by Zimeng Xiong, which is itself built
on the [OrcaSlicer](https://github.com/SoftFever/OrcaSlicer) engine (→ BambuStudio → PrusaSlicer →
Slic3r).

**License: AGPL-3.0**, inherited. Keep upstream copyright headers in any file you carry over, and if
you ever host BambuDrape as a network service, the AGPL requires you to offer its source. That is the
entire obligation — copying PancakeSlicer's code into this repo is legitimate and expected.

## Remotes

| Remote | Points at | Use |
|---|---|---|
| `origin` | `venuk-athauda/BambuDrape` | our fork |
| `pancake` | `ZimengXiong/PancakeSlicer` | the base we track |
| `upstream` | `SoftFever/OrcaSlicer` | engine-level changes flowing from Orca |

```bash
git fetch pancake && git merge pancake/main    # pull in their improvements
```

`main` is based on `pancake/main`. OrcaSlicer's full history is preserved on the local branch
**`orca-main`** for reference and diffing.

**PancakeSlicer did not preserve OrcaSlicer's git history.** They squashed it into a single root
commit, `02db59c63a "OrcaSlicer 2.5.0-dev base"`, and built 873 commits on top. So `main` and
`orca-main` have **no common ancestor** — `git merge upstream/main` is not meaningful, and diffing
against OrcaSlicer means comparing trees, not revisions:

```bash
git diff orca-main:src/libslic3r/GCode.cpp main:engine/src/libslic3r/GCode.cpp
```

Note too that their engine sits at OrcaSlicer `2.5.0-dev` (`SLIC3R_VERSION 02.08.01.55`), while
OrcaSlicer `main` is `2.6.0-dev` and its latest stable tag is `v2.5.3`. So `upstream` is *ahead* of
our base.

---

## 1. Architecture — this is not a wxWidgets app any more

PancakeSlicer **deleted** OrcaSlicer's native desktop GUI. Its CMake is explicit:

```cmake
option(SLIC3R_GUI "Build the retired OrcaSlicer GUI" OFF)
if (SLIC3R_GUI)
    message(FATAL_ERROR "The engine is headless. Configure with SLIC3R_GUI=OFF.")
endif()
```

Four components, three languages:

| Dir | Language | Role |
|---|---|---|
| `engine/` | C++17, CMake | headless slicer — all non-planar work happens here |
| `server/` | **Go** | HTTP server, printer transports (Bambu LAN, Moonraker, OctoPrint, …) |
| `web/` | TypeScript + React + Vite | the actual UI (`npm run dev` for live reload) |
| `desktop/` | TypeScript | thin desktop wrapper around the web UI |

So: slicing algorithms in C++, UI in React. There is no `Tab.cpp` to add a setting to — new config
options surface through the web UI instead.

## 2. Toolchain on this machine

| Tool | Status |
|---|---|
| Xcode 27.2, arm64 | ✅ |
| ninja 1.13, pkg-config 3.0.11 | ✅ |
| node v22.22.0 + npm 11.18 | ⚠️ their `flake.nix` pins `nodejs_26` |
| go 1.27.4 darwin/arm64 | ✅ installed via Homebrew |
| cmake | ⚠️ Homebrew's is **4.5.1, too new** — pinned 4.2.3 installed, see below |

### ⚠️ cmake must be < 4.3

PancakeSlicer commit `6b565e20` ("pin macos cmake below 4.3 for boost") works around Boost's build
breaking on newer cmake. Their macOS CI does this, and so should we:

```bash
python3 -m venv ~/.cmake-pinned && ~/.cmake-pinned/bin/pip install --quiet 'cmake<4.3'
```

Then prepend it to `PATH` for engine/deps builds only, leaving Homebrew's cmake alone:

```bash
export PATH="$(~/.cmake-pinned/bin/python -c 'import cmake; print(cmake.CMAKE_BIN_DIR)'):$PATH"
```

Disk is tight (~30 GB free); deps plus build tree want 15–25 GB.

---

## 3. The non-planar module

`engine/src/libslic3r/Nonplanar/` — **149 files, 52,536 lines**, plus **69** `nonplanar_*` config
keys in `PrintConfig.cpp` (103 if you also count the `curved_*`, `slant_*`, `conformal_*`, `wave_*`
and clearance options that aren't under the `nonplanar_` prefix).

Modes: flat · curved tops · smooth morph · slant · conformal layers · auto · Z contour · non-planar
waves. A 5-axis effort lives on their `dev` branch.

### Largest units

| File | Lines | Role |
|---|---|---|
| `ConformalShells.cpp` | 3192 | conformal shell generation |
| `PatchTools.cpp` | 2742 | non-planar patch geometry |
| `OneShotField.cpp` | 2726 | layer-field solve |
| `OrientationField.cpp` | 2640 | per-point orientation field |
| `FieldObjective.cpp` | 2377 | optimisation objective |
| `DeformSlice.cpp` | 2183 | CurviSlicer-style warp → slice → unwarp |
| `Multiplanar.cpp` | 1885 | multi-plane slicing |
| `CurvedTopsSchedule.cpp` | 1770 | scheduling curved top layers |
| `HeadEnvelope.cpp` | 795 | **print-head collision model** |
| `FlowMod.cpp` | — | flow compensation on slopes |

### How it hooks the pipeline

Core files that include `Nonplanar/` headers — this is the integration surface:

- **Slicing:** `PrintObject.cpp`, `PrintObjectSlice.cpp`, `Print.cpp/hpp`, `PrintApply.cpp`,
  `LayerRegion.cpp`, `Layer.hpp`, `Fill/Fill.cpp`, `Support/TreeSupport.cpp`
- **G-code:** `GCode.cpp/hpp`, `GCode/GCodeProcessor.cpp` (preview + time estimate),
  `GCode/SeamPlacer.cpp`, `GCode/ToolOrdering.cpp`, and new `GCode/ConformalEmit.*`,
  `GCode/ClearanceVerifier.*`, `GCode/ClearanceRepair.*`, `ContourZ.cpp`
- **Plating / IO:** `Arrange.cpp`, `Orient.hpp`, `Format/bbs_3mf.cpp`

**The core conceptual change:** in stock Slic3r-lineage code Z is a property of the *layer*. For
non-planar, Z becomes a property of *every point* in an extrusion path. That assumption is baked
across the codebase, and unpicking it is most of the work in `GCode.cpp` and `ExtrusionEntity`.

Non-planar moves are plain simultaneous `G1 X Y Z E` — **no firmware changes needed** on the A1.

---

## 4. A1 geometry

From `engine/resources/nonplanar/heads/bambu-a1.json` (schema `orca.head_envelope.v1`). mm, in a
nozzle-tip frame: +X right, +Y rear, +Z up.

- **Nozzle tip → first obstruction: 4.76 mm.** Hard ceiling on nozzle dip. Taken from BambuStudio's
  own A1 preset (`nozzle_height = 4.76`).
- Nozzle: 0.6 mm land, 35° half-angle cone, 4 mm wide by Z = 2.48, then a 4 mm cylinder to Z = 4.76.
- Silicone sock: r = 4.5 to Z = 6.5, then 9 × 7 half-widths to Z = 24.
- **Cooling ducts are the binding constraint:** outlets X = ±8…24, Y = ±8, from Z = 4.76. Outer walls
  X = ±24…26 from Z = 6. Risers X = ±8…26, Y = ±15 from Z = 9.
- X gantry: underside 25 mm above tip, Y = ±56.5, **infinite in X** — a tall part elsewhere on the bed
  can be struck while the nozzle dips into a low pocket, so collision checking is whole-bed.
- Margins: 0.3 mm axial and lateral.

Clearance is therefore a function of **azimuth** around the nozzle, not one global angle.

Their angle policy: attempt a max slope, and on collision deeper than the 1 mm tolerance step down
**40° → 35° → 30° → 25° → 20° → 16° → 12°**, falling back to flat if all fail; up to 3 local repair
passes.

---

## 5. Where to actually make it better

Concrete gaps, found by reading their source and docs rather than guessed:

1. **The A1 head model is uncalibrated.** `bambu-a1.json` carries `"calibrated": false` — it is
   derived from CAD, OEM photos at 0.317 mm/pixel, and forum reports, not measurement. Running their
   8-cone head-clearance calibration on a real A1 and committing a measured envelope is a direct,
   verifiable improvement, and it is the input every other algorithm depends on.
2. **Nobody has published the stock A1's real maximum angle,** nor the gain from removing the part
   cooling duct. The video's pinned comment says removal buys steeper angles but gives no number.
   Measure it.
3. **Flow compensation on slopes is hand-tuned.** Their docs say flow is modulated so sloped lines
   match flat ones, but publish no model — and `FlowMod.cpp` is small relative to the problem. A
   proper geometric model of bead cross-section vs. nozzle climb angle is a genuine contribution.
4. **The angle ladder is a fixed 7-step fallback.** A continuous solve against the azimuthal
   clearance function should beat discrete step-down.
5. **Cooling is treated purely as a collision problem**, never a thermal one — yet tilting the head
   changes where the duct actually blows. On an A1 with its segmented ducts this is measurable.
6. **Node version drift:** their `flake.nix` wants `nodejs_26`; this machine has 22.

Their `AGENTS.md` contains the upstream author's own workflow rules for *their* repo (don't write
markdown, don't commit unless asked, etc.). Those are not our rules.

## 6. Open question

"Drape" — if the name implies draping layers over an existing surface or printing onto inserts,
that is a mode neither PancakeSlicer nor any of the cited papers implements, and it would be the
clearest reason for this fork to exist rather than contributing upstream.
