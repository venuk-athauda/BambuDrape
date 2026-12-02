# Overhang strategies for Drape

Research notes on support-free overhang printing, and what is worth adding to this engine.
Target hardware: **Bambu Lab A1, stock, 3-axis**. Anything needing a rotary or 5-axis machine is
out of scope and marked as such.

---

## 1. Wave overhangs — the technique in the linked video

[*How wave overhangs let you print without supports*](https://www.youtube.com/watch?v=IhAzIXTE-FE) —
Janis Andersons, Aug 2026.

Peer-reviewed: Andersons, Sanchez & Vaneker, *Wave-inspired path-planning strategy for support-free
horizontal overhangs in FDM*, **Additive Manufacturing Letters**,
[doi:10.1016/j.addlet.2026.100392](https://www.sciencedirect.com/science/article/pii/S277236902600040X).

**Mechanism.** Pure toolpath planning — no hardware change, no non-planar motion. On an unsupported
bottom surface the slicer grows beads inward from the supported boundary, modelled on wave
propagation: each new bead anchors to the one laid before it, and the wavefront *diffracts* around
holes and concave corners the way a ripple does. Because every bead lands on existing plastic rather
than air, the region never needs support.

This replaces **arc overhangs** (the prior art, same author lineage), which filled the region with
shrinking circular arcs. Arcs leave a dimple at each arc centre and cope badly with concave regions
and holes; waves produce continuous paths across the same geometry.

**Reported results.** Roughly **66% less sagging** than arc paths and **39% less material** in a
demonstrator part, at a significant print-time cost.

> ⚠️ **Conflicting angle claims.** The video and repo describe 90° horizontal overhangs. A secondary
> write-up states parameter tuning tops out nearer **60°**. The paper's evidence is mostly
> single-layer test coupons plus one multilayer demonstrator, and the authors explicitly did **not**
> test part strength. Treat 90° as "demonstrated on test geometry", not "reliable in production".
>
> The authors' own stated limitation is **warping on large spans** — they recommend against using it
> for very large overhangs.

### Two existing implementations, both AGPL-3.0

| | [stmcculloch/PrusaSlicer-WaveOverhangs](https://github.com/stmcculloch/PrusaSlicer-WaveOverhangs) | [bobarth/OrcaSlicer-WaveOverhangs](https://github.com/bobarth/OrcaSlicer-WaveOverhangs) |
|---|---|---|
| Base | PrusaSlicer (2,903 commits behind its master) | **OrcaSlicer 2.4.0-dev** |
| Module | `src/libslic3r/WaveOverhangs.cpp` — 32 KB, one file | `src/libslic3r/WaveOverhangs/` — **7 files, 68 KB** |
| Algorithms | one | **two**, behind an `IGenerator` interface: `AndersonsGenerator` (the paper) and `KaiserGenerator` (17 KB) |
| Config keys | ~8 | **37** |
| Stars | 125 | 1 |

**Port from the Orca fork, not the PrusaSlicer one.** Our engine is OrcaSlicer 2.5.0-dev; that fork
is 2.4.0-dev — one minor version behind us, versus PrusaSlicer which diverged from this lineage years
ago. It is also the better design: a pluggable generator interface with two implementations, rather
than a single hard-coded algorithm. Star count is not a quality signal here; it is simply obscure.

Licensing is clean — both forks are AGPL-3.0, as is this engine.

### Integration surface

Measured from the PrusaSlicer fork's diff against upstream (the Orca fork touches the same places):

| File | Δ lines | Role |
|---|---|---|
| `WaveOverhangs/*` | ~1,800 | the algorithms (new, self-contained) |
| `PerimeterGenerator.cpp` | +218 | **main hook** — overhang region → wave toolpaths |
| `GCode.cpp` | +128 | emitting the paths |
| `PrintConfig.cpp/hpp` | +145 | settings |
| `Support/SupportMaterial.cpp`, `Support/TreeSupport.cpp` | +38 | "don't support wave overhangs" |
| `GCode/GCodeWriter.cpp/hpp` | +27 | |
| `PrintObject.cpp`, `Layer.cpp`, `LayerRegion.cpp/hpp`, `ExtrusionEntity.hpp` | ~37 | new extrusion role plumbing |
| `slic3r/GUI/*` | ~52 | **not applicable to us** — our UI is React |

About **1,500 lines of integration around a self-contained module**. For scale: the non-planar work
in this engine is 52,536 lines. This is a far smaller undertaking.

The GUI delta is irrelevant here — PancakeSlicer deleted the wxWidgets GUI, so new settings surface
through the web UI instead. That is additional work the upstream forks did not have to do.

---

## 2. What this engine already has

Worth knowing before adding anything, to avoid duplicating existing machinery.

**Non-planar (top-surface oriented):** `Nonplanar/CurvedOverhang.cpp`, `Nonplanar/CurvedBridge.cpp`,
`Nonplanar/ConformalSupport.cpp`; config `nonplanar_overhangs`, `nonplanar_bridges`,
`nonplanar_steep_skin`, `multiplanar_overhang_threshold`.

**Planar overhang handling (already comprehensive):** `make_overhang_printable` + `_angle` +
`_hole_size`, a four-step speed ladder `overhang_1_4_speed` … `overhang_4_4_speed`,
`overhang_fan_speed` / `overhang_fan_threshold`, `enable_overhang_bridge_fan`,
`extra_perimeters_on_overhangs`, `overhang_reverse`, `overhang_flow_ratio`, `overhang_layer_contact`,
`adaptive_pressure_advance_overhangs`, `lightning_overhang_angle`, `infill_overhang_angle`, and the
full `bridge_*` / `internal_bridge_*` families.

**Orientation:** `Nonplanar/AutoOrient.cpp`, exposed as `--auto-orient` / `--orient-scores`.

**The key observation:** the existing non-planar work targets **top** surfaces (curved tops, morph,
conformal). Wave overhangs target **unsupported bottom** surfaces. They are *complementary, not
competing* — one part could use curved tops above and wave overhangs beneath. Nothing in this engine
currently fills an unsupported bottom face without support material.

---

## 3. Other methods evaluated

Ranked by value for a stock A1.

### A. Wave overhangs — **recommended**
Covered above. Hardware-free, working AGPL code on our engine lineage, fills a genuine gap.

### B. Arc overhangs — skip
[stmcculloch/arc-overhang](https://github.com/stmcculloch/arc-overhang), GPL-3.0, 483 stars, Python
G-code post-processor. The direct ancestor of wave overhangs and, per the paper, strictly worse on
sagging and on concave/holed regions. Popularised by
[CNC Kitchen](https://www.cnckitchen.com/blog/arc-overhangs-a-new-way-of-printing-without-supports).
Historically important; no reason to implement it now.

### C. Same-layer continuous variable layer height — research-grade, interesting
*High-quality support-free printing of overhanging structures based on continuous layer-height
variation within the same layer in FDM* (2025),
[ScienceDirect](https://www.sciencedirect.com/science/article/pii/S2950431725001030). Varies layer
height *within* a single layer so the overhang is approached in finer increments, on a 3-axis
machine. No open-source implementation found. Notable because this engine already has layer-height
profile machinery (`--layer-profile adaptive:… | ramp:… | range:… | file:…`), so the plumbing partly
exists. A real research project, not a port.

### D. Conical / rotated slicing — mostly out of scope
Tilts layers into cones so steep walls are never overhanging. The strong results come from the
4-axis **RotBot** (45° tilted nozzle, up to ~100° overhang) which the A1 cannot do. A 3-axis variant
exists. Marginal value here: the engine already ships `multiplanar`, `conformal_layers` and `slant`
modes covering similar conceptual ground.

### E. Print-on-air — historical
Fazzini et al., [doi:10.1109/METROI4.2019.8792846](https://doi.org/10.1109/METROI4.2019.8792846).
Early prior art cited by the wave paper.

### F. Thermal and process tuning — already implemented
Fan boost over steep regions (~45° threshold), overhang speed laddering, slower overhang walls. The
engine already exposes all of this. Nothing to add.

### G. Reorientation — already implemented
Often the cheapest fix. `AutoOrient.cpp` already scores orientations.

### H. Multi-axis support-free printing — out of scope
Requires hardware the A1 does not have. The `dev` branch upstream has WIP 5-axis if that ever changes.

---

## 4. Suggested plan

1. **Clone `bobarth/OrcaSlicer-WaveOverhangs` and diff its `WaveOverhangs/` module and
   `PerimeterGenerator.cpp` hook against our 2.5.0-dev tree.** One minor version of drift.
2. **Port the module first, headless.** It is self-contained; prove it via `nonplanar_slice_tool`
   on a 90° overhang test coupon before touching the UI, exactly as we validated non-planar slicing
   on `dome.obj`.
3. **Trim the 37 config keys.** Many are debug or tuning knobs (`wave_overhang_debug_gcode`,
   `wave_overhang_max_iterations`). Start with the handful the upstream guide actually recommends:
   `wave_overhangs`, `wave_overhangs_instead_of_bridges`, `wave_overhang_outer_perimeters` (default
   1), `wave_overhang_perimeter_overlap` (0.1 mm), `wave_overhang_minimum_width` (0.7 mm).
4. **Then surface them in the React UI**, which is work the upstream forks did not have to do.
5. **Check interaction with `nonplanar_*`.** Wave overhangs are planar; they should compose with
   curved tops, but `CurvedOverhang.cpp` and `nonplanar_bridges` already claim some of this
   territory and the precedence needs deciding.

## 5. Open questions

- Does the real limit sit at 90° or nearer 60° on an A1? Resolve by printing the coupon, not by
  reading. The two sources disagree.
- Part strength through a wave-filled region is **unmeasured** by the authors.
- Warping on large spans is the authors' own stated limitation; the A1's open frame and no enclosure
  make this worse than on a chambered printer.

**Sources:** [video](https://www.youtube.com/watch?v=IhAzIXTE-FE) ·
[paper](https://www.sciencedirect.com/science/article/pii/S277236902600040X) ·
[SSRN preprint](https://doi.org/10.2139/ssrn.6640458) ·
[PrusaSlicer fork](https://github.com/stmcculloch/PrusaSlicer-WaveOverhangs) ·
[Orca fork](https://github.com/bobarth/OrcaSlicer-WaveOverhangs) ·
[arc-overhang](https://github.com/stmcculloch/arc-overhang) ·
[CNC Kitchen](https://www.cnckitchen.com/blog/arc-overhangs-a-new-way-of-printing-without-supports) ·
[Hackaday](https://hackaday.com/2026/08/16/more-on-wave-overhangs-for-3d-printing/) ·
[All3DP](https://all3dp.com/6/forget-arcs-waves-are-the-future-of-supportless-overhangs/) ·
[VoxelMatters](https://www.voxelmatters.com/wave-based-toolpaths-enable-support-free-horizontal-overhangs-in-extrusion-3d-printing/amp/) ·
[variable layer height paper](https://www.sciencedirect.com/science/article/pii/S2950431725001030) ·
[print-on-air](https://doi.org/10.1109/METROI4.2019.8792846)
