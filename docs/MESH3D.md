# 3D structural skeleton and inferred vasculature

Two browser pages sit on top of the same atlas:

| page | what it is | data status |
|---|---|---|
| `docs/brain3d.html` | whole-brain structural skeleton from the Allen CCF 2017 annotation volume at 50 µm | **observed** geometry (one atlas, one specimen) |
| `docs/vessels3d.html` | vascular scaffold grown per CCF region | **inferred / assumed**, calibrated on one observed block |

Both are single self-contained HTML files (no network, no API key, no GPU required
beyond a WebGL2 browser).  Rebuild with:

```
python scripts/build_3d.py                 # docs/brain3d.html   (~3.6 MB)
python scripts/build_vessels_3d.py --min-mm3 1 --limit 120 --budget-vessels 60000
                                           # docs/vessels3d.html (~0.55 MB)
```

## 1. Structural skeleton (`brain3d`)

### Where the surface comes from

`refbrain/mesh3d.py` extracts the **label boundary** of the annotation volume: every
pair of face-adjacent voxels whose labels differ produces a quad, including faces
against label 0 (outside the annotated brain) which form the silhouette.  No
isosurface is marched, because a discrete label field has no isosurface — the
boundary *is* the structure.

Faces are merged into 1-D runs along the last in-plane axis, then packed as
rectangles instead of a vertex table.

### Encoding (10 bytes per face, 11 above 256 rendered labels)

```
axis   uint8    0 = AP, 1 = DV, 2 = ML in bits 0-1
                bit 7 set = the face touches label 0 (outer brain surface)
plane  uint16   grid index of the face along `axis`
u0     uint16   first corner along the first in-plane axis
v0     uint16   first corner along the second in-plane axis
run    uint16   run length along the second in-plane axis
label  uint8/16 index into the label table
```

Measured on the CCF at 50 µm, `min_volume_mm3 = 1.0`:

| quantity | value |
|---|---|
| quads (faces) | 765,799 |
| labels in the volume | 670 |
| labels above 1 mm³ | 129 |
| mesh payload (zlib) | 3.54 MB |
| page size | 3.65 MB |
| browser decode | ~2 s |

A shared vertex table with uint32 indices was 7.8 MB and a chunked uint16 vertex
variant 9.9 MB — both worse, because the quads are axis-aligned and run-merged.

### Why 50 µm and why 1 mm³

At 50 µm the largest label set still resolves: 670 of 673 labelled structures keep
their own voxels, and the whole volume is 264×160×228.  Below 1 mm³ a structure
contributes a handful of voxels whose boundary faces dominate the payload without
being placeable by eye (a 1 mm³ sphere is 1.24 mm across, i.e. 25 voxels at this
resolution).  Both are CLI flags; lowering them costs bytes, not correctness.

### Honest limits

* One atlas is one specimen's average, not one animal's instantaneous anatomy.
* Only labels present in the annotation can be picked.  Parents (`Isocortex`,
  `SSp`, `CTX`) own zero voxels, so their volume is the sum of descendants and they
  are not clickable.
* Internal faces of sub-threshold labels are culled, which leaves faint light-grey
  patches where a small nucleus sits next to a large one; the silhouette is kept so
  the outline never develops holes.
* No glia, no cell types, no cross-region wiring is rendered yet.  The label →
  geometry → picking path is the seam those layers are meant to attach to.

## 2. Inferred vasculature (`vessels3d`)

### What is measured, and what is not

The only imaged vascular geometry in this project is one 610×610×660 µm block
(4870 segments, `RB:VNW:BOAS2014-AMIRA`).  Everything on this page is derived from
that block's *statistics* or assumed.  The page states this in a banner and tags
every panel.

| tier | content |
|---|---|
| **observed** | diameter percentiles (median 6.12 µm, p05–p95 4.02–12.28 µm), median segment length 33.4 µm, 19 830 segments/mm³, capillary fraction 0.454 |
| **derived** | 992 parallel capillary paths per mm³; Murray inlet diameter `D_in = d_cap·n_leaf^(1/3)`; tree resistance `Σ η(D)·L/(K·D⁴)`; per-region flow and coverage |
| **inferred** | every vessel path and every bifurcation — produced by the growth rule, never observed |
| **assumed** | branch angle 0.55 ± 0.28 rad, tortuosity σ 0.22, path/radius 1.4, haematocrit 0.45, arterial driving pressure 25 mmHg, venous outlet 5 mmHg, regional CBF per major division |

### Construction

1. One entry per annotation label that **owns voxels** (`region_table`), so regions
   cannot overlap.  Labels outside the brain and Allen's `root` are excluded; whole
   white-matter groups are excluded by ancestor (`fiber tracts`, `ventricular
   systems`).  Regions below `--min-mm3` are dropped and reported as gaps.
2. Leaves are allocated proportional to region volume inside a vessel budget
   (`allocate_leaves`).
3. **The tree grows inside the region's own annotation mask** (`RegionMask`).  Each
   candidate step is marched against the label volume; if the region ends first the
   branch shortens and turns tangentially, so a thin sheet gets a flat tree instead
   of a spike through it.  The growth axis is the region's **longest** axis, found by
   testing 16 directions: a cortical layer is a 200 µm sheet, and a direction picked
   at random would collapse the tree into its thickness.
4. Diameters follow Murray's cube law from the inlet down to the **observed** median
   capillary diameter; flow splits by downstream leaf count.
5. The venous tree grows from the opposite surface point with diameters scaled by
   1.09 and flow by 1.15.
6. The tree's series/parallel resistance is summed with Pries–Secomb viscosity and
   driven by an assumed pressure gap.  **Flow is therefore a prediction from the
   geometry, not a copy of the published CBF**, and the ratio of the two is the
   coverage fraction the page reports.

Why the mask matters, measured on the current build:

| build | segment endpoints inside their own region |
|---|---|
| equivalent-sphere growth (earlier) | 13.8 % |
| mask-aware growth (current) | **98.3 %** |

The 1.7 % that still fall outside are single steps of 5–25 µm that overshoot the
voxelised border; they are kept rather than clipped so no segment has zero length.
Without the mask the cortex looked empty in the render: its layers are thin, and a
sphere-shaped tree centred on a layer spent most of its segments in the white
matter underneath.

Measured defaults (`--min-mm3 1 --limit 120 --budget-vessels 60000`):

| quantity | value |
|---|---|
| regions with a tree | 116 |
| volume covered | 316.3 mm³ of 506.1 mm³ annotated brain (62 %) |
| segments | 55,656 |
| inlet diameter | 22.7 – 49.0 µm |
| coverage of the real capillary cross-section | 1.2 % – 45 % (median 5.2 %) |
| skeleton leaf velocity | 0.33 – 3.8 mm/s (median 0.69) |
| reference velocity of the real bed | 0.59 mm/s (derived, matches the observed 0.3–1.0 mm/s band) |
| max Reynolds | 0.02 (laminar) |
| payload | 0.27 MB |

The gap between the skeleton velocity and the real-bed velocity *is* the coverage
fraction.  A subsample of the capillary bed cannot carry the whole regional flow at
physiological pressures — that is why the coverage column matters more than the
absolute numbers.  Four small regions land above 2 mm/s at the leaf because their
drawn tree is short and therefore has too little resistance; that is a limit of the
subsample, not a physiological claim, and the page prints the number rather than
hiding it.

### Known limits — stated, not hidden

* **Not connected.** Trees are grown per region and are never joined to each other
  or to the great vessels, because no public dataset gives whole-brain vascular
  connectivity.  No such edges were invented.
* **Not a measurement.** Whole-brain capillary geometry has never been imaged in any
  animal.  Every vessel here is `inferred`.
* **38 % of the brain volume has no tree** (small nuclei and white-matter groups).
* **Vein and artery are not the same fluid path**; the venous tree is a mirror, so
  arterio-venous transit cannot be inferred from this page.
* **Widths are exaggerated for display** (default ×9 relative to whole-brain
  framing).  True diameters are in the panel and in the packed data.

## 3. Sections at any angle

Both pages share one section model: a plane with a unit normal, a position along
that normal, and either a half-space cut (`剖开`) or a slab of chosen thickness
(`薄层`).

| control | effect |
|---|---|
| 剖切面 / 剖面 | preset normal (coronal AP / horizontal DV / sagittal ML) |
| 方位 | two sliders yaw / pitch that rotate the normal away from the preset, so an **arbitrary** angle is reachable |
| 位置 | slides the plane along its normal across the bounding box |
| 薄层厚 | slab thickness, 20 µm – 3 mm |

`brain3d.html` clips the mesh in the vertex and fragment shaders (unused clip
attribute removed, normal passed as a uniform), and the section panel lists every
structure whose bounding box the plane crosses.

`vessels3d.html` clips the ribbons, keeps the brain silhouette unclipped for spatial
context, tints the vessels that cross the plane, and reports for the current
section: the plane normal and point, how many regions it touches (centroid-radius
estimate), and **how many of the 55,656 segments it cuts** — 1,186 for an
AP 6.22 mm / ±100 µm slab, 2,850 for an oblique ML 4.71 mm / ±200 µm slab.

The translucent disk in slab mode marks the plane position only.  It is not a real
section image: this project has no measured histology slice to show, and nothing
here pretends otherwise.

## 4. Using the pages

`brain3d.html`: drag to rotate, wheel to zoom, click a region to open its coverage
panel (anatomy `data_backed` vs `not_covered`); use ??? + ?? + ?? to cut at any
angle and read which structures the section crosses.

`vessels3d.html`: click a vessel or a region in the list to isolate and frame that
tree, or switch ?? to ?? and slide ?? to walk through the network one section at
a time; the panel then shows geometry, derived diameters, predicted flow, coverage,
velocity and Reynolds with a provenance pill on each row.  The right column lists
the measured statistics, the derived relations, the assumed parameters and the
per-region coverage table.
