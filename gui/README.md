# JardIN educational viewer

A browser page that replays an educational run of JardIN step by step: the
maps, the peaks, and what was decided at each stage. Plain HTML, CSS and
JavaScript, with no libraries, no build step and no server.

## Use

```
python main.py mol.ins --method direct --educational
python main.py mol.ins --method intrinsic-phasing --educational
```

This writes `mol_steps/` next to the input. Open `gui/index.html` in a
browser (Chrome, Edge, Firefox or Safari), click **Open steps folder** and
choose `mol_steps`, or drop the folder on the page. The files are read
locally and nothing is uploaded.

If the folders are served over HTTP, a run can also be opened from the URL:

```
python -m http.server            (in the JardIN folder)
http://localhost:8000/gui/index.html?steps=../path/to/mol_steps/
```

- Left and right arrow keys go to the previous and next step.
- PageUp and PageDown move the section.
- Click a peak in the table to show the section through it.
- `?theme=light` or `?theme=dark` forces a theme.

## What it shows

- **Tabs per method.** The tabs follow the method that produced the run
  (see below). A stage the method has but the run did not record is shown
  greyed out ("not recorded").
- **Section view.** A section through the map, drawn true to the cell
  angle, with contours (every n·rms), a colour scale (one hue for density,
  blue-red for signed maps such as E-maps) and the peaks within ±d Å of the
  section. Hover to read map values.
- **3D view.** The cell, the map above n·rms as a point cloud, and the
  atoms or peaks as balls and sticks. Drag to rotate, scroll to zoom, and
  use the "along a/b/c" buttons. Space-group steps can add the symmetry
  copies; the structure step keeps each molecule whole.
- **Frames.** P1-solution maps sit at an arbitrary origin. Once the run has
  a symmetry step, they can be shown in the space-group frame
  (x′ = s·x + t, using that step's origin shift and hand). Steps with peaks
  but no map of their own (one image, asymmetric-unit peaks, atoms,
  structure) are drawn on the latest earlier map in the same frame.
- **Step panels.** These give data statistics, the comparison of starting
  approaches (the one with the lowest R_alpha is marked "chosen"), the
  scores of the symmetry operations, convergence of density modification,
  atom identification with Z ≈ scale × integral, and the structure-building
  links.

## Method detection

The `method` field of `steps.json` names the method. Names are matched
case-insensitively, and spaces and hyphens count as `_`:

| `method` | Tabs |
|---|---|
| `direct` (`direct_methods`, `dm`) | Normalization, Patterson, Superposition, Tangent formula, Symmetry, Density modification, Atoms, Structure |
| `intrinsic_phasing` (`intrinsic`, `dual_space`, `shelxt`) | Normalization, Patterson, Superposition, Dual-space recycling, Symmetry, Density modification, Atoms, Structure |
| `charge_flipping` (`charge_flip`, `flipping`, `cf`, `superflip`) | Normalization, Charge flipping, Symmetry, Density modification, Atoms, Structure |
| `patterson` (`patterson_method`, `heavy_atom`) | Normalization, Patterson, Superposition, Heavy atoms, Fourier recycling, Symmetry, Atoms, Structure |

Files without a `method` field (written before it existed) get their method
from the step names: `emap_*` means direct methods, `*flip*` charge
flipping, `dual_space_*` or `trial_*` intrinsic phasing, and `heavy*` or
`fourier*` the Patterson method. An unknown method gets every tab that has
steps. Steps that match no tab go to an **Other steps** tab, so nothing is
hidden.

JardIN implements direct methods and intrinsic phasing
(`--method intrinsic-phasing`). The charge-flipping and Patterson-method
layouts are ready for when those methods record steps, and are tested only
with made-up step names (`tests/test.html`).

An intrinsic-phasing run records the same data, Patterson and superposition
steps as direct methods. It then records the dual-space recycling of the
best trial of the chosen start: `dual_space_<start>_start` and one
`dual_space_<start>_cycle_<n>` map per mask. Each cycle step holds the masked
density, the mask peaks, the randomly deleted peaks (drawn as dashed hollow
circles) and CC(G0, Gc). The E-maps carry their CC, and the start with the
highest CC is marked "chosen".

## Adding a method

A new solution method only has to write steps with the existing
`StepWriter` (`educational.c`) and pass its name to
`finish_educational_steps` in `main.py`. To get its own tabs, add an entry to
`JardIN.METHODS` in `jardin-data.js`: a label, a summary, `detect` patterns
and `tabs`, each with step-name patterns.

Step names already understood:

| Step name | Tab |
|---|---|
| `strong_reflections`, `evalues`, `normalization*` | Normalization |
| `patterson*` | Patterson |
| `superposition*`, `single_image*` | Superposition |
| `emap_*`, `tangent*` | Tangent formula (direct methods) |
| `dual_space*`, `trial_*`, `cycle_*` | Dual-space recycling |
| `charge_flip*`, `flip*`, `cycle_*` | Charge flipping |
| `symmetry`, `space_group*`, `origin*` | Symmetry |
| `density_cycle_*` | Density modification |
| `asu_peaks`, `atoms` | Atoms |
| `structure` | Structure |

Use the frames `"Patterson (interatomic vectors)"`, `"P1 image (origin at an
atom)"`, `"P1 solution"` and `"space group"` so that the viewer explains the
coordinates and can move maps between frames. A symmetry step whose `extra`
holds `origin_shift` and `inverted` provides that move.

## Files

| File | Contents |
|---|---|
| `index.html` | the page |
| `style.css` | layout, light and dark themes |
| `jardin-data.js` | loading, gzip, CCP4 parsing, symmetry operations, method detection, tab grouping, frames |
| `jardin-views.js` | section view, 3D view, charts |
| `app.js` | the page logic: tabs, step pages, controls |
| `tests/test.html` | unit tests of `jardin-data.js`; with `?steps=<url>` it also checks every map of a run against `steps.json` |
| `tests/smoke.html` | opens a run (`?run=<url>`) in the real page, visits every tab and step, and reports errors |

The tests run in any browser. To run them headless:

```
msedge --headless --allow-file-access-from-files --virtual-time-budget=60000 --dump-dom "file:///<path>/gui/tests/test.html?steps=file:///<path>/mol_steps/"
```

The result is the text of `<pre id="results">`, which ends in `ALL OK` when
every test passes.
