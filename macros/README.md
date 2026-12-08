# Macro Configuration Guide

This guide explains how the bundled Geant4 macros work and how a new user can
safely customize detector geometry, optical materials, readout layouts, trigger
coincidence, particle sources, and ROOT output tiers.

---

## 1. Included Example Macros

Run batch macros from a working directory (such as `results/`), passing the
macro path and an optional positive integer random seed:

```bash
mkdir -p results && cd results
../build/cherenkov ../macros/example_gun_direct_sipm.mac 12345
```

| Macro | Purpose | Key Settings |
|---|---|---|
| [`example_gun_direct_sipm.mac`](example_gun_direct_sipm.mac) | Quick sanity check / deterministic baseline | 1000 downward 3 GeV `mu-`, 10 cm `Water_Default` core, 3 mm PMMA shell, 24 SiPMs (`3×3 mm`), `fullAll` |
| [`example_direct_sipm.mac`](example_direct_sipm.mac) | Cosmic-ray 24-channel reference (10 cm water) | 2000 CRY muons, 10 cm `Water_Default` + 3 mm PMMA shell, 24 × (`3×3 mm`) SiPMs, `thinAll` |
| [`example_cry_acrylic_5cm_6sipm.mac`](example_cry_acrylic_5cm_6sipm.mac) | Solid acrylic 5 cm cube with 1 SiPM per face | 2000 CRY muons, 5 cm `PMMA_SNO_A`, no outer shell, 6 × (`25×25 mm`) centered SiPMs, `thinAll`, `firstExit` |
| [`example_cry_acrylic_5cm_24sipm_triggered.mac`](example_cry_acrylic_5cm_24sipm_triggered.mac) | Solid acrylic 5 cm cube tiled with 24 SiPMs | 10000 CRY muons, 5 cm `PMMA_SNO_A`, 4 × (`25×25 mm`) per face (0 mm gap), `triggered`, `firstExit` |
| [`example_concentrator_input.mac`](example_concentrator_input.mac) | Asymmetric layout + concentrator aperture phase space | `ConcentratorInput` mode, 3×3 on `±X`, auto-fill on `±Z`, `±Y` disabled, `phaseSpace` incident output |
| [`init_vis.mac`](init_vis.mac), [`vis.mac`](vis.mac) | Interactive OpenGL/Qt event display | Loaded automatically when `./cherenkov` starts with no arguments |

### Visualization Quick Start

From `build/` (so `./cherenkov` finds symlinked `init_vis.mac` and `vis.mac`):

```bash
cd build
./cherenkov
```

Qt builds using ToolsSG default to `TSGQtZB` (override with
`G4VIS_DEFAULT_DRIVER`). Inside the Geant4 UI prompt you can fire a single muon
and inspect optical tracks:

```text
/generator/mode Gun
/generator/particle mu-
/generator/energy 3 GeV
/generator/position 0 0 0 mm
/generator/direction 0 -1 0
/generator/useAutoY true
/run/beamOn 1
```

To expose the thin Tyvek cutout edges in the viewer, temporarily hide readout
boxes with `/vis/geometry/set/visibility SensorBox 0 false` and
`/vis/geometry/set/visibility CouplingBox 0 false`.

---

## 2. Mandatory Command Order & Unit Rules

Geant4 multi-threaded runs (`G4MTRunManager`) share detector geometry across
worker threads. Keep commands in this exact order:

1. **Before `/run/initialize`:**
   - `/run/numberOfThreads` (defaults to `2` in `cherenkov.cc`)
   - All `/detector/*`, `/readout/*`, and `/process/optical/*` commands
   - Optional optical dataset overrides (`/detector/waterRayleighFile`, `/detector/pmmaAbsFile`, `/detector/couplingFile`)
   - You can also set `/trigger/*` and `/output/*` here (or while Idle between `/run/beamOn` calls).
2. **`/run/initialize`** — validates geometry, checks overlaps, and constructs the physical volumes.
3. **After `/run/initialize`:**
   - Source setup (`/generator/*`, `/CRY/*`)
   - `/run/printProgress` and `/run/beamOn N`

> [!IMPORTANT]
> **Units convention:**
> - `/detector/*` and `/generator/position` take **explicit Geant4 units** (`mm`, `cm`, `MeV`, `GeV`, `ns`). All box sizes (`coreSize`, `scintSize`, `readoutSize`, `couplingSize`, `tyvekHoleSize`) are **full dimensions** (width × height × thickness), not half-sizes.
> - `/readout/uniformGrid`, `/readout/planeGrid`, and `/readout/planeAuto` take **bare numeric values in millimeters** (no `mm` suffix).
> - `/generator/direction` and `/generator/polarization` are dimensionless non-zero 3-vectors.

---

## 3. Step-by-Step Configuration Reference

### 3.1 Radiator Core & Optional Outer Shell

The detector is centered at `(0, 0, 0)`. The central radiator is `Core`,
optionally wrapped on all six sides by `OuterShell`.

| Command | Default | Accepted values / Notes |
|---|---|---|
| `/detector/coreProfile` | `Water_Default` | `Water_Default` or `PMMA_SNO_A`. Authoritative material + optical datasets + provenance. |
| `/detector/coreMaterial` | `Water` | Legacy alias: `Water` $\rightarrow$ `Water_Default`, `Acrylic` or `PMMA` $\rightarrow$ `PMMA_SNO_A`. |
| `/detector/coreSize` | `100 100 100 mm` | Full `(X, Y, Z)` dimensions of `Core` (`> 0`). |
| `/detector/useOuterShell` | `true` | `true` or `false`. (Legacy alias: `/detector/useAcrylicShell`). |
| `/detector/outerShellProfile` | `PMMA_SNO_A` | Curated shell profile (`PMMA_SNO_A`). |
| `/detector/outerShellThickness` | `3 mm` | Radial thickness (`>= 0`; must be `> 0` if `useOuterShell` is `true`). (Legacy alias: `/detector/setAcrylicThickness`). |

*Example — solid 5 cm acrylic cube without an outer shell:*
```text
/detector/coreProfile PMMA_SNO_A
/detector/coreSize 50 50 50 mm
/detector/useOuterShell false
/detector/outerShellThickness 0 mm
```

---

### 3.2 Reflector (Tyvek) & Optical Coupling Stack

Outside the radiator (`Core`, or `OuterShell` if enabled), each active readout
pad consists of a `CouplingBox` (`PDMS_Generic`) directly against the radiator
wall and a `SensorBox` (`G4_Si` or `G4_AIR`) stacked outside it along the face
outward normal.

| Command | Default | Accepted values / Notes |
|---|---|---|
| `/detector/tyvekPosition` | `Inside` | `Inside`: placed just inside `Core` walls (with `1 um` clearance).<br>`Outside`: placed outside `OuterShell` (or outside `Core` if `useOuterShell false`). |
| `/detector/setTyvekThickness` | `0.1 mm` | `0 mm` disables the main Tyvek sheet. In `Inside` mode, must be `> 1 um` and smaller than every core half-dimension. |
| `/detector/tyvekHoleSize` | `25 25 0.1 mm` | X/Y cut the readout aperture in the Tyvek sheet (Z is ignored by geometry). Must satisfy `holeSize >= max(readoutSize, couplingSize)` in X and Y whenever `tyvekThickness > 0`. |
| `/detector/couplingProfile` | `PDMS_Generic` | Curated coupling profile (`PDMS_Generic`). |
| `/detector/couplingSize` | `25 25 1 mm` | `(U, V, thickness)` of each optical coupling pad. |
| `/detector/wrapCouplingSides` | `false` | `true` builds a Tyvek-surface collar (`CouplingWrap`, `VolumeID=8`) around exposed coupling pad side walls (prevents `Coupling -> World` side leakage when `couplingSize.z > tyvekThickness` or `tyvekHoleSize > couplingSize`). Inside an `Outside` Tyvek sheet, the lower collar foot is clamped **per axis `(U, V)`** to `min(couplingWrapThickness, 0.5 * (tyvekHoleSize - couplingSize))` (`0` on any zero-margin axis so `4×3` or `3×4` holes never intrude into `Tyvek`). |
| `/detector/couplingWrapThickness` | `0 mm` | Side-collar thickness when `/detector/wrapCouplingSides true`. `0 mm` reuses `tyvekThickness` (or `0.1 mm` if sheet Tyvek is `0`). |
| `/detector/readoutSize` | `25 25 1 mm` | `(U, V, thickness)` of each sensor/aperture volume. (Legacy alias: `/detector/sipmSize`). |
| `/detector/sensorMode` | `DirectSiPM` | `DirectSiPM` (`SiPM`): `G4_Si` + wavelength PDE (`SiPM_PDE.txt`) + `DetectedSignal` output.<br>`ConcentratorInput`: `G4_AIR` aperture with `EFFICIENCY=0` (ideal entrance phase space only). |

> [!TIP]
> When `tyvekPosition Outside` is used with a `0.2 mm` Tyvek foil and `1.0 mm`
> PDMS coupling pad, `0.8 mm` of the PDMS side wall is exposed to World air if
> `wrapCouplingSides` is `false`. Set `/detector/wrapCouplingSides true` whenever
> modeling potted/taped SiPM housings to prevent lateral edge escapes. If the
> Tyvek cutout is oversized along only one axis (for example `tyvekHoleSize 4 3 0.1 mm`
> or `3 4 0.1 mm` with `couplingSize 3 3 1 mm`), the lower collar automatically
> fills only the axis with positive clearance and leaves the zero-margin wall
> bounded directly by the main `Tyvek` sheet. The sheet contains only the solid
> material left after cutting the apertures. If the apertures consume the entire
> sheet, the geometry omits its physical volume.

---

### 3.3 Readout Layouts Across the Six Faces

Readout faces are identified by name (`FaceID` `0..5`):

| Face | `FaceID` | Outward Normal | Local `U` Axis | Local `V` Axis | Valid extents |
|---|---:|---|---|---|---|
| `+X` / `-X` | `0` / `1` | `+X` / `-X` | `-Z` / `+Z` | `+Y` / `+Y` | `CoreZ × CoreY` |
| `+Z` / `-Z` | `2` / `3` | `+Z` / `-Z` | `+X` / `-X` | `+Y` / `+Y` | `CoreX × CoreY` |
| `+Y` / `-Y` | `4` / `5` | `+Y` / `-Y` | `+X` / `+X` | `-Z` / `+Z` | `CoreX × CoreZ` |

Three commands configure channels (last command wins for each affected face):

1. **Same fixed grid on all 6 faces:**
   ```text
   /readout/uniformGrid nU nV pitchU_mm pitchV_mm
   ```
   - `nU = 0` or `nV = 0` disables all faces (`ChannelCount = 0`).
   - Centers are placed symmetrically at `(i - 0.5*(n - 1)) * pitch`.
   - Validation requires `pitch >= footprint` (when `n > 1`) and full footprint inside the Core face (`[-halfU, +halfU] × [-halfV, +halfV]`).
   - Note: `(readout, coupling, tyvekHole)` footprint uses the **Core face** extent (even when `OuterShell` is active) so apertures never spill across shell corners.

2. **Per-face fixed grid with optional offset:**
   ```text
   /readout/planeGrid <face> <enabled> nU nV pitchU_mm pitchV_mm offsetU_mm offsetV_mm
   ```
   Example (3×3 sensors on `+X`, bottom face `-Y` disabled):
   ```text
   /readout/planeGrid +X true 3 3 15 15 0 0
   /readout/planeGrid -Y false 0 0 10 10 0 0
   ```

3. **Per-face automatic fill (maximizes grid count within margins):**
   ```text
   /readout/planeAuto <face> <enabled> gapU_mm gapV_mm marginU_mm marginV_mm
   ```
   Example (fill `+Z` keeping 2 mm edge margins and 2 mm inter-pad gaps):
   ```text
   /readout/planeAuto +Z true 2 2 2 2
   ```

---

### 3.4 Trigger Scintillator Paddles & `scintGapMode`

Two plastic scintillator paddles (`G4_PLASTIC_SC_VINYLTOLUENE`) sit symmetrically
at `+scintY` (`ScintTop`) and `-scintY` (`ScintBottom`) in World air.

| Command | Default | Notes |
|---|---|---|
| `/detector/scintSize` | `110 10 110 mm` | Full `(X, Y, Z)` of each paddle. |
| `/detector/scintGap` | `15 mm` | Distance between the reference plane (`scintGapMode`) and the **inner** face of each paddle. |
| `/detector/scintGapMode` | `fixedRadiatorGap` | Reference plane used to compute `scintY`:<br>• `fixedRadiatorGap` **(default):** from `Core + OuterShell` (`hy + tShell`). **Invariant** when changing `couplingSize.z`, `readoutSize.z`, `tyvekThickness`, or enabling `+Y/-Y` readout.<br>• `fixedCoreGap`: from `Core` (`hy`) regardless of `OuterShell`.<br>• `autoEnvelope`: outside whichever layers are actually built on `+Y/-Y`.<br>• `stackEnvelope`: v1 compatibility formula (`max(hy + tShell + tGel + tSensor, tyvekTop)`). |
| `/detector/sourceDistance` | `20 mm` | Height of auto-Y particle gun / CRY source plane **above the outer top surface** of `ScintTop`. |
| `/trigger/scintThreshold` | `0 MeV` | Minimum pulse energy deposit required on each paddle (`ScintTop` AND `ScintBottom`). |
| `/trigger/integrationWindow` | `100 ns` | Deposits on a paddle within `integrationWindow` of the pulse start are summed into one pulse. |
| `/trigger/coincidenceWindow` | `100 ns` | Max allowed `|TimeTop - TimeBottom|` between qualifying top and bottom pulses. |

> [!CAUTION]
> In `fixedRadiatorGap` or `fixedCoreGap`, if you reduce `/detector/scintGap` below
> the vertical stack thickness on `+Y/-Y`, `ValidateConfiguration()` aborts with
> `ScintillatorOverlap`. Either increase `scintGap` or switch to
> `/detector/scintGapMode autoEnvelope`.

---

### 3.5 Particle Generators (`Gun` vs `CRY`)

#### Option A — Deterministic Single Particle (`/generator/mode Gun`)

```text
/generator/mode Gun
/generator/particle mu-
/generator/energy 3 GeV
/generator/position 0 0 0 mm
/generator/direction 0 -1 0
/generator/time 0 ns
/generator/useAutoY true          # overrides Y to sit sourceDistance above ScintTop
```
Notes:
- Calling `/generator/position` automatically sets `useAutoY = false`; place `/generator/useAutoY true` **after** `/generator/position` if you only want to specify `(X, Z)` and auto-compute `Y`.
- For `opticalphoton`, also set `/generator/polarization` (non-zero 3-vector; projected perpendicular to direction automatically).

#### Option B — Cosmic-Ray Shower Generator (`/generator/mode CRY`)

Either pass space-separated setup via `/CRY/input ...` followed by `/CRY/update` (or load a setup file via `/CRY/file <path>`):

```text
/generator/mode CRY
/CRY/timeMode relative            # relative (default: t0 = earliest shower particle), absolute, or zero
/CRY/axisMode legacySwap          # legacySwap (default: (x,y)->(X,+Z)) or rightHanded ((x,y)->(X,-Z), det=+1)
/CRY/input returnGammas 0
/CRY/input returnElectrons 0
/CRY/input returnNeutrons 0
/CRY/input returnProtons 0
/CRY/input returnPions 0
/CRY/input returnMuons 1
/CRY/input date 6-18-2026
/CRY/input latitude 4.63
/CRY/input altitude 0
/CRY/input subboxLength 0.15
/CRY/update
```

> [!WARNING]
> Ensure the CRY `subboxLength` plane (`m` in CRY, e.g. `0.15` = 15 cm × 15 cm)
> fits well inside the Geant4 `World` box; any generated primary outside `World`
> cleanly aborts the run (`PrimaryOutsideWorld`).

---

### 3.6 Optical Physics & Dataset Overrides (Before `/run/initialize`)

Enabled optical processes by default (`cherenkov.cc`):
- `Cerenkov`, `OpAbsorption`, `OpRayleigh`, `OpBoundary`: **true**
- `Scintillation`, `OpMieHG`, `OpWLS`, `OpWLS2`: **false**

Toggle any process before `/run/initialize`:
```text
/process/optical/processActivation OpRayleigh false
```

Expert optical table overrides (for systematic studies; recorded in `RunConfig` & `OpticalDataFingerprint_FNV1a64`):
- `/detector/waterRayleighFile <basename_in_data>`
- `/detector/pmmaAbsFile <basename_in_data>`
- `/detector/couplingFile <path_to_rindex_table>`

---

### 3.7 ROOT Output Controls (`/output/*`)

| Command | Default | Options & Tradeoffs |
|---|---|---|
| `/output/fileName` | `output_cerenkov` | Base prefix; writes `<fileName>_run<RunID>.root`. **Parent folder must already exist.** |
| `/output/eventMode` | `thinAll` | `thinAll`: `TriggerEvent`, `ScintDeposit`, `PrimaryTruth` for all events; detailed `Track`/`Photon`/`SensorIncident`/`DetectedSignal` only for triggered events.<br>`triggered`: writes thin & detailed rows only for triggered events (`RunStatistics` still keeps total generated denominator).<br>`fullAll`: full details for every generated event (diagnostic/small runs). |
| `/output/coreBoundaryMode` | `off` | `off` or `firstExit` (populates `CoreBoundaryCrossing` with each photon's first successful transmission out of `Core`). |
| `/output/coreBoundaryDetail` | `basic` | `basic` (position, UV, direction, time, wavelength) or `phaseSpace` (adds polarization). |
| `/output/incidentDetail` | `auto` | `auto` selects `minimal` in `DirectSiPM` and `phaseSpace` in `ConcentratorInput`. Can force `minimal` or `phaseSpace`. |
| `/output/photonBirthDetail` | `basic` | `basic` or `full` (adds `BirthX/Y/Z_mm` and `BirthDirX/Y/Z`). |
| `/output/boundaryDebug` | `false` | `true` populates `BoundaryDebug` (every optical boundary step + `FirstRayleighScatter`). **Very large files — use only for small debug runs (1–100 events).** |
| `/output/maxOpticalBounces` | `0` | `0` disables cut; `> 0` kills trapped optical photons after N reflections (`EndReason = 4`). |
| `/output/compressionLevel` | `6` | ROOT compression `0..9`. |

---

## 4. Common Beginner Mistakes & Fixes

| Error / Symptom | Cause | Fix |
|---|---|---|
| `Set geometry/readout commands before /run/initialize` | Geometry/readout/dataset override placed after `/run/initialize` in MT mode | Move all `/detector/*` and `/readout/*` lines above `/run/initialize`. |
| `ROOT output directory is missing` | `/output/fileName out/run` used when folder `out/` does not exist | Create the directory first (`mkdir -p out`). |
| `TyvekHoleTooSmall` | `tyvekHoleSize` X/Y smaller than `readoutSize` or `couplingSize` when `tyvekThickness > 0` | Set `tyvekHoleSize >= max(readoutSize, couplingSize)` in X and Y. |
| `GridOutsideFace` / `OverlappingGrid` | `(n-1)*pitch + footprint + 2*|offset| > CoreFaceSize` or `pitch < footprint` | Shrink sensor/hole footprint, reduce `nU/nV` or `pitch`, or use `/readout/planeAuto`. |
| `ScintillatorOverlap` | `scintGap` too small for `fixedRadiatorGap`/`fixedCoreGap` stack | Increase `/detector/scintGap` or use `/detector/scintGapMode autoEnvelope`. |
| `Unknown optical dataset` / file open failure | `/detector/pmmaAbsFile` or `waterRayleighFile` given with a path containing `/` | Pass **only the filename** inside `data/` (use `/detector/couplingFile` for an external RINDEX path). |

See [`SCHEMA.md`](../SCHEMA.md) and [`README_TREE_INFO.md`](../README_TREE_INFO.md) for the exact ROOT branch structure and join keys.
