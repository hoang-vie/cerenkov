# Cerenkov (v2)

`Cerenkov` is a configurable Geant4 simulation of Cherenkov photon generation,
optical transport, and readout response in a box detector. It supports a water
or PMMA radiator (`Core`), an optional outer shell (`OuterShell`), optical
coupling pads (`Coupling`), diffuse Tyvek reflectors (`Tyvek` and optional
coupling side-wall collars `CouplingWrap`), six independent readout faces
(`DirectSiPM` or `ConcentratorInput`), and a two-paddle energy-deposit trigger,
with either a deterministic particle gun or the CRY 1.7 cosmic-ray shower
generator.

## Key Improvements in v2

- **Modular optical & material management:** Separated material tables,
  curated `MaterialProfile` capability checks, and deterministic FNV-1a-64
  provenance fingerprinting into `OpticalDataManager`, unified photon energy
  conversion via exact `h_Planck * c_light` (`OpticalUnits.hh`), and eliminated
  duplicate runtime dataset-override code paths.
- **Decoupled trigger/gun spacing (`/detector/scintGapMode`):** Defaults to
  `fixedRadiatorGap`, keeping trigger paddle and auto-Y source coordinates
  strictly invariant when sweeping `CouplingZ`, `ReadoutZ`, `TyvekThickness`,
  or vertical readout planes, while enforcing overlap safety in
  `ValidateConfiguration()`. Legacy `stackEnvelope`, `fixedCoreGap`, and
  `autoEnvelope` modes remain selectable via macro.
- **Optional coupling side-wall reflector (`/detector/wrapCouplingSides`):**
  Constructs Tyvek-surface collars around exposed coupling pad walls
  (`VolumeID = 8`, `CouplingWrap`) to suppress edge light leaks into `World`.
  Above the sheet (or across the full coupling thickness for `Inside` Tyvek /
  `tyvekThickness = 0`), the upper collar uses `couplingWrapThickness`; inside
  an oversized `Outside` Tyvek cutout (`tyvekHoleSize > couplingSize`), the
  lower collar foot is clamped independently along local `(U, V)` to
  `min(couplingWrapThickness, 0.5 * (tyvekHoleSize - couplingSize))` and drops
  to `0` on any zero-margin axis (e.g. `4×3 mm` or `3×4 mm` cutouts around
  `3×3 mm` coupling pads) so the collar never intrudes into `Tyvek`. Compatible
  with tiled zero-gap arrays, spaced or anisotropic grids, `Inside` Tyvek, and
  sheet-free setups.
- **Multithreaded CRY safety & axis control:** Replaced CRY 1.7's non-thread-safe
  `CRYParticle::PDGid()` lookup with stateless `ResolveCryPdg()`, added null
  guards on `RNGWrapper`, and exposed `/CRY/axisMode` (`legacySwap` default or
  proper right-handed `rightHanded`).
- **Offline build support & additive schema (`general-v1.11`):** `CMakeLists.txt`
  accepts `-DCRY_LOCAL_ARCHIVE=...` or `-DCRY_SOURCE_DIR=...` (auto-detecting
  `third_party/cry_v1.7.tar.gz` if present) and appends columns `160..163`
  to `RunConfig` while keeping columns `0..159` (`general-v1.6`–`v1.10`)
  backward-compatible.

## Repository Layout

- [cherenkov.cc](cherenkov.cc), [CMakeLists.txt](CMakeLists.txt): application entry point (`FTFP_BERT` + `G4EmStandardPhysics_option4` + `G4OpticalPhysics`) and build configuration.
- `include/`, `src/`: modular Geant4 detector construction, optical material registry, generators, stepping/tracking/event/run actions, trigger decision, and ROOT ntuple writer.
- `data/`: versioned optical property tables (RINDEX, ABSLENGTH, RAYLEIGH, Tyvek reflectivity, SiPM PDE) and provenance notes.
- `macros/`: batch and visualization macros plus the detailed configuration guide in [macros/README.md](macros/README.md).
- [SCHEMA.md](SCHEMA.md), [README_TREE_INFO.md](README_TREE_INFO.md): complete `general-v1.11` ROOT schema, tree join rules, and column reference.
- [analysis/analyze_general.C](analysis/analyze_general.C): standalone CERN ROOT C++ quick-look analysis macro.

## Build

Requirements: a C++17 compiler, CMake 3.22 or newer, GNU Make, and Geant4
(multithreaded build recommended for parallel workers; optional visualization
drivers for interactive sessions). ROOT is recommended to inspect output trees.

From the repository root:

```bash
cmake -S . -B build
cmake --build build -j4
```

Helpful CMake options:

- `-DGeant4_DIR=/path/to/lib/cmake/Geant4` if Geant4 is not automatically discovered.
- `-DWITH_GEANT4_UIVIS=OFF` for headless cluster builds without OpenGL/Qt drivers.
- `-DCRY_LOCAL_ARCHIVE=/path/to/cry_v1.7.tar.gz` or `-DCRY_SOURCE_DIR=/path/to/CRY-1.7` for offline builds without network access to LLNL.
- Re-run `cmake -S . -B build` after creating a new Git commit so `BuildInfo.hh` updates `RunConfig.GitCommit` and `GitDirty`.

## Run an Example

Run inside a dedicated output directory so ROOT files from different runs do not overwrite one another:

```bash
mkdir -p results_test
cd results_test
../build/cherenkov ../macros/example_gun_direct_sipm.mac 12345
```

Or run the cosmic CRY examples:

```bash
../build/cherenkov ../macros/example_direct_sipm.mac 12345
../build/cherenkov ../macros/example_cry_acrylic_5cm_24sipm_triggered.mac 12345
```

The second command-line argument sets the random seed (if omitted, a seed is
generated automatically and recorded in `RunConfig.RNGSeed`). Output filenames
specified by `/output/fileName` are relative to the current working directory;
make sure any parent directory exists beforehand.

To learn how to customize geometry, materials, readout layouts, trigger windows,
and generators, see the step-by-step [Macro Configuration Guide](macros/README.md).

## Inspect the ROOT Output

Open the output file with CERN ROOT:

```bash
root -l results_test/example_gun_direct_sipm_run0.root
```

At the ROOT prompt:

```cpp
RunConfig->Scan("SchemaVersion:CoreProfile:ScintGapMode:WrapCouplingSides:ChannelCount")
TriggerEvent->Scan("EventID:TriggerPassed:NOpticalTracks:NIncident:NDetected", "", "", 10)
Photon->Print()
SensorIncident->Print()
DetectedSignal->Print()
```

Or generate summary diagnostic plots with the included ROOT macro (run from a
directory where `../data` resolves to `data/`, or pass `dataDir` explicitly):

```bash
cd results_test
root -l -b -q '../analysis/analyze_general.C("example_gun_direct_sipm_run0.root", 13, true, "primaryEmitter", "../data")'
```

| Tree | What a row means |
|---|---|
| `RunConfig` | Run configuration, geometry/material/optical provenance, and embedded Git build metadata. |
| `RunStatistics` | Per-worker generated, triggered, detailed event counts, and CRY simulated time (sum rows for totals). |
| `TriggerEvent` | Event-level trigger decision, paddle deposits, and optical summary counts (`thinAll` keeps rejected events). |
| `PrimaryTruth` | Non-optical primary particle kinematics aligned with `TriggerEvent`. |
| `Track` / `TrackVolume` | Non-optical track ancestry, Core entry/exit points, path lengths, `Edep`, and `DeltaKE`. |
| `Photon` | One row per optical photon with birth state, transport counters, flags, and terminal `EndReason`. |
| `CoreBoundaryCrossing` | Optional first optical transmission out of `Core` (`/output/coreBoundaryMode firstExit`). |
| `SensorIncident` | Optical arrivals at readout entrances before PDE selection (phase space for `ConcentratorInput`). |
| `DetectedSignal` | Recorded SiPM detections after wavelength-dependent PDE in `DirectSiPM` mode. |
| `ChannelMap` / `VolumeMap` | Authoritative mapping from `ChannelID` / `VolumeID` to 3D geometry and materials. |

See [SCHEMA.md](SCHEMA.md) and [README_TREE_INFO.md](README_TREE_INFO.md) for the
exact column definitions, join keys (`(RunID, EventID, PhotonID)` / `TrackID`),
and physical caveats (effective flat-efficiency PDE model, absence of electronics
jitter/dark-count digitization, and empirical PMMA absorption band `300–500 nm`).
