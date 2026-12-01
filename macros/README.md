# Macro guide

Use [`example_gun_direct_sipm.mac`](example_gun_direct_sipm.mac) for a quick
installation check with ten 3 GeV muons. Use
[`example_direct_sipm.mac`](example_direct_sipm.mac) for 2,000 cosmic muon
events with 24 SiPMs. [`example_concentrator_input.mac`](example_concentrator_input.mac)
records readout input phase space. `init_vis.mac` and `vis.mac` configure an
interactive session with a visualization-enabled Geant4.

## Command order and units

1. Set the worker count, detector geometry, readout planes, table overrides,
   and Geant4 optical process activation **before** `/run/initialize`.
2. Set trigger and output policy before the first `/run/beamOn`. These can
   also be set while the simulation is idle between runs.
3. After `/run/initialize`, configure the particle source. For CRY, either
   supply `/CRY/input key value` lines followed by `/CRY/update`, or load one
   whitespace-separated configuration with `/CRY/file path`.
4. Use `/run/beamOn N` to transport events. Output is named
   `<fileName>_run<id>.root`. Create the output parent directory first.

In a multithreaded build, `/run/numberOfThreads` defaults to 2 in this
application. `/process/optical/processActivation` takes a process name and
a Boolean. Cerenkov, OpAbsorption, OpRayleigh and OpBoundary are enabled by
default. Scintillation, OpMieHG, OpWLS and OpWLS2 are disabled.

Use explicit units on Geant4 commands that accept them. Detector sizes are
**full** dimensions. The readout layout commands instead take bare millimeter
numbers by design. Gun direction and polarization are dimensionless, nonzero
vectors.

## Geometry and readout

| Option | Units and defaults |
|---|---|
| `/detector/coreProfile`, `/detector/coreSize` | `Water_Default` and 100 × 100 × 100 mm. `PMMA_SNO_A` is also accepted. |
| `/detector/useOuterShell`, `/detector/outerShellProfile`, `/detector/outerShellThickness` | `true`, `PMMA_SNO_A`, 3 mm. |
| `/detector/scintSize`, `/detector/scintGap`, `/detector/sourceDistance` | 110 × 10 × 110 mm, 15 mm gap, 20 mm above the upper paddle for an automatically positioned source. |
| `/detector/readoutSize`, `/detector/couplingSize`, `/detector/couplingProfile` | 25 × 25 × 1 mm for both volumes, `PDMS_Generic`. The examples choose their own dimensions. |
| `/detector/tyvekPosition`, `/detector/setTyvekThickness`, `/detector/tyvekHoleSize` | `Inside`, 0.1 mm, hole footprint 25 × 25 mm by default. The hole must cover the sensor and coupling footprint. Thickness 0 disables Tyvek. |
| `/readout/uniformGrid nU nV pitchU_mm pitchV_mm` | Default 2 × 2 with 50 mm pitches on each of six faces. The cosmic example uses `2 2 25 25`. A zero count disables the grid. |
| `/readout/planeGrid face enabled nU nV pitchU_mm pitchV_mm offsetU_mm offsetV_mm` | Per-face fixed grid, including offsets. Faces include `+X`, `-X`, `+Y`, `-Y`, `+Z`, `-Z`. |
| `/readout/planeAuto face enabled gapU_mm gapV_mm marginU_mm marginV_mm` | Per-face automatic grid, using edge-to-edge gaps and margins. |
| `/detector/sensorMode` | `DirectSiPM` by default. `ConcentratorInput` exports entrance data with detections disabled. |

`Inside` places Tyvek against the inside of the radiator with a small
geometry clearance. `Outside` places it outside the outer shell when the
shell is present, or outside the core otherwise. The Tyvek position changes
which material boundary photons encounter, so keep it fixed when comparing
runs. The hole size's first two components set the footprint. The cutter
depth follows the Tyvek geometry.

Use the packaged optical tables for the examples. Expert overrides belong
before initialization. `/detector/waterRayleighFile` and
`/detector/pmmaAbsFile` take filenames inside `data/`.
`/detector/couplingFile` takes a path to an RINDEX table.

## Source and trigger

- `/generator/mode CRY|Gun` defaults to `CRY`. A CRY configuration must be
  supplied. The cosmic macro explicitly sets the muon selection, date,
  latitude, altitude and subbox length.
- Gun defaults are `mu-`, 3 GeV, direction `0 -1 0`, time 0 ns and auto-Y
  enabled. The position defaults to the origin before applying auto-Y.
  Setting `/generator/position` disables auto-Y. Put
  `/generator/useAutoY true` after the position command to enable it again.
  `/generator/polarization` defaults to `1 0 0` for optical-photon use.
- `/CRY/timeMode relative` is the default and uses the earliest primary in the
  shower as the time origin. `absolute` retains the worker's CRY clock and
  records a double-precision event origin in `TriggerEvent.TimeOrigin_ns`.
  `zero` starts all primaries at time zero.
- `/trigger/scintThreshold` defaults to 0 MeV per paddle.
  `/trigger/integrationWindow` and `/trigger/coincidenceWindow` both default
  to 100 ns. Deposits on each paddle are grouped within the integration
  window from the first deposit of the pulse. A qualifying pulse on each
  paddle must fall within the coincidence window, using its first-deposit time.

## Output and diagnostics

| Option | Default and meaning |
|---|---|
| `/output/eventMode` | `thinAll` writes event summaries for all events and details for triggered events. `triggered` writes only accepted events. `fullAll` writes all event details. |
| `/output/fileName`, `/output/compressionLevel` | `output_cerenkov`, compression level 6. |
| `/output/incidentDetail` | `auto` selects `minimal` in DirectSiPM and `phaseSpace` in ConcentratorInput. |
| `/output/photonBirthDetail` | `basic`. Use `full` to retain photon birth position and direction. |
| `/output/coreBoundaryMode`, `/output/coreBoundaryDetail` | `off` and `basic`. Use `firstExit` and optionally `phaseSpace` to record Core exits. |
| `/output/boundaryDebug`, `/output/maxOpticalBounces` | `false` and 0. Zero means no application bounce cut. Debug output can be large. |

See the [ROOT tree reference](../README_TREE_INFO.md) for field names.
