# Cherenkov Detector Simulation with Geant4 V2

V2 simulates Cherenkov photon production, optical transport, and detector
readout in a rectangular radiator. The radiator (`Core`) can be water or
polymethyl methacrylate (PMMA). Photons can pass through an optional outer
shell, reflect from Tyvek, and reach readout elements through optical coupling
pads on any of the six faces. Two scintillator paddles provide the trigger.
The primary source can be a particle gun or the CRY 1.7 cosmic-ray shower generator.

| Document | Contents |
|---|---|
| [Macro guide](macros/README.md) | Detector geometry, materials, readout, trigger, source, and ROOT output settings |
| [Analysis guide](analysis/README.md) | ROOT input, reconstruction methods, plot definitions, reference results, and per-event normalization |
| [ROOT schema](SCHEMA.md) and [branch reference](README_TREE_INFO.md) | Tree definitions, branch names, units, and keys for joining records |

## Repository layout

| Path | Contents |
|---|---|
| `src/` | Detector construction, primary generation, optical tracking, trigger, and ROOT output |
| `include/` | C++ declarations and simulation configuration |
| `data/` | Refractive-index, absorption, scattering, Tyvek reflectance, and SiPM PDE tables |
| `macros/` | Examples for particle-gun and CRY runs, geometry, triggers, and output modes |
| `analysis/` | CERN ROOT macro. The separate analysis workspace also contains Python reporting tools |
| `third_party/` | Optional location for a local CRY 1.7 archive for offline builds |

## Model scope and assumptions

- One SiPM detection represents one photon accepted according to the photon
  detection efficiency (PDE). The model omits dark counts, optical crosstalk,
  afterpulsing, gain fluctuations, and electronic timing jitter.
- The reflected component of Tyvek scattering is Lambertian. The reflection
  probability depends on wavelength. The air gap for an Outside Tyvek sheet
  defaults to 0 mm. For example, `/detector/tyvekAirGap 0.1 mm` adds a 0.1 mm
  air layer between the radiator or outer shell and that sheet.
- A 25 × 25 mm readout element in the PMMA examples is an effective
  photosensitive area. It uses the typical PDE curve of the 3 × 3 mm
  Hamamatsu S13360-3050CS. The modeled area is continuous, so gaps between
  chips in a tiled assembly are omitted.
- The PMMA SNO UVT Sample A absorption data were measured from 300 to
  500 nm. The transport table spans 200–900 nm using modeled values
  outside the measured range.
- The default polydimethylsiloxane (PDMS) optical grease profile assumes
  a bulk absorption length of 10 m. A material-specific measurement is
  needed to characterize the absorption of a particular grease.

## Detector configuration

**Readout.** `DirectSiPM` records arrival attempts at the readout entrance and
successful SiPM detections separately. `ConcentratorInput` represents an optical
aperture and can record the position, direction, and polarization of photons at
its entrance. Readout layouts can vary by face. The run configuration and
channel geometry are stored in `RunConfig` and `ChannelMap`.

**Optical properties.** Separate material profiles specify the radiator, outer
shell, optical coupling, and surfaces. The optical data fingerprint identifies
the tables used by the simulation and lets the analysis check that it is using
the same files before comparing results with theoretical expectations.

**Trigger paddle placement.** The default `fixedRadiatorGap` fixes the
radiator-to-paddle separation. For valid geometries, the paddle and
automatically positioned source stay fixed when the optical coupling,
Tyvek, or readout thickness changes. Use `stackEnvelope` to place the paddles
relative to the envelope of the assembled detector, as in the V1 geometry.
The macro guide also describes `fixedCoreGap` and `autoEnvelope`.

**Tyvek around the coupling pads.** The main Tyvek sheet and the optional
coupling side-wall reflectors can be configured separately. When an opening
in the Outside sheet is larger than the pad, the part of the reflector
inside that opening is limited by the available clearance along each local
axis. For example, a 4 × 3 mm opening around a 3 × 3 mm pad has clearance
along one axis only. Use `/detector/wrapCouplingSides false` to omit the
side-wall reflectors when reproducing the V1 reference geometry.

**CRY axes and ROOT metadata.** `legacySwap` preserves the historical
axis convention. `rightHanded` uses a right-handed coordinate transform.
The `general-v1.12` schema retains the existing `RunConfig` column order
and records the CRY axis convention, paddle spacing, coupling side-wall
reflectors, trigger pulse-time convention, Outside Tyvek air gap, and
World half-sizes.

## Quickstart

Run these commands from the repository root. The build requires a C++17
compiler, CMake 3.22 or later, GNU Make, and Geant4. Use a multithreaded
Geant4 build for runs with multiple workers. Interactive visualization
requires the corresponding drivers in the Geant4 installation.

### 1. Set up Geant4 and build

Replace `/path/to/geant4.sh` with the path from your Geant4 installation.

```bash
source /path/to/geant4.sh
cmake -S . -B build
cmake --build build -j4
```

- Set `-DGeant4_DIR=...` if CMake cannot locate Geant4.
- Set `-DWITH_GEANT4_UIVIS=OFF` for a batch-only build.
- For an offline build, place the CRY archive at `third_party/cry_v1.7.tar.gz`
  or point `-DCRY_LOCAL_ARCHIVE=...` or `-DCRY_SOURCE_DIR=...` to a local copy.
- Reconfigure CMake after changing commits so the next build records the
  correct revision in `RunConfig`.

### 2. Simulate 50 muon events

Use a fresh output directory for each run. The commands below copy the
particle-gun configuration with a reduced event count. The final argument is
the random seed. If omitted, the application generates a seed and records
it in `RunConfig`.

```bash
mkdir -p results
run=$(mktemp -d results/gun_example.XXXXXX)
sed 's|^/run/beamOn 1000$|/run/beamOn 50|' \
    macros/example_gun_direct_sipm.mac > "$run/run.mac"
(cd "$run" && ../../build/cherenkov run.mac 12345 > simulation.log 2>&1)
```

For run 0, `/output/fileName` in this macro produces
`$run/example_gun_direct_sipm_run0.root`.

### 3. Generate a PDF report

Keep the `run` variable from step 2. The CERN ROOT macro in this checkout
can generate a PDF in the run directory. This example selects both muon
charge signs and passes the optical data path explicitly.

```bash
(cd "$run" && root -l -b -q \
    '../../analysis/analyze_general.C("example_gun_direct_sipm_run0.root",13,true,"primaryEmitter","../../data")')
```

Open `$run/report_example_gun_direct_sipm_run0_PDG13_primaryEmitter.pdf`.

If your analysis workspace includes `analysis/analyze_detector.py`, you can
also generate the Python report. It requires Python 3.10 or later, NumPy,
Matplotlib, and Uproot 5 or later. Reuse an existing environment if these
packages are already installed.

```bash
python3 -m venv build/analysis_env
build/analysis_env/bin/python -m pip install numpy matplotlib 'uproot>=5'
build/analysis_env/bin/python analysis/analyze_detector.py \
    "$run/example_gun_direct_sipm_run0.root" --data-dir data -o "$run/report"
```

Open `$run/report/report.pdf`. The analyzer checks the optical data fingerprint
before using the supplied tables for theoretical comparisons. The optional
`--audit` requires PyROOT. Load the CERN ROOT environment and verify that the
same Python interpreter can run `import ROOT`.

## Run with the CRY source

Use `macros/example_cry_acrylic_5cm_24sipm_triggered.mac` for the 50 mm PMMA
radiator and 24 readout channels. Enable `firstExit` to record photons that
first transmit out of the Core. Use `thinAll` to retain summary information
for events that fail the trigger. [Macro guide](macros/README.md)

### Reproduce the V1 geometry in a 100,000-event CRY run

The reference macro uses a 50 × 50 × 50 mm PMMA radiator, 24 effective
25 × 25 mm SiPM areas, 1 mm of PDMS optical grease, and a 0.2 mm Outside
Tyvek sheet. It disables the reflectors around the coupling pads.
`stackEnvelope` places the source at an automatic Y coordinate of
71.5 mm. The reference run used 12 workers, the `legacySwap` CRY axis
convention, seed 725100, `triggered` event output, and `firstExit`.

```bash
mkdir -p results
run=$(mktemp -d results/cry24_v1_geometry.XXXXXX)
cp macros/example_cry_acrylic_5cm_24sipm_v1_geometry_100k.mac "$run/run.mac"
(cd "$run" && ../../build/cherenkov run.mac 725100 > simulation.log 2>&1)
```

The reference macro writes
`cry_acrylic_5cm_24sipm_v1_geometry_100k_run0.root` for run 0. The standard V2
CRY macro writes `cry_acrylic_5cm_24sipm_triggered_run0.root`.

To reproduce the historical optical input as well as the geometry, use the
data from V1 commit `57561e6`. The historical reference run used a separate
build with optical data fingerprint `47eb185ffc4c509c`. For comparisons,
also check the random seed, worker count, CRY axis convention, trigger
settings, and build revision recorded in ROOT. These settings can affect
which events pass the trigger and the photon counts in each event.

## Analyze an existing run

Keep the original `*_runN.root` file for event-level reanalysis. Derived
PDFs, CSVs, JSON summaries, and ROOT histograms serve different analysis
and plotting tasks. The analysis guide explains the source trees,
denominators, plots, and the campaign with 5,011 triggered events.
[Analysis guide](analysis/README.md)
