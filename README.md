# Cerenkov

Cerenkov is a Geant4 simulation of Cherenkov light in a box detector. The
examples use a water radiator, optional PMMA shell, PDMS coupling, Tyvek
reflector, SiPM readout and a two-paddle energy-deposit trigger. You can use a
particle gun or the CRY cosmic-ray generator.

## Build

You need a C++17 compiler, CMake 3.22 or newer, GNU Make and Geant4 with its
physics datasets. Use Geant4 with multithreading for the worker counts in the
examples. ROOT is used to inspect the output. CMake downloads the CRY 1.7
source archive and Geant4 writes the ROOT file.

From the repository root:

```bash
cmake -S . -B build
cmake --build build -j4
```

If CMake cannot find Geant4, provide its config directory with
`-DGeant4_DIR=/path/to/lib/cmake/Geant4`. For a Geant4 installation without
visualization drivers, configure with `-DWITH_GEANT4_UIVIS=OFF` and use the
batch examples. Rerun the configure step after changing Git revisions to
refresh the Git metadata embedded in the executable.

## Run an example

```bash
mkdir -p results
cd results
../build/cherenkov ../macros/example_gun_direct_sipm.mac 12345
../build/cherenkov ../macros/example_direct_sipm.mac 12345
```

The first example shoots ten 3 GeV negative muons downward and writes
`example_gun_direct_sipm_run0.root`. Start here to check your installation.
The second runs 2,000 CRY events with muons only. It uses 24 SiPMs across six
faces, with 25 mm spacing between neighboring sensor centers on each face.
It writes `example_cosmic_24sipm_run0.root`. The last argument sets the random
seed. Output paths are relative to the directory where you run the executable.
Use a fresh directory to keep earlier output with the same name.

## Read the ROOT file

From `results/`:

```bash
root -l example_gun_direct_sipm_run0.root
```

At the ROOT prompt:

```cpp
TriggerEvent->Scan("EventID:TriggerPassed:NOpticalTracks:NIncident:NDetected", "", "", 10)
Photon->Print()
SensorIncident->Print()
DetectedSignal->Print()
```

| Tree | What a row means |
|---|---|
| `TriggerEvent` | Event-level trigger decision and optical counts. In `thinAll`, use it to see both accepted and rejected events. |
| `Photon` | A tracked optical photon with birth, path and endpoint information. |
| `CoreBoundaryCrossing` | Optional first successful exit of each photon from the radiator. Enable it with `/output/coreBoundaryMode firstExit`. |
| `SensorIncident` | An arrival at a readout entrance before applying the SiPM response. |
| `DetectedSignal` | A recorded optical detection after applying the configured SiPM PDE in `DirectSiPM` mode. |

Join photon rows by `(RunID, EventID, PhotonID)`, and use `ChannelMap` to
interpret the channel ID. The cosmic example uses `thinAll`, which writes
detailed rows for accepted events. Use `fullAll` if you need detailed rows
from rejected events too. `RunConfig` records the configuration, dataset
fingerprint, Git commit, branch and dirty flag as captured at CMake configure
time. See the [macro guide](macros/README.md), the [schema](SCHEMA.md) and
the [tree reference](README_TREE_INFO.md).

The sensor model uses an effective wavelength-dependent PDE and the
trigger uses energy deposits with configurable integration and coincidence
windows. Comparison with hardware requires measured sensor response,
reflector and coupling properties, and trigger calibration.
