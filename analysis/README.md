# Cherenkov Detector V2 Analysis Guide

This guide explains which data enter each analysis, how records are combined,
what each output measures, and how to interpret the result. The CERN ROOT
macro `analyze_general.C` is included in the simulation repository. The
Python commands refer to the separate analysis workspace. Files under
`results/` are generated locally by the simulation and analysis.

## Analysis workflow

```mermaid
flowchart TD
    R["Simulation ROOT file"]
    R --> D["analyze_detector.py"]
    R --> C["analyze_sipm_centroid.py"]
    R --> B["analyze_sipm_bottom_check.py"]
    D --> DP["Detector report<br/>report.pdf · CSV · summary.json · histograms.root"]
    C --> CP["Centroid and muon exit maps<br/>PDF · centroid_events.csv · centroid_summary.json"]
    CP -->|"Bottom CSV and JSON"| S["analyze_bottom_centroid_shape.py"]
    R -.->|"Core dimensions from RunConfig"| S
    S --> SP["3D centroid and simulated muon exits<br/>PDF · spatial_bins.csv · summary.json · bottom_centroid.root"]
    B --> BP["All detections and time-gated detections<br/>PDF · centroid_events.csv · centroid_summary.json"]
```

Start with `analyze_detector.py` for the full detector report. Add
`--per-event` for optical yields and spectra averaged over events. Use
`--manifest jobs.tsv` to combine several simulation ROOT files while
retaining the shard identifier in the event tables. Centroid reconstruction
uses `DirectSiPM` detections. The Bottom 3D analysis reads the reconstructed
event table and obtains the Core dimensions from the ROOT input recorded
in that table's metadata.

- [1. Input data and event selection](#1-input-data-and-event-selection)
- [2. Detector analysis methods](#2-detector-analysis-methods)
- [3. Muon position and direction reconstruction](#3-muon-position-and-direction-reconstruction)
- [4. Reading plots and tables](#4-reading-plots-and-tables)
- [5. Reference results](#5-reference-results)
- [6. Reanalysis and verification](#6-reanalysis-and-verification)

## 1. Input data and event selection

### Which file contains the measurement?

The original `*_runN.root` file stores simulation events, tracks, photons,
arrival attempts, and detections at the detail level selected in the run
macro. These records support new selections, new histogram binning, and
event-by-event checks. A derived histogram stores binned counts and cannot
recover the original event associations.

Keep the macro, log, and seed alongside the ROOT file. Read `RunConfig` to
confirm the actual dimensions, materials, modes, channel count, seed,
and executable revision. Identical macro or file names can describe runs
with different optical tables.

The optical tables specify refractive index, bulk absorption length,
reflectance, and SiPM photon detection efficiency (PDE). The analyzer checks
the optical data fingerprint before using those tables for theoretical
comparisons. When the tables cannot be verified, simulation counts remain
available and the corresponding theoretical comparisons are omitted. The
PMMA reference absorption data have a directly measured range of 300–500 nm.
The transport table also includes modeled values outside that range.

| ROOT trees | Record and use |
|---|---|
| `RunConfig`, `RunStatistics` | Run metadata and worker-level statistics. Sum across workers to obtain the generated, triggered, and detailed event counts. |
| `TriggerEvent`, `ScintDeposit`, `PrimaryTruth` | Event summary, individual paddle energy deposits, and primary non-optical particles. These trees describe the trigger decision, Top and Bottom pulse times, and the generated primary population at the available output level. |
| `Track`, `TrackVolume` | Non-optical particle tracks and totals by track and volume. They provide parentage, vertex direction, Core entry and exit points, path length, deposited energy, and kinetic-energy loss. |
| `Photon` | One optical photon track, with origin, wavelength, birth time, emission angle when defined, transport milestones, interaction counts, and terminal outcome. |
| `CoreBoundaryCrossing` | With `firstExit`, the first transmission of a photon out of the Core. The record includes its assigned face, position, post-boundary direction, and time. |
| `SensorIncident` | A photon arrival attempt at a readout entrance, identified by photon and channel. A reflected photon can return and generate another record. |
| `DetectedSignal`, `ChannelEvent` | Individual SiPM detections and event–channel aggregates. These trees provide detection times and two ways to verify the number of detections per channel. |
| `ChannelMap`, `VolumeMap` | Channel centers and dimensions, face assignments, and volume names and materials. |
| `BoundaryDebug` | Optional optical boundary steps and statuses used to investigate escape, reflection, and absorption at individual interfaces. |

### What is a triggered event?

An event is one simulated source event. A CRY event can contain several
particles from a cosmic-ray shower. The trigger groups energy deposits in
each scintillator paddle within an integration window. A pair of
above-threshold pulses must satisfy the coincidence requirement. A SiPM
detection is an optical photon recorded at the detector readout. A
triggered event with zero detections contributes to the zero bin in
detailed-event count distributions.

| Output mode | Records stored | Analysis population |
|---|---|---|
| `triggered` | Event summaries and detailed trees for events that pass the trigger. `RunStatistics` retains the total number generated. | Trigger efficiency uses the whole run. Detailed optical distributions use the triggered sample. |
| `thinAll` | Summary trigger and primary records for all events. Detailed photon and track records for triggered events. | The summary supports comparisons with events that fail the trigger. Detailed photon counts for those events are unavailable. |
| `fullAll` | Detailed records for all events. | Optical comparisons between events that pass and fail the trigger are possible. Output can be substantially larger. |

The trigger efficiency is the number of triggered events divided by the
number generated, both from `RunStatistics`. In the historical
100,000-event run, 1,946 events passed and the efficiency was 1.946%.
The `TriggerEvent` tree in that `triggered` run contains only 1,946 rows.
An individual plot may have a smaller population. Timing plots need a valid
timestamp, while centroid residuals need a matching simulated muon exit point.

## 2. Detector analysis methods

### Join records and select photons

1. **Identify the event.** Use `RunID` and `EventID` within one ROOT file.
   Include the shard when combining files. Two files can both contain
   `RunID=0, EventID=809`. Geant4 can write worker output in a different order.
2. **Identify the photon.** Add `PhotonID` when joining `Photon` to
   `SensorIncident`, `DetectedSignal`, or `CoreBoundaryCrossing`. To assign
   a detection position, match the detection to a unique arrival with the
   same photon, channel, and stored boundary time. An unmatched detection
   can still contribute to the overall detection count. The spatial map
   records the missing position separately.
3. **Associate geometry and origin.** `ChannelID` gives the readout face,
   center, and size. `VolumeID` identifies the photon birth or terminal
   volume. The parent track identifies the immediate emitter. If a muon
   produces a secondary electron that emits Cherenkov light, the immediate
   emitter is the electron and the primary ancestor is the muon.
4. **Fix the selection before comparing runs.** `--pdg 0` includes all
   photons. With a PDG filter, `primaryEmitter` selects photons directly
   emitted by the specified primary, `emitter` selects immediate emitters
   of that type regardless of generation, and `ancestor` selects by the
   primary ancestor. Both muon charge signs are included unless the sign is
   required explicitly. The muon transport analysis has its own track
   selection. Photon filters affect optical counts, while Core energy
   deposition remains the total for the event.

### Photon transport and counting conventions

A photon born in the Core may encounter its boundary, reflect, and
continue propagating. **First Core exit** requires transmission across that
boundary into another volume. **Extraction into the optical coupling**
occurs when a photon crosses from the Core or shell into a coupling pad.
An **arrival attempt** occurs at the coupling-to-readout interface. A
**detection** is a SiPM boundary interaction classified as `Detection`.

- **Arrival attempts** count every arrival record, including repeated
  arrivals of the same photon.
- **Unique photons at readout** count each photon once across the detector.
- **Unique photon–channel pairs** count a photon once for each channel it
  reaches. A photon that reaches two channels contributes two pairs.
- **Active channels per event** count distinct channels with at least one
  arrival or detection, according to the plotted series.
- **Terminal outcome** is stored in `EndReason`. Code 0 is unclassified,
  1 is detection, 2 is bulk absorption, 3 is escape from the World,
  4 is a user-defined optical-bounce limit, 5 is boundary absorption,
  and 6 is another stop. The stored terminal volume of a boundary step
  can be the destination volume. Use the optional boundary records to
  identify the interface.

The photon transport summary for **photons born in the Core** uses that
same birth cohort at every checkpoint. The first-exit map also includes
selected photons born elsewhere that enter and then transmit out of the
Core. For Inside Tyvek, the exit is defined by the Geant4 Core volume
boundary and assigned to a nominal face of the radiator.

`DirectSiPM` provides arrival attempts and detections. `ConcentratorInput`
provides photon phase space at an optical aperture, including the recorded
position, direction, and, when enabled, polarization. SiPM detection
efficiencies and detection-weighted centroids use `DirectSiPM` data.

### Spatial coordinates and time references

The first-exit map uses U/V coordinates and the face identifier recorded at
transmission. The readout map adds each hit's local offset to the channel
center. The detection map uses the position of the matched arrival. All six
faces are unfolded onto a common diagram. A face total counts entries that
fell in its bins. `hitmap_counts.csv` lists missing coordinates, entries
outside the bins, and unknown face identifiers.

Three time references occur in the reports.

| Time quantity | Definition |
|---|---|
| Stored event time | Timestamp in the simulation event convention. For CRY relative mode, zero corresponds to the earliest generated primary in the shower. In CRY absolute mode, adding `TimeOrigin_ns` restores the worker's CRY timestamp. |
| Optical propagation delay | Arrival or detection time minus the birth time of the same photon. |
| Delay relative to Top | Hit time minus the Top scintillator pulse time `TimeTop_ns`. |

First arrival and first detection are the separate earliest times over all
readout channels in an event. The times can coincide when the same arrival
produces both records. `RunConfig.TriggerPulseTimeMode` identifies the
pulse-time convention. In `firstDeposit`, the assigned time is the first
deposit in the accepted pulse. In `thresholdCrossing`, it is the deposit
that brings the integrated pulse energy to threshold. The convention also
enters the coincidence test, so verify it when comparing timing gates
across runs.

### Physics checks

**Cherenkov emission angle.** Compare the recorded emission angle with
`acos(1 / (β × n(λ)))` for eligible photons produced in the Core. The
comparison requires a valid wavelength and emitter speed with `βn > 1`.
The refractive index is interpolated in photon energy from the run's table.
When available, `EmitterBeta` describes the charged particle's step-averaged
speed in units of the speed of light. The angle residual checks the
emission angle relative to the emitter direction. The incidence angle at
the SiPM also reflects the intervening optical transport.

**Frank–Tamm photon yield.** The analysis integrates the predicted spectrum
over each wavelength bin in the refractive-index table's supported range.
It multiplies by the length of each eligible charged-particle segment in
the Core and sums the contributions, including segments with an expected
yield and zero simulated photons. Compare with the number of simulated
Cherenkov photons from the same selection and wavelength range. This
yield estimate uses the track's vertex speed throughout the segment.
The approximation is generally better for high-energy muons crossing
the Core than for slowing secondaries. The primary-muon yield comparison
includes eligible primary muons with a Core path, including those that
scatter or stop. The traversing-muon stopping-power selection adds
geometric criteria.

**SiPM PDE.** Within each wavelength bin, divide the number of detections
matched to an arrival by the number of `SensorIncident` records, including
repeated attempts. The expected PDE is the mean tabulated PDE evaluated
at the wavelengths of those same attempts. For example, 120 expected
detections in 500 attempts give 24%. If 125 detections are matched,
the simulation gives 25% and the residual is +1 percentage point.
Detections per photon produced describe the overall optical collection
and readout response. Detections per unique photon that reaches the
readout use a denominator of photons rather than attempts.

**Muon stopping power.** For each track and volume, `TrackVolume` gives
the path length, local energy deposition, and kinetic-energy loss. Divide
by the length in cm for MeV/cm. `Edep_per_cm` measures local energy
deposition. `DeltaKE_per_cm` also includes energy transferred to secondaries
that can leave the volume. The Core sample selects primary muons with
entry and exit points, a termination volume outside the Core, and a
Core path length within 5% of the entry-to-exit chord. The Bethe–Bloch
reference gives the mean collisional stopping power at the vertex energy
for materials with model parameters. It excludes segments with vertex
`βγ < 0.1`. Rare large transfers can separate the mean from the median.
`Edep_per_cm`, `DeltaKE_per_cm`, and `BetheBlochAtVertex_MeV_per_cm` in
`muon_track_volume.csv` all use MeV/cm.

### Statistical uncertainty and independent checks

For a pooled fraction, sum the numerator and denominator before dividing.
Events with fractions 1/2 and 10/100 give a pooled fraction of 11/102
(10.8%). The arithmetic mean of the two event fractions is 30% and treats
each event equally. Photon observations within one event share the same
particle tracks and geometry. The event-clustered standard error uses the
event residual `successes − pooled fraction × attempts`. `N` indicates
the number of contributing events. Trigger efficiency also has a 95%
Wilson confidence interval, including when zero events pass the trigger.

The report checks event totals, photon identities, sources, channels,
matching of detections to arrivals, and histogram coverage. The CERN ROOT
audit independently re-reads the original data and compares counts,
bins, and PDE where the optical tables are available. Agreement verifies
the data reduction. Validation against a physical detector requires a
comparison with measurements.

## 3. Muon position and direction reconstruction

### Detection-weighted centroid

For the historical PMMA geometry, channels 20–23 are the four Bottom
channels. For each event, obtain `NDetected` from `ChannelEvent` and the
channel centers from `ChannelMap`. Weight each center by its detected
photon count divided by the total detected in that event on the same
face. The sum of the weighted coordinates is `U_rec_mm, V_rec_mm`.
This applies the signal-weighting method of the Mikov poster to simulated
photon counts. For Bottom (−Y), U = X and V = Z. The other faces use their
own channel groups and local axes.

For example, centers `(−12.5, −12.5)`, `(+12.5, −12.5)`,
`(−12.5, +12.5)`, and `(+12.5, +12.5)` mm with counts 50, 30, 10, and
10 have weights 0.5, 0.3, 0.1, and 0.1. The result is U = −2.5 mm and
V = −7.5 mm. Zero detections leave the position undefined. Raising the
minimum count can exclude additional events. The label **PE** in older
products denotes simulated primary detections. In measured SiPM signals,
pedestal subtraction and gain calibration can be used to estimate
photoelectron counts from charge.

### Simulated muon exit point and paired comparisons

The simulated reference position is the exit point of a primary muon at
the Core boundary. The event must have a unique primary muon satisfying
the track selection, with entry and exit points. The exit is assigned to
the nearest nominal face within 0.01 mm to handle edges consistently.
For the 50 mm Core, Bottom is at Y = −25 mm. Compare the centroid and muon
exit in the same event.

- **Bias** is the mean signed reconstructed-minus-reference coordinate
  residual. Positive and negative residuals can cancel.
- **RMS** describes the magnitude of the residual along each axis.
  The **radial error** is the two-dimensional distance between points.
  The median and P90 describe the 50th and 90th percentiles of this distance.
- **Pearson correlation** measures linear association. The slope of
  reconstructed versus true position measures spatial response. A slope
  of 0.37 corresponds to about 0.37 mm of reconstructed displacement per
  1 mm of displacement of the simulated exit point.
- A positive-weight centroid stays in the convex hull of the channel
  centers. Four centers on Bottom enclose only the central region of the
  PMMA face. Optical redistribution among channels can reduce the
  position response further.

### Time gates, cross-calibration, and direction

**Full** uses all recorded detections on the face. The analysis independently
counts `DetectedSignal` rows and compares them with `ChannelEvent.NDetected`
for each event and channel. **Gated** keeps detections satisfying
`t_start ≤ t_detection − t_Top < t_stop`. A narrow gate can suppress late
reflected light and reduce the number of events with usable signals on
both faces. Compare position errors on the intersection of events with
two reconstructed positions and a simulated muon exit. Also inspect
the number of events retained by each selection.

`N_total` in the face centroid CSV is the number of detections on the
face in one event. `N_full` and `N_gated` are the corresponding counts
in the comparison CSV. `N_top_full` and `N_top_gated` describe the Top
face when reconstructing the Top-to-Bottom direction.

**Cross-calibration** fits the simulated position as a function of the
centroid separately along U and V. Fit on run A and apply the coefficients
to run B, then optionally reverse the roles. The runs must use distinct
seeds and compatible configurations and channel maps, including the air
gap, reflectors, trigger, source, and optical tables. The comparison
ignores run ID, seed, worker count, and the geometry generation counter.
Keep the training ROOT file to check its configuration. Compare the
calibrated positions on the independent test sample with both the raw
centroid and a prediction at the center of the face.

**Top-to-Bottom direction** uses the reconstructed centroids in global
coordinates at the two readout planes. Normalize the vector from Top to
Bottom. The comparison sample requires a primary muon entering at Top
and exiting at Bottom, a valid vertex direction, and a centroid on both
faces for both timing selections. The angular error is the 3D opening
angle relative to the vertex direction. Compare with the vertical
downward vector `(0, −1, 0)`. The chord between the simulated entry and
exit points provides a separate measure of track deflection in the Core.

### Bottom histograms and the 3D centroid plot

On a U/V grid, store the number of events, the sum of detected photons,
and detected photons per event in each occupied bin. Each centroid
contributes one event to the count, regardless of its photon yield.
The default 20 × 20 grid on the 50 × 50 mm face uses 2.5 × 2.5 mm bins.
A finer grid resolves smaller regions and typically has fewer events per
bin. Check the total event and photon counts after rebinning.

The height of each 3D point represents event count. Its Viridis color
represents the mean number of detections per event, with the same scale as
the corresponding 2D map. The ROOT viewer also displays a gray mesh of the
event distribution after Gaussian smoothing with a width of one bin.
For a smoothed mean photon yield, divide the smoothed photon sum by the
smoothed event count. The distributions of reconstructed centroids and
simulated muon exits are stored separately and can be compared using the
same events and bin edges.

## 4. Reading plots and tables

### Which output supports a particular result?

| File | Contents |
|---|---|
| `report.pdf`, `*.png` | Detector maps, distributions, and physics checks. Pages depend on the available data and analysis mode. |
| `summary.json` | Configuration, generated, triggered and detailed event counts, photon totals, fractions, standard errors, and unavailable measurements. |
| `histograms.root` | Values and edges for the binned distributions. |
| `events.csv` | One row per recorded event with trigger and detail flags, Core energy deposition, counts of photons and active channels, and first photon times. |
| `channels.csv`, `faces.csv`, `hitmap_counts.csv` | Counts by channel and face and the coordinate coverage of each spatial map. |
| `wavelength.csv`, `event_statistics.csv`, `diagnostic_ranges.csv` | Binned spectra, estimators and event-level standard errors, and counts of rows with valid, missing, or out-of-range values. |
| `photon_losses.csv`, `boundary_interfaces.csv` | Photon outcomes by source and terminal volume, terminal reason, and whether the photon reached the readout. The second table counts interface steps when boundary debugging is enabled. |
| `muon_track_volume.csv` | Muon segments by volume, with path length, energy deposition, kinetic-energy loss, and stopping-power reference quantities. |
| `centroid_events.csv`, `centroid_summary.json` | Event-level positions and directions and the statistics for their comparison with simulated tracks. These files occur in the relevant face or gated-analysis directory. |
| `spatial_bins.csv`, `bottom_centroid.root` | Counts of events and mean detections per Bottom spatial bin. The ROOT file also stores the unbinned centroid coordinates. |
| `independent_audit.csv` | For each independent check, the reported value, recomputed value, and pass status. |

### Detector report

Find the page by the plot title or the corresponding filename.
**Entries** count the objects identified by the axis and selection. They
may be photons, arrival attempts, events, or track segments. A color scale
may represent the count in a spatial bin or the total for a readout
channel. Read the color bar before comparing plots. `Rows / bin width`
is a count density, which accounts for variable bin widths. `SE` is
the standard error and `pp` means percentage points. The cover and
coverage pages give the generated, triggered, and detailed event counts.
Reports made from `triggered` output describe a trigger-selected optical
sample. The diagnostic range table accounts for missing and out-of-range
entries.

#### Trigger, spatial maps, and photon origins

| Plot | Axes, color, and interpretation |
|---|---|
| `events` | Upper left shows detailed-event distributions of counts for photons produced, arrival attempts, unique photons reaching the readout, and detected photons. Upper right shows energy deposition in the paddles. Lower left shows Core energy deposition. Lower right shows Top minus Bottom pulse time (ns) for events with both times. The three latter panels use the valid `TriggerEvent` records for each quantity. |
| `event_response` | Compares active channel counts, photon yield versus energy deposition, the earliest arrival and detection, and yield versus channel multiplicity. See [Event response](#event-response). |
| `hitmap_core_exit`, `hitmap_incident`, `hitmap_detected` | X and Y (mm) are coordinates on the unfolded detector. Bottom is central, −X is left, +X is right, +Z is above, −Z is below, and Top attaches above +Z. Color counts first Core exits, arrival attempts, or SiPM detections per bin. The readout maps outline channels and use one color scale across all six faces. Read `hitmap_counts.csv` for position and face coverage. |
| `origami_incident`, `origami_unique`, `origami_detected` | Each rectangle shows a channel total on the unfolded detector. The three maps count attempts, unique photon–channel pairs, and detections. A photon that reaches two channels contributes one pair to each channel. The annotated face total sums its channels. |
| `photon_sources` | Groups photons by immediate emitter: primary, secondary, optical primary, or unresolved emitter. The left panel counts photons at each milestone. The right panel divides arrivals or detections by the number of selected photons in the corresponding group. A group can produce many detections with a modest detection fraction. |
| `outcomes` | The upper panel shows milestones for the same Core-born cohort. The lower panel groups all selected photons by the recorded terminal volume and colors them by outcome, such as bulk absorption, boundary absorption, World escape, a safety cut, or detection. At a boundary the recorded terminal volume can be the destination volume. |
| `loss_wavelength` | Four panels show wavelength (nm) for bulk absorption, boundary absorption, World escape, and safety cuts. Each curve is a terminal volume and Y is photon count per bin. The production spectrum also affects the observed loss spectrum. |

#### Spectra, angles, and PDE

| Plot | Axes, color, and interpretation |
|---|---|
| `physics_checks` | The upper table counts photon cohorts by immediate emitter and transport checkpoint. `Unique at readout` counts photons and `Arrival rows` counts attempts. The lower table summarizes trigger efficiency, PDE, Frank–Tamm yield, and stopping power with the standard error and number of contributing events. |
| `diagnostics` | Four panels show source-resolved production spectra, arrival and Core exit angles relative to the face normal, timing, and stopping power for primary muons crossing the Core. Timing includes both event-level quantities and photon-level delays. The timing axis uses counts per bin width to account for wider bins in the tail. |
| `wavelength` | Every X axis is wavelength (nm). Upper left shows counts at the optical milestones. Upper right compares simulated Core Cherenkov production for eligible tracks with the Frank–Tamm expectation. Lower left compares matched detections with the sum of tabulated PDE values for the arrival attempts. Lower right divides both counts by the number of attempts to obtain the PDE curves. |
| `pde_check` | Upper panel compares simulated matched detections per attempt with the mean tabulated PDE for the same attempts in each wavelength bin. Lower panel shows the simulation minus the table in percentage points. Error bars represent ±1 event-clustered SE where defined. |
| `angles` | Upper left shows Cherenkov emission angle relative to the emitter versus wavelength. Upper right shows the difference between the recorded angle and `acos(1/(βn))` in the eligible Core sample. Lower left compares all arrival attempts, the first arrival of each photon, and arrivals matched to detections. Lower right shows incidence angle versus wavelength. The 2D panels use counts per bin as color. |
| `angles_by_face`, `core_exit_angles` | The first plot counts readout arrivals by pre-boundary incidence angle on each face. The second plot shows the angle and wavelength of the first transmitted photon leaving the Core using its post-boundary direction. Angles are measured relative to the corresponding outward normal. |

#### Timing, optical histories, and energy deposition

| Plot | Axes, color, and interpretation |
|---|---|
| `timing` | Upper left compares birth, arrival, and detection times in the event clock. Upper right uses delays from the birth time of the same photon. Lower left shows event-level first arrival and first detection. Lower right shows birth-to-arrival delay versus incidence angle, with one entry per eligible arrival. |
| `transport_timing` | Time since birth (ns) to the first encounter with the Core boundary, transmission into the optical coupling, or the end of the track. Each panel uses photons with the required timestamp. |
| `history` | X counts interactions per photon and Y counts optical tracks. Panels show boundary reflections, total internal reflections, Tyvek reflections, and Rayleigh scattering. Individual reflection categories can contribute to the total boundary-reflection count. |
| `phase_space` | The upper panels give the path length at track termination and at the first Rayleigh scattering (mm). The lower panels show local X/Y arrival positions and local Z at the readout entrance (mm), with channels overlaid in their local coordinates. Use the spatial maps for face coordinates. |
| `entrance_direction` | The upper panels show local X/Y/Z direction and polarization components at the readout entrance. The lower panels show azimuth in degrees and the distribution of the two transverse direction components. Direction and polarization components are dimensionless. The page requires direction data in the ROOT file. |
| `birth_positions` | Three projections (XY, XZ, and YZ) of the photon birth position in global coordinates (mm), colored by the number of photons per bin. The page requires birth coordinates. |
| `muon_core` | For selected primary muons traversing the Core, the upper left shows path length (mm), the upper right compares local deposition, kinetic-energy loss, and Bethe–Bloch (MeV/cm), the lower left shows kinetic-energy loss (MeV) against length, and the lower right compares simulated stopping power to the vertex-energy reference. A ratio of one corresponds to that reference. |
| `muon_volume_*` | One page per volume. Left compares local energy deposition per unit length with kinetic-energy loss per unit length. Right plots kinetic-energy loss per unit length against vertex `βγ` on a logarithmic horizontal axis. Each point is a primary-muon segment in that volume. |

### Event response

The figure uses all detector channels in events with `Detailed=True`.
In `triggered` output these events passed the trigger. The accompanying
columns are in `events.csv`.

| Label | Definition |
|---|---|
| **At readout** / **With ≥1 photon arrival** | `SelectedIncidentChannels` is the number of distinct channels with at least one arrival attempt in the event. |
| **With detections** / **With ≥1 SiPM detection** | `SelectedDetectedChannels` is the number of distinct channels with at least one detected photon. |
| **First arrival** | `FirstIncident_ns` is the earliest recorded arrival time across the detector in that event. |
| **First detection** | `FirstDetection_ns` is the earliest detection time across the detector. The first arrival and first detection can correspond to different photons. When both records refer to the same interaction, the model stores the same boundary time. |
| **Core energy deposit (Edep)** | `EdepCoreTotal_MeV` is the total local energy deposited in the Core in that event. Optical source filters do not change this field. |

1. **Upper left, active channels.** X is the number of distinct active
   channels and Y is the number of events. Ten arrivals in one channel
   contribute one active channel. A detailed event with zero active
   channels contributes to bin zero.
2. **Upper right, yield versus Core energy deposition.** X is the local
   energy deposition in the Core and Y is the total detected photon
   count for `DirectSiPM`. Color shows event count per bin.
3. **Lower left, earliest photon times.** The cumulative distribution
   function is normalized separately for events with each valid time.
   For example, 80% at 0.4 ns on the first-detection curve means that
   80% of events with a detection recorded their first detection at
   or before 0.4 ns. The legend gives each sample size. Missing times
   are `nan` in the CSV. To compare with the Top pulse, subtract
   `TriggerEvent.TimeTop_ns` when that timestamp is available.
4. **Lower right, yield versus number of detecting channels.** X is the
   number of channels with detections and Y is the total detected photon
   count. Color shows how many events fall in that pair of bins.

In `ConcentratorInput`, the yield panels use unique photons reaching
the aperture and the timing panel has a first-arrival curve. In both
readout modes, the active-channel plot counts channels per event. Use
`pde_check` for the efficiency per arrival attempt.

For example, historical `RunID=0, EventID=809` contains 3,106 arrival photons
across 23 channels and 727 detected photons across 20 channels. First
arrival and first detection occur at 0.215 ns and 0.277 ns, respectively,
and the Core energy deposition is 11.240 MeV. The 0.062 ns difference is
between two event-level minima. Inspect the original `PhotonID` values
to identify the photons. The historical run has 1,946 detailed events,
including one without arrivals or detections. Both timing curves use
1,945 events.

### Centroid, position, and direction plots

These plots use face-local U/V coordinates unless specified otherwise.
On Bottom, U = X and V = Z, in mm. Note whether the plot includes the
full sample, a time-gated selection, or only events with a simulated
reference position.

| Plot | Axes, color, and interpretation |
|---|---|
| `centroid_six_faces` | Each panel is one face. A blue point is one event centroid, a plus marks a channel center, and the orange diamond is the centroid computed from totals across all events. The diamond gives greater weight to events with more detections. |
| `sipm_centroid` | Both panels use reconstructed U/V. Left shows the event count per bin. Right shows mean detected photons per event within that bin. Empty bins are blank. Plus marks indicate SiPM centers. |
| `sipm_centroid_truth` | In the upper panels, X is the simulated exit coordinate and Y is the reconstructed coordinate along U or V. Color counts paired events and the diagonal gives equal reconstructed and reference coordinates. A narrower spread along Y indicates compression toward the center. The lower panels show signed reconstructed-minus-reference residuals in mm. |
| `muon_truth_hitmap` | Left shows triggered events with a selected primary muon exiting through the face, including events without a centroid. Middle and right show simulated and reconstructed positions for the same matched events. All three panels share binning and a color scale. The CSV stores coordinates and match status, and the ROOT file stores the three histograms. |
| `muon_truth_example_event` | Example Bottom event with radial error closest to the sample median. The channel centers are annotated with their detected photon counts and fractions. Separate markers show the simulated and reconstructed positions in that event. |
| `bottom_centroid_poster_3d`, `bottom_centroid.root` | U/V are reconstructed centroid coordinates. Height is the event count per bin and point color gives mean detected photons per event on Bottom. The ROOT viewer also displays a 2D map and a gray mesh of the smoothed event distribution. See [ROOT centroid plots and rebinning](#root-centroid-plots-and-rebinning). |
| `bottom_centroid_vs_muon_exit` | Top shows matched U/V maps on identical bin edges, with a shared square-root color normalization of event counts. The dashed rectangle connects the four SiPM centers. Bottom shows the U and V projections as a percentage of matched events per bin. |
| `muon_exit_vs_centroids` | Left to right shows the simulated muon exit, the full-event centroid, and the time-gated centroid. The maps share event selection, binning, and color scale. |
| `position_response` | First two panels show full-event reconstructed coordinates against the simulated ones (mm) with the `y = x` reference. The final panel compares cumulative radial errors for all detections, gated detections, the face-center baseline, and cross-calibration when enabled. For a fixed cumulative fraction, a curve farther left has smaller errors. |
| `direction_response` | First two panels compare full-event slopes with slopes from the vertex direction, using dimensionless `d_X/(-d_Y)` and `d_Z/(-d_Y)`. The final panel compares cumulative 3D angular errors for the full window, the time gate, and the vertical downward baseline. |
| `direction_error` | Uses the same matched events and direction estimates as the final `direction_response` panel. Y is the number of events per angular bin. |

Use `centroid_summary.json` for sample sizes, bias, median and P90 radial
errors, Pearson correlation, and response slopes. Use
`centroid_events.csv` to trace a particular point to its event.

### Additional plots from `analyze_general.C`

The macro uses the same basic axis conventions for wavelength, angle,
optical histories, and stopping power. It selects photons associated
with muons by default, so check the source filter before comparing with
the Python report. Several panels use their own time reference or denominator.

| Plot | Interpretation |
|---|---|
| Primary kinetic energy / zenith cosine | X is kinetic energy at the vertex (MeV) or the cosine relative to downward −Y. Y is the number of selected primaries. |
| Transport reach / Detection after reaching readout / Total detection | X is wavelength (nm). The denominators are photons produced, unique photons reaching the readout, and photons produced, respectively. The numerators are photons reaching readout, detections, and detections. The Python PDE check divides matched detections by arrival attempts. |
| Detected photon delay | X is detection time minus Top pulse time (ns). Y counts detections with a valid Top time. |
| First Core-boundary position | X–Z projection (mm) of the first encounter with the Core boundary, colored by photon count. Use `hitmap_core_exit` for first transmissions across that boundary. |
| Muon decay proper time / electron or positron energy | First plot counts decays by muon proper time (µs). Second counts decay electrons and positrons by vertex kinetic energy (MeV). A free-lifetime fit requires a positive-muon selection and sufficient decay events. |

## 5. Reference results

### V2 run with 100,000 events and the V1 geometry

The historical reference used a 50 × 50 × 50 mm PMMA Core, 24 effective
25 × 25 mm SiPM areas, 1 mm PDMS coupling, a 0.2 mm Outside Tyvek sheet,
and two 50 × 10 × 50 mm scintillator paddles. The coupling side-wall
reflectors were disabled. `stackEnvelope` reproduced the V1 placement,
with `GunY = 71.5 mm`. CRY used `legacySwap`, seed 725100, 12 workers,
and optical data fingerprint `47eb185ffc4c509c`. The threshold was
0.1 MeV per paddle. Both the integration and coincidence windows were
100 ns. The output used `triggered` and `firstExit`.

| Quantity | Result | Interpretation |
|---|---:|---|
| Triggered events | 1,946 of 100,000 (1.946%) | The 95% Wilson interval is 1.862–2.033%. |
| Photons in the detailed sample | 12,156,342 | The detailed optical sample is conditional on the trigger. 11,710,735 photons were born in the Core. |
| First Core exits | 6,410,828 | Includes photons born outside the Core that subsequently enter and transmit out. |
| SiPM arrival attempts | 6,488,875 | The unique photon count happened to equal the arrival count in this run. |
| SiPM detections | 1,502,122 | All detections had a matched position and fell in a bin. Bottom accounted for 681,482. |
| Detections per arrival attempt | 23.149% ± 0.018 percentage points | Arrival-weighted PDE for this spectrum. The simulation minus tabulated expectation was −0.013 ± 0.016 percentage points. |
| Detections per stored photon | Approximately 12.36% | Includes optical transport and the readout detection probability. |
| Primary-muon Frank–Tamm comparison | 0.9977 ± 0.0004 (simulation / expectation) | Compares production in the selected wavelength range. |
| Primary muons traversing the Core | Mean Edep/L = 1.878 MeV/cm and mean ΔKE/L = 2.692 MeV/cm | Kinetic-energy loss includes energy transferred to secondaries. |
| Independent audit | 191 of 191 checks passed | The annotated report was also compared with the earlier report using 127 ROOT histograms and nine CSV tables. |

Of the 11,710,735 Core-born photons, 6,315,609 encountered the Core
boundary, 6,305,434 transmitted out, 6,159,138 reached readout, and
1,445,510 were detected. These counts use a common birth cohort. The
first-exit map also includes 105,394 photons born outside the Core.

### Does the Bottom centroid reproduce the muon exit distribution?

The Mikov poster used four 3 × 3 mm SiPMs connected to optical
concentrators on Bottom. The V2 reference used four direct 25 × 25 mm
readout areas on Bottom and readout on the other five faces. The event
selections also differ. This comparison tests the poster's centroid
estimator on V2 by pairing each reconstructed position with its
simulated muon exit. [Mikov poster](https://ifirse.icise.vn/nugroup/meeting/uploads/vhem2026/2026/11/poster-06_20261126-085046_fb56a4_Mikov_Cherenkov_Poster_Final_BACKUP.pdf)

Of 1,945 events with a Bottom centroid, 1,921 had a matching simulated
muon exit. Only 756 of the 1,921 simulated exits were inside the rectangle
formed by the four SiPM centers. The reconstructed centroids stay inside
this rectangle by construction. Pearson correlations along U and V were
0.928 and 0.926, with response slopes of 0.367 and 0.372. The median and
P90 radial errors were 10.05 mm and 15.99 mm. Predicting the center of
the face for every matched event gave a median error of 16.16 mm.

The centroid improves on the face-center baseline and preserves the
direction of the spatial variation. The reconstructed distribution is
compressed toward the center, especially near the edges. Use the
matched maps and projections in `bottom_centroid_vs_muon_exit.pdf` to
assess the width and shape as well as the correlation.

For 1,443 events with both reconstructed directions and a simulated
reference, the full sample and the [0, 20) ns gate both gave a median
angular error of 18.51°. The vertical downward baseline gave 15.37°
on the same sample. The simulated Core chord differed from the vertex
direction by a median of 0.081°. In this configuration, the Bottom
centroid carried position information while the Top-to-Bottom angular
estimate performed worse than the vertical baseline.

### Independent timing and cross-calibration samples

Two validation runs generated 10,000 CRY events each with the same
50 mm PMMA and 24-channel `DirectSiPM` configuration, `triggered` output,
and fingerprint `47eb185ffc4c509c`. Seeds 176983305 and 724104 yielded
196 and 194 triggered events, respectively. The [0, 20) ns gate gave
195 and 192 paired positions and 130 and 139 paired directions.
These runs are independent of the 100,000-event reference.

| Seed | SHA-256 of the historical ROOT input |
|---|---|
| 176983305 | `91b66423cadfcb57f3b8b99a9a9ca692c395d65f3b6723809eaecd3c2bf8247b` |
| 724104 | `81582fe3f521f34935f7c6551f05d636a8665bc21d5be1ea5772a296c9a19562` |

| Quantity | Seed 176983305 | Seed 724104 |
|---|---:|---:|
| Face-center baseline median error | 15.97 mm | 15.58 mm |
| Raw centroid median / P90 | 9.97 / 15.98 mm | 9.71 / 16.08 mm |
| Cross-calibrated median / P90 | 6.30 / 9.01 mm | 5.60 / 10.37 mm |
| Median Top-to-Bottom angular error | 19.77° | 18.05° |
| Vertical downward baseline, median angular error | 15.12° | 16.32° |
| Bottom detections before / after applying [0.25, 0.35) ns | 68,603 / 48,838 | 68,725 / 49,012 |
| Paired positions for the narrow gate | 195 | 191 |
| Median paired radial error, full / narrow gate | 9.97 / 6.22 mm | 9.78 / 6.19 mm |
| Paired directions for the narrow gate | 27 | 27 |
| Median paired angular error, full / narrow gate | 17.28° / 22.36° | 20.89° / 25.70° |

Cross-calibration reduced the position error on independent seeds. The
narrow gate also reduced position error, while reducing directional
coverage and increasing the angular error on the matched sample. A
physical timing gate also depends on readout thresholds, signal jitter,
and electronics. The simulation counts primary detections and omits dark
counts, crosstalk, afterpulsing, electronic delays, and ADC/TDC effects.

### V1 and V2 comparison

The historical 100,000-event runs used the V1 geometry and the same
optical input tables.

| Quantity | V1 | V2 |
|---|---:|---:|
| Generated events | 100,000 | 100,000 |
| Triggered events | 1,946 | 1,946 |
| Photons in the detailed sample | 12,163,602 | 12,156,342 |
| First Core exits | 6,414,562 | 6,410,828 |
| SiPM arrival attempts | 6,492,741 | 6,488,875 |
| SiPM detections | 1,503,082 | 1,502,122 |

The runs shared 1,945 triggered event IDs. On that intersection, the
produced, arrival, and detected photon counts each differed in 21 events.
V2 recorded 960 fewer detections overall, a difference of about 0.064%.
Aggregate agreement and event-by-event reproducibility are separate checks.

Short CRY runs used 2,000 events, seed 725100, four workers, and
fingerprint `5118206865304ba3`. V1 and V2 agreed event by event at both
coupling thicknesses in the compatibility configuration. The default
V2 geometry changes the paddle and automatically placed source positions.

| PDMS thickness | 2,000-event CRY configuration | GunY (mm) | Triggered events | Arrivals | Detections |
|---|---|---:|---:|---:|---:|
| 1 mm | V1 and V2 compatibility configuration | 71.5 | 33 | 111,046 | 25,675 |
| 1 mm | V2 default geometry | 70.0 | 34 | 114,605 | 26,522 |
| 0.3 mm | V1 and V2 compatibility configuration | 70.8 | 34 | 106,236 | 24,717 |
| 0.3 mm | V2 default geometry | 70.0 | 37 | 132,883 | 31,308 |

A separate 40-muon gun run at seed 12345, one worker, and GunY = 99.5 mm
gave 2,713 detections in V1 and 2,496 in the V2 compatibility
configuration. Record the generator, seed, worker count, optical
fingerprint, and geometry mode when comparing runs.

The `fixedRadiatorGap` scan kept GunY at 70.0 mm when reducing PDMS
thickness from 1 mm to 0.3 mm. The corresponding historical V1 geometry
changed GunY from 71.5 mm to 70.8 mm, so the comparison includes the
change in trigger geometry. To isolate photons produced in the PDMS,
select the PDMS birth volume. Photons born outside the Core include
several volumes.

For the historical V1 runs with 100,000 events, the 1 mm and 0.3 mm
configurations yielded 1,946 and 1,993 triggered events. The respective
numbers of Core-born photons escaping the World were 138,998 and
17,915. Detection per arrival was 23.15% and 23.36%, respectively. A
fixed-spacing scan is needed to isolate the effect of coupling thickness.
In the two historical runs, about 65% of photons carried the flag for
transport in PMMA outside the directly measured 300–500 nm absorption
range. The flag covers both ends of the spectrum.

In a separate 120-muon run at 3 GeV, enabling the coupling side-wall
reflectors reduced World escapes from 6,637 to 59 and increased arrivals
from 385,488 to 395,577. The overlap check and all 191 audit checks passed.
A 54-channel 3 × 3 grid test passed all 251 checks with a 0.1 mm Tyvek
sheet and with the sheet disabled. The 4 × 3 mm and 3 × 4 mm openings
around 3 × 3 mm coupling pads were separate tests of each local axis,
with 154 of 154 audit checks passing.

### Archived reports

An archive may contain only `hists_*.root` or PDFs. These are aggregated
distributions. Check geometry, optical tables, trigger selection, and
photon origin before comparing them. For example, `hPanorama` describes a
boundary encounter, `hTTS` uses the trigger time reference, and
`hTransfer` groups photon sources and birth volumes. Some older material
labels were inferred from directories when ROOT reported
`CoreMaterial: Unknown`. Keep the 100 mm water geometry with
100 × 10 × 100 mm paddles, a 0.5 mm shell, and a 25 × 25 mm aperture
separate from the water configuration with a 3 mm shell,
110 × 10 × 110 mm paddles, and a 3 × 3 mm aperture.

## 6. Reanalysis and verification

The commands assume the repository root as the working directory and
a Python 3.10+ environment with NumPy, Matplotlib, and Uproot 5.
`--audit` requires PyROOT in the same Python environment. Replace
`../analysis_env/bin/python` with the interpreter for your workspace.

### PMMA campaign and per-event report

```bash
run=results/v2_cry_pmma50mm_24sipm_274k_seed726000_v1geom
../analysis_env/bin/python analysis/analyze_detector.py \
    --manifest "$run/jobs.tsv" --data-dir "$run/optical_input" \
    --audit --per-event -o "$run/report_recheck"
```

This campaign generated 274,000 CRY events and retained 5,011 triggered
events across nine independent seeds (726000–726008). It used the
V1-compatible geometry, 1 mm PDMS, and no coupling side-wall reflectors.
The V2 optical data fingerprint was `5118206865304ba3`. The Tyvek
table differs from the one used for the historical 100,000-event run.
The local combined PDF includes the per-event report, detector report,
and comparisons of centroids with simulated muon exits.

`detector_report/report.pdf` and its count tables summarize the detailed
sample. `--per-event` adds `event_optics.csv`, with one row per detailed
event. It records produced photons, first Core exits, arrival attempts,
unique photons reaching readout, detections, and photons grouped by
terminal outcome. Terminal loss categories partition the undetected
photons. `N_NeverReachedReadout` describes transport history and can
overlap the terminal loss categories. Use `Shard`, `RunID`, and `EventID`
together as the event key.

In `detector_report/per_event/report.pdf`, each photon-count bin is
divided by the total number of detailed events, including those that
contribute zero to the bin. In this `triggered` campaign the denominator
is 5,011. For the `Mean_*` columns, first compute the mean wavelength,
angle, or time within each event. The run-level average then weights each
event with a valid mean equally. The count of contributing events can
differ by observable. PDE and Frank–Tamm ratios retain their original
denominators. Angles, energies, and times retain their units. The
normalized photon histograms are under `mean_per_event/` in
`detector_report/per_event/histograms.root`. The CSV tables in the same
directory include counts per channel, face, and loss category alongside
the corresponding per-event means.

### ROOT centroid plots and rebinning

`centroid_inputs.root` combines the records needed for centroid and muon
exit analyses. `centroid_event_index.csv` maps the combined event
identifier back to the shard, original event identifier, and seed.
The simulation ROOT files in `jobs.tsv` remain the input for the full
detector report.

```bash
run=results/v2_cry_pmma50mm_24sipm_274k_seed726000_v1geom
input="$run/centroid_inputs.root"
../analysis_env/bin/python analysis/analyze_sipm_centroid.py \
    "$input" --face all -o "$run/centroids_recheck"
../analysis_env/bin/python analysis/analyze_sipm_bottom_check.py \
    "$input" --gate-ns 0 20 -o "$run/bottom_recheck"
../analysis_env/bin/python analysis/analyze_bottom_centroid_shape.py \
    "$run/centroids_recheck/-Y" --bins 30 24 --root-only -o "$run/bottom_root_30x24"
root -l "analysis/view_bottom_centroid.C(\"$run/bottom_root_30x24/bottom_centroid.root\")"
```

Use new output directories for each execution. Select `--face=-Y` for
Bottom alone. `--bins 30` applies a 30 × 30 grid. `--bins 30 24` applies
30 U bins and 24 V bins. `--root-only` writes ROOT, CSV, and JSON.
Omit it to also render PNG and PDF. Drag the ROOT 3D canvas to rotate.
The precomputed 30 × 30 file is
`$run/bottom_centroid_3d_30x30/bottom_centroid.root`.

To redraw the **event-count** distribution directly in ROOT, open
`bottom_centroid.root` with `root -l` and enter the following for a
50 × 50 mm face. Rebinning the CSV through Python also recomputes the
mean photon maps and the matched muon comparison.

```cpp
auto *events = _file0->Get<TTree>("events");
events->Draw("V_rec_mm:U_rec_mm>>bottom_rebin(35,-25,25,25,-25,25)", "", "LEGO");
```

In the centroid ROOT file, `centroid_events` stores event counts,
`detected_photons` stores photon totals, and `mean_detected_photons`
stores their ratio per occupied bin. Use the event counts to identify
empty bins, which are stored as zero in the mean histogram.
`smoothed_centroid_events` and `smoothed_mean_detected_photons` are the
smoothed distributions. `paired_centroids` and `paired_muon_exits`
use identical event selection and binning. The `events` tree stores
unbinned coordinates, counts by channel, and whether a simulated exit
is available. Undefined correlations or slopes are `null` in JSON and
the available events still contribute to the histograms.

### Campaigns, audits, and diagnostic runs

`jobs.tsv` records `shard`, `seed`, `events`, and `root`. ROOT paths can be
relative to the manifest. Verify the geometry, materials, optical
tables, output mode, and analysis selection before combining runs.
Compatible histograms are added bin by bin. Fractions, standard errors,
and quantiles are recomputed from the combined data rather than
averaged across shards. `counts_by_shard.csv` records coverage and audit status.

```bash
bash analysis/run_cry24_campaign.sh results/cry24_main 1000000 10000 2 8 725000
OPENBLAS_NUM_THREADS=1 ../analysis_env/bin/python analysis/analyze_detector.py \
    --manifest results/cry24_main/jobs.tsv --audit -o results/cry24_main/report
```

This example uses the 24-channel water CRY configuration with first Core
exits and readout phase space. It runs 100 shards of 10,000 events, up to
two jobs concurrently, with eight workers per job and seeds starting at
725000. When resumed with the same arguments, the script checks the seed,
run ID, and generated-event count of each completed ROOT file. The stored
configuration, binary checksum, and simulation logs support investigation
of discrepancies.

For an interface diagnostic, run a small sample with `fullAll`,
`firstExit`, readout `phaseSpace`, photon birth detail `full`, and
`boundaryDebug`. Use `--tables-only` to produce tables and histograms
without drawing. The audit checks the reduction against the original ROOT
records. The Geant4 fixtures cover known off-center points on all six
faces, zero-trigger data, missing optional trees, inactive channels,
repeated arrivals, unmatched detections, and out-of-range positions.

```bash
../analysis_env/bin/python -m unittest discover -s analysis/tests -v
../analysis_env/bin/python analysis/tests/run_fixtures.py results/cry24_fixtures
```

For timing and cross-calibration, pass two simulation ROOT files with
compatible configurations and distinct random seeds. The script
compares the wide and narrow gates and uses each run in turn to calibrate
the other. Add `--audit` to run CERN ROOT checks or `--fixtures` to run
the Geant4 fixtures.

```bash
bash analysis/run_pe_analysis.sh run_a.root run_b.root results/pe_new
```

The default reference ROOT inputs were generated in a local workspace.
When either default is missing and no input arguments are supplied, the
script lists the missing files and prints the syntax
`ROOT_A.root ROOT_B.root [OUTPUT]`. If `OUTPUT` is omitted, the script
creates a fresh directory under `results/pe_batch.*`. Set
`ANALYSIS_PYTHON` to choose the Python interpreter.
