#include "RunAction.hh"

#include "BuildInfo.hh"
#include "DetectorConstruction.hh"
#include "PrimaryGeneratorAction.hh"
#include "SimulationMetadata.hh"

#include "G4AccumulableManager.hh"
#include "G4AnalysisManager.hh"
#include "G4Exception.hh"
#include "G4Material.hh"
#include "G4OpticalParameters.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#ifdef G4MULTITHREADED
#include "G4MTRunManager.hh"
#endif
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4VUserPhysicsList.hh"
#include "G4Version.hh"
#include "Randomize.hh"

#include <cmath>
#include <cstdlib>
#include <sstream>
#include <string>
#include <utility>

namespace {
G4bool IsSingleWriterWorker() {
  return !G4Threading::IsMultithreadedApplication() ||
         (!G4Threading::IsMasterThread() && G4Threading::G4GetThreadId() == 0);
}

void CreateRoleColumns(G4AnalysisManager* am, const G4String& prefix) {
  am->CreateNtupleSColumn(prefix + "Profile");
  am->CreateNtupleSColumn(prefix + "ProfileG4Material");
  am->CreateNtupleSColumn(prefix + "ProfileRindexDataset");
  am->CreateNtupleSColumn(prefix + "ProfileAbsDataset");
  am->CreateNtupleSColumn(prefix + "ProfileRayleighDataset");
  am->CreateNtupleFColumn(prefix + "ProfileRindexValidMin_nm");
  am->CreateNtupleFColumn(prefix + "ProfileRindexValidMax_nm");
  am->CreateNtupleFColumn(prefix + "ProfileAbsValidMin_nm");
  am->CreateNtupleFColumn(prefix + "ProfileAbsValidMax_nm");
  am->CreateNtupleFColumn(prefix + "ProfileRayleighValidMin_nm");
  am->CreateNtupleFColumn(prefix + "ProfileRayleighValidMax_nm");
  am->CreateNtupleSColumn(prefix + "ProfileRindexStatus");
  am->CreateNtupleSColumn(prefix + "ProfileAbsStatus");
  am->CreateNtupleSColumn(prefix + "ProfileRayleighStatus");
  am->CreateNtupleSColumn(prefix + "ProfileOutOfRangePolicy");
}

void FillRoleColumns(G4AnalysisManager* am,
                     G4int ntupleID,
                     G4int startCol,
                     const MaterialProfile* profile,
                     const DetectorConstruction* det) {
  const auto rangeOrUnset = [&](const G4String& dataset) -> std::pair<G4double, G4double> {
    if (dataset.empty()) return {-1.0, -1.0};
    return det->GetDatasetWavelengthRange(dataset);
  };
  const auto rindexRange = rangeOrUnset(profile ? profile->rindexDataset : "");
  const auto absRange = rangeOrUnset(profile ? profile->absDataset : "");
  const auto rayleighRange = rangeOrUnset(profile ? profile->rayleighDataset : "");

  am->FillNtupleSColumn(ntupleID, startCol + 0, profile ? profile->profileName : "");
  am->FillNtupleSColumn(ntupleID, startCol + 1,
      (profile && profile->material) ? profile->material->GetName() : "");
  am->FillNtupleSColumn(ntupleID, startCol + 2, profile ? profile->rindexDataset : "");
  am->FillNtupleSColumn(ntupleID, startCol + 3, profile ? profile->absDataset : "");
  am->FillNtupleSColumn(ntupleID, startCol + 4, profile ? profile->rayleighDataset : "");
  am->FillNtupleFColumn(ntupleID, startCol + 5, static_cast<G4float>(rindexRange.first));
  am->FillNtupleFColumn(ntupleID, startCol + 6, static_cast<G4float>(rindexRange.second));
  am->FillNtupleFColumn(ntupleID, startCol + 7, static_cast<G4float>(absRange.first));
  am->FillNtupleFColumn(ntupleID, startCol + 8, static_cast<G4float>(absRange.second));
  am->FillNtupleFColumn(ntupleID, startCol + 9, static_cast<G4float>(rayleighRange.first));
  am->FillNtupleFColumn(ntupleID, startCol + 10, static_cast<G4float>(rayleighRange.second));
  am->FillNtupleSColumn(ntupleID, startCol + 11, profile ? profile->rindexStatus : "");
  am->FillNtupleSColumn(ntupleID, startCol + 12, profile ? profile->absStatus : "");
  am->FillNtupleSColumn(ntupleID, startCol + 13, profile ? profile->rayleighStatus : "");
  am->FillNtupleSColumn(ntupleID, startCol + 14, profile ? profile->outOfRangePolicy : "");
}

std::pair<G4double, G4double> MeasuredAbsRangeOrUnset(const MaterialProfile* profile) {
  if (!profile ||
      profile->absMeasuredMinNm <= 0.0 ||
      profile->absMeasuredMaxNm <= profile->absMeasuredMinNm) {
    return {-1.0, -1.0};
  }
  return {profile->absMeasuredMinNm, profile->absMeasuredMaxNm};
}
}  // namespace

RunAction::RunAction() {
  auto* am = G4AnalysisManager::Instance();
  am->SetVerboseLevel(0);
  am->SetNtupleMerging(true);
  am->SetDefaultFileType("root");

  auto* accum = G4AccumulableManager::Instance();
  accum->Register(fGeneratedEvents);
  accum->Register(fTriggeredEvents);
  accum->Register(fDetailedEvents);
  accum->Register(fCRYSimulatedTime_s);

  am->CreateNtuple("TriggerEvent", "Thin event and trigger summary");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("TriggerPassed");
  am->CreateNtupleFColumn("EdepTop_MeV");
  am->CreateNtupleFColumn("EdepBottom_MeV");
  am->CreateNtupleFColumn("TimeTop_ns");
  am->CreateNtupleFColumn("TimeBottom_ns");
  am->CreateNtupleIColumn("NPrimaryNonOptical");
  am->CreateNtupleIColumn("NNonOpticalTracks");
  am->CreateNtupleIColumn("NOpticalTracks");
  am->CreateNtupleIColumn("NIncident");
  am->CreateNtupleIColumn("NDetected");
  am->CreateNtupleFColumn("EdepCoreTotal_MeV");
  am->CreateNtupleDColumn("TimeOrigin_ns");
  am->FinishNtuple(kTriggerEvent);

  am->CreateNtuple("ScintDeposit", "Sparse raw scintillator step deposits for offline trigger reconstruction");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("PaddleID");
  am->CreateNtupleIColumn("TrackID");
  am->CreateNtupleFColumn("Time_ns");
  am->CreateNtupleFColumn("Edep_MeV");
  am->FinishNtuple(kScintDeposit);

  am->CreateNtuple("Track", "Generic non-optical track truth");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("TrackID");
  am->CreateNtupleIColumn("ParentID");
  am->CreateNtupleIColumn("RootPrimaryTrackID");
  am->CreateNtupleIColumn("PDG");
  am->CreateNtupleFColumn("Charge_e");
  am->CreateNtupleIColumn("CreatorProcessType");
  am->CreateNtupleIColumn("CreatorProcessSubType");
  am->CreateNtupleSColumn("CreatorProcessName");
  am->CreateNtupleIColumn("BirthVolumeID");
  am->CreateNtupleFColumn("VertexKE_MeV");
  am->CreateNtupleFColumn("VertexTime_ns");
  am->CreateNtupleFColumn("VertexX_mm");
  am->CreateNtupleFColumn("VertexY_mm");
  am->CreateNtupleFColumn("VertexZ_mm");
  am->CreateNtupleFColumn("DirX");
  am->CreateNtupleFColumn("DirY");
  am->CreateNtupleFColumn("DirZ");
  am->CreateNtupleIColumn("CoreEntrySet");
  am->CreateNtupleFColumn("CoreEntryX_mm");
  am->CreateNtupleFColumn("CoreEntryY_mm");
  am->CreateNtupleFColumn("CoreEntryZ_mm");
  am->CreateNtupleIColumn("CoreExitSet");
  am->CreateNtupleFColumn("CoreExitX_mm");
  am->CreateNtupleFColumn("CoreExitY_mm");
  am->CreateNtupleFColumn("CoreExitZ_mm");
  am->CreateNtupleFColumn("EndTime_ns");
  am->CreateNtupleFColumn("EndProperTime_ns");
  am->CreateNtupleFColumn("EndX_mm");
  am->CreateNtupleFColumn("EndY_mm");
  am->CreateNtupleFColumn("EndZ_mm");
  am->CreateNtupleIColumn("EndVolumeID");
  am->CreateNtupleIColumn("EndProcessType");
  am->CreateNtupleIColumn("EndProcessSubType");
  am->CreateNtupleSColumn("EndProcessName");
  am->CreateNtupleIColumn("EndTrackStatus");
  am->FinishNtuple(kTrack);

  am->CreateNtuple("TrackVolume", "Per-track per-volume deposited energy and path length");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("TrackID");
  am->CreateNtupleIColumn("VolumeID");
  am->CreateNtupleFColumn("Edep_MeV");
  am->CreateNtupleFColumn("DeltaKE_MeV");
  am->CreateNtupleFColumn("Length_mm");
  am->CreateNtupleIColumn("NSteps");
  am->FinishNtuple(kTrackVolume);

  am->CreateNtuple("Photon", "One compact summary row per optical photon");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("PhotonID");
  am->CreateNtupleIColumn("ParentTrackID");
  am->CreateNtupleIColumn("SourceTrackID");
  am->CreateNtupleIColumn("CreatorProcessType");
  am->CreateNtupleIColumn("CreatorProcessSubType");
  am->CreateNtupleIColumn("OriginVolumeID");
  am->CreateNtupleFColumn("Wavelength_nm");
  am->CreateNtupleFColumn("BirthTime_ns");
  am->CreateNtupleFColumn("EmissionAngle_deg");
  am->CreateNtupleFColumn("BirthX_mm");
  am->CreateNtupleFColumn("BirthY_mm");
  am->CreateNtupleFColumn("BirthZ_mm");
  am->CreateNtupleFColumn("BirthDirX");
  am->CreateNtupleFColumn("BirthDirY");
  am->CreateNtupleFColumn("BirthDirZ");
  am->CreateNtupleIColumn("ReachedCoreWall");
  am->CreateNtupleFColumn("FirstWallTime_ns");
  am->CreateNtupleFColumn("FirstWallX_mm");
  am->CreateNtupleFColumn("FirstWallY_mm");
  am->CreateNtupleFColumn("FirstWallZ_mm");
  am->CreateNtupleIColumn("ExtractedToReadout");
  am->CreateNtupleFColumn("ExtractionTime_ns");
  am->CreateNtupleIColumn("NBoundaryReflections");
  am->CreateNtupleIColumn("NTIR");
  am->CreateNtupleIColumn("NTyvekReflections");
  am->CreateNtupleIColumn("NRayleigh");
  am->CreateNtupleIColumn("EndReason");
  am->CreateNtupleIColumn("EndVolumeID");
  am->CreateNtupleFColumn("EndTime_ns");
  am->CreateNtupleIColumn("KilledBySafetyCut");
  am->CreateNtupleFColumn("FirstRayleighTrackLength_mm");
  am->CreateNtupleFColumn("EndTrackLength_mm");
  am->CreateNtupleIColumn("AcrylicAbsOutOfRange");
  am->CreateNtupleFColumn("EmitterBeta");
  am->FinishNtuple(kPhoton);

  am->CreateNtuple("SensorIncident", "Photon phase space at readout entrance");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("PhotonID");
  am->CreateNtupleIColumn("ChannelID");
  am->CreateNtupleFColumn("Wavelength_nm");
  am->CreateNtupleFColumn("Time_ns");
  am->CreateNtupleFColumn("LocalX_mm");
  am->CreateNtupleFColumn("LocalY_mm");
  am->CreateNtupleFColumn("LocalZ_mm");
  am->CreateNtupleFColumn("LocalDirX");
  am->CreateNtupleFColumn("LocalDirY");
  am->CreateNtupleFColumn("LocalDirZ");
  am->CreateNtupleFColumn("LocalPolX");
  am->CreateNtupleFColumn("LocalPolY");
  am->CreateNtupleFColumn("LocalPolZ");
  am->CreateNtupleFColumn("IncidentAngle_deg");
  am->CreateNtupleIColumn("NBoundaryReflections");
  am->CreateNtupleIColumn("NTIR");
  am->CreateNtupleIColumn("NTyvekReflections");
  am->CreateNtupleIColumn("NRayleigh");
  am->CreateNtupleFColumn("EntranceX_mm");
  am->CreateNtupleFColumn("EntranceY_mm");
  am->CreateNtupleFColumn("EntranceZ_mm");
  am->CreateNtupleIColumn("Forward");
  am->FinishNtuple(kSensorIncident);

  am->CreateNtuple("DetectedSignal", "Detected optical photons in DirectSiPM mode");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("PhotonID");
  am->CreateNtupleIColumn("ChannelID");
  am->CreateNtupleFColumn("Time_ns");
  am->FinishNtuple(kDetectedSignal);

  am->CreateNtuple("ChannelEvent", "Sparse per-event readout-channel aggregate");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("ChannelID");
  am->CreateNtupleIColumn("NIncident");
  am->CreateNtupleIColumn("NDetected");
  am->CreateNtupleFColumn("FirstIncidentTime_ns");
  am->CreateNtupleFColumn("FirstDetectedTime_ns");
  am->FinishNtuple(kChannelEvent);

  am->CreateNtuple("RunConfig", "Run configuration and provenance");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("GeometryVersion");
  am->CreateNtupleFColumn("CoreX_mm");
  am->CreateNtupleFColumn("CoreY_mm");
  am->CreateNtupleFColumn("CoreZ_mm");
  am->CreateNtupleFColumn("ScintX_mm");
  am->CreateNtupleFColumn("ScintY_mm");
  am->CreateNtupleFColumn("ScintZ_mm");
  am->CreateNtupleFColumn("ReadoutX_mm");
  am->CreateNtupleFColumn("ReadoutY_mm");
  am->CreateNtupleFColumn("ReadoutZ_mm");
  am->CreateNtupleFColumn("CouplingX_mm");
  am->CreateNtupleFColumn("CouplingY_mm");
  am->CreateNtupleFColumn("CouplingZ_mm");
  am->CreateNtupleFColumn("HoleX_mm");
  am->CreateNtupleFColumn("HoleY_mm");
  am->CreateNtupleFColumn("AcrylicThickness_mm");
  am->CreateNtupleFColumn("TyvekThickness_mm");
  am->CreateNtupleFColumn("ScintGap_mm");
  am->CreateNtupleFColumn("SourceDistance_mm");
  am->CreateNtupleSColumn("TyvekConfig");
  am->CreateNtupleSColumn("CoreMaterial");
  am->CreateNtupleIColumn("UseAcrylicShell");
  am->CreateNtupleSColumn("SensorMode");
  am->CreateNtupleFColumn("ScintThreshold_MeV");
  am->CreateNtupleFColumn("CoincidenceWindow_ns");
  am->CreateNtupleFColumn("IntegrationWindow_ns");
  am->CreateNtupleSColumn("OutputEventMode");
  am->CreateNtupleSColumn("IncidentDetail");
  am->CreateNtupleSColumn("PhotonBirthDetail");
  am->CreateNtupleIColumn("BoundaryDebug");
  am->CreateNtupleIColumn("MaxOpticalBounces");
  am->CreateNtupleIColumn("ChannelCount");
  am->CreateNtupleIColumn("CompressionLevel");
  am->CreateNtupleSColumn("AcrylicRindexDataset");
  am->CreateNtupleSColumn("AcrylicAbsDataset");
  am->CreateNtupleSColumn("TyvekDataset");
  am->CreateNtupleSColumn("GeneratorMode");
  am->CreateNtupleSColumn("CRYTimeMode");
  am->CreateNtupleSColumn("CRYConfig");
  am->CreateNtupleSColumn("Geant4Version");
  am->CreateNtupleSColumn("PhysicsList");
  am->CreateNtupleDColumn("RNGSeed");
  am->CreateNtupleSColumn("AirRindexDataset");
  am->CreateNtupleSColumn("WaterRindexDataset");
  am->CreateNtupleSColumn("WaterAbsDataset");
  am->CreateNtupleSColumn("WaterRayleighDataset");
  am->CreateNtupleSColumn("CouplingRindexDataset");
  am->CreateNtupleSColumn("SensorPDEDataset");
  am->CreateNtupleSColumn("GunParticle");
  am->CreateNtupleFColumn("GunEnergy_MeV");
  am->CreateNtupleFColumn("GunX_mm");
  am->CreateNtupleFColumn("GunY_mm");
  am->CreateNtupleFColumn("GunZ_mm");
  am->CreateNtupleFColumn("GunDirX");
  am->CreateNtupleFColumn("GunDirY");
  am->CreateNtupleFColumn("GunDirZ");
  am->CreateNtupleFColumn("GunTime_ns");
  am->CreateNtupleIColumn("GunUseAutoY");
  am->CreateNtupleFColumn("GunPolX");
  am->CreateNtupleFColumn("GunPolY");
  am->CreateNtupleFColumn("GunPolZ");
  am->CreateNtupleSColumn("SchemaVersion");
  am->CreateNtupleIColumn("NThreads");
  am->CreateNtupleSColumn("RNGEngine");
  am->CreateNtupleSColumn("CRYVersion");
  am->CreateNtupleFColumn("DefaultCut_mm");
  am->CreateNtupleIColumn("CerenkovEnabled");
  am->CreateNtupleIColumn("ScintillationEnabled");
  am->CreateNtupleIColumn("AbsorptionEnabled");
  am->CreateNtupleIColumn("RayleighEnabled");
  am->CreateNtupleIColumn("MieEnabled");
  am->CreateNtupleIColumn("BoundaryEnabled");
  am->CreateNtupleIColumn("WLSEnabled");
  am->CreateNtupleIColumn("WLS2Enabled");
  am->CreateNtupleFColumn("AcrylicAbsValidMin_nm");
  am->CreateNtupleFColumn("AcrylicAbsValidMax_nm");
  am->CreateNtupleSColumn("AcrylicAbsOutOfRangePolicy");
  am->CreateNtupleSColumn("CouplingAbsDataset");
  am->CreateNtupleSColumn("CouplingMaterialModel");
  am->CreateNtupleSColumn("SensorModel");
  am->CreateNtupleSColumn("ProjectRevision");
  am->CreateNtupleFColumn("AcrylicRindexValidMin_nm");
  am->CreateNtupleFColumn("AcrylicRindexValidMax_nm");
  am->CreateNtupleFColumn("CouplingRindexValidMin_nm");
  am->CreateNtupleFColumn("CouplingRindexValidMax_nm");
  am->CreateNtupleFColumn("CouplingAbsValidMin_nm");
  am->CreateNtupleFColumn("CouplingAbsValidMax_nm");
  am->CreateNtupleFColumn("WaterRindexValidMin_nm");
  am->CreateNtupleFColumn("WaterRindexValidMax_nm");
  am->CreateNtupleFColumn("WaterAbsValidMin_nm");
  am->CreateNtupleFColumn("WaterAbsValidMax_nm");
  am->CreateNtupleFColumn("WaterRayleighValidMin_nm");
  am->CreateNtupleFColumn("WaterRayleighValidMax_nm");
  am->CreateNtupleSColumn("WaterRayleighModelStatus");
  am->CreateNtupleSColumn("OpticalDataOutOfRangePolicy");
  am->CreateNtupleSColumn("CoreEntryExitSemantic");
  am->CreateNtupleSColumn("SensorPDEOperatingPoint");
  am->CreateNtupleSColumn("OpticalDataFingerprint_FNV1a64");

  // general-v1.8: additive profile-aware metadata (columns 99..153).
  am->CreateNtupleSColumn("MaterialProfileRegistryVersion");             // 99
  am->CreateNtupleSColumn("LegacyRunConfigCompatibility");               // 100
  CreateRoleColumns(am, "Core");                                         // 101..115
  am->CreateNtupleIColumn("UseOuterShell");                               // 116
  am->CreateNtupleFColumn("OuterShellThickness_mm");                      // 117
  CreateRoleColumns(am, "OuterShell");                                   // 118..132
  CreateRoleColumns(am, "Coupling");                                     // 133..147
  am->CreateNtupleFColumn("CoreProfileAbsMeasuredMin_nm");                  // 148
  am->CreateNtupleFColumn("CoreProfileAbsMeasuredMax_nm");                  // 149
  am->CreateNtupleFColumn("OuterShellProfileAbsMeasuredMin_nm");            // 150
  am->CreateNtupleFColumn("OuterShellProfileAbsMeasuredMax_nm");            // 151
  am->CreateNtupleFColumn("CouplingProfileAbsMeasuredMin_nm");              // 152
  am->CreateNtupleFColumn("CouplingProfileAbsMeasuredMax_nm");              // 153

  // general-v1.9: append-only Core-boundary recorder metadata (154..156).
  am->CreateNtupleSColumn("CoreBoundaryMode");                              // 154
  am->CreateNtupleSColumn("CoreBoundaryDetail");                            // 155
  am->CreateNtupleSColumn("CoreBoundarySemantic");                          // 156

  // general-v1.10: append-only build/source provenance (157..159).
  am->CreateNtupleSColumn("GitCommit");                                     // 157
  am->CreateNtupleSColumn("GitBranch");                                     // 158
  am->CreateNtupleIColumn("GitDirty");                                      // 159

  // general-v1.11: append-only flexible geometry/generator controls (160..163).
  am->CreateNtupleSColumn("ScintGapMode");                                  // 160
  am->CreateNtupleIColumn("WrapCouplingSides");                             // 161
  am->CreateNtupleFColumn("CouplingWrapThickness_mm");                      // 162
  am->CreateNtupleSColumn("CRYAxisMode");                                   // 163

  // general-v1.12: append-only trigger pulse-time mode, Tyvek air gap, and World half-size (164..168).
  am->CreateNtupleSColumn("TriggerPulseTimeMode");                          // 164
  am->CreateNtupleFColumn("TyvekAirGap_mm");                                // 165
  am->CreateNtupleFColumn("WorldHalfX_mm");                                 // 166
  am->CreateNtupleFColumn("WorldHalfY_mm");                                 // 167
  am->CreateNtupleFColumn("WorldHalfZ_mm");                                 // 168

  am->FinishNtuple(kRunConfig);

  am->CreateNtuple("ChannelMap", "Readout channel geometry");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("ChannelID");
  am->CreateNtupleIColumn("FaceID");
  am->CreateNtupleSColumn("FaceName");
  am->CreateNtupleIColumn("GridU");
  am->CreateNtupleIColumn("GridV");
  am->CreateNtupleFColumn("LocalU_mm");
  am->CreateNtupleFColumn("LocalV_mm");
  am->CreateNtupleFColumn("CenterX_mm");
  am->CreateNtupleFColumn("CenterY_mm");
  am->CreateNtupleFColumn("CenterZ_mm");
  am->CreateNtupleFColumn("NormalX");
  am->CreateNtupleFColumn("NormalY");
  am->CreateNtupleFColumn("NormalZ");
  am->CreateNtupleFColumn("SizeU_mm");
  am->CreateNtupleFColumn("SizeV_mm");
  am->CreateNtupleFColumn("EntranceCenterX_mm");
  am->CreateNtupleFColumn("EntranceCenterY_mm");
  am->CreateNtupleFColumn("EntranceCenterZ_mm");
  am->FinishNtuple(kChannelMap);

  am->CreateNtuple("VolumeMap", "Stable volume category map for this schema");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("VolumeID");
  am->CreateNtupleSColumn("VolumeName");
  am->CreateNtupleSColumn("MaterialName");
  am->FinishNtuple(kVolumeMap);

  am->CreateNtuple("RunStatistics", "Per-worker run counters; sum rows for run totals");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("WorkerThreadID");
  am->CreateNtupleIColumn("GeneratedEvents");
  am->CreateNtupleIColumn("TriggeredEvents");
  am->CreateNtupleIColumn("DetailedEvents");
  am->CreateNtupleDColumn("CRYSimulatedTime_s");
  am->FinishNtuple(kRunStatistics);

  am->CreateNtuple("BoundaryDebug", "Optical boundary log plus tagged first-Rayleigh debug rows; debug only");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("PhotonID");
  am->CreateNtupleIColumn("StepNumber");
  am->CreateNtupleIColumn("PreVolumeID");
  am->CreateNtupleIColumn("PostVolumeID");
  am->CreateNtupleIColumn("BoundaryStatus");
  am->CreateNtupleFColumn("Time_ns");
  am->CreateNtupleFColumn("X_mm");
  am->CreateNtupleFColumn("Y_mm");
  am->CreateNtupleFColumn("Z_mm");
  am->CreateNtupleFColumn("PreDirX");
  am->CreateNtupleFColumn("PreDirY");
  am->CreateNtupleFColumn("PreDirZ");
  am->CreateNtupleFColumn("PostDirX");
  am->CreateNtupleFColumn("PostDirY");
  am->CreateNtupleFColumn("PostDirZ");
  am->CreateNtupleFColumn("PrePolX");
  am->CreateNtupleFColumn("PrePolY");
  am->CreateNtupleFColumn("PrePolZ");
  am->CreateNtupleFColumn("PostPolX");
  am->CreateNtupleFColumn("PostPolY");
  am->CreateNtupleFColumn("PostPolZ");
  am->CreateNtupleSColumn("BoundaryStatusName");
  am->FinishNtuple(kBoundaryDebug);

  am->CreateNtuple("ReadoutPlaneConfig", "Configured readout layout per detector face");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("FaceID");
  am->CreateNtupleSColumn("FaceName");
  am->CreateNtupleIColumn("Enabled");
  am->CreateNtupleIColumn("AutoFill");
  am->CreateNtupleIColumn("NU");
  am->CreateNtupleIColumn("NV");
  am->CreateNtupleFColumn("PitchU_mm");
  am->CreateNtupleFColumn("PitchV_mm");
  am->CreateNtupleFColumn("OffsetU_mm");
  am->CreateNtupleFColumn("OffsetV_mm");
  am->CreateNtupleFColumn("GapU_mm");
  am->CreateNtupleFColumn("GapV_mm");
  am->CreateNtupleFColumn("MarginU_mm");
  am->CreateNtupleFColumn("MarginV_mm");
  am->FinishNtuple(kReadoutPlaneConfig);

  am->CreateNtuple("PrimaryTruth", "Lightweight non-optical primary truth aligned with the thin event tier");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("TrackID");
  am->CreateNtupleIColumn("PDG");
  am->CreateNtupleFColumn("VertexKE_MeV");
  am->CreateNtupleFColumn("VertexTime_ns");
  am->CreateNtupleFColumn("VertexX_mm");
  am->CreateNtupleFColumn("VertexY_mm");
  am->CreateNtupleFColumn("VertexZ_mm");
  am->CreateNtupleFColumn("DirX");
  am->CreateNtupleFColumn("DirY");
  am->CreateNtupleFColumn("DirZ");
  am->FinishNtuple(kPrimaryTruth);

  am->CreateNtuple("CoreBoundaryCrossing",
                   "First successful optical-photon exit from the Core logical volume");
  am->CreateNtupleIColumn("RunID");
  am->CreateNtupleIColumn("EventID");
  am->CreateNtupleIColumn("PhotonID");
  am->CreateNtupleIColumn("ParentTrackID");
  am->CreateNtupleIColumn("SourceTrackID");
  am->CreateNtupleIColumn("RootPrimaryTrackID");
  am->CreateNtupleIColumn("OriginVolumeID");
  am->CreateNtupleIColumn("FaceID");
  am->CreateNtupleFColumn("X_mm");
  am->CreateNtupleFColumn("Y_mm");
  am->CreateNtupleFColumn("Z_mm");
  am->CreateNtupleFColumn("LocalU_mm");
  am->CreateNtupleFColumn("LocalV_mm");
  am->CreateNtupleFColumn("DirX");
  am->CreateNtupleFColumn("DirY");
  am->CreateNtupleFColumn("DirZ");
  am->CreateNtupleFColumn("CosThetaNormal");
  am->CreateNtupleFColumn("Wavelength_nm");
  am->CreateNtupleFColumn("Time_ns");
  am->CreateNtupleFColumn("PolX");
  am->CreateNtupleFColumn("PolY");
  am->CreateNtupleFColumn("PolZ");
  am->FinishNtuple(kCoreBoundaryCrossing);
}

RunAction::~RunAction() = default;

void RunAction::CountEvent(G4bool triggered, G4bool detailsWritten) {
  fGeneratedEvents += 1;
  if (triggered) fTriggeredEvents += 1;
  if (detailsWritten) fDetailedEvents += 1;
}

void RunAction::BeginOfRunAction(const G4Run* run) {
  G4RunManager::GetRunManager()->SetRandomNumberStore(false);
  G4AccumulableManager::Instance()->Reset();

  auto* det = static_cast<const DetectorConstruction*>(
      G4RunManager::GetRunManager()->GetUserDetectorConstruction());
  auto* am = G4AnalysisManager::Instance();

  const auto* gen = dynamic_cast<const PrimaryGeneratorAction*>(
      G4RunManager::GetRunManager()->GetUserPrimaryGeneratorAction());
  const G4bool usesCRY = gen ? gen->GetGeneratorMode() == "CRY"
                             : G4Threading::IsMasterThread() && CherenkovMetadata::MasterUsesCRY;
  if (det && usesCRY) {
    std::istringstream config(gen ? std::string(gen->GetCRYConfigString())
                                 : CherenkovMetadata::MasterCRYConfig);
    std::string subbox;
    for (std::string key, value; config >> key >> value;) {
      if (key == "subboxLength") subbox = value;
    }
    if (!subbox.empty()) {
      const G4double halfSubbox = 0.5 * std::atof(subbox.c_str()) * m;
      const auto worldHalf = det->GetWorldHalfSize();
      if (!std::isfinite(halfSubbox) || halfSubbox <= 0.0 ||
          halfSubbox >= worldHalf.x() || halfSubbox >= worldHalf.z() ||
          std::abs(det->GetGunPosY()) >= worldHalf.y()) {
        G4Exception("RunAction::BeginOfRunAction", "CRYSubboxExceedsWorld", FatalException,
                    "CRY requires a positive subboxLength and a source plane strictly inside World. "
                    "Increase /detector/worldMinHalfSize or reduce subboxLength.");
        return;
      }
    }
  }

  if (det) {
    am->SetCompressionLevel(det->GetCompressionLevel());
    const G4String file = det->GetOutputFileName() + "_run" +
                          std::to_string(run->GetRunID());
    am->SetFileName(file);
  }
  if (!am->OpenFile()) {
    G4Exception("RunAction::BeginOfRunAction", "RootOutputOpen", FatalException,
                "Failed to open the ROOT output file.");
    return;
  }

  fCRYTimeStart_s = (gen && gen->GetGeneratorMode() == "CRY")
      ? gen->GetCRYTimeSimulated() : 0.0;

  if (!det || !IsSingleWriterWorker()) return;

  const auto core = det->GetCoreFullSize();
  const auto scint = det->GetScintSize();
  const auto readout = det->GetReadoutSize();
  const auto coupling = det->GetCouplingSize();
  const auto hole = det->GetTyvekHoleSize();

  am->FillNtupleIColumn(kRunConfig,0,run->GetRunID());
  am->FillNtupleIColumn(kRunConfig,1,static_cast<G4int>(det->GetGeometryVersion()));
  am->FillNtupleFColumn(kRunConfig,2,core.x()/mm);
  am->FillNtupleFColumn(kRunConfig,3,core.y()/mm);
  am->FillNtupleFColumn(kRunConfig,4,core.z()/mm);
  am->FillNtupleFColumn(kRunConfig,5,scint.x()/mm);
  am->FillNtupleFColumn(kRunConfig,6,scint.y()/mm);
  am->FillNtupleFColumn(kRunConfig,7,scint.z()/mm);
  am->FillNtupleFColumn(kRunConfig,8,readout.x()/mm);
  am->FillNtupleFColumn(kRunConfig,9,readout.y()/mm);
  am->FillNtupleFColumn(kRunConfig,10,readout.z()/mm);
  am->FillNtupleFColumn(kRunConfig,11,coupling.x()/mm);
  am->FillNtupleFColumn(kRunConfig,12,coupling.y()/mm);
  am->FillNtupleFColumn(kRunConfig,13,coupling.z()/mm);
  am->FillNtupleFColumn(kRunConfig,14,hole.x()/mm);
  am->FillNtupleFColumn(kRunConfig,15,hole.y()/mm);
  am->FillNtupleFColumn(kRunConfig,16,det->GetUseOuterShell() ? det->GetOuterShellThickness()/mm : 0.0);
  am->FillNtupleFColumn(kRunConfig,17,det->GetTyvekThickness()/mm);
  am->FillNtupleFColumn(kRunConfig,18,det->GetScintGap()/mm);
  am->FillNtupleFColumn(kRunConfig,19,det->GetSourceDistance()/mm);
  am->FillNtupleSColumn(kRunConfig,20,det->GetTyvekConfig());
  am->FillNtupleSColumn(kRunConfig,21,det->GetCoreMaterialName());
  am->FillNtupleIColumn(kRunConfig,22,det->GetUseOuterShell()?1:0);
  am->FillNtupleSColumn(kRunConfig,23,det->GetSensorMode());
  am->FillNtupleFColumn(kRunConfig,24,det->GetScintThreshold()/MeV);
  am->FillNtupleFColumn(kRunConfig,25,det->GetCoincidenceWindow()/ns);
  am->FillNtupleFColumn(kRunConfig,26,det->GetScintIntegrationWindow()/ns);
  am->FillNtupleSColumn(kRunConfig,27,det->GetOutputEventMode());
  am->FillNtupleSColumn(kRunConfig,28,det->GetIncidentDetail());
  am->FillNtupleSColumn(kRunConfig,29,det->GetPhotonBirthDetail());
  am->FillNtupleIColumn(kRunConfig,30,det->GetBoundaryDebug()?1:0);
  am->FillNtupleIColumn(kRunConfig,31,det->GetMaxOpticalBounces());
  am->FillNtupleIColumn(kRunConfig,32,det->GetChannelCount());
  am->FillNtupleIColumn(kRunConfig,33,det->GetCompressionLevel());
  am->FillNtupleSColumn(kRunConfig,34,det->GetAcrylicRindexDataset());
  am->FillNtupleSColumn(kRunConfig,35,det->GetAcrylicAbsDataset());
  am->FillNtupleSColumn(kRunConfig,36,det->GetTyvekDataset());
  am->FillNtupleSColumn(kRunConfig,37,gen ? gen->GetGeneratorMode() : "Unknown");
  am->FillNtupleSColumn(kRunConfig,38,gen ? gen->GetTimeMode() : "Unknown");
  am->FillNtupleSColumn(kRunConfig,39,gen ? gen->GetCRYConfigString() : "");
  am->FillNtupleSColumn(kRunConfig,40,G4Version);
  am->FillNtupleSColumn(kRunConfig,41,"FTFP_BERT+G4EmStandardPhysics_option4+G4OpticalPhysics");
  am->FillNtupleDColumn(kRunConfig,42,static_cast<G4double>(CherenkovMetadata::InitialSeed.load()));
  am->FillNtupleSColumn(kRunConfig,43,det->GetAirRindexDataset());
  am->FillNtupleSColumn(kRunConfig,44,det->GetWaterRindexDataset());
  am->FillNtupleSColumn(kRunConfig,45,det->GetWaterAbsDataset());
  am->FillNtupleSColumn(kRunConfig,46,det->GetWaterRayleighDataset());
  am->FillNtupleSColumn(kRunConfig,47,det->GetCouplingRindexDataset());
  am->FillNtupleSColumn(kRunConfig,48,det->GetSensorPdeDataset());

  G4ThreeVector gunPos;
  G4ThreeVector gunDir(0., -1., 0.);
  G4double gunEnergy = 0.0;
  G4double gunTime = 0.0;
  G4bool gunAutoY = false;
  G4ThreeVector gunPol(1., 0., 0.);
  G4String gunParticle;
  if (gen) {
    gunPos = gen->GetGunPosition();
    gunDir = gen->GetGunDirection();
    gunEnergy = gen->GetGunEnergy();
    gunTime = gen->GetGunTime();
    gunAutoY = gen->GetGunUseAutoY();
    gunPol = gen->GetGunPolarization();
    gunParticle = gen->GetGunParticleName();
    if (gunAutoY) gunPos.setY(det->GetGunPosY());
  }
  am->FillNtupleSColumn(kRunConfig,49,gunParticle);
  am->FillNtupleFColumn(kRunConfig,50,gunEnergy/MeV);
  am->FillNtupleFColumn(kRunConfig,51,gunPos.x()/mm);
  am->FillNtupleFColumn(kRunConfig,52,gunPos.y()/mm);
  am->FillNtupleFColumn(kRunConfig,53,gunPos.z()/mm);
  am->FillNtupleFColumn(kRunConfig,54,gunDir.x());
  am->FillNtupleFColumn(kRunConfig,55,gunDir.y());
  am->FillNtupleFColumn(kRunConfig,56,gunDir.z());
  am->FillNtupleFColumn(kRunConfig,57,gunTime/ns);
  am->FillNtupleIColumn(kRunConfig,58,gunAutoY?1:0);
  am->FillNtupleFColumn(kRunConfig,59,gunPol.x());
  am->FillNtupleFColumn(kRunConfig,60,gunPol.y());
  am->FillNtupleFColumn(kRunConfig,61,gunPol.z());

  auto* runManager = G4RunManager::GetRunManager();
  G4int nThreads = 1;
#ifdef G4MULTITHREADED
  if (G4Threading::IsMultithreadedApplication()) {
    if (auto* masterRunManager = G4MTRunManager::GetMasterRunManager()) {
      nThreads = masterRunManager->GetNumberOfThreads();
    }
  }
#endif
  const auto* physics = runManager->GetUserPhysicsList();
  const G4double defaultCut = physics ? physics->GetDefaultCutValue() : -1.0;
  const auto* optical = G4OpticalParameters::Instance();

  am->FillNtupleSColumn(kRunConfig,62,"general-v1.12");
  am->FillNtupleIColumn(kRunConfig,63,nThreads);
  am->FillNtupleSColumn(kRunConfig,64,"CLHEP::RanecuEngine");
  am->FillNtupleSColumn(kRunConfig,65,"1.7");
  am->FillNtupleFColumn(kRunConfig,66,defaultCut >= 0.0 ? defaultCut/mm : -1.0);
  am->FillNtupleIColumn(kRunConfig,67,optical->GetProcessActivation("Cerenkov") ? 1 : 0);
  am->FillNtupleIColumn(kRunConfig,68,optical->GetProcessActivation("Scintillation") ? 1 : 0);
  am->FillNtupleIColumn(kRunConfig,69,optical->GetProcessActivation("OpAbsorption") ? 1 : 0);
  am->FillNtupleIColumn(kRunConfig,70,optical->GetProcessActivation("OpRayleigh") ? 1 : 0);
  am->FillNtupleIColumn(kRunConfig,71,optical->GetProcessActivation("OpMieHG") ? 1 : 0);
  am->FillNtupleIColumn(kRunConfig,72,optical->GetProcessActivation("OpBoundary") ? 1 : 0);
  am->FillNtupleIColumn(kRunConfig,73,optical->GetProcessActivation("OpWLS") ? 1 : 0);
  am->FillNtupleIColumn(kRunConfig,74,optical->GetProcessActivation("OpWLS2") ? 1 : 0);

  const auto acrAbsRange = det->GetDatasetWavelengthRange(det->GetAcrylicAbsDataset());
  const auto acrRindexRange = det->GetDatasetWavelengthRange(det->GetAcrylicRindexDataset());
  const auto coupRindexRange = det->GetDatasetWavelengthRange(det->GetCouplingRindexDataset());
  const auto coupAbsRange = det->GetDatasetWavelengthRange(det->GetCouplingAbsDataset());
  const auto waterRindexRange = det->GetDatasetWavelengthRange(det->GetWaterRindexDataset());
  const auto waterAbsRange = det->GetDatasetWavelengthRange(det->GetWaterAbsDataset());
  const auto waterRayleighRange = det->GetDatasetWavelengthRange(det->GetWaterRayleighDataset());

  const auto* waterProfile = det->GetMaterialProfile("Water_Default");
  const auto* coreProfile = det->GetMaterialProfile(det->GetCoreProfileName());
  const auto* shellProfile = det->GetMaterialProfile(det->GetOuterShellProfileName());
  const auto* couplingProfile = det->GetMaterialProfile(det->GetCouplingProfileName());

  const G4bool isDirectSiPM = (det->GetSensorMode() == "DirectSiPM");
  am->FillNtupleFColumn(kRunConfig,75,static_cast<G4float>(acrAbsRange.first));
  am->FillNtupleFColumn(kRunConfig,76,static_cast<G4float>(acrAbsRange.second));
  am->FillNtupleSColumn(kRunConfig,77,"Geant4EndpointClamp; validity stored explicitly");
  am->FillNtupleSColumn(kRunConfig,78,det->GetCouplingAbsDataset());
  am->FillNtupleSColumn(kRunConfig,79,couplingProfile ? couplingProfile->materialLabel : "");
  am->FillNtupleSColumn(kRunConfig,80,isDirectSiPM ? "Hamamatsu_S13360-3050CS_effective_PDE" : "ConcentratorInput_Aperture");
  am->FillNtupleSColumn(kRunConfig,81,CherenkovBuildInfo::ProjectRevision);
  am->FillNtupleFColumn(kRunConfig,82,static_cast<G4float>(acrRindexRange.first));
  am->FillNtupleFColumn(kRunConfig,83,static_cast<G4float>(acrRindexRange.second));
  am->FillNtupleFColumn(kRunConfig,84,static_cast<G4float>(coupRindexRange.first));
  am->FillNtupleFColumn(kRunConfig,85,static_cast<G4float>(coupRindexRange.second));
  am->FillNtupleFColumn(kRunConfig,86,static_cast<G4float>(coupAbsRange.first));
  am->FillNtupleFColumn(kRunConfig,87,static_cast<G4float>(coupAbsRange.second));
  am->FillNtupleFColumn(kRunConfig,88,static_cast<G4float>(waterRindexRange.first));
  am->FillNtupleFColumn(kRunConfig,89,static_cast<G4float>(waterRindexRange.second));
  am->FillNtupleFColumn(kRunConfig,90,static_cast<G4float>(waterAbsRange.first));
  am->FillNtupleFColumn(kRunConfig,91,static_cast<G4float>(waterAbsRange.second));
  am->FillNtupleFColumn(kRunConfig,92,static_cast<G4float>(waterRayleighRange.first));
  am->FillNtupleFColumn(kRunConfig,93,static_cast<G4float>(waterRayleighRange.second));
  am->FillNtupleSColumn(kRunConfig,94,waterProfile ? waterProfile->rayleighStatus : "");
  am->FillNtupleSColumn(kRunConfig,95,"Geant4EndpointClamp; compare photon wavelengths to per-dataset valid ranges");
  am->FillNtupleSColumn(kRunConfig,96,"CoreLogicalVolumeBoundary");
  am->FillNtupleSColumn(kRunConfig,97,isDirectSiPM ? "Hamamatsu_typical_PDE_curve_Vover=3V" : "NotApplicable");
  am->FillNtupleSColumn(kRunConfig,98,det->GetOpticalDataFingerprint());

  am->FillNtupleSColumn(kRunConfig,99,det->GetMaterialProfileRegistryVersion());
  am->FillNtupleSColumn(kRunConfig,100,"general-v1.6 RunConfig columns 0-98 preserved");
  FillRoleColumns(am, kRunConfig, 101, coreProfile, det);
  am->FillNtupleIColumn(kRunConfig,116,det->GetUseOuterShell()?1:0);
  am->FillNtupleFColumn(kRunConfig,117,det->GetUseOuterShell() ? det->GetOuterShellThickness()/mm : 0.0);
  FillRoleColumns(am, kRunConfig, 118, shellProfile, det);
  FillRoleColumns(am, kRunConfig, 133, couplingProfile, det);

  const auto coreAbsMeasuredRange = MeasuredAbsRangeOrUnset(coreProfile);
  const auto shellAbsMeasuredRange = MeasuredAbsRangeOrUnset(shellProfile);
  const auto couplingAbsMeasuredRange = MeasuredAbsRangeOrUnset(couplingProfile);
  am->FillNtupleFColumn(kRunConfig,148,static_cast<G4float>(coreAbsMeasuredRange.first));
  am->FillNtupleFColumn(kRunConfig,149,static_cast<G4float>(coreAbsMeasuredRange.second));
  am->FillNtupleFColumn(kRunConfig,150,static_cast<G4float>(shellAbsMeasuredRange.first));
  am->FillNtupleFColumn(kRunConfig,151,static_cast<G4float>(shellAbsMeasuredRange.second));
  am->FillNtupleFColumn(kRunConfig,152,static_cast<G4float>(couplingAbsMeasuredRange.first));
  am->FillNtupleFColumn(kRunConfig,153,static_cast<G4float>(couplingAbsMeasuredRange.second));

  am->FillNtupleSColumn(kRunConfig,154,det->GetCoreBoundaryMode());
  am->FillNtupleSColumn(kRunConfig,155,det->GetCoreBoundaryDetail());
  am->FillNtupleSColumn(
      kRunConfig,156,
      "FirstSuccessfulCoreExit; post-boundary position/direction/polarization; "
      "FaceID convention +X,-X,+Z,-Z,+Y,-Y");
  am->FillNtupleSColumn(kRunConfig,157,CherenkovBuildInfo::GitCommit);
  am->FillNtupleSColumn(kRunConfig,158,CherenkovBuildInfo::GitBranch);
  am->FillNtupleIColumn(kRunConfig,159,CherenkovBuildInfo::GitDirty);

  am->FillNtupleSColumn(kRunConfig,160,det->GetScintGapMode());
  am->FillNtupleIColumn(kRunConfig,161,det->GetWrapCouplingSides()?1:0);
  am->FillNtupleFColumn(kRunConfig,162,
      static_cast<G4float>(det->GetWrapCouplingSides()
          ? det->EffectiveCouplingWrapThickness()/mm
          : det->GetCouplingWrapThickness()/mm));
  am->FillNtupleSColumn(kRunConfig,163,gen ? gen->GetCryAxisMode() : "Unknown");

  am->FillNtupleSColumn(kRunConfig,164,det->GetTriggerPulseTimeMode());
  am->FillNtupleFColumn(kRunConfig,165,det->GetTyvekAirGap()/mm);
  const auto worldHalf = det->GetWorldHalfSize();
  am->FillNtupleFColumn(kRunConfig,166,worldHalf.x()/mm);
  am->FillNtupleFColumn(kRunConfig,167,worldHalf.y()/mm);
  am->FillNtupleFColumn(kRunConfig,168,worldHalf.z()/mm);

  am->AddNtupleRow(kRunConfig);

  const auto& planes = det->GetPlaneConfigs();
  for (G4int face = 0; face < 6; ++face) {
    const auto& p = planes[face];
    am->FillNtupleIColumn(kReadoutPlaneConfig,0,run->GetRunID());
    am->FillNtupleIColumn(kReadoutPlaneConfig,1,face);
    am->FillNtupleSColumn(kReadoutPlaneConfig,2,det->FaceName(face));
    am->FillNtupleIColumn(kReadoutPlaneConfig,3,p.enabled?1:0);
    am->FillNtupleIColumn(kReadoutPlaneConfig,4,p.autoFill?1:0);
    am->FillNtupleIColumn(kReadoutPlaneConfig,5,p.nU);
    am->FillNtupleIColumn(kReadoutPlaneConfig,6,p.nV);
    am->FillNtupleFColumn(kReadoutPlaneConfig,7,p.pitchU/mm);
    am->FillNtupleFColumn(kReadoutPlaneConfig,8,p.pitchV/mm);
    am->FillNtupleFColumn(kReadoutPlaneConfig,9,p.offsetU/mm);
    am->FillNtupleFColumn(kReadoutPlaneConfig,10,p.offsetV/mm);
    am->FillNtupleFColumn(kReadoutPlaneConfig,11,p.gapU/mm);
    am->FillNtupleFColumn(kReadoutPlaneConfig,12,p.gapV/mm);
    am->FillNtupleFColumn(kReadoutPlaneConfig,13,p.marginU/mm);
    am->FillNtupleFColumn(kReadoutPlaneConfig,14,p.marginV/mm);
    am->AddNtupleRow(kReadoutPlaneConfig);
  }

  for (const auto& ch : det->GetChannelMap()) {
    am->FillNtupleIColumn(kChannelMap,0,run->GetRunID());
    am->FillNtupleIColumn(kChannelMap,1,ch.channelID);
    am->FillNtupleIColumn(kChannelMap,2,ch.faceID);
    am->FillNtupleSColumn(kChannelMap,3,det->FaceName(ch.faceID));
    am->FillNtupleIColumn(kChannelMap,4,ch.gridU);
    am->FillNtupleIColumn(kChannelMap,5,ch.gridV);
    am->FillNtupleFColumn(kChannelMap,6,ch.localU/mm);
    am->FillNtupleFColumn(kChannelMap,7,ch.localV/mm);
    am->FillNtupleFColumn(kChannelMap,8,ch.center.x()/mm);
    am->FillNtupleFColumn(kChannelMap,9,ch.center.y()/mm);
    am->FillNtupleFColumn(kChannelMap,10,ch.center.z()/mm);
    am->FillNtupleFColumn(kChannelMap,11,ch.normal.x());
    am->FillNtupleFColumn(kChannelMap,12,ch.normal.y());
    am->FillNtupleFColumn(kChannelMap,13,ch.normal.z());
    am->FillNtupleFColumn(kChannelMap,14,ch.sizeU/mm);
    am->FillNtupleFColumn(kChannelMap,15,ch.sizeV/mm);
    am->FillNtupleFColumn(kChannelMap,16,ch.entranceCenter.x()/mm);
    am->FillNtupleFColumn(kChannelMap,17,ch.entranceCenter.y()/mm);
    am->FillNtupleFColumn(kChannelMap,18,ch.entranceCenter.z()/mm);
    am->AddNtupleRow(kChannelMap);
  }

  for (const auto& v : det->GetVolumeMap()) {
    am->FillNtupleIColumn(kVolumeMap,0,run->GetRunID());
    am->FillNtupleIColumn(kVolumeMap,1,v.volumeID);
    am->FillNtupleSColumn(kVolumeMap,2,v.name);
    am->FillNtupleSColumn(kVolumeMap,3,v.materialName);
    am->AddNtupleRow(kVolumeMap);
  }
}

void RunAction::EndOfRunAction(const G4Run* run) {
  auto* accum = G4AccumulableManager::Instance();
  auto* am = G4AnalysisManager::Instance();

  const G4bool eventProcessingInstance =
      !G4Threading::IsMultithreadedApplication() || !IsMaster();

  if (eventProcessingInstance) {
    const auto* gen = dynamic_cast<const PrimaryGeneratorAction*>(
        G4RunManager::GetRunManager()->GetUserPrimaryGeneratorAction());
    if (gen && gen->GetGeneratorMode() == "CRY") {
      const G4double elapsed = gen->GetCRYTimeSimulated() - fCRYTimeStart_s;
      if (elapsed >= 0.0) fCRYSimulatedTime_s += elapsed;
    }

    const G4int workerID = G4Threading::IsMultithreadedApplication()
        ? G4Threading::G4GetThreadId() : 0;
    am->FillNtupleIColumn(kRunStatistics,0,run->GetRunID());
    am->FillNtupleIColumn(kRunStatistics,1,workerID);
    am->FillNtupleIColumn(kRunStatistics,2,fGeneratedEvents.GetValue());
    am->FillNtupleIColumn(kRunStatistics,3,fTriggeredEvents.GetValue());
    am->FillNtupleIColumn(kRunStatistics,4,fDetailedEvents.GetValue());
    am->FillNtupleDColumn(kRunStatistics,5,fCRYSimulatedTime_s.GetValue());
    am->AddNtupleRow(kRunStatistics);
  }

  if (IsMaster()) accum->Merge();

  const auto written = am->Write();
  const auto closed = am->CloseFile();
  if (!written || !closed) {
    G4Exception("RunAction::EndOfRunAction", "RootOutputFinalize", FatalException,
                "Failed to write or close the ROOT output file.");
  }
}
