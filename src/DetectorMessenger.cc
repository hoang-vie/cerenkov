#include "DetectorMessenger.hh"
#include "DetectorConstruction.hh"

#include "G4Exception.hh"
#include "G4RunManager.hh"
#include "G4StateManager.hh"
#include "G4Threading.hh"
#include "G4UIcmdWith3VectorAndUnit.hh"
#include "G4UIcmdWithABool.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIdirectory.hh"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <optional>
#include <sstream>

namespace {
std::optional<G4bool> ParseBoolToken(G4String token) {
  std::transform(token.begin(), token.end(), token.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (token == "1" || token == "true" || token == "on" || token == "yes") return true;
  if (token == "0" || token == "false" || token == "off" || token == "no") return false;
  return std::nullopt;
}

void FailCommand(G4UIcommand* command, const char* message) {
  G4ExceptionDescription description;
  description << message;
  command->CommandFailed(description);
}
}  // namespace

DetectorMessenger::DetectorMessenger(DetectorConstruction* detector)
  : fDetector(detector) {
  fDetectorDir = new G4UIdirectory("/detector/");
  fReadoutDir = new G4UIdirectory("/readout/");
  fTriggerDir = new G4UIdirectory("/trigger/");
  fOutputDir = new G4UIdirectory("/output/");

  fTyvekPositionCmd = new G4UIcmdWithAString("/detector/tyvekPosition", this);
  fTyvekPositionCmd->SetCandidates("Inside Outside");

  fCoreMaterialCmd = new G4UIcmdWithAString("/detector/coreMaterial", this);
  fCoreMaterialCmd->SetCandidates("Water Acrylic PMMA");
  fCoreMaterialCmd->SetGuidance(
      "Convenience material alias. Prefer /detector/coreProfile for reproducible curated profiles.");

  fCoreProfileCmd = new G4UIcmdWithAString("/detector/coreProfile", this);
  fCoreProfileCmd->SetCandidates("Water_Default PMMA_SNO_A");
  fCoreProfileCmd->SetGuidance(
      "Canonical curated bulk-material profile for the Core.");

  fCoreSizeCmd = new G4UIcmdWith3VectorAndUnit("/detector/coreSize", this);
  fCoreSizeCmd->SetDefaultUnit("mm");

  fScintSizeCmd = new G4UIcmdWith3VectorAndUnit("/detector/scintSize", this);
  fScintSizeCmd->SetDefaultUnit("mm");

  fReadoutSizeCmd = new G4UIcmdWith3VectorAndUnit("/detector/readoutSize", this);
  fReadoutSizeCmd->SetDefaultUnit("mm");

  fLegacySipmSizeCmd = new G4UIcmdWith3VectorAndUnit("/detector/sipmSize", this);
  fLegacySipmSizeCmd->SetDefaultUnit("mm");

  fLegacySipmPitchCmd = new G4UIcmdWithADoubleAndUnit("/detector/sipmPitch", this);
  fLegacySipmPitchCmd->SetDefaultUnit("mm");

  fHoleSizeCmd = new G4UIcmdWith3VectorAndUnit("/detector/tyvekHoleSize", this);
  fHoleSizeCmd->SetDefaultUnit("mm");
  fHoleSizeCmd->SetGuidance(
      "X/Y define the Tyvek readout opening; Z is ignored by geometry.");

  fCouplingSizeCmd = new G4UIcmdWith3VectorAndUnit("/detector/couplingSize", this);
  fCouplingSizeCmd->SetDefaultUnit("mm");

  fWrapCouplingSidesCmd = new G4UIcmdWithABool("/detector/wrapCouplingSides", this);
  fWrapCouplingSidesCmd->SetGuidance(
      "Enclose exposed coupling pad side walls in a Tyvek-surface collar to prevent World edge leakage.");

  fCouplingWrapThicknessCmd = new G4UIcmdWithADoubleAndUnit("/detector/couplingWrapThickness", this);
  fCouplingWrapThicknessCmd->SetDefaultUnit("mm");
  fCouplingWrapThicknessCmd->SetParameterName("couplingWrapThickness", false);
  fCouplingWrapThicknessCmd->SetRange("couplingWrapThickness>=0");
  fCouplingWrapThicknessCmd->SetGuidance(
      "Collar thickness for /detector/wrapCouplingSides (0 = follow tyvekThickness, or 0.1 mm).");

  fOuterShellThicknessCmd = new G4UIcmdWithADoubleAndUnit("/detector/outerShellThickness", this);
  fOuterShellThicknessCmd->SetDefaultUnit("mm");
  fOuterShellThicknessCmd->SetParameterName("outerShellThickness", false);
  fOuterShellThicknessCmd->SetRange("outerShellThickness>=0");
  fOuterShellThicknessCmd->SetGuidance("Thickness of the optional outer shell.");

  fUseOuterShellCmd = new G4UIcmdWithABool("/detector/useOuterShell", this);
  fUseOuterShellCmd->SetGuidance("Enable/disable the optional outer shell.");

  fOuterShellProfileCmd = new G4UIcmdWithAString("/detector/outerShellProfile", this);
  fOuterShellProfileCmd->SetCandidates("PMMA_SNO_A");
  fOuterShellProfileCmd->SetGuidance("Curated bulk-material profile for OuterShell.");

  fLegacyAcrylicThicknessCmd = new G4UIcmdWithADoubleAndUnit("/detector/setAcrylicThickness", this);
  fLegacyAcrylicThicknessCmd->SetDefaultUnit("mm");
  fLegacyAcrylicThicknessCmd->SetGuidance("Legacy alias of /detector/outerShellThickness.");

  fLegacyUseAcrylicShellCmd = new G4UIcmdWithABool("/detector/useAcrylicShell", this);
  fLegacyUseAcrylicShellCmd->SetGuidance("Legacy alias of /detector/useOuterShell.");

  fTyvekThicknessCmd = new G4UIcmdWithADoubleAndUnit("/detector/setTyvekThickness", this);
  fTyvekThicknessCmd->SetDefaultUnit("mm");

  fTyvekAirGapCmd = new G4UIcmdWithADoubleAndUnit("/detector/tyvekAirGap", this);
  fTyvekAirGapCmd->SetDefaultUnit("mm");
  fTyvekAirGapCmd->SetParameterName("gap", false);
  fTyvekAirGapCmd->SetRange("gap>=0");
  fTyvekAirGapCmd->SetGuidance("Air gap between the radiator or shell and Outside Tyvek.");

  fWorldMinHalfSizeCmd = new G4UIcmdWith3VectorAndUnit("/detector/worldMinHalfSize", this);
  fWorldMinHalfSizeCmd->SetDefaultUnit("mm");
  fWorldMinHalfSizeCmd->SetParameterName("x", "y", "z", false);
  fWorldMinHalfSizeCmd->SetRange("x>=0 && y>=0 && z>=0");
  fWorldMinHalfSizeCmd->SetGuidance("Minimum World half-sizes along X, Y and Z.");

  fLegacySiPMOffsetCmd = new G4UIcmdWithADoubleAndUnit("/detector/setSiPMOffsetY", this);
  fLegacySiPMOffsetCmd->SetDefaultUnit("mm");

  fScintGapCmd = new G4UIcmdWithADoubleAndUnit("/detector/scintGap", this);
  fScintGapCmd->SetDefaultUnit("mm");

  fScintGapModeCmd = new G4UIcmdWithAString("/detector/scintGapMode", this);
  fScintGapModeCmd->SetCandidates("fixedRadiatorGap fixedCoreGap autoEnvelope stackEnvelope");
  fScintGapModeCmd->SetGuidance(
      "Reference plane for scintGap: fixedRadiatorGap (default, independent of couplingZ), "
      "fixedCoreGap, autoEnvelope (present +Y/-Y layers), or stackEnvelope (v1 formula).");

  fSourceDistanceCmd = new G4UIcmdWithADoubleAndUnit("/detector/sourceDistance", this);
  fSourceDistanceCmd->SetDefaultUnit("mm");

  fCouplingProfileCmd = new G4UIcmdWithAString("/detector/couplingProfile", this);
  fCouplingProfileCmd->SetCandidates("PDMS_Generic");
  fCouplingProfileCmd->SetGuidance("Curated bulk-material profile for optical coupling.");

  fCouplingFileCmd = new G4UIcmdWithAString("/detector/couplingFile", this);
  fCouplingFileCmd->SetGuidance("Expert override of the active coupling profile RINDEX dataset.");

  fWaterRayleighFileCmd = new G4UIcmdWithAString("/detector/waterRayleighFile", this);
  fWaterRayleighFileCmd->SetGuidance(
      "Validation override of Water_Default RAYLEIGH using a data/ basename.");

  fPmmaAbsFileCmd = new G4UIcmdWithAString("/detector/pmmaAbsFile", this);
  fPmmaAbsFileCmd->SetGuidance(
      "Validation override of PMMA_SNO_A ABSLENGTH using a data/ basename.");

  fSensorModeCmd = new G4UIcmdWithAString("/detector/sensorMode", this);
  fSensorModeCmd->SetCandidates("DirectSiPM SiPM ConcentratorInput");

  fUniformGridCmd = new G4UIcmdWithAString("/readout/uniformGrid", this);
  fUniformGridCmd->SetGuidance("nU nV pitchU_mm pitchV_mm");

  fPlaneGridCmd = new G4UIcmdWithAString("/readout/planeGrid", this);
  fPlaneGridCmd->SetGuidance("face enabled nU nV pitchU_mm pitchV_mm offsetU_mm offsetV_mm");

  fPlaneAutoCmd = new G4UIcmdWithAString("/readout/planeAuto", this);
  fPlaneAutoCmd->SetGuidance("face enabled gapU_mm gapV_mm marginU_mm marginV_mm");

  fScintThresholdCmd = new G4UIcmdWithADoubleAndUnit("/trigger/scintThreshold", this);
  fScintThresholdCmd->SetDefaultUnit("MeV");
  fScintThresholdCmd->SetParameterName("scintThreshold", false);
  fScintThresholdCmd->SetRange("scintThreshold>=0");

  fCoincidenceWindowCmd = new G4UIcmdWithADoubleAndUnit("/trigger/coincidenceWindow", this);
  fCoincidenceWindowCmd->SetDefaultUnit("ns");
  fCoincidenceWindowCmd->SetParameterName("coincidenceWindow", false);
  fCoincidenceWindowCmd->SetRange("coincidenceWindow>=0");

  fIntegrationWindowCmd = new G4UIcmdWithADoubleAndUnit("/trigger/integrationWindow", this);
  fIntegrationWindowCmd->SetDefaultUnit("ns");
  fTriggerPulseTimeModeCmd = new G4UIcmdWithAString("/trigger/pulseTimeMode", this);
  fTriggerPulseTimeModeCmd->SetCandidates("firstDeposit thresholdCrossing");
  fIntegrationWindowCmd->SetParameterName("integrationWindow", false);
  fIntegrationWindowCmd->SetRange("integrationWindow>=0");

  fEventModeCmd = new G4UIcmdWithAString("/output/eventMode", this);
  fEventModeCmd->SetCandidates("triggered thinAll fullAll");

  fIncidentDetailCmd = new G4UIcmdWithAString("/output/incidentDetail", this);
  fIncidentDetailCmd->SetCandidates("auto minimal phaseSpace");

  fPhotonBirthDetailCmd = new G4UIcmdWithAString("/output/photonBirthDetail", this);
  fPhotonBirthDetailCmd->SetCandidates("basic full");

  fCoreBoundaryModeCmd = new G4UIcmdWithAString("/output/coreBoundaryMode", this);
  fCoreBoundaryModeCmd->SetCandidates("off firstExit");

  fCoreBoundaryDetailCmd = new G4UIcmdWithAString("/output/coreBoundaryDetail", this);
  fCoreBoundaryDetailCmd->SetCandidates("basic phaseSpace");

  fBoundaryDebugCmd = new G4UIcmdWithABool("/output/boundaryDebug", this);

  fMaxBouncesCmd = new G4UIcmdWithAnInteger("/output/maxOpticalBounces", this);
  fMaxBouncesCmd->SetParameterName("maxOpticalBounces", false);
  fMaxBouncesCmd->SetRange("maxOpticalBounces>=0");

  fFileNameCmd = new G4UIcmdWithAString("/output/fileName", this);

  fCompressionCmd = new G4UIcmdWithAnInteger("/output/compressionLevel", this);
  fCompressionCmd->SetParameterName("compressionLevel", false);
  fCompressionCmd->SetRange("compressionLevel>=0 && compressionLevel<=9");

  for (auto* cmd : {
      static_cast<G4UIcommand*>(fTyvekPositionCmd),
      static_cast<G4UIcommand*>(fCoreMaterialCmd),
      static_cast<G4UIcommand*>(fCoreProfileCmd),
      static_cast<G4UIcommand*>(fCoreSizeCmd),
      static_cast<G4UIcommand*>(fScintSizeCmd),
      static_cast<G4UIcommand*>(fReadoutSizeCmd),
      static_cast<G4UIcommand*>(fLegacySipmSizeCmd),
      static_cast<G4UIcommand*>(fLegacySipmPitchCmd),
      static_cast<G4UIcommand*>(fHoleSizeCmd),
      static_cast<G4UIcommand*>(fCouplingSizeCmd),
      static_cast<G4UIcommand*>(fWrapCouplingSidesCmd),
      static_cast<G4UIcommand*>(fCouplingWrapThicknessCmd),
      static_cast<G4UIcommand*>(fOuterShellThicknessCmd),
      static_cast<G4UIcommand*>(fUseOuterShellCmd),
      static_cast<G4UIcommand*>(fOuterShellProfileCmd),
      static_cast<G4UIcommand*>(fLegacyAcrylicThicknessCmd),
      static_cast<G4UIcommand*>(fLegacyUseAcrylicShellCmd),
      static_cast<G4UIcommand*>(fTyvekThicknessCmd),
      static_cast<G4UIcommand*>(fTyvekAirGapCmd),
      static_cast<G4UIcommand*>(fWorldMinHalfSizeCmd),
      static_cast<G4UIcommand*>(fLegacySiPMOffsetCmd),
      static_cast<G4UIcommand*>(fScintGapCmd),
      static_cast<G4UIcommand*>(fScintGapModeCmd),
      static_cast<G4UIcommand*>(fSourceDistanceCmd),
      static_cast<G4UIcommand*>(fCouplingProfileCmd),
      static_cast<G4UIcommand*>(fSensorModeCmd),
      static_cast<G4UIcommand*>(fUniformGridCmd),
      static_cast<G4UIcommand*>(fPlaneGridCmd),
      static_cast<G4UIcommand*>(fPlaneAutoCmd),
      static_cast<G4UIcommand*>(fCouplingFileCmd),
      static_cast<G4UIcommand*>(fWaterRayleighFileCmd),
      static_cast<G4UIcommand*>(fPmmaAbsFileCmd),
      static_cast<G4UIcommand*>(fScintThresholdCmd),
      static_cast<G4UIcommand*>(fCoincidenceWindowCmd),
      static_cast<G4UIcommand*>(fIntegrationWindowCmd),
      static_cast<G4UIcommand*>(fTriggerPulseTimeModeCmd),
      static_cast<G4UIcommand*>(fEventModeCmd),
      static_cast<G4UIcommand*>(fIncidentDetailCmd),
      static_cast<G4UIcommand*>(fPhotonBirthDetailCmd),
      static_cast<G4UIcommand*>(fCoreBoundaryModeCmd),
      static_cast<G4UIcommand*>(fCoreBoundaryDetailCmd),
      static_cast<G4UIcommand*>(fBoundaryDebugCmd),
      static_cast<G4UIcommand*>(fMaxBouncesCmd),
      static_cast<G4UIcommand*>(fFileNameCmd),
      static_cast<G4UIcommand*>(fCompressionCmd)}) {
    cmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  }
}

DetectorMessenger::~DetectorMessenger() {
  delete fTyvekPositionCmd;
  delete fCoreMaterialCmd;
  delete fCoreProfileCmd;
  delete fCoreSizeCmd;
  delete fScintSizeCmd;
  delete fReadoutSizeCmd;
  delete fLegacySipmSizeCmd;
  delete fLegacySipmPitchCmd;
  delete fHoleSizeCmd;
  delete fCouplingSizeCmd;
  delete fWrapCouplingSidesCmd;
  delete fCouplingWrapThicknessCmd;
  delete fOuterShellThicknessCmd;
  delete fUseOuterShellCmd;
  delete fOuterShellProfileCmd;
  delete fLegacyAcrylicThicknessCmd;
  delete fLegacyUseAcrylicShellCmd;
  delete fTyvekThicknessCmd;
  delete fTyvekAirGapCmd;
  delete fWorldMinHalfSizeCmd;
  delete fLegacySiPMOffsetCmd;
  delete fScintGapCmd;
  delete fScintGapModeCmd;
  delete fSourceDistanceCmd;
  delete fCouplingProfileCmd;
  delete fCouplingFileCmd;
  delete fWaterRayleighFileCmd;
  delete fPmmaAbsFileCmd;
  delete fSensorModeCmd;
  delete fUniformGridCmd;
  delete fPlaneGridCmd;
  delete fPlaneAutoCmd;
  delete fScintThresholdCmd;
  delete fCoincidenceWindowCmd;
  delete fIntegrationWindowCmd;
  delete fTriggerPulseTimeModeCmd;
  delete fEventModeCmd;
  delete fIncidentDetailCmd;
  delete fPhotonBirthDetailCmd;
  delete fCoreBoundaryModeCmd;
  delete fCoreBoundaryDetailCmd;
  delete fBoundaryDebugCmd;
  delete fMaxBouncesCmd;
  delete fFileNameCmd;
  delete fCompressionCmd;
  delete fDetectorDir;
  delete fReadoutDir;
  delete fTriggerDir;
  delete fOutputDir;
}

G4bool DetectorMessenger::GeometryChangeAllowed() const {
  const auto state = G4StateManager::GetStateManager()->GetCurrentState();
  if (state == G4State_PreInit) return true;
  if (state == G4State_Idle && G4Threading::IsMultithreadedApplication()) {
    return false;
  }
  return state == G4State_Idle;
}

void DetectorMessenger::GeometryChanged() const {
  if (G4StateManager::GetStateManager()->GetCurrentState() == G4State_Idle) {
    G4RunManager::GetRunManager()->ReinitializeGeometry(true);
  }
}

void DetectorMessenger::SetNewValue(G4UIcommand* command, G4String value) {
  const G4bool geometryCommand =
      command == fTyvekPositionCmd || command == fCoreMaterialCmd ||
      command == fCoreProfileCmd || command == fCoreSizeCmd || command == fScintSizeCmd ||
      command == fReadoutSizeCmd || command == fLegacySipmSizeCmd || command == fLegacySipmPitchCmd ||
      command == fHoleSizeCmd || command == fCouplingSizeCmd ||
      command == fWrapCouplingSidesCmd || command == fCouplingWrapThicknessCmd ||
      command == fOuterShellThicknessCmd || command == fUseOuterShellCmd ||
      command == fOuterShellProfileCmd ||
      command == fLegacyAcrylicThicknessCmd || command == fLegacyUseAcrylicShellCmd ||
      command == fTyvekThicknessCmd || command == fTyvekAirGapCmd ||
      command == fWorldMinHalfSizeCmd || command == fLegacySiPMOffsetCmd ||
      command == fScintGapCmd || command == fScintGapModeCmd ||
      command == fSourceDistanceCmd || command == fCouplingProfileCmd ||
      command == fSensorModeCmd || command == fUniformGridCmd ||
      command == fPlaneGridCmd || command == fPlaneAutoCmd;

  if (geometryCommand && !GeometryChangeAllowed()) {
    FailCommand(command, "Set geometry/readout commands before /run/initialize in multi-threaded mode.");
    return;
  }

  if ((command == fCouplingFileCmd || command == fWaterRayleighFileCmd ||
       command == fPmmaAbsFileCmd) &&
      G4StateManager::GetStateManager()->GetCurrentState() == G4State_Idle &&
      G4Threading::IsMultithreadedApplication()) {
    FailCommand(command, "Set optical table overrides before /run/initialize in multi-threaded mode.");
    return;
  }

  if (command == fTyvekPositionCmd) fDetector->SetTyvekPosition(value);
  else if (command == fCoreMaterialCmd) fDetector->SetCoreMaterial(value);
  else if (command == fCoreProfileCmd) fDetector->SetCoreProfile(value);
  else if (command == fCoreSizeCmd) fDetector->SetCoreSize(fCoreSizeCmd->GetNew3VectorValue(value));
  else if (command == fScintSizeCmd) fDetector->SetScintSize(fScintSizeCmd->GetNew3VectorValue(value));
  else if (command == fReadoutSizeCmd) fDetector->SetReadoutSize(fReadoutSizeCmd->GetNew3VectorValue(value));
  else if (command == fLegacySipmSizeCmd) fDetector->SetReadoutSize(fLegacySipmSizeCmd->GetNew3VectorValue(value));
  else if (command == fLegacySipmPitchCmd) fDetector->SetSipmPitch(fLegacySipmPitchCmd->GetNewDoubleValue(value));
  else if (command == fHoleSizeCmd) fDetector->SetTyvekHoleSize(fHoleSizeCmd->GetNew3VectorValue(value));
  else if (command == fCouplingSizeCmd) fDetector->SetCouplingSize(fCouplingSizeCmd->GetNew3VectorValue(value));
  else if (command == fWrapCouplingSidesCmd) fDetector->SetWrapCouplingSides(fWrapCouplingSidesCmd->GetNewBoolValue(value));
  else if (command == fCouplingWrapThicknessCmd) fDetector->SetCouplingWrapThickness(fCouplingWrapThicknessCmd->GetNewDoubleValue(value));
  else if (command == fOuterShellThicknessCmd) fDetector->SetOuterShellThickness(fOuterShellThicknessCmd->GetNewDoubleValue(value));
  else if (command == fUseOuterShellCmd) fDetector->SetUseOuterShell(fUseOuterShellCmd->GetNewBoolValue(value));
  else if (command == fOuterShellProfileCmd) fDetector->SetOuterShellProfile(value);
  else if (command == fLegacyAcrylicThicknessCmd) fDetector->SetAcrylicThickness(fLegacyAcrylicThicknessCmd->GetNewDoubleValue(value));
  else if (command == fLegacyUseAcrylicShellCmd) fDetector->SetUseAcrylicShell(fLegacyUseAcrylicShellCmd->GetNewBoolValue(value));
  else if (command == fTyvekAirGapCmd) fDetector->SetTyvekAirGap(fTyvekAirGapCmd->GetNewDoubleValue(value));
  else if (command == fWorldMinHalfSizeCmd) fDetector->SetWorldMinHalfSize(fWorldMinHalfSizeCmd->GetNew3VectorValue(value));
  else if (command == fTyvekThicknessCmd) fDetector->SetTyvekThickness(fTyvekThicknessCmd->GetNewDoubleValue(value));
  else if (command == fLegacySiPMOffsetCmd) fDetector->SetSiPMOffsetY(fLegacySiPMOffsetCmd->GetNewDoubleValue(value));
  else if (command == fScintGapCmd) fDetector->SetScintGap(fScintGapCmd->GetNewDoubleValue(value));
  else if (command == fScintGapModeCmd) fDetector->SetScintGapMode(value);
  else if (command == fSourceDistanceCmd) fDetector->SetSourceDistance(fSourceDistanceCmd->GetNewDoubleValue(value));
  else if (command == fCouplingProfileCmd) fDetector->SetCouplingProfile(value);
  else if (command == fWaterRayleighFileCmd) fDetector->SetWaterRayleighFile(value);
  else if (command == fPmmaAbsFileCmd) fDetector->SetPmmaAbsFile(value);
  else if (command == fSensorModeCmd) fDetector->SetSensorMode(value);
  else if (command == fUniformGridCmd) {
    std::istringstream input(value);
    G4int nU = 0, nV = 0;
    G4double pitchU = 0, pitchV = 0;
    G4String extra;
    if (!(input >> nU >> nV >> pitchU >> pitchV) || (input >> extra) ||
        nU < 0 || nV < 0 || pitchU < 0 || pitchV < 0) {
      FailCommand(command, "Use: /readout/uniformGrid nU nV pitchU_mm pitchV_mm (all nonnegative).");
      return;
    }
    fDetector->SetUniformGrid(nU, nV, pitchU*mm, pitchV*mm);
  } else if (command == fPlaneGridCmd) {
    std::istringstream input(value);
    G4String faceToken, enabledToken, extra;
    G4int nU = 0, nV = 0;
    G4double pitchU = 0, pitchV = 0, offsetU = 0, offsetV = 0;
    if (!(input >> faceToken >> enabledToken >> nU >> nV >> pitchU >> pitchV >> offsetU >> offsetV) ||
        (input >> extra) || nU < 0 || nV < 0 || pitchU < 0 || pitchV < 0) {
      FailCommand(command, "Use: /readout/planeGrid face enabled nU nV pitchU_mm pitchV_mm offsetU_mm offsetV_mm.");
      return;
    }
    const auto face = fDetector->ParseFace(faceToken);
    const auto enabled = ParseBoolToken(enabledToken);
    if (face < 0 || !enabled.has_value()) {
      FailCommand(command, "Invalid readout face or enabled flag. Use a face such as +X and true or false.");
      return;
    }
    if (*enabled && (nU == 0 || nV == 0)) {
      FailCommand(command, "An enabled planeGrid must have positive nU and nV.");
      return;
    }
    fDetector->SetPlaneGrid(face, *enabled, nU, nV, pitchU*mm, pitchV*mm, offsetU*mm, offsetV*mm);
  } else if (command == fPlaneAutoCmd) {
    std::istringstream input(value);
    G4String faceToken, enabledToken, extra;
    G4double gapU = 0, gapV = 0, marginU = 0, marginV = 0;
    if (!(input >> faceToken >> enabledToken >> gapU >> gapV >> marginU >> marginV) ||
        (input >> extra) || gapU < 0 || gapV < 0 || marginU < 0 || marginV < 0) {
      FailCommand(command, "Use: /readout/planeAuto face enabled gapU_mm gapV_mm marginU_mm marginV_mm.");
      return;
    }
    const auto face = fDetector->ParseFace(faceToken);
    const auto enabled = ParseBoolToken(enabledToken);
    if (face < 0 || !enabled.has_value()) {
      FailCommand(command, "Invalid readout face or enabled flag. Use a face such as +X and true or false.");
      return;
    }
    fDetector->SetPlaneAutoFill(face, *enabled, gapU*mm, gapV*mm, marginU*mm, marginV*mm);
  }
  else if (command == fCouplingFileCmd) fDetector->SetCouplingFile(value);
  else if (command == fScintThresholdCmd) fDetector->SetScintThreshold(fScintThresholdCmd->GetNewDoubleValue(value));
  else if (command == fCoincidenceWindowCmd) fDetector->SetCoincidenceWindow(fCoincidenceWindowCmd->GetNewDoubleValue(value));
  else if (command == fTriggerPulseTimeModeCmd) fDetector->SetTriggerPulseTimeMode(value);
  else if (command == fIntegrationWindowCmd) fDetector->SetScintIntegrationWindow(fIntegrationWindowCmd->GetNewDoubleValue(value));
  else if (command == fEventModeCmd) fDetector->SetOutputEventMode(value);
  else if (command == fIncidentDetailCmd) fDetector->SetIncidentDetail(value);
  else if (command == fPhotonBirthDetailCmd) fDetector->SetPhotonBirthDetail(value);
  else if (command == fCoreBoundaryModeCmd) fDetector->SetCoreBoundaryMode(value);
  else if (command == fCoreBoundaryDetailCmd) fDetector->SetCoreBoundaryDetail(value);
  else if (command == fBoundaryDebugCmd) fDetector->SetBoundaryDebug(fBoundaryDebugCmd->GetNewBoolValue(value));
  else if (command == fMaxBouncesCmd) fDetector->SetMaxOpticalBounces(fMaxBouncesCmd->GetNewIntValue(value));
  else if (command == fFileNameCmd) {
    const auto parent = std::filesystem::path(value.c_str()).parent_path();
    std::error_code error;
    if (!parent.empty() && !std::filesystem::is_directory(parent, error)) {
      const auto message = "ROOT output directory is missing or is not a directory: " + parent.string();
      FailCommand(command, message.c_str());
      return;
    }
    fDetector->SetOutputFileName(value);
  }
  else if (command == fCompressionCmd) fDetector->SetCompressionLevel(fCompressionCmd->GetNewIntValue(value));

  if (geometryCommand) GeometryChanged();
}
