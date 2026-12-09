#ifndef DetectorConstruction_h
#define DetectorConstruction_h 1

#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4VUserDetectorConstruction.hh"
#include "OpticalDataManager.hh"
#include "globals.hh"

#include <array>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

class DetectorMessenger;
class G4LogicalVolume;
class G4Material;
class G4MaterialPropertiesTable;
class G4OpticalSurface;
class G4VPhysicalVolume;

enum ReadoutFace {
  kPlusX  = 0,
  kMinusX = 1,
  kPlusZ  = 2,
  kMinusZ = 3,
  kPlusY  = 4,
  kMinusY = 5
};

struct ReadoutPlaneConfig {
  G4bool enabled = true;
  G4bool autoFill = false;
  G4int nU = 2;
  G4int nV = 2;
  G4double pitchU = 50.0*mm;
  G4double pitchV = 50.0*mm;
  G4double offsetU = 0.0;
  G4double offsetV = 0.0;
  G4double gapU = 0.0;
  G4double gapV = 0.0;
  G4double marginU = 0.0;
  G4double marginV = 0.0;
};

struct VolumeDescriptor {
  G4int volumeID = -1;
  G4String name;
  G4String materialName;
};

struct ChannelDescriptor {
  G4int channelID = -1;
  G4int faceID = -1;
  G4int gridU = -1;
  G4int gridV = -1;
  G4double localU = 0.0;
  G4double localV = 0.0;
  G4ThreeVector center = G4ThreeVector();          // readout-volume center
  G4ThreeVector entranceCenter = G4ThreeVector();  // inward entrance plane center
  G4ThreeVector normal = G4ThreeVector();
  G4double sizeU = 0.0;
  G4double sizeV = 0.0;
};

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
  DetectorConstruction();
  ~DetectorConstruction() override;

  G4VPhysicalVolume* Construct() override;
  void ConstructSDandField() override;

  // Optical dataset/profile controls.
  void SetCouplingFile(G4String filepath);
  void SetWaterRayleighFile(G4String filename);
  void SetPmmaAbsFile(G4String filename);
  void SetCouplingProfile(G4String profileName);
  void SetCoreMaterial(G4String name);
  void SetCoreProfile(G4String profileName);
  void SetOuterShellProfile(G4String profileName);

  // Geometry controls.
  void SetTyvekPosition(const G4String& pos);
  void SetCoreSize(const G4ThreeVector& size) { fCoreHalf = size / 2.0; }
  void SetScintSize(const G4ThreeVector& size) { fScintSize = size; }
  void SetReadoutSize(const G4ThreeVector& size) { fReadoutSize = size; }
  void SetSipmSize(const G4ThreeVector& size) { SetReadoutSize(size); }
  void SetTyvekHoleSize(const G4ThreeVector& size) { fTyvekHoleSize = size; }
  void SetCouplingSize(const G4ThreeVector& size) { fCouplingSize = size; }
  void SetOuterShellThickness(G4double value) { fOuterShellThickness = value; }
  void SetUseOuterShell(G4bool value) { fUseOuterShell = value; }
  void SetAcrylicThickness(G4double value) { SetOuterShellThickness(value); }
  void SetUseAcrylicShell(G4bool value) { SetUseOuterShell(value); }
  void SetTyvekThickness(G4double value) { fTyvekThickness = value; }
  void SetTyvekAirGap(G4double value) { fTyvekAirGap = value; }
  void SetScintGap(G4double value) { fScintGap = value; }
  void SetScintGapMode(G4String mode);
  void SetSourceDistance(G4double value) { fSourceDist = value; }
  void SetWorldMinHalfSize(const G4ThreeVector& size) { fWorldMinHalf = size; }
  void SetWrapCouplingSides(G4bool value) { fWrapCouplingSides = value; }
  void SetCouplingWrapThickness(G4double value) { fCouplingWrapThickness = value; }

  // Detector/trigger/output options.
  void SetSensorMode(G4String mode);
  void SetScintThreshold(G4double value) { fScintThreshold = value; }
  void SetCoincidenceWindow(G4double value) { fCoincidenceWindow = value; }
  void SetScintIntegrationWindow(G4double value) { fScintIntegrationWindow = value; }
  void SetTriggerPulseTimeMode(G4String mode);

  void SetOutputEventMode(G4String mode);
  void SetIncidentDetail(G4String mode);
  void SetPhotonBirthDetail(G4String mode);
  void SetCoreBoundaryMode(G4String mode);
  void SetCoreBoundaryDetail(G4String mode);
  void SetBoundaryDebug(G4bool value) { fBoundaryDebug = value; }
  void SetMaxOpticalBounces(G4int value) { fMaxOpticalBounces = value < 0 ? 0 : value; }
  void SetOutputFileName(const G4String& value) { fOutputFileName = value; }
  void SetCompressionLevel(G4int value);

  // Readout plane layout.
  void SetUniformGrid(G4int nU, G4int nV, G4double pitchU, G4double pitchV);
  void SetPlaneGrid(G4int face, G4bool enabled, G4int nU, G4int nV,
                    G4double pitchU, G4double pitchV,
                    G4double offsetU, G4double offsetV);
  void SetPlaneAutoFill(G4int face, G4bool enabled,
                        G4double gapU, G4double gapV,
                        G4double marginU, G4double marginV);
  void SetSipmPitch(G4double halfSpacing) {
    SetUniformGrid(2, 2, 2.0*halfSpacing, 2.0*halfSpacing);
  }
  void SetSiPMOffsetY(G4double offset) {
    for (auto& p : fPlanes) p.offsetV = offset;
  }

  // Face / coordinate utilities.
  G4int ParseFace(const G4String& faceName) const;
  G4String FaceName(G4int face) const;
  G4int ResolveCoreFace(const G4ThreeVector& boundaryPosition) const;
  std::pair<G4double, G4double> GetFaceLocalUV(
      G4int face, const G4ThreeVector& worldPosition) const;
  G4ThreeVector GetFaceNormal(G4int face) const { return FaceNormal(face); }

  // Runtime/provenance getters.
  G4double GetGunPosY() const;
  G4String GetCoreMaterialName() const { return fCoreMaterialName; }
  G4String GetCoreProfileName() const { return fCoreProfileName; }
  G4String GetMaterialProfileRegistryVersion() const { return "curated-bulk-v2_absMeasuredRange"; }
  const MaterialProfile* GetMaterialProfile(const G4String& profileName) const {
    return fOptics.GetProfile(profileName);
  }
  G4bool GetUseOuterShell() const { return fUseOuterShell; }
  G4String GetOuterShellProfileName() const { return fOuterShellProfileName; }
  G4String GetCouplingProfileName() const { return fCouplingProfileName; }
  G4bool GetUseAcrylicShell() const { return GetUseOuterShell(); }
  G4ThreeVector GetCoreFullSize() const { return fCoreHalf * 2.0; }
  G4ThreeVector GetScintSize() const { return fScintSize; }
  G4ThreeVector GetReadoutSize() const { return fReadoutSize; }
  G4ThreeVector GetSipmSize() const { return fReadoutSize; }
  G4double GetSipmThickness() const { return fReadoutSize.z(); }
  G4ThreeVector GetTyvekHoleSize() const { return fTyvekHoleSize; }
  G4ThreeVector GetCouplingSize() const { return fCouplingSize; }
  G4double GetOuterShellThickness() const { return fOuterShellThickness; }
  G4double GetAcrylicThickness() const { return GetOuterShellThickness(); }
  G4double GetTyvekThickness() const { return fTyvekThickness; }
  G4double GetTyvekAirGap() const {
    return fTyvekConfig == "Outside" && fTyvekThickness > 0.0 ? fTyvekAirGap : 0.0;
  }
  G4ThreeVector GetWorldHalfSize() const { return fWorldHalf; }
  G4double GetScintGap() const { return fScintGap; }
  G4String GetScintGapMode() const { return fScintGapMode; }
  G4double GetSourceDistance() const { return fSourceDist; }
  G4bool GetWrapCouplingSides() const { return fWrapCouplingSides; }
  G4double GetCouplingWrapThickness() const { return fCouplingWrapThickness; }
  G4double EffectiveCouplingWrapThickness() const;
  G4String GetTyvekConfig() const { return fTyvekConfig; }
  G4String GetSensorMode() const { return fSensorMode; }
  G4double GetScintThreshold() const { return fScintThreshold; }
  G4double GetCoincidenceWindow() const { return fCoincidenceWindow; }
  G4double GetScintIntegrationWindow() const { return fScintIntegrationWindow; }
  const G4String& GetTriggerPulseTimeMode() const { return fTriggerPulseTimeMode; }

  G4String GetOutputEventMode() const { return fOutputEventMode; }
  G4String GetIncidentDetail() const { return fIncidentDetail; }
  G4String GetPhotonBirthDetail() const { return fPhotonBirthDetail; }
  G4String GetCoreBoundaryMode() const { return fCoreBoundaryMode; }
  G4String GetCoreBoundaryDetail() const { return fCoreBoundaryDetail; }
  G4bool GetBoundaryDebug() const { return fBoundaryDebug; }
  G4int GetMaxOpticalBounces() const { return fMaxOpticalBounces; }
  G4String GetOutputFileName() const { return fOutputFileName; }
  G4int GetCompressionLevel() const { return fCompressionLevel; }

  const std::array<ReadoutPlaneConfig, 6>& GetPlaneConfigs() const { return fPlanes; }
  const std::vector<ChannelDescriptor>& GetChannelMap() const { return fChannels; }
  const std::vector<VolumeDescriptor>& GetVolumeMap() const { return fVolumeDescriptors; }
  G4int GetChannelCount() const { return static_cast<G4int>(fChannels.size()); }
  const ChannelDescriptor* GetChannelDescriptor(G4int id) const;

  std::uint64_t GetGeometryVersion() const { return fGeometryVersion; }
  G4int GetVolumeID(const G4LogicalVolume* lv) const;

  G4LogicalVolume* GetCoreLV() const { return fLogicCore; }
  G4LogicalVolume* GetOuterShellLV() const { return fLogicOuterShell; }
  G4LogicalVolume* GetAcrylicLV() const { return GetOuterShellLV(); }
  G4LogicalVolume* GetScintTopLV() const { return fLogicScintTop; }
  G4LogicalVolume* GetScintBottomLV() const { return fLogicScintBottom; }
  G4LogicalVolume* GetTyvekLV() const { return fLogicTyvek; }
  G4LogicalVolume* GetCouplingLV() const { return fLogicCoupling; }
  G4LogicalVolume* GetCouplingWrapLV() const { return fLogicCouplingWrap; }
  G4LogicalVolume* GetSensorLV() const { return fLogicSensor; }
  G4LogicalVolume* GetWorldLV() const { return fLogicWorld; }

  G4String GetAirRindexDataset() const { return fOptics.AirRindexDataset(); }
  G4String GetWaterRindexDataset() const;
  G4String GetWaterAbsDataset() const;
  G4String GetWaterRayleighDataset() const;
  G4String GetAcrylicRindexDataset() const;
  G4String GetAcrylicAbsDataset() const;
  G4String GetCouplingRindexDataset() const;
  G4String GetCouplingAbsDataset() const;
  G4String GetSensorPdeDataset() const { return fOptics.SensorPdeDataset(); }
  G4String GetTyvekDataset() const { return fOptics.TyvekDataset(); }
  std::pair<G4double, G4double> GetDatasetWavelengthRange(const G4String& dataset) const {
    return fOptics.GetDatasetWavelengthRange(dataset);
  }
  G4String GetOpticalDataFingerprint() const {
    return fOptics.ComputeFingerprint(fCouplingProfileName, fTyvekThickness > 0.0 || fWrapCouplingSides);
  }

private:
  struct FaceExtents {
    G4double halfU = 0.0;
    G4double halfV = 0.0;
    G4double halfNormal = 0.0;
  };

  FaceExtents GetFaceExtents(G4int face) const;
  G4double ComputeVerticalEnvelopeY() const;
  G4double ComputeScintTopY() const;
  std::vector<std::pair<G4double, G4double>> BuildPlaneCoordinates(G4int face) const;
  G4RotationMatrix* BuildFaceRotation(G4int face);
  G4ThreeVector FaceNormal(G4int face) const;
  void RegisterVolume(G4LogicalVolume* lv, G4int id, const G4String& name);
  void ValidateConfiguration() const;

  G4OpticalSurface* BuildTyvekSurface();
  G4OpticalSurface* BuildSensorSurface();
  G4OpticalSurface* BuildCouplingWrapIfEnabled(
      const std::array<std::vector<std::pair<G4double, G4double>>, 6>& faceCoords,
      G4OpticalSurface* tyvekSurface);

  OpticalDataManager fOptics;
  DetectorMessenger* fMessenger = nullptr;
  G4bool fCheckOverlaps = true;

  G4Material* fCoreMat = nullptr;
  G4Material* fOuterShellMat = nullptr;
  G4Material* fCouplingMat = nullptr;

  // The surface registry is global. Reuse the surfaces and own their tables here.
  G4OpticalSurface* fTyvekSurface = nullptr;
  G4OpticalSurface* fGelInterface = nullptr;
  std::array<G4OpticalSurface*, 2> fSensorSurfaces{};
  std::unique_ptr<G4MaterialPropertiesTable> fTyvekSurfaceProperties;
  std::array<std::unique_ptr<G4MaterialPropertiesTable>, 2> fSensorSurfaceProperties;

  G4LogicalVolume* fLogicWorld = nullptr;
  G4LogicalVolume* fLogicCore = nullptr;
  G4LogicalVolume* fLogicOuterShell = nullptr;
  G4LogicalVolume* fLogicScintTop = nullptr;
  G4LogicalVolume* fLogicScintBottom = nullptr;
  G4LogicalVolume* fLogicTyvek = nullptr;
  G4LogicalVolume* fLogicCoupling = nullptr;
  G4LogicalVolume* fLogicCouplingWrap = nullptr;
  G4LogicalVolume* fLogicSensor = nullptr;

  std::vector<G4RotationMatrix*> fRotations;
  std::vector<ChannelDescriptor> fChannels;
  std::unordered_map<const G4LogicalVolume*, G4int> fVolumeIds;
  std::vector<VolumeDescriptor> fVolumeDescriptors;
  std::array<ReadoutPlaneConfig, 6> fPlanes;
  std::uint64_t fGeometryVersion = 0;

  G4String fTyvekConfig = "Inside";
  G4String fCoreMaterialName = "Water";
  G4String fCoreProfileName = "Water_Default";
  G4String fOuterShellProfileName = "PMMA_SNO_A";
  G4String fCouplingProfileName = "PDMS_Generic";
  G4ThreeVector fCoreHalf;
  G4ThreeVector fScintSize;
  G4ThreeVector fReadoutSize;
  G4ThreeVector fTyvekHoleSize;
  G4ThreeVector fCouplingSize;
  G4double fOuterShellThickness = 3.0*mm;
  G4bool fUseOuterShell = true;
  G4double fTyvekThickness = 0.1*mm;
  G4double fTyvekAirGap = 0.0;
  G4ThreeVector fWorldMinHalf;
  G4ThreeVector fWorldHalf;
  G4double fScintGap = 15.0*mm;
  G4String fScintGapMode = "fixedRadiatorGap";
  G4double fSourceDist = 20.0*mm;
  G4bool fWrapCouplingSides = false;
  G4double fCouplingWrapThickness = 0.0;

  G4String fSensorMode = "DirectSiPM";
  G4double fScintThreshold = 0.0*MeV;
  G4double fCoincidenceWindow = 100.0*ns;
  G4double fScintIntegrationWindow = 100.0*ns;
  G4String fTriggerPulseTimeMode = "firstDeposit";

  G4String fOutputEventMode = "thinAll";
  G4String fIncidentDetail = "auto";
  G4String fPhotonBirthDetail = "basic";
  G4String fCoreBoundaryMode = "off";
  G4String fCoreBoundaryDetail = "basic";
  G4bool fBoundaryDebug = false;
  G4int fMaxOpticalBounces = 0;
  G4String fOutputFileName = "output_cerenkov";
  G4int fCompressionLevel = 6;
};

#endif
