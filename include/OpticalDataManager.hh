#ifndef OpticalDataManager_h
#define OpticalDataManager_h 1

#include "MaterialProfile.hh"
#include "globals.hh"

#include <map>
#include <string>
#include <utility>
#include <vector>

class G4Material;

enum class OpticalPropertySlot {
  kRindex,
  kAbsLength,
  kRayleigh
};

// Manages curated optical datasets, G4Material construction, bulk material
// profiles, and deterministic dataset provenance fingerprinting.
class OpticalDataManager {
public:
  OpticalDataManager() = default;

  void Initialize();

  G4String DataPath(const G4String& fileName) const;
  void ReadOpticalData(const G4String& filename,
                       std::vector<G4double>& photonEnergies,
                       std::vector<G4double>& properties,
                       G4bool unitInterval = false);

  const MaterialProfile* GetProfile(const G4String& profileName) const;
  MaterialProfile* FindProfile(const G4String& profileName);
  std::vector<G4String> EligibleProfileNames(
      G4bool forCore, G4bool forOuterShell, G4bool forCoupling) const;

  void ApplyProfileOptics(MaterialProfile& profile);
  void OverrideProfileDataset(const G4String& profileName,
                              OpticalPropertySlot slot,
                              const G4String& datasetOrPath,
                              G4bool requireBasename,
                              const G4String& statusLabel,
                              const G4String& outOfRangePolicy,
                              const char* callerTag);

  std::pair<G4double, G4double> GetDatasetWavelengthRange(
      const G4String& dataset) const;
  G4String ComputeFingerprint(const G4String& couplingProfileName,
                              G4bool includeTyvek) const;

  G4Material* Air() const { return fAir; }
  G4Material* Water() const { return fWater; }
  G4Material* Acrylic() const { return fAcrylic; }
  G4Material* CouplingBaseline() const { return fCouplingMat; }
  G4Material* Sensor() const { return fSensorMat; }
  G4Material* Scintillator() const { return fScintMat; }
  G4Material* DummyTyvek() const { return fDummyTyvekMat; }

  const G4String& AirRindexDataset() const { return fAirRindexDataset; }
  const G4String& SensorPdeDataset() const { return fSensorPdeDataset; }
  const G4String& TyvekDataset() const { return fTyvekDataset; }

private:
  void RegisterProfile(const MaterialProfile& profile);
  G4String ProfileDataset(const G4String& profileName,
                          OpticalPropertySlot slot) const;

  struct LoadedOpticalData {
    std::string bytes;
    std::pair<G4double, G4double> wavelengthRange;
  };

  std::map<G4String, LoadedOpticalData> fLoadedOpticalData;
  std::map<G4String, MaterialProfile> fMaterialProfiles;

  G4Material* fAir = nullptr;
  G4Material* fWater = nullptr;
  G4Material* fAcrylic = nullptr;
  G4Material* fCouplingMat = nullptr;
  G4Material* fSensorMat = nullptr;
  G4Material* fScintMat = nullptr;
  G4Material* fDummyTyvekMat = nullptr;

  G4String fAirRindexDataset = "Air_RINDEX.txt";
  G4String fSensorPdeDataset = "SiPM_PDE.txt";
  G4String fTyvekDataset = "Tyvek_REF.txt";
};

#endif
