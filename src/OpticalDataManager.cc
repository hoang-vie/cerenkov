#include "OpticalDataManager.hh"
#include "OpticalUnits.hh"

#include "G4Element.hh"
#include "G4Exception.hh"
#include "G4Material.hh"
#include "G4MaterialPropertiesTable.hh"
#include "G4NistManager.hh"
#include "G4RunManager.hh"
#include "G4StateManager.hh"
#include "G4SystemOfUnits.hh"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <set>
#include <sstream>

#ifndef OPTICAL_DATA_DIR
#define OPTICAL_DATA_DIR "../data"
#endif

namespace {
G4String ToLowerAscii(G4String text) {
  std::transform(text.begin(), text.end(), text.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return text;
}
}  // namespace

G4String OpticalDataManager::DataPath(const G4String& fileName) const {
  if (std::filesystem::path(fileName.c_str()).is_absolute()) return fileName;
  return G4String(OPTICAL_DATA_DIR) + "/" + fileName;
}

void OpticalDataManager::ReadOpticalData(const G4String& filename,
                                         std::vector<G4double>& photonEnergies,
                                         std::vector<G4double>& properties,
                                         G4bool unitInterval) {
  std::ifstream file(filename, std::ios::binary);
  if (!file.is_open()) {
    G4Exception("OpticalDataManager::ReadOpticalData", "FileOpenError",
                FatalException, ("Cannot open optical data file: " + filename).c_str());
  }

  std::string bytes{std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
  std::istringstream input(bytes);
  struct DataPoint { G4double energy; G4double value; };
  std::vector<DataPoint> data;
  std::set<G4double> wavelengths;
  G4String line;
  G4int lineNo = 0;

  while (std::getline(input, line)) {
    ++lineNo;
    const auto first = line.find_first_not_of(" \t\r\n");
    if (first == G4String::npos || line[first] == '#') continue;

    std::istringstream iss(line);
    G4double wavelength = 0.0;
    G4double value = 0.0;
    if (!(iss >> wavelength >> value)) {
      G4Exception("OpticalDataManager::ReadOpticalData", "MalformedData",
                  FatalException,
                  ("Malformed optical-data row in " + filename +
                   " at line " + std::to_string(lineNo)).c_str());
    }
    if (!std::isfinite(wavelength) || wavelength <= 0.0 || !std::isfinite(value)) {
      G4Exception("OpticalDataManager::ReadOpticalData", "NonPhysicalData",
                  FatalException,
                  ("Non-finite/non-positive wavelength or non-finite value in " +
                   filename + " at line " + std::to_string(lineNo)).c_str());
    }
    if (unitInterval) {
      if (value < 0.0 || value > 1.0) {
        G4Exception("OpticalDataManager::ReadOpticalData", "ProbabilityOutOfRange",
                    FatalException,
                    ("Probability/reflectivity outside [0,1] in " + filename +
                     " at line " + std::to_string(lineNo)).c_str());
      }
    } else if (value <= 0.0) {
      G4Exception("OpticalDataManager::ReadOpticalData", "NonPositiveProperty",
                  FatalException,
                  ("Optical property must be > 0 in " + filename +
                   " at line " + std::to_string(lineNo)).c_str());
    }
    if (!wavelengths.insert(wavelength).second) {
      G4Exception("OpticalDataManager::ReadOpticalData", "DuplicateWavelength",
                  FatalException,
                  ("Duplicate wavelength in " + filename +
                   " at line " + std::to_string(lineNo)).c_str());
    }
    data.push_back({CherenkovOptics::PhotonEnergyFromWavelengthNm(wavelength), value});
  }

  if (data.size() < 2) {
    G4Exception("OpticalDataManager::ReadOpticalData", "InsufficientData",
                FatalException, ("Need at least two optical data points in: " + filename).c_str());
  }

  std::sort(data.begin(), data.end(),
            [](const DataPoint& a, const DataPoint& b) { return a.energy < b.energy; });

  photonEnergies.clear();
  properties.clear();
  photonEnergies.reserve(data.size());
  properties.reserve(data.size());
  for (const auto& point : data) {
    photonEnergies.push_back(point.energy);
    properties.push_back(point.value);
  }
  fLoadedOpticalData[filename] = {std::move(bytes), {*wavelengths.begin(), *wavelengths.rbegin()}};
}

std::pair<G4double, G4double> OpticalDataManager::GetDatasetWavelengthRange(
    const G4String& dataset) const {
  const auto loaded = fLoadedOpticalData.find(DataPath(dataset));
  if (loaded != fLoadedOpticalData.end()) return loaded->second.wavelengthRange;
  G4Exception("OpticalDataManager::GetDatasetWavelengthRange", "DatasetNotLoaded",
              FatalException, ("Optical dataset was not loaded: " + dataset).c_str());
  return {-1.0, -1.0};
}

const MaterialProfile* OpticalDataManager::GetProfile(const G4String& profileName) const {
  auto it = fMaterialProfiles.find(profileName);
  if (it != fMaterialProfiles.end()) return &it->second;

  const G4String norm = ToLowerAscii(profileName);
  for (const auto& kv : fMaterialProfiles) {
    if (ToLowerAscii(kv.first) == norm) return &kv.second;
  }
  return nullptr;
}

MaterialProfile* OpticalDataManager::FindProfile(const G4String& profileName) {
  return const_cast<MaterialProfile*>(
      static_cast<const OpticalDataManager*>(this)->GetProfile(profileName));
}

std::vector<G4String> OpticalDataManager::EligibleProfileNames(
    G4bool forCore, G4bool forOuterShell, G4bool forCoupling) const {
  std::vector<G4String> names;
  for (const auto& kv : fMaterialProfiles) {
    const auto& p = kv.second;
    if ((forCore && p.allowAsCore) ||
        (forOuterShell && p.allowAsOuterShell) ||
        (forCoupling && p.allowAsCoupling)) {
      names.push_back(p.profileName);
    }
  }
  return names;
}

void OpticalDataManager::RegisterProfile(const MaterialProfile& profile) {
  if (profile.profileName.empty() || !profile.material) {
    G4Exception("OpticalDataManager::RegisterProfile",
                "InvalidMaterialProfile", FatalException,
                "Material profiles require a non-empty profileName and G4Material pointer.");
  }
  if (fMaterialProfiles.find(profile.profileName) != fMaterialProfiles.end()) {
    G4Exception("OpticalDataManager::RegisterProfile",
                "DuplicateMaterialProfile", FatalException,
                ("Duplicate material profile: " + profile.profileName).c_str());
  }
  fMaterialProfiles.emplace(profile.profileName, profile);
}

void OpticalDataManager::ApplyProfileOptics(MaterialProfile& profile) {
  auto* mpt = new G4MaterialPropertiesTable();

  if (!profile.rindexDataset.empty()) {
    std::vector<G4double> e, n;
    ReadOpticalData(DataPath(profile.rindexDataset), e, n);
    mpt->AddProperty("RINDEX", e, n);
  }

  if (!profile.absDataset.empty()) {
    std::vector<G4double> e, l;
    ReadOpticalData(DataPath(profile.absDataset), e, l);
    for (auto& x : l) x *= profile.absLengthUnit;
    mpt->AddProperty("ABSLENGTH", e, l);
  }

  if (!profile.rayleighDataset.empty()) {
    std::vector<G4double> e, l;
    ReadOpticalData(DataPath(profile.rayleighDataset), e, l);
    for (auto& x : l) x *= profile.rayleighLengthUnit;
    mpt->AddProperty("RAYLEIGH", e, l);
  }

  profile.material->SetMaterialPropertiesTable(mpt);
}

void OpticalDataManager::OverrideProfileDataset(const G4String& profileName,
                                                OpticalPropertySlot slot,
                                                const G4String& datasetOrPath,
                                                G4bool requireBasename,
                                                const G4String& statusLabel,
                                                const G4String& outOfRangePolicy,
                                                const char* callerTag) {
  auto* profile = FindProfile(profileName);
  if (!profile) {
    G4Exception(callerTag, "MissingMaterialProfile", FatalException,
                ("Material profile is not registered: " + profileName).c_str());
    return;
  }

  if (requireBasename &&
      (datasetOrPath.find('/') != std::string::npos ||
       datasetOrPath.find('\\') != std::string::npos)) {
    G4Exception(callerTag, "DatasetMustBeBasename", JustWarning,
                "Use a filename from the project data/ directory, not a path.");
    return;
  }

  const G4String resolved = requireBasename
      ? datasetOrPath
      : G4String(std::filesystem::absolute(std::filesystem::path(datasetOrPath.c_str())).string());

  // Validate file syntax/values before mutating active profile fields.
  std::vector<G4double> testE, testV;
  ReadOpticalData(DataPath(resolved), testE, testV);

  if (slot == OpticalPropertySlot::kRindex) {
    profile->rindexDataset = resolved;
    profile->rindexStatus = statusLabel;
  } else if (slot == OpticalPropertySlot::kAbsLength) {
    profile->absDataset = resolved;
    profile->absStatus = statusLabel;
  } else {
    profile->rayleighDataset = resolved;
    profile->rayleighStatus = statusLabel;
  }

  if (!outOfRangePolicy.empty()) {
    profile->outOfRangePolicy = outOfRangePolicy;
  }

  ApplyProfileOptics(*profile);

  if (G4StateManager::GetStateManager()->GetCurrentState() != G4State_PreInit) {
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}

G4String OpticalDataManager::ProfileDataset(const G4String& profileName,
                                            OpticalPropertySlot slot) const {
  const auto* p = GetProfile(profileName);
  if (!p) return "";
  switch (slot) {
    case OpticalPropertySlot::kRindex: return p->rindexDataset;
    case OpticalPropertySlot::kAbsLength: return p->absDataset;
    case OpticalPropertySlot::kRayleigh: return p->rayleighDataset;
  }
  return "";
}

G4String OpticalDataManager::ComputeFingerprint(const G4String& couplingProfileName,
                                                  G4bool includeTyvek) const {
  // FNV-1a-64 over active dataset labels + exact file bytes in a fixed order.
  const std::array<G4String, 10> datasets = {{
      fAirRindexDataset,
      ProfileDataset("Water_Default", OpticalPropertySlot::kRindex),
      ProfileDataset("Water_Default", OpticalPropertySlot::kAbsLength),
      ProfileDataset("Water_Default", OpticalPropertySlot::kRayleigh),
      ProfileDataset("PMMA_SNO_A", OpticalPropertySlot::kRindex),
      ProfileDataset("PMMA_SNO_A", OpticalPropertySlot::kAbsLength),
      ProfileDataset(couplingProfileName, OpticalPropertySlot::kRindex),
      ProfileDataset(couplingProfileName, OpticalPropertySlot::kAbsLength),
      fSensorPdeDataset,
      fTyvekDataset,
  }};

  std::uint64_t hash = 14695981039346656037ULL;
  constexpr std::uint64_t prime = 1099511628211ULL;
  auto mixByte = [&](unsigned char c) {
    hash ^= static_cast<std::uint64_t>(c);
    hash *= prime;
  };

  for (std::size_t i = 0; i < datasets.size(); ++i) {
    if (i == 9 && !includeTyvek) continue;
    const auto& dataset = datasets[i];
    for (const char c : dataset) mixByte(static_cast<unsigned char>(c));
    mixByte(0xff);

    const auto loaded = fLoadedOpticalData.find(DataPath(dataset));
    if (loaded == fLoadedOpticalData.end()) {
      G4Exception("OpticalDataManager::ComputeFingerprint",
                  "DatasetNotLoaded", FatalException,
                  ("Optical dataset was not loaded: " + dataset).c_str());
      return {};
    }
    for (const char c : loaded->second.bytes) mixByte(static_cast<unsigned char>(c));
    mixByte(0x00);
  }

  std::ostringstream os;
  os << std::hex << std::setfill('0') << std::setw(16) << hash;
  return os.str();
}

void OpticalDataManager::Initialize() {
  auto* nist = G4NistManager::Instance();
  fLoadedOpticalData.clear();
  fMaterialProfiles.clear();

  fAir = nist->FindOrBuildMaterial("G4_AIR");
  fWater = nist->FindOrBuildMaterial("G4_WATER");
  fAcrylic = nist->FindOrBuildMaterial("G4_PLEXIGLASS");

  if (auto* existing = G4Material::GetMaterial("OpticalGrease_PDMS_Generic", false)) {
    fCouplingMat = existing;
  } else {
    auto* H  = nist->FindOrBuildElement("H");
    auto* C  = nist->FindOrBuildElement("C");
    auto* O  = nist->FindOrBuildElement("O");
    auto* Si = nist->FindOrBuildElement("Si");
    fCouplingMat = new G4Material("OpticalGrease_PDMS_Generic", 0.97*g/cm3, 4);
    // PDMS repeat unit: [-Si(CH3)2-O-] = C2 H6 O Si.
    fCouplingMat->AddElement(C,  2);
    fCouplingMat->AddElement(H,  6);
    fCouplingMat->AddElement(O,  1);
    fCouplingMat->AddElement(Si, 1);
  }

  fSensorMat = nist->FindOrBuildMaterial("G4_Si");
  fScintMat = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
  fDummyTyvekMat = nist->FindOrBuildMaterial("G4_POLYETHYLENE");

  {
    auto* mpt = new G4MaterialPropertiesTable();
    std::vector<G4double> e, v;
    ReadOpticalData(DataPath(fAirRindexDataset), e, v);
    mpt->AddProperty("RINDEX", e, v);
    fAir->SetMaterialPropertiesTable(mpt);
  }

  MaterialProfile water;
  water.profileName = "Water_Default";
  water.materialLabel = "Water";
  water.material = fWater;
  water.allowAsCore = true;
  water.rindexDataset = "Water_RINDEX_Daimon2007_21p5C.txt";
  water.absDataset = "Water_ABS_Fewell2019_Pure23C.txt";
  water.rayleighDataset = "Water_RAYLEIGH_ZhangHu2009_PMH_21p5C.txt";
  water.absLengthUnit = m;
  water.rayleighLengthUnit = m;
  water.rindexStatus = "Daimon2007_21p5C_SellmeierSampling";
  water.absStatus = "Fewell2019_PureWater";
  water.rayleighStatus = "ZhangHu2009_PMH_21p5C_delta0p039_MFPValidated_AngularApproxDocumented";
  water.outOfRangePolicy = "Geant4EndpointClamp";
  RegisterProfile(water);

  MaterialProfile pmma;
  pmma.profileName = "PMMA_SNO_A";
  pmma.materialLabel = "Acrylic";
  pmma.material = fAcrylic;
  pmma.allowAsCore = true;
  pmma.allowAsOuterShell = true;
  pmma.rindexDataset = "PMMA_RINDEX_Roychowdhury2020_Cauchy3Anchor.txt";
  pmma.absDataset = "PMMA_SNO_UVT_SampleA_ABS_Measured300to500_Model200to900.txt";
  pmma.absLengthUnit = mm;
  pmma.absMeasuredMinNm = 300.0;
  pmma.absMeasuredMaxNm = 500.0;
  pmma.rindexStatus = "Roychowdhury2020_Cauchy3Anchor_Approximation";
  pmma.absStatus = "SNO_UVT_SampleA_Measured300to500_plus_explicit_transport_model_200to900";
  pmma.rayleighStatus = "NotConfigured";
  pmma.outOfRangePolicy =
      "Measured300to500;"
      "UV250to300_AnchoredExp300to320;"
      "UV200to250_Hold250;"
      "Visible500to900_Hold500;"
      "OutsideSupport_Geant4EndpointClamp";
  RegisterProfile(pmma);

  MaterialProfile pdms;
  pdms.profileName = "PDMS_Generic";
  pdms.materialLabel = "OpticalGrease_PDMS_Generic";
  pdms.material = fCouplingMat;
  pdms.allowAsCoupling = true;
  pdms.rindexDataset = "OpticalGrease_PDMS_RINDEX_Roychowdhury2018_Cauchy3Anchor.txt";
  pdms.absDataset = "OpticalGrease_PDMS_ABS_Generic10m.txt";
  pdms.absLengthUnit = m;
  pdms.rindexStatus = "Roychowdhury2018_Cauchy3Anchor_Approximation";
  pdms.absStatus = "Generic10m_Placeholder_NotVendorMeasurement";
  pdms.rayleighStatus = "NotConfigured";
  pdms.outOfRangePolicy = "Geant4EndpointClamp";
  RegisterProfile(pdms);

  ApplyProfileOptics(*FindProfile("Water_Default"));
  ApplyProfileOptics(*FindProfile("PMMA_SNO_A"));
  ApplyProfileOptics(*FindProfile("PDMS_Generic"));
}
