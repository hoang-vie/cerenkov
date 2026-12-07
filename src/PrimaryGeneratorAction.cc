#include "PrimaryGeneratorAction.hh"

#include "CRYGenerator.h"
#include "CRYParticle.h"
#include "CRYSetup.h"
#include "DetectorConstruction.hh"
#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4LogicalVolume.hh"
#include "G4OpticalPhoton.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VSolid.hh"
#include "PrimaryGeneratorMessenger.hh"
#include "RNGWrapper.hh"
#include "Randomize.hh"
#include "SimulationMetadata.hh"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>

#ifndef CRY_DATA_DIR
#define CRY_DATA_DIR "./CRY-1.7-prefix/src/CRY-1.7/data"
#endif

namespace {
void AbortPrimaryGeneration(G4Event* event, const char* code, const char* message) {
  event->SetEventAborted();
  CherenkovMetadata::PrimaryGenerationFailed.store(true);
  G4Exception("PrimaryGeneratorAction::GeneratePrimaries", code, RunMustBeAborted, message);
}

bool ValidatePosition(G4Event* event, const G4VSolid* world, const G4ThreeVector& position,
                      const char* source) {
  if (world && std::isfinite(position.x()) && std::isfinite(position.y()) &&
      std::isfinite(position.z()) && world->Inside(position) == kInside) {
    return true;
  }
  std::ostringstream message;
  message << source << " primary position is not inside World (mm): " << position / mm;
  AbortPrimaryGeneration(event, "PrimaryOutsideWorld", message.str().c_str());
  return false;
}

// Stateless PDG mapping matching CRYParticle::PDGid(), avoiding CRY 1.7's
// unsynchronized mutation of a non-const static std::map in worker threads.
int ResolveCryPdg(CRYParticle* particle) {
  if (!particle) return 0;
  const auto id = particle->id();
  int base = 0;
  switch (id) {
    case CRYParticle::Electron: base = 11; break;
    case CRYParticle::Muon:     base = 13; break;
    case CRYParticle::Gamma:    base = 22; break;
    case CRYParticle::Neutron:  base = 2112; break;
    case CRYParticle::Proton:   base = 2212; break;
    case CRYParticle::Pion:     base = 211; break;
    case CRYParticle::Kaon:     base = 321; break;
    default:                    return 0;
  }
  int anti = 1;
  if (id == CRYParticle::Electron || id == CRYParticle::Muon) {
    if (particle->charge() > 0) anti = -1;
  } else {
    if (particle->charge() < 0) anti = -1;
  }
  return anti * base;
}

G4String ToLowerAscii(G4String s) {
  std::transform(s.begin(), s.end(), s.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}
}  // namespace

PrimaryGeneratorAction::PrimaryGeneratorAction(const char* inputfile)
  : fParticleGun(new G4ParticleGun(1)),
    fParticles(new std::vector<CRYParticle*>),
    fParticleTable(G4ParticleTable::GetParticleTable()) {
  fMessenger = new PrimaryGeneratorMessenger(this);

  if (inputfile && std::string(inputfile).size() > 0) {
    CRYFromFile(inputfile);
  }
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() {
  if (fParticles) {
    for (auto* p : *fParticles) delete p;
  }
  delete fMessenger;
  delete fParticleGun;
  delete fParticles;
  delete fGenerator;
  delete fCrySetup;
}

G4String PrimaryGeneratorAction::CRYDataDirectory() const {
  return CRY_DATA_DIR;
}

G4double PrimaryGeneratorAction::GetCRYTimeSimulated() const {
  return fGenerator ? fGenerator->timeSimulated() : 0.0;
}

void PrimaryGeneratorAction::ConfigureCRY(const std::string& setupString) {
  auto* setup = new CRYSetup(setupString, CRYDataDirectory().c_str());
  RNGWrapper<CLHEP::HepRandomEngine>::set(
      CLHEP::HepRandom::getTheEngine(), &CLHEP::HepRandomEngine::flat);
  setup->setRandomFunction(RNGWrapper<CLHEP::HepRandomEngine>::rng);

  delete fGenerator;
  delete fCrySetup;
  fCrySetup = setup;
  fGenerator = new CRYGenerator(setup);
  fCryConfigString = setupString;
  fInputState = 0;
}

G4ThreeVector PrimaryGeneratorAction::MapCryPosition(
    CRYParticle* particle, G4double gunY) const {
  const G4double zCryMapped = (fCryAxisMode == "rightHanded")
      ? -particle->y()*m
      : particle->y()*m;
  return G4ThreeVector(particle->x()*m, gunY, zCryMapped);
}

G4ThreeVector PrimaryGeneratorAction::MapCryDirection(CRYParticle* particle) const {
  const G4double dirZ = (fCryAxisMode == "rightHanded")
      ? -particle->v()
      : particle->v();
  return G4ThreeVector(particle->u(), particle->w(), dirZ);
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event) {
  auto* runManager = G4RunManager::GetRunManager();
  if (CherenkovMetadata::PrimaryGenerationFailed.load()) {
    event->SetEventAborted();
    runManager->AbortRun();
    return;
  }
  const auto* det = static_cast<const DetectorConstruction*>(
      runManager->GetUserDetectorConstruction());
  const auto* worldVolume = det ? det->GetWorldLV() : nullptr;
  const auto* world = worldVolume ? worldVolume->GetSolid() : nullptr;

  if (fGeneratorMode == "Gun") {
    auto* particle = fParticleTable->FindParticle(fGunParticleName);
    if (!particle) {
      AbortPrimaryGeneration(event, "UnknownGunParticle",
                             "Requested particle is not in G4ParticleTable.");
      return;
    }

    G4ThreeVector position = fGunPosition;
    if (fGunUseAutoY && det) position.setY(det->GetGunPosY());
    if (!ValidatePosition(event, world, position, "Gun")) return;
    fParticleGun->SetParticleDefinition(particle);
    fParticleGun->SetParticleEnergy(fGunEnergy);
    fParticleGun->SetParticlePosition(position);
    fParticleGun->SetParticleMomentumDirection(fGunDirection);
    if (particle == G4OpticalPhoton::OpticalPhotonDefinition()) {
      G4ThreeVector pol = fGunPolarization - fGunDirection * fGunPolarization.dot(fGunDirection);
      if (pol.mag2() <= 0.) {
        pol = fGunDirection.orthogonal();
      }
      fParticleGun->SetParticlePolarization(pol.unit());
    }
    fParticleGun->SetParticleTime(fGunTime);
    fParticleGun->GeneratePrimaryVertex(event);
    return;
  }

  if (fInputState != 0 || !fGenerator) {
    AbortPrimaryGeneration(event, "CRYNotInitialized",
                           "CRY mode requires /CRY/input ... followed by /CRY/update, or /CRY/file.");
    return;
  }

  // Keep the thread-local RNG hook synchronized with the active Geant4 engine.
  RNGWrapper<CLHEP::HepRandomEngine>::set(
      CLHEP::HepRandom::getTheEngine(), &CLHEP::HepRandomEngine::flat);

  for (auto* p : *fParticles) delete p;
  fParticles->clear();
  fGenerator->genEvent(fParticles);

  G4double tMin = 0.0;
  if (!fParticles->empty()) {
    tMin = (*fParticles)[0]->t();
    for (auto* p : *fParticles) tMin = std::min(tMin, p->t());
  }

  const G4double gunY = det ? det->GetGunPosY() : 120.0*cm;
  for (auto* p : *fParticles) {
    if (!ValidatePosition(event, world, MapCryPosition(p, gunY), "CRY")) {
      for (auto* particle : *fParticles) delete particle;
      fParticles->clear();
      return;
    }
  }

  for (auto* p : *fParticles) {
    auto* definition = fParticleTable->FindParticle(ResolveCryPdg(p));
    if (!definition) continue;

    fParticleGun->SetParticleDefinition(definition);
    fParticleGun->SetParticleEnergy(p->ke()*MeV);
    fParticleGun->SetParticlePosition(MapCryPosition(p, gunY));
    fParticleGun->SetParticleMomentumDirection(MapCryDirection(p));

    G4double time = 0.0;
    if (fTimeMode == "absolute") time = p->t()*s;
    else if (fTimeMode == "relative") time = (p->t() - tMin)*s;
    fParticleGun->SetParticleTime(time);
    fParticleGun->GeneratePrimaryVertex(event);
  }

  for (auto* p : *fParticles) delete p;
  fParticles->clear();
}

void PrimaryGeneratorAction::InputCRY() {
  fInputState = 1;
}

void PrimaryGeneratorAction::UpdateCRY(std::string* input) {
  if (!input || (input->empty() && fInputState == 0)) return;
  ConfigureCRY(*input);
}

bool PrimaryGeneratorAction::CRYFromFile(G4String fileName) {
  std::ifstream in(fileName);
  if (!in) {
    fInputState = -1;
    G4Exception("PrimaryGeneratorAction::CRYFromFile", "CRYFileOpenFailed",
                JustWarning, ("Cannot open CRY input file: " + fileName).c_str());
    return false;
  }
  std::ostringstream setup;
  for (std::string token; in >> token;) setup << token << ' ';
  ConfigureCRY(setup.str());
  return true;
}

void PrimaryGeneratorAction::SetTimeMode(const G4String& mode) {
  if (mode == "relative" || mode == "absolute" || mode == "zero") {
    fTimeMode = mode;
    return;
  }
  G4Exception("PrimaryGeneratorAction::SetTimeMode", "InvalidTimeMode", JustWarning,
              "Supported modes: relative absolute zero.");
}

void PrimaryGeneratorAction::SetCryAxisMode(const G4String& mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "legacyswap") {
    fCryAxisMode = "legacySwap";
    return;
  }
  if (norm == "righthanded") {
    fCryAxisMode = "rightHanded";
    return;
  }
  G4Exception("PrimaryGeneratorAction::SetCryAxisMode", "InvalidCryAxisMode", JustWarning,
              "Supported CRY axis modes: legacySwap, rightHanded.");
}

void PrimaryGeneratorAction::SetGeneratorMode(const G4String& mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "cry") {
    fGeneratorMode = "CRY";
  } else if (norm == "gun") {
    fGeneratorMode = "Gun";
  } else {
    G4Exception("PrimaryGeneratorAction::SetGeneratorMode", "InvalidGeneratorMode",
                JustWarning, "Supported modes: CRY Gun.");
  }
}

void PrimaryGeneratorAction::SetGunParticle(const G4String& particleName) {
  fGunParticleName = particleName;
}

void PrimaryGeneratorAction::SetGunDirection(const G4ThreeVector& dir) {
  if (dir.mag2() <= 0.) {
    G4Exception("PrimaryGeneratorAction::SetGunDirection", "ZeroDirection",
                JustWarning, "Gun direction must be non-zero.");
    return;
  }
  fGunDirection = dir.unit();
}

void PrimaryGeneratorAction::SetGunPolarization(const G4ThreeVector& pol) {
  if (pol.mag2() <= 0.) {
    G4Exception("PrimaryGeneratorAction::SetGunPolarization", "ZeroPolarization",
                JustWarning, "Gun polarization must be non-zero.");
    return;
  }
  fGunPolarization = pol.unit();
}
