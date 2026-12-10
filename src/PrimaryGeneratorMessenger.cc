#include "PrimaryGeneratorMessenger.hh"

#include "G4String.hh"
#include "G4SystemOfUnits.hh"
#include "G4UIcmdWith3Vector.hh"
#include "G4UIcmdWith3VectorAndUnit.hh"
#include "G4UIcmdWithABool.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcmdWithoutParameter.hh"
#include "G4UIdirectory.hh"
#include "PrimaryGeneratorAction.hh"
#include "SimulationMetadata.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <utility>

namespace {
void FailCRYCommand(G4UIcommand* command, const std::string& message) {
  G4ExceptionDescription description;
  description << message;
  command->CommandFailed(description);
}

bool ValidCRYDate(const std::string& value) {
  std::istringstream input(value);
  int month, day, year;
  char firstDash, secondDash;
  if (!(input >> month >> firstDash >> day >> secondDash >> year) || !input.eof() ||
      firstDash != '-' || secondDash != '-' || month < 1 || month > 12 || year < 1) {
    return false;
  }
  const std::array<int, 12> monthLengths{31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  const bool leapDay = month == 2 && year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
  return day >= 1 && day <= monthLengths[month - 1] + leapDay;
}

std::string ParseCRYConfiguration(const std::string& text, CherenkovMetadata::CRYConfiguration& result) {
  const std::array<std::string, 7> species{
      "returnNeutrons", "returnProtons", "returnGammas", "returnElectrons",
      "returnMuons", "returnPions", "returnKaons"};
  std::array<bool, species.size()> enabled;
  enabled.fill(true);
  int minParticles = 1;
  int maxParticles = 1000000;
  std::istringstream input(text);
  for (std::string key, value; input >> key;) {
    if (!(input >> value)) return "Missing CRY value after " + key + ".";
    if (key == "date") {
      if (!ValidCRYDate(value)) return "Invalid CRY date. Use month-day-year.";
    } else {
      char* end = nullptr;
      const double number = std::strtod(value.c_str(), &end);
      if (end == value.c_str() || *end != '\0' || !std::isfinite(number)) {
        return "Invalid CRY number for " + key + ": " + value + ".";
      }
      const auto particle = std::find(species.begin(), species.end(), key);
      if (particle != species.end()) {
        enabled[particle - species.begin()] = number > 0.5;
      } else if (key == "subboxLength") {
        result.subboxLengthM = number;
      } else if (key == "altitude") {
        if (number != 0 && number != 2100 && number != 11300) {
          return "CRY altitude must be 0, 2100 or 11300 m.";
        }
      } else if (key == "nParticlesMin" || key == "nParticlesMax") {
        if (number < 0 || number > std::numeric_limits<int>::max() || std::trunc(number) != number) {
          return "CRY particle counts must be nonnegative integers.";
        }
        (key == "nParticlesMin" ? minParticles : maxParticles) = static_cast<int>(number);
      } else if (key != "latitude" && key != "xoffset" && key != "yoffset" && key != "zoffset") {
        return "Unknown CRY parameter: " + key + ".";
      }
    }
    result.setup += key + " " + value + " ";
  }
  if (result.subboxLengthM <= 0.0) return "Specify a positive CRY subboxLength in metres.";
  // CRY 1.7 stores at most nParticlesMax - 1 particles in a shower.
  if (maxParticles < 1 || minParticles >= maxParticles ||
      (minParticles > 0 && std::none_of(enabled.begin(), enabled.end(), [](bool on) { return on; }))) {
    return "CRY particle settings cannot satisfy nParticlesMin.";
  }
  return {};
}
}  // namespace

PrimaryGeneratorMessenger::PrimaryGeneratorMessenger(PrimaryGeneratorAction* action)
  : fAction(action) {
  fGeneratorDir = new G4UIdirectory("/generator/");
  fGeneratorDir->SetGuidance("General primary generator settings.");

  fDirectionCmd = new G4UIcmdWith3Vector("/generator/direction", this);
  fDirectionCmd->SetParameterName("x", "y", "z", false);
  fDirectionCmd->SetRange("x != 0 || y != 0 || z != 0");
  fDirectionCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fPolarizationCmd = new G4UIcmdWith3Vector("/generator/polarization", this);
  fPolarizationCmd->SetParameterName("x", "y", "z", false);
  fPolarizationCmd->SetRange("x != 0 || y != 0 || z != 0");
  fPolarizationCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fCRYDir = new G4UIdirectory("/CRY/");
  fCRYDir->SetGuidance("CRY configuration.");

  fFileCmd = new G4UIcmdWithAString("/CRY/file", this);
  fFileCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fFileCmd->SetToBeBroadcasted(false);

  fInputCmd = new G4UIcmdWithAString("/CRY/input", this);
  fInputCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fInputCmd->SetToBeBroadcasted(false);

  fUpdateCmd = new G4UIcmdWithoutParameter("/CRY/update", this);
  fUpdateCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
  fUpdateCmd->SetToBeBroadcasted(false);

  fModeCmd = new G4UIcmdWithAString("/generator/mode", this);
  fModeCmd->SetCandidates("CRY Gun");
  fModeCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  if (!fAction) return;

  fTimeModeCmd = new G4UIcmdWithAString("/CRY/timeMode", this);
  fTimeModeCmd->SetCandidates("relative absolute zero");
  fTimeModeCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fAxisModeCmd = new G4UIcmdWithAString("/CRY/axisMode", this);
  fAxisModeCmd->SetCandidates("legacySwap rightHanded");
  fAxisModeCmd->SetGuidance(
      "CRY (x,y)->(X,Z) axis mapping: legacySwap (det=-1) or rightHanded (-y->+Z, det=+1).");
  fAxisModeCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fParticleCmd = new G4UIcmdWithAString("/generator/particle", this);
  fParticleCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fEnergyCmd = new G4UIcmdWithADoubleAndUnit("/generator/energy", this);
  fEnergyCmd->SetUnitCategory("Energy");
  fEnergyCmd->SetDefaultUnit("GeV");
  fEnergyCmd->SetParameterName("gunEnergy", false);
  fEnergyCmd->SetRange("gunEnergy>=0");
  fEnergyCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fPositionCmd = new G4UIcmdWith3VectorAndUnit("/generator/position", this);
  fPositionCmd->SetUnitCategory("Length");
  fPositionCmd->SetDefaultUnit("mm");
  fPositionCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fGunTimeCmd = new G4UIcmdWithADoubleAndUnit("/generator/time", this);
  fGunTimeCmd->SetUnitCategory("Time");
  fGunTimeCmd->SetDefaultUnit("ns");
  fGunTimeCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

  fUseAutoYCmd = new G4UIcmdWithABool("/generator/useAutoY", this);
  fUseAutoYCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
}

PrimaryGeneratorMessenger::~PrimaryGeneratorMessenger() {
  delete fUseAutoYCmd;
  delete fGunTimeCmd;
  delete fPolarizationCmd;
  delete fDirectionCmd;
  delete fPositionCmd;
  delete fEnergyCmd;
  delete fParticleCmd;
  delete fModeCmd;
  delete fGeneratorDir;
  delete fAxisModeCmd;
  delete fTimeModeCmd;
  delete fUpdateCmd;
  delete fInputCmd;
  delete fFileCmd;
  delete fCRYDir;
}

void PrimaryGeneratorMessenger::SetNewValue(G4UIcommand* command, G4String value) {
  if (command == fInputCmd) {
    fCRYInput += value + " ";
    CherenkovMetadata::CRYConfig.reset();
    return;
  }
  if (command == fUpdateCmd || command == fFileCmd) {
    if (command == fUpdateCmd && fCRYInput.empty() && CherenkovMetadata::CRYConfig) return;
    CherenkovMetadata::CRYConfig.reset();
    std::string input = fCRYInput;
    if (command == fFileCmd) {
      std::ifstream file(value.c_str());
      if (!file) {
        FailCRYCommand(command, "Cannot open CRY input file: " + value);
        return;
      }
      std::ostringstream contents;
      contents << file.rdbuf();
      if (file.bad() || contents.bad()) {
        FailCRYCommand(command, "Cannot read CRY input file: " + value);
        return;
      }
      input = contents.str();
    }
    auto config = std::make_shared<CherenkovMetadata::CRYConfiguration>();
    const auto error = ParseCRYConfiguration(input, *config);
    if (!error.empty()) {
      FailCRYCommand(command, error);
      return;
    }
    CherenkovMetadata::CRYConfig = std::move(config);
    fCRYInput.clear();
    return;
  }
  if (!fAction) {
    if (command == fModeCmd) {
      const auto mode = G4StrUtil::to_lower_copy(value);
      if (mode == "cry" || mode == "gun") {
        CherenkovMetadata::MasterUsesCRY = (mode == "cry");
      }
    }
    return;
  }
  if (command == fTimeModeCmd) {
    fAction->SetTimeMode(value);
  } else if (command == fAxisModeCmd) {
    fAction->SetCryAxisMode(value);
  } else if (command == fModeCmd) {
    fAction->SetGeneratorMode(value);
  } else if (command == fParticleCmd) {
    fAction->SetGunParticle(value);
  } else if (command == fEnergyCmd) {
    fAction->SetGunEnergy(fEnergyCmd->GetNewDoubleValue(value));
  } else if (command == fPositionCmd) {
    fAction->SetGunPosition(fPositionCmd->GetNew3VectorValue(value));
  } else if (command == fDirectionCmd) {
    fAction->SetGunDirection(fDirectionCmd->GetNew3VectorValue(value));
  } else if (command == fPolarizationCmd) {
    fAction->SetGunPolarization(fPolarizationCmd->GetNew3VectorValue(value));
  } else if (command == fGunTimeCmd) {
    fAction->SetGunTime(fGunTimeCmd->GetNewDoubleValue(value));
  } else if (command == fUseAutoYCmd) {
    fAction->SetGunUseAutoY(fUseAutoYCmd->GetNewBoolValue(value));
  }
}
