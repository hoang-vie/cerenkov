#ifndef OpticalUnits_h
#define OpticalUnits_h 1

#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "globals.hh"

#include <limits>

namespace CherenkovOptics {

inline G4double PhotonEnergyFromWavelengthNm(G4double wavelengthNm) {
  if (wavelengthNm <= 0.0) return std::numeric_limits<G4double>::quiet_NaN();
  const G4double hc = h_Planck * c_light;
  return hc / (wavelengthNm * nm);
}

inline G4double WavelengthNmFromEnergy(G4double photonEnergy) {
  if (photonEnergy <= 0.0) return std::numeric_limits<G4double>::quiet_NaN();
  const G4double hc = h_Planck * c_light;
  return (hc / photonEnergy) / nm;
}

}  // namespace CherenkovOptics

#endif
