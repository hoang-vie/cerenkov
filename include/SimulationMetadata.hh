#ifndef SimulationMetadata_h
#define SimulationMetadata_h 1

#include <atomic>
#include <memory>
#include <string>

namespace CherenkovMetadata {
inline std::atomic<long> InitialSeed{0};
inline std::atomic<bool> PrimaryGenerationFailed{false};
struct CRYConfiguration {
  std::string setup;
  double subboxLengthM = 0.0;
};

// UI commands publish a configuration between runs. Workers only read it
// during a run, and each constructs its own CRY generator from that snapshot.
inline bool MasterUsesCRY = true;
inline std::shared_ptr<const CRYConfiguration> CRYConfig;
}

#endif
