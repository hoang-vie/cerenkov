#ifndef SimulationMetadata_h
#define SimulationMetadata_h 1

#include <atomic>
#include <string>

namespace CherenkovMetadata {
inline std::atomic<long> InitialSeed{0};
inline std::atomic<bool> PrimaryGenerationFailed{false};
// Only the MT master reads or writes these. Workers own their CRY setup.
inline bool MasterUsesCRY = true;
inline std::string MasterCRYConfig;
}

#endif
