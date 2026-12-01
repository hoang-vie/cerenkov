#ifndef SimulationMetadata_h
#define SimulationMetadata_h 1

#include <atomic>

namespace CherenkovMetadata {
inline std::atomic<long> InitialSeed{0};
inline std::atomic<bool> PrimaryGenerationFailed{false};
}

#endif
