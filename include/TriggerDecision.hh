#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

struct ScintDeposit {
  int trackID = 0;
  double edepMeV = 0.0;
  double timeNs = 0.0;
};

namespace CherenkovTrigger {

struct Decision {
  bool passed = false;
  double topTimeNs = -1.0;
  double bottomTimeNs = -1.0;
};

enum class PulseTime { FirstDeposit, ThresholdCrossing };

inline Decision Evaluate(const std::vector<ScintDeposit>& topDeposits,
                         const std::vector<ScintDeposit>& bottomDeposits,
                         double thresholdMeV, double coincidenceNs, double integrationNs,
                         PulseTime pulseTime = PulseTime::FirstDeposit) {
  struct Pulse { double startNs; double timeNs; double edepMeV; };
  const auto buildPulses = [integrationNs, thresholdMeV, pulseTime](std::vector<ScintDeposit> deposits) {
    std::vector<Pulse> pulses;
    if (deposits.empty()) return pulses;
    std::sort(deposits.begin(), deposits.end(),
              [](const ScintDeposit& a, const ScintDeposit& b) { return a.timeNs < b.timeNs; });
    const auto& first = deposits.front();
    Pulse current{first.timeNs, first.timeNs, first.edepMeV};
    for (std::size_t i = 1; i < deposits.size(); ++i) {
      const auto& deposit = deposits[i];
      if (deposit.timeNs - current.startNs <= integrationNs) {
        const double previous = current.edepMeV;
        current.edepMeV += deposit.edepMeV;
        if (pulseTime == PulseTime::ThresholdCrossing &&
            previous < thresholdMeV && current.edepMeV >= thresholdMeV)
          current.timeNs = deposit.timeNs;
      } else {
        pulses.push_back(current);
        current = {deposit.timeNs, deposit.timeNs, deposit.edepMeV};
      }
    }
    pulses.push_back(current);
    return pulses;
  };

  const auto top = buildPulses(topDeposits);
  const auto bottom = buildPulses(bottomDeposits);
  double bestTime = 1.0e300;
  double bestDifference = 1.0e300;
  Decision decision;
  for (const auto& t : top) {
    if (t.edepMeV < thresholdMeV) continue;
    for (const auto& b : bottom) {
      if (b.edepMeV < thresholdMeV) continue;
      const double difference = std::abs(t.timeNs - b.timeNs);
      if (difference > coincidenceNs) continue;
      const double time = std::max(t.timeNs, b.timeNs);
      if (time < bestTime || (time == bestTime && difference < bestDifference)) {
        bestTime = time;
        bestDifference = difference;
        decision = {true, t.timeNs, b.timeNs};
      }
    }
  }
  return decision;
}

}  // namespace CherenkovTrigger
