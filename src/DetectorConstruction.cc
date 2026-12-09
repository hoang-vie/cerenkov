#include "DetectorConstruction.hh"
#include "DetectorMessenger.hh"

#include "G4Box.hh"
#include "G4Exception.hh"
#include "G4LogicalBorderSurface.hh"
#include "G4LogicalSkinSurface.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4MaterialPropertiesTable.hh"
#include "G4MultiUnion.hh"
#include "G4OpticalSurface.hh"
#include "G4PVPlacement.hh"
#include "G4SubtractionSolid.hh"
#include "G4Transform3D.hh"
#include "G4VisAttributes.hh"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <string>

namespace {
constexpr G4double kInsideTyvekClearance = 1.0*um;
constexpr G4double kTyvekHolePadding = 1.0*nm;
constexpr G4double kCollarCornerClearance = 1.0*um;
constexpr G4double kAutoFillTolerance = 1e-12*mm;
constexpr G4double kGeomEps = 1.0e-9*mm;

G4String ToLowerAscii(G4String value) {
  std::transform(value.begin(), value.end(), value.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return value;
}

G4int AutoFillCount(G4double halfExtent, G4double margin, G4double footprint, G4double gap) {
  const auto remaining = 2.0*(halfExtent - margin) - footprint;
  if (remaining < -kAutoFillTolerance) return 0;
  return 1 + static_cast<G4int>(std::floor((remaining + kAutoFillTolerance) /
                                          (footprint + gap)));
}

struct Rect2D {
  G4double u0 = 0.0;
  G4double u1 = 0.0;
  G4double v0 = 0.0;
  G4double v1 = 0.0;
};

struct BoxBounds {
  std::array<G4double, 3> low;
  std::array<G4double, 3> high;
};

BoxBounds Bounds(const G4ThreeVector& center, const G4ThreeVector& halfSize) {
  const G4ThreeVector half(std::abs(halfSize.x()), std::abs(halfSize.y()), std::abs(halfSize.z()));
  const auto low = center - half;
  const auto high = center + half;
  return {{low.x(), low.y(), low.z()}, {high.x(), high.y(), high.z()}};
}

// Partition each intersecting box into disjoint pieces outside the cut.
void SubtractBox(std::vector<BoxBounds>& boxes, const BoxBounds& cut) {
  std::vector<BoxBounds> remaining;
  for (auto box : boxes) {
    BoxBounds overlap;
    bool intersects = true;
    for (int axis = 0; axis < 3; ++axis) {
      overlap.low[axis] = std::max(box.low[axis], cut.low[axis]);
      overlap.high[axis] = std::min(box.high[axis], cut.high[axis]);
      intersects &= overlap.high[axis] - overlap.low[axis] > kGeomEps;
    }
    if (!intersects) {
      remaining.push_back(box);
      continue;
    }
    for (int axis = 0; axis < 3; ++axis) {
      if (overlap.low[axis] - box.low[axis] > kGeomEps) {
        auto piece = box;
        piece.high[axis] = overlap.low[axis];
        remaining.push_back(piece);
      }
      if (box.high[axis] - overlap.high[axis] > kGeomEps) {
        auto piece = box;
        piece.low[axis] = overlap.high[axis];
        remaining.push_back(piece);
      }
      box.low[axis] = overlap.low[axis];
      box.high[axis] = overlap.high[axis];
    }
  }
  boxes = std::move(remaining);
}

G4VSolid* BuildTyvekSolid(const std::vector<BoxBounds>& pieces) {
  if (pieces.empty()) return nullptr;
  auto* shell = new G4MultiUnion("TyvekShell");
  for (const auto& box : pieces) {
    const G4ThreeVector low(box.low[0], box.low[1], box.low[2]);
    const G4ThreeVector high(box.high[0], box.high[1], box.high[2]);
    const auto half = 0.5 * (high - low);
    auto* piece = new G4Box("TyvekPiece", half.x(), half.y(), half.z());
    shell->AddNode(*piece, G4Transform3D(G4RotationMatrix(), 0.5 * (high + low)));
  }
  shell->Voxelize();
  return shell;
}

std::vector<Rect2D> MergeTouchingRects(std::vector<Rect2D> rects) {
  if (rects.size() <= 1) return rects;
  bool merged = true;
  while (merged) {
    merged = false;
    std::sort(rects.begin(), rects.end(), [](const Rect2D& a, const Rect2D& b) {
      if (a.v0 != b.v0) return a.v0 < b.v0;
      return a.u0 < b.u0;
    });
    for (std::size_t i = 0; i < rects.size() && !merged; ++i) {
      for (std::size_t j = i + 1; j < rects.size(); ++j) {
        auto& a = rects[i];
        const auto& b = rects[j];
        const bool sameV = std::abs(a.v0 - b.v0) <= kGeomEps && std::abs(a.v1 - b.v1) <= kGeomEps;
        const bool overlapU = b.u0 <= a.u1 + kGeomEps && a.u0 <= b.u1 + kGeomEps;
        const bool sameU = std::abs(a.u0 - b.u0) <= kGeomEps && std::abs(a.u1 - b.u1) <= kGeomEps;
        const bool overlapV = b.v0 <= a.v1 + kGeomEps && a.v0 <= b.v1 + kGeomEps;
        if ((sameV && overlapU) || (sameU && overlapV)) {
          a.u0 = std::min(a.u0, b.u0);
          a.u1 = std::max(a.u1, b.u1);
          a.v0 = std::min(a.v0, b.v0);
          a.v1 = std::max(a.v1, b.v1);
          rects.erase(rects.begin() + static_cast<std::ptrdiff_t>(j));
          merged = true;
          break;
        }
      }
    }
  }
  return rects;
}

void AppendCollarLayerToUnion(
    G4MultiUnion* targetUnion,
    const G4String& tag,
    const std::vector<std::pair<G4double, G4double>>& coords,
    G4double halfCouplingU, G4double halfCouplingV,
    G4double wrapWidthU, G4double wrapWidthV,
    G4double outerBoundU, G4double outerBoundV,
    G4double zCenter, G4double halfZ,
    G4RotationMatrix* rot,
    G4bool& hasSolids) {
  const G4double effWrapU = (wrapWidthU > 1.0e-5*mm) ? wrapWidthU : 0.0;
  const G4double effWrapV = (wrapWidthV > 1.0e-5*mm) ? wrapWidthV : 0.0;
  if (coords.empty() || halfZ <= 0.5e-9*mm || (effWrapU <= 0.0 && effWrapV <= 0.0)) return;

  std::vector<Rect2D> outerRects;
  std::vector<Rect2D> cutRects;
  outerRects.reserve(coords.size());
  cutRects.reserve(coords.size());

  for (const auto& uv : coords) {
    const G4double cu0 = uv.first - halfCouplingU;
    const G4double cu1 = uv.first + halfCouplingU;
    const G4double cv0 = uv.second - halfCouplingV;
    const G4double cv1 = uv.second + halfCouplingV;
    cutRects.push_back({cu0, cu1, cv0, cv1});

    const G4double ou0 = std::max(-outerBoundU, cu0 - effWrapU);
    const G4double ou1 = std::min( outerBoundU, cu1 + effWrapU);
    const G4double ov0 = std::max(-outerBoundV, cv0 - effWrapV);
    const G4double ov1 = std::min( outerBoundV, cv1 + effWrapV);
    if (ou1 > ou0 + 1.0e-5*mm && ov1 > ov0 + 1.0e-5*mm) {
      outerRects.push_back({ou0, ou1, ov0, ov1});
    }
  }

  outerRects = MergeTouchingRects(std::move(outerRects));
  cutRects = MergeTouchingRects(std::move(cutRects));

  // Build the remaining material as boxes so overlap checks can sample thin strips.
  std::vector<BoxBounds> pieces;
  for (const auto& outer : outerRects) {
    std::vector<BoxBounds> remaining{
        {{outer.u0, outer.v0, -halfZ}, {outer.u1, outer.v1, halfZ}}};
    for (const auto& cut : cutRects) {
      SubtractBox(remaining, {{cut.u0, cut.v0, -halfZ}, {cut.u1, cut.v1, halfZ}});
    }
    for (const auto& piece : pieces) {
      SubtractBox(remaining, piece);
    }
    pieces.insert(pieces.end(), remaining.begin(), remaining.end());
  }
  for (std::size_t i = 0; i < pieces.size(); ++i) {
    const auto& piece = pieces[i];
    const G4ThreeVector low(piece.low[0], piece.low[1], piece.low[2]);
    const G4ThreeVector high(piece.high[0], piece.high[1], piece.high[2]);
    const auto half = 0.5 * (high - low);
    const auto pos = (*rot) * (0.5 * (high + low) + G4ThreeVector(0.0, 0.0, zCenter));
    auto* solid = new G4Box(tag + "_" + std::to_string(i), half.x(), half.y(), half.z());
    targetUnion->AddNode(*solid, G4Transform3D(*rot, pos));
  }
  hasSolids |= !pieces.empty();
}
}  // namespace

DetectorConstruction::DetectorConstruction() {
  fCoreHalf = G4ThreeVector(50.0*mm, 50.0*mm, 50.0*mm);
  fScintSize = G4ThreeVector(110.0*mm, 10.0*mm, 110.0*mm);
  fReadoutSize = G4ThreeVector(25.0*mm, 25.0*mm, 1.0*mm);
  fTyvekHoleSize = G4ThreeVector(25.0*mm, 25.0*mm, 0.1*mm);
  fCouplingSize = G4ThreeVector(25.0*mm, 25.0*mm, 1.0*mm);

  for (auto& p : fPlanes) {
    p.enabled = true;
    p.autoFill = false;
    p.nU = 2;
    p.nV = 2;
    p.pitchU = 50.0*mm;
    p.pitchV = 50.0*mm;
  }

  fMessenger = new DetectorMessenger(this);
  fOptics.Initialize();
  SetOuterShellProfile(fOuterShellProfileName);
  SetCouplingProfile(fCouplingProfileName);
  SetCoreProfile(fCoreProfileName);
}

DetectorConstruction::~DetectorConstruction() {
  delete fMessenger;
  for (auto* rot : fRotations) delete rot;
  if (fTyvekSurface) fTyvekSurface->SetMaterialPropertiesTable(nullptr);
  for (auto* surface : fSensorSurfaces) {
    if (surface) surface->SetMaterialPropertiesTable(nullptr);
  }
}

void DetectorConstruction::SetTyvekPosition(const G4String& pos) {
  const G4String norm = ToLowerAscii(pos);
  if (norm == "inside") fTyvekConfig = "Inside";
  else if (norm == "outside") fTyvekConfig = "Outside";
  else G4Exception("DetectorConstruction::SetTyvekPosition", "InvalidTyvekPosition",
                   JustWarning, "Supported Tyvek positions: Inside, Outside.");
}

void DetectorConstruction::SetScintGapMode(G4String mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "fixedradiatorgap" || norm == "radiator") fScintGapMode = "fixedRadiatorGap";
  else if (norm == "fixedcoregap" || norm == "core") fScintGapMode = "fixedCoreGap";
  else if (norm == "autoenvelope") fScintGapMode = "autoEnvelope";
  else if (norm == "stackenvelope" || norm == "legacy") fScintGapMode = "stackEnvelope";
  else G4Exception("DetectorConstruction::SetScintGapMode", "InvalidScintGapMode",
                   JustWarning,
                   "Supported modes: fixedRadiatorGap, fixedCoreGap, autoEnvelope, stackEnvelope.");
}

G4double DetectorConstruction::EffectiveCouplingWrapThickness() const {
  if (fCouplingWrapThickness > 0.0) return fCouplingWrapThickness;
  return fTyvekThickness > 0.0 ? fTyvekThickness : 0.1*mm;
}

G4String DetectorConstruction::GetWaterRindexDataset() const {
  const auto* p = fOptics.GetProfile("Water_Default");
  return p ? p->rindexDataset : "";
}

G4String DetectorConstruction::GetWaterAbsDataset() const {
  const auto* p = fOptics.GetProfile("Water_Default");
  return p ? p->absDataset : "";
}

G4String DetectorConstruction::GetWaterRayleighDataset() const {
  const auto* p = fOptics.GetProfile("Water_Default");
  return p ? p->rayleighDataset : "";
}

G4String DetectorConstruction::GetAcrylicRindexDataset() const {
  const auto* p = fOptics.GetProfile("PMMA_SNO_A");
  return p ? p->rindexDataset : "";
}

G4String DetectorConstruction::GetAcrylicAbsDataset() const {
  const auto* p = fOptics.GetProfile("PMMA_SNO_A");
  return p ? p->absDataset : "";
}

G4String DetectorConstruction::GetCouplingRindexDataset() const {
  const auto* p = fOptics.GetProfile(fCouplingProfileName);
  return p ? p->rindexDataset : "";
}

G4String DetectorConstruction::GetCouplingAbsDataset() const {
  const auto* p = fOptics.GetProfile(fCouplingProfileName);
  return p ? p->absDataset : "";
}

void DetectorConstruction::SetCoreProfile(G4String profileName) {
  auto* profile = fOptics.FindProfile(profileName);
  if (!profile || !profile->allowAsCore) {
    G4Exception("DetectorConstruction::SetCoreProfile", "InvalidCoreProfile",
                JustWarning,
                "Requested profile is missing or not eligible for the Core role.");
    return;
  }
  fCoreProfileName = profile->profileName;
  fCoreMaterialName = profile->materialLabel;
  fCoreMat = profile->material;
}

void DetectorConstruction::SetCoreMaterial(G4String name) {
  const G4String norm = ToLowerAscii(name);
  if (norm == "water") {
    SetCoreProfile("Water_Default");
  } else if (norm == "acrylic" || norm == "pmma") {
    SetCoreProfile("PMMA_SNO_A");
  } else {
    G4Exception("DetectorConstruction::SetCoreMaterial", "InvalidCoreMaterial",
                JustWarning,
                "Supported core materials are Water and Acrylic/PMMA.");
  }
}

void DetectorConstruction::SetOuterShellProfile(G4String profileName) {
  auto* profile = fOptics.FindProfile(profileName);
  if (!profile || !profile->allowAsOuterShell) {
    G4Exception("DetectorConstruction::SetOuterShellProfile",
                "InvalidOuterShellProfile", JustWarning,
                "Requested profile is missing or not eligible for the OuterShell role.");
    return;
  }
  fOuterShellProfileName = profile->profileName;
  fOuterShellMat = profile->material;
}

void DetectorConstruction::SetCouplingProfile(G4String profileName) {
  auto* profile = fOptics.FindProfile(profileName);
  if (!profile || !profile->allowAsCoupling) {
    G4Exception("DetectorConstruction::SetCouplingProfile",
                "InvalidCouplingProfile", JustWarning,
                "Requested profile is missing or not eligible for the Coupling role.");
    return;
  }
  fCouplingProfileName = profile->profileName;
  fCouplingMat = profile->material;
}

void DetectorConstruction::SetWaterRayleighFile(G4String filename) {
  fOptics.OverrideProfileDataset(
      "Water_Default", OpticalPropertySlot::kRayleigh, filename, true,
      "RuntimeValidationOverride_via_waterRayleighFile", "",
      "DetectorConstruction::SetWaterRayleighFile");
}

void DetectorConstruction::SetPmmaAbsFile(G4String filename) {
  fOptics.OverrideProfileDataset(
      "PMMA_SNO_A", OpticalPropertySlot::kAbsLength, filename, true,
      "RuntimeValidationOverride_via_pmmaAbsFile",
      "ExplicitAbsTableOverride;MeasuredValidityFromProfile;"
      "NumericalSupportFromDataset;OutsideSupport_Geant4EndpointClamp",
      "DetectorConstruction::SetPmmaAbsFile");
  if (auto* profile = fOptics.FindProfile("PMMA_SNO_A")) {
    if (profile->absDataset ==
        "PMMA_SNO_UVT_SampleA_ABS_Measured300to500_Model200to900.txt") {
      profile->absMeasuredMinNm = 300.0;
      profile->absMeasuredMaxNm = 500.0;
    } else {
      profile->absMeasuredMinNm = -1.0;
      profile->absMeasuredMaxNm = -1.0;
    }
  }
}

void DetectorConstruction::SetCouplingFile(G4String filepath) {
  fOptics.OverrideProfileDataset(
      fCouplingProfileName, OpticalPropertySlot::kRindex, filepath, false,
      "RuntimeOverride_via_legacy_couplingFile", "",
      "DetectorConstruction::SetCouplingFile");
  const auto* profile = fOptics.GetProfile(fCouplingProfileName);
  if (profile) fCouplingMat = profile->material;
}

void DetectorConstruction::SetSensorMode(G4String mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "sipm" || norm == "directsipm" || norm == "direct") {
    fSensorMode = "DirectSiPM";
  } else if (norm == "concentratorinput" || norm == "concentrator" || norm == "aperture") {
    fSensorMode = "ConcentratorInput";
  } else {
    G4Exception("DetectorConstruction::SetSensorMode", "InvalidSensorMode",
                JustWarning, "Use DirectSiPM or ConcentratorInput.");
  }
}

void DetectorConstruction::SetTriggerPulseTimeMode(G4String mode) {
  const auto selected = ToLowerAscii(mode);
  if (selected == "firstdeposit") fTriggerPulseTimeMode = "firstDeposit";
  else if (selected == "thresholdcrossing") fTriggerPulseTimeMode = "thresholdCrossing";
  else {
    G4Exception("DetectorConstruction::SetTriggerPulseTimeMode", "InvalidPulseTimeMode",
                FatalException, "Use firstDeposit or thresholdCrossing.");
  }
}

void DetectorConstruction::SetOutputEventMode(G4String mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "triggered" || norm == "triggeredonly") fOutputEventMode = "triggered";
  else if (norm == "thinall") fOutputEventMode = "thinAll";
  else if (norm == "fullall") fOutputEventMode = "fullAll";
  else G4Exception("DetectorConstruction::SetOutputEventMode", "InvalidOutputMode",
                   JustWarning, "Use triggered, thinAll, or fullAll.");
}

void DetectorConstruction::SetIncidentDetail(G4String mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "auto") fIncidentDetail = "auto";
  else if (norm == "minimal") fIncidentDetail = "minimal";
  else if (norm == "phasespace" || norm == "full") fIncidentDetail = "phaseSpace";
  else G4Exception("DetectorConstruction::SetIncidentDetail", "InvalidIncidentDetail",
                   JustWarning, "Use auto, minimal, or phaseSpace.");
}

void DetectorConstruction::SetPhotonBirthDetail(G4String mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "basic") fPhotonBirthDetail = "basic";
  else if (norm == "full") fPhotonBirthDetail = "full";
  else G4Exception("DetectorConstruction::SetPhotonBirthDetail", "InvalidPhotonBirthDetail",
                   JustWarning, "Use basic or full.");
}

void DetectorConstruction::SetCoreBoundaryMode(G4String mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "off" || norm == "none") fCoreBoundaryMode = "off";
  else if (norm == "firstexit" || norm == "first") fCoreBoundaryMode = "firstExit";
  else G4Exception("DetectorConstruction::SetCoreBoundaryMode", "InvalidCoreBoundaryMode",
                   JustWarning, "Use off or firstExit.");
}

void DetectorConstruction::SetCoreBoundaryDetail(G4String mode) {
  const G4String norm = ToLowerAscii(mode);
  if (norm == "basic" || norm == "minimal") fCoreBoundaryDetail = "basic";
  else if (norm == "phasespace" || norm == "full") fCoreBoundaryDetail = "phaseSpace";
  else G4Exception("DetectorConstruction::SetCoreBoundaryDetail", "InvalidCoreBoundaryDetail",
                   JustWarning, "Use basic or phaseSpace.");
}

void DetectorConstruction::SetCompressionLevel(G4int value) {
  fCompressionLevel = std::max(0, std::min(9, value));
}

void DetectorConstruction::SetUniformGrid(G4int nU, G4int nV,
                                          G4double pitchU, G4double pitchV) {
  nU = std::max(0, nU);
  nV = std::max(0, nV);
  for (auto& p : fPlanes) {
    p.enabled = (nU > 0 && nV > 0);
    p.autoFill = false;
    p.nU = nU;
    p.nV = nV;
    p.pitchU = pitchU;
    p.pitchV = pitchV;
    p.offsetU = 0.0;
    p.offsetV = 0.0;
  }
}

void DetectorConstruction::SetPlaneGrid(G4int face, G4bool enabled,
                                        G4int nU, G4int nV,
                                        G4double pitchU, G4double pitchV,
                                        G4double offsetU, G4double offsetV) {
  if (face < 0 || face >= 6) return;
  auto& p = fPlanes[face];
  p.enabled = enabled && nU > 0 && nV > 0;
  p.autoFill = false;
  p.nU = std::max(0, nU);
  p.nV = std::max(0, nV);
  p.pitchU = pitchU;
  p.pitchV = pitchV;
  p.offsetU = offsetU;
  p.offsetV = offsetV;
}

void DetectorConstruction::SetPlaneAutoFill(G4int face, G4bool enabled,
                                            G4double gapU, G4double gapV,
                                            G4double marginU, G4double marginV) {
  if (face < 0 || face >= 6) return;
  auto& p = fPlanes[face];
  p.enabled = enabled;
  p.autoFill = true;
  p.nU = 0;
  p.nV = 0;
  p.pitchU = 0.0;
  p.pitchV = 0.0;
  p.gapU = std::max(0.0, gapU);
  p.gapV = std::max(0.0, gapV);
  p.marginU = std::max(0.0, marginU);
  p.marginV = std::max(0.0, marginV);
  p.offsetU = 0.0;
  p.offsetV = 0.0;
}

G4int DetectorConstruction::ParseFace(const G4String& faceName) const {
  G4String s = faceName;
  std::transform(s.begin(), s.end(), s.begin(),
                 [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
  if (s == "+X" || s == "PX" || s == "PLUSX") return kPlusX;
  if (s == "-X" || s == "NX" || s == "MINUSX") return kMinusX;
  if (s == "+Z" || s == "PZ" || s == "PLUSZ") return kPlusZ;
  if (s == "-Z" || s == "NZ" || s == "MINUSZ") return kMinusZ;
  if (s == "+Y" || s == "PY" || s == "PLUSY") return kPlusY;
  if (s == "-Y" || s == "NY" || s == "MINUSY") return kMinusY;
  return -1;
}

G4String DetectorConstruction::FaceName(G4int face) const {
  static const char* names[6] = {"+X", "-X", "+Z", "-Z", "+Y", "-Y"};
  return (face >= 0 && face < 6) ? names[face] : "Unknown";
}

DetectorConstruction::FaceExtents DetectorConstruction::GetFaceExtents(G4int face) const {
  const G4double hx = fCoreHalf.x();
  const G4double hy = fCoreHalf.y();
  const G4double hz = fCoreHalf.z();
  if (face == kPlusX || face == kMinusX) return {hz, hy, hx};
  if (face == kPlusZ || face == kMinusZ) return {hx, hy, hz};
  return {hx, hz, hy};
}

G4int DetectorConstruction::ResolveCoreFace(const G4ThreeVector& boundaryPosition) const {
  const G4double hx = fCoreHalf.x();
  const G4double hy = fCoreHalf.y();
  const G4double hz = fCoreHalf.z();

  struct Candidate { G4double residual; G4int face; };
  const std::array<Candidate, 6> candidates = {{
      {std::abs(boundaryPosition.x() - hx), kPlusX},
      {std::abs(boundaryPosition.x() + hx), kMinusX},
      {std::abs(boundaryPosition.z() - hz), kPlusZ},
      {std::abs(boundaryPosition.z() + hz), kMinusZ},
      {std::abs(boundaryPosition.y() - hy), kPlusY},
      {std::abs(boundaryPosition.y() + hy), kMinusY}
  }};

  auto best = candidates.front();
  for (const auto& candidate : candidates) {
    if (candidate.residual < best.residual) best = candidate;
  }
  return best.face;
}

std::pair<G4double, G4double> DetectorConstruction::GetFaceLocalUV(
    G4int face, const G4ThreeVector& worldPosition) const {
  switch (face) {
    case kPlusX:  return {-worldPosition.z(),  worldPosition.y()};
    case kMinusX: return { worldPosition.z(),  worldPosition.y()};
    case kPlusZ:  return { worldPosition.x(),  worldPosition.y()};
    case kMinusZ: return {-worldPosition.x(),  worldPosition.y()};
    case kPlusY:  return { worldPosition.x(), -worldPosition.z()};
    case kMinusY: return { worldPosition.x(),  worldPosition.z()};
    default:      return {std::numeric_limits<G4double>::quiet_NaN(),
                          std::numeric_limits<G4double>::quiet_NaN()};
  }
}

const ChannelDescriptor* DetectorConstruction::GetChannelDescriptor(G4int id) const {
  if (id < 0 || id >= static_cast<G4int>(fChannels.size())) return nullptr;
  return &fChannels[id];
}

void DetectorConstruction::RegisterVolume(G4LogicalVolume* lv, G4int id,
                                          const G4String& name) {
  if (!lv) return;
  fVolumeIds[lv] = id;
  VolumeDescriptor d;
  d.volumeID = id;
  d.name = name;
  d.materialName = lv->GetMaterial() ? lv->GetMaterial()->GetName() : "Unknown";
  fVolumeDescriptors.push_back(d);
}

G4int DetectorConstruction::GetVolumeID(const G4LogicalVolume* lv) const {
  if (!lv) return -1;
  auto it = fVolumeIds.find(lv);
  return it == fVolumeIds.end() ? -1 : it->second;
}

G4ThreeVector DetectorConstruction::FaceNormal(G4int face) const {
  switch (face) {
    case kPlusX:  return G4ThreeVector( 1, 0, 0);
    case kMinusX: return G4ThreeVector(-1, 0, 0);
    case kPlusZ:  return G4ThreeVector( 0, 0, 1);
    case kMinusZ: return G4ThreeVector( 0, 0,-1);
    case kPlusY:  return G4ThreeVector( 0, 1, 0);
    case kMinusY: return G4ThreeVector( 0,-1, 0);
    default:      return G4ThreeVector();
  }
}

G4RotationMatrix* DetectorConstruction::BuildFaceRotation(G4int face) {
  auto* rot = new G4RotationMatrix();
  if (face == kPlusX)       rot->rotateY( 90*deg);
  else if (face == kMinusX) rot->rotateY(-90*deg);
  else if (face == kPlusZ)  {}
  else if (face == kMinusZ) rot->rotateY(180*deg);
  else if (face == kPlusY)  rot->rotateX(-90*deg);
  else if (face == kMinusY) rot->rotateX( 90*deg);
  fRotations.push_back(rot);
  return rot;
}

std::vector<std::pair<G4double, G4double>> DetectorConstruction::BuildPlaneCoordinates(
    G4int face) const {
  const auto& p = fPlanes[face];
  std::vector<std::pair<G4double, G4double>> coords;
  if (!p.enabled) return coords;

  const auto ext = GetFaceExtents(face);
  const G4double holeU = fTyvekThickness > 0.0 ? fTyvekHoleSize.x() : 0.0;
  const G4double holeV = fTyvekThickness > 0.0 ? fTyvekHoleSize.y() : 0.0;
  const G4double footprintU = std::max({fReadoutSize.x(), fCouplingSize.x(), holeU});
  const G4double footprintV = std::max({fReadoutSize.y(), fCouplingSize.y(), holeV});

  G4int nU = p.nU;
  G4int nV = p.nV;
  G4double pitchU = p.pitchU;
  G4double pitchV = p.pitchV;

  if (p.autoFill) {
    pitchU = footprintU + p.gapU;
    pitchV = footprintV + p.gapV;
    nU = AutoFillCount(ext.halfU, p.marginU, footprintU, p.gapU);
    nV = AutoFillCount(ext.halfV, p.marginV, footprintV, p.gapV);
  }

  if (nU <= 0 || nV <= 0) return coords;

  for (G4int iu = 0; iu < nU; ++iu) {
    const G4double u = (iu - 0.5*(nU - 1))*pitchU + p.offsetU;
    for (G4int iv = 0; iv < nV; ++iv) {
      const G4double v = (iv - 0.5*(nV - 1))*pitchV + p.offsetV;
      if (std::abs(u) + 0.5*footprintU > ext.halfU + kGeomEps ||
          std::abs(v) + 0.5*footprintV > ext.halfV + kGeomEps) {
        continue;
      }
      coords.emplace_back(u, v);
    }
  }
  return coords;
}

G4double DetectorConstruction::ComputeVerticalEnvelopeY() const {
  const G4double hy = fCoreHalf.y();
  const G4double tShell = fUseOuterShell ? fOuterShellThickness : 0.0;
  const G4double tTyv = std::max(0.0, fTyvekThickness);
  const G4double tGel = fCouplingSize.z();
  const G4double tSensor = fReadoutSize.z();
  const G4bool insideTyvek = (fTyvekConfig == "Inside");

  G4double envY = hy + tShell;
  if (!insideTyvek && tTyv > 0.0) {
    envY = std::max(envY, hy + tShell + GetTyvekAirGap() + tTyv);
  }
  const G4bool hasVerticalReadout = fPlanes[kPlusY].enabled || fPlanes[kMinusY].enabled;
  if (hasVerticalReadout) {
    envY = std::max(envY, hy + tShell + tGel + tSensor);
  }
  if (fWrapCouplingSides && tGel > 0.0 && (insideTyvek || tTyv <= 2.0*um || GetTyvekAirGap() > 0.0) && !hasVerticalReadout) {
    // Side-face collars can reach up to tWrap past hy + tShell if +/-Y planes are absent.
    const G4bool hasSideWrap = fPlanes[kPlusX].enabled || fPlanes[kMinusX].enabled ||
                               fPlanes[kPlusZ].enabled || fPlanes[kMinusZ].enabled;
    if (hasSideWrap) envY = std::max(envY, hy + tShell + EffectiveCouplingWrapThickness());
  }
  return envY;
}

G4double DetectorConstruction::ComputeScintTopY() const {
  const G4double hy = fCoreHalf.y();
  const G4double tShell = fUseOuterShell ? fOuterShellThickness : 0.0;
  const G4double halfScintY = 0.5*fScintSize.y();

  if (fScintGapMode == "fixedCoreGap") {
    return hy + fScintGap + halfScintY;
  }
  if (fScintGapMode == "fixedRadiatorGap") {
    return hy + tShell + fScintGap + halfScintY;
  }
  if (fScintGapMode == "autoEnvelope") {
    return ComputeVerticalEnvelopeY() + fScintGap + halfScintY;
  }
  // stackEnvelope: exact pre-v2 formula.
  const G4double sensorTop = hy + tShell + fCouplingSize.z() + fReadoutSize.z();
  const G4double tyvekTop = (fTyvekConfig == "Inside") ? hy : hy + tShell + GetTyvekAirGap() + fTyvekThickness;
  return std::max(sensorTop, tyvekTop) + fScintGap + halfScintY;
}

G4double DetectorConstruction::GetGunPosY() const {
  return ComputeScintTopY() + 0.5*fScintSize.y() + fSourceDist;
}

void DetectorConstruction::ValidateConfiguration() const {
  auto fatal = [](const char* code, const std::string& message) {
    G4Exception("DetectorConstruction::ValidateConfiguration", code,
                FatalException, message.c_str());
  };
  auto positive3 = [&](const G4ThreeVector& v, const char* name) {
    if (v.x() <= 0.0 || v.y() <= 0.0 || v.z() <= 0.0) {
      fatal("InvalidDimension", std::string(name) + " dimensions must all be > 0.");
    }
  };

  positive3(fCoreHalf * 2.0, "Core");
  positive3(fScintSize, "Scintillator");
  positive3(fReadoutSize, "Readout element");
  positive3(fCouplingSize, "Coupling element");
  if (fOuterShellThickness < 0.0 || fTyvekThickness < 0.0 || fTyvekAirGap < 0.0 ||
      fScintGap < 0.0 || fSourceDist < 0.0 || fCouplingWrapThickness < 0.0 ||
      fWorldMinHalf.x() < 0.0 || fWorldMinHalf.y() < 0.0 || fWorldMinHalf.z() < 0.0) {
    fatal("NegativeGeometryParameter",
          "Thicknesses, wrap width, scintillator gap and source distance must be >= 0.");
  }
  if (fTyvekAirGap > 0.0 && fTyvekConfig == "Inside") {
    fatal("InvalidTyvekAirGap", "A positive Tyvek air gap requires Outside Tyvek.");
  }
  if (fUseOuterShell && fOuterShellThickness <= 0.0) {
    fatal("ZeroOuterShell", "Outer shell is enabled but outer-shell thickness is not > 0.");
  }
  if (fTyvekThickness > 0.0) {
    if (fTyvekHoleSize.x() <= 0.0 || fTyvekHoleSize.y() <= 0.0) {
      fatal("InvalidTyvekHole", "Tyvek hole X/Y dimensions must be > 0 when Tyvek is enabled.");
    }
    if (fTyvekHoleSize.x() + 1e-12*mm < std::max(fReadoutSize.x(), fCouplingSize.x()) ||
        fTyvekHoleSize.y() + 1e-12*mm < std::max(fReadoutSize.y(), fCouplingSize.y())) {
      fatal("TyvekHoleTooSmall",
            "Tyvek hole must be at least as large as the readout/coupling footprint in X and Y.");
    }
    if (fTyvekConfig == "Inside" && fTyvekThickness <= kInsideTyvekClearance) {
      fatal("InsideTyvekTooThin", "Inside Tyvek thickness must exceed its 1 um clearance.");
    }
    if (fTyvekConfig == "Inside" &&
        (fTyvekThickness >= fCoreHalf.x() || fTyvekThickness >= fCoreHalf.y() ||
         fTyvekThickness >= fCoreHalf.z())) {
      fatal("TyvekTooThick", "Inside Tyvek thickness must be smaller than every core half-dimension.");
    }
  }

  const G4double holeU = fTyvekThickness > 0.0 ? fTyvekHoleSize.x() : 0.0;
  const G4double holeV = fTyvekThickness > 0.0 ? fTyvekHoleSize.y() : 0.0;
  const G4double footprintU = std::max({fReadoutSize.x(), fCouplingSize.x(), holeU});
  const G4double footprintV = std::max({fReadoutSize.y(), fCouplingSize.y(), holeV});

  for (G4int face = 0; face < 6; ++face) {
    const auto& cfg = fPlanes[face];
    if (!cfg.enabled) continue;
    const auto ext = GetFaceExtents(face);

    if (cfg.autoFill) {
      if (AutoFillCount(ext.halfU, cfg.marginU, footprintU, cfg.gapU) == 0 ||
          AutoFillCount(ext.halfV, cfg.marginV, footprintV, cfg.gapV) == 0) {
        fatal("AutoFillNoElement", std::string("AutoFill on face ") + FaceName(face) +
              " cannot fit even one readout element with the requested margins.");
      }
      continue;
    }

    if (cfg.nU <= 0 || cfg.nV <= 0) {
      fatal("InvalidGridCount", std::string("Enabled fixed grid on face ") + FaceName(face) +
            " must have nU,nV > 0.");
    }
    if ((cfg.nU > 1 && cfg.pitchU <= 0.0) || (cfg.nV > 1 && cfg.pitchV <= 0.0)) {
      fatal("InvalidGridPitch", std::string("Enabled fixed grid on face ") + FaceName(face) +
            " requires positive pitch when count > 1.");
    }
    if ((cfg.nU > 1 && cfg.pitchU + 1e-12*mm < footprintU) ||
        (cfg.nV > 1 && cfg.pitchV + 1e-12*mm < footprintV)) {
      fatal("OverlappingGrid", std::string("Fixed-grid pitch on face ") + FaceName(face) +
            " is smaller than the readout/coupling/hole footprint and would overlap elements.");
    }

    const G4double extentU = 0.5*(cfg.nU - 1)*cfg.pitchU + 0.5*footprintU + std::abs(cfg.offsetU);
    const G4double extentV = 0.5*(cfg.nV - 1)*cfg.pitchV + 0.5*footprintV + std::abs(cfg.offsetV);
    if (extentU > ext.halfU + kGeomEps || extentV > ext.halfV + kGeomEps) {
      fatal("GridOutsideFace", std::string("Fixed grid on face ") + FaceName(face) +
            " extends beyond the radiator face. Reduce count/pitch/offset or use AutoFill.");
    }
  }

  const G4double scintInnerY = ComputeScintTopY() - 0.5*fScintSize.y();
  const G4double envY = ComputeVerticalEnvelopeY();
  if (scintInnerY < envY - 1.0e-12*mm) {
    fatal("ScintillatorOverlap",
          "Trigger scintillator inner face overlaps the +Y/-Y detector stack under current "
          "scintGapMode. Increase /detector/scintGap or select autoEnvelope/stackEnvelope.");
  }
}

G4OpticalSurface* DetectorConstruction::BuildTyvekSurface() {
  if (fTyvekSurface) return fTyvekSurface;
  std::vector<G4double> e, r;
  fOptics.ReadOpticalData(fOptics.DataPath(fOptics.TyvekDataset()), e, r, true);
  fTyvekSurfaceProperties = std::make_unique<G4MaterialPropertiesTable>();
  fTyvekSurfaceProperties->AddProperty("REFLECTIVITY", e, r);
  fTyvekSurface = new G4OpticalSurface("TyvekSurface");
  fTyvekSurface->SetType(dielectric_metal);
  fTyvekSurface->SetModel(unified);
  fTyvekSurface->SetFinish(ground);
  fTyvekSurface->SetMaterialPropertiesTable(fTyvekSurfaceProperties.get());
  return fTyvekSurface;
}

G4OpticalSurface* DetectorConstruction::BuildSensorSurface() {
  const G4bool aperture = fSensorMode == "ConcentratorInput";
  const std::size_t mode = aperture ? 1 : 0;
  auto*& surface = fSensorSurfaces[mode];
  if (surface) return surface;
  std::vector<G4double> energies, efficiency;
  fOptics.ReadOpticalData(fOptics.DataPath(fOptics.SensorPdeDataset()), energies, efficiency, true);
  if (aperture) std::fill(efficiency.begin(), efficiency.end(), 0.0);
  std::vector<G4double> reflectivity(energies.size(), 0.0);
  auto& properties = fSensorSurfaceProperties[mode];
  properties = std::make_unique<G4MaterialPropertiesTable>();
  properties->AddProperty("EFFICIENCY", energies, efficiency);
  properties->AddProperty("REFLECTIVITY", energies, reflectivity);
  surface = new G4OpticalSurface(aperture ? "ApertureSurface" : "SensorSurface");
  surface->SetType(dielectric_metal);
  surface->SetFinish(polished);
  surface->SetModel(glisur);
  surface->SetMaterialPropertiesTable(properties.get());
  return surface;
}

G4OpticalSurface* DetectorConstruction::BuildCouplingWrapIfEnabled(
    const std::array<std::vector<std::pair<G4double, G4double>>, 6>& faceCoords,
    G4OpticalSurface* tyvekSurface) {
  const G4double tGel = fCouplingSize.z();
  if (!fWrapCouplingSides || tGel <= 0.0) return nullptr;

  if (!tyvekSurface) tyvekSurface = BuildTyvekSurface();

  const G4double tShell = fUseOuterShell ? fOuterShellThickness : 0.0;
  const G4double tTyv = std::max(0.0, fTyvekThickness);
  const G4bool insideTyvek = (fTyvekConfig == "Inside");
  const G4double tWrap = EffectiveCouplingWrapThickness();
  const G4double rx = fCoreHalf.x() + tShell;
  const G4double ry = fCoreHalf.y() + tShell;
  const G4double rz = fCoreHalf.z() + tShell;
  const G4double halfCU = 0.5*fCouplingSize.x();
  const G4double halfCV = 0.5*fCouplingSize.y();
  const G4bool outsideHasSheet = !insideTyvek && tTyv > 0.0;
  const G4double sheetStart = GetTyvekAirGap();
  const G4double sheetEnd = outsideHasSheet ? sheetStart + tTyv : 0.0;
  const G4bool holeWider = outsideHasSheet &&
      (fTyvekHoleSize.x() > fCouplingSize.x() + kGeomEps ||
       fTyvekHoleSize.y() > fCouplingSize.y() + kGeomEps);

  auto hasFaceBandB = [&](G4int f) {
    if (faceCoords[f].empty()) return false;
    const G4double zS = std::min(sheetEnd, tGel);
    return (tGel - zS) > 1.0e-5*mm;
  };
  const G4bool hasUpperY = hasFaceBandB(kPlusY) || hasFaceBandB(kMinusY);
  const G4bool hasUpperZ = hasFaceBandB(kPlusZ) || hasFaceBandB(kMinusZ);

  auto* wrapUnion = new G4MultiUnion("CouplingWrapUnion");
  G4bool hasSolids = false;

  for (G4int face = 0; face < 6; ++face) {
    const auto& coords = faceCoords[face];
    if (coords.empty()) continue;

    const auto ext = GetFaceExtents(face);
    const G4double surfaceDistance = ext.halfNormal + tShell;
    auto* rot = BuildFaceRotation(face);

    const G4double hGap = std::min(sheetStart, tGel);
    if (hGap > 1.0e-5*mm) {
      // Perpendicular Tyvek starts at the transverse edge of the gap.
      const G4double edgeExtension = std::min(tWrap, sheetStart);
      const bool sideX = face == kPlusX || face == kMinusX;
      const bool sideZ = face == kPlusZ || face == kMinusZ;
      const bool hasYReadout = !faceCoords[kPlusY].empty() || !faceCoords[kMinusY].empty();
      const bool hasZReadout = !faceCoords[kPlusZ].empty() || !faceCoords[kMinusZ].empty();
      const auto boundU = sideX ? rz + (hasZReadout ? 0.0 : edgeExtension) : rx + edgeExtension;
      const auto boundV = (sideX || sideZ) ? ry + (hasYReadout ? 0.0 : edgeExtension)
                                            : rz + edgeExtension;
      AppendCollarLayerToUnion(
          wrapUnion, "CouplingWrapGap_F" + std::to_string(face), coords,
          halfCU, halfCV, tWrap, tWrap, boundU, boundV,
          surfaceDistance + 0.5*hGap, 0.5*hGap, rot, hasSolids);
    }

    // Lower collar inside oversized Tyvek cutouts when hole > coupling.
    // Clamp the collar foot independently per (U, V) axis so zero margin in
    // one direction yields 0 foot width instead of intruding into the main sheet.
    if (holeWider) {
      const G4double zLow = std::min(sheetStart, tGel);
      const G4double hLower = std::min(sheetEnd, tGel) - zLow;
      const G4double holeMarginU = std::max(0.0, 0.5*(fTyvekHoleSize.x() - fCouplingSize.x()));
      const G4double holeMarginV = std::max(0.0, 0.5*(fTyvekHoleSize.y() - fCouplingSize.y()));
      const G4double wLowerU = (holeMarginU > 1.0e-5*mm) ? std::min(tWrap, holeMarginU) : 0.0;
      const G4double wLowerV = (holeMarginV > 1.0e-5*mm) ? std::min(tWrap, holeMarginV) : 0.0;
      if ((wLowerU > 1.0e-5*mm || wLowerV > 1.0e-5*mm) && hLower > 1.0e-5*mm) {
        AppendCollarLayerToUnion(
            wrapUnion, "CouplingWrapLow_F" + std::to_string(face), coords,
            halfCU, halfCV, wLowerU, wLowerV, ext.halfU, ext.halfV,
            surfaceDistance + zLow + 0.5*hLower, 0.5*hLower, rot, hasSolids);
      }
    }

    // Upper collar extending from top of Outside Tyvek (or radiator surface) to tGel.
    const G4double zStartOffset = std::min(sheetEnd, tGel);
    const G4double hUpper = tGel - zStartOffset;
    if (hUpper <= 1.0e-5*mm) continue;

    G4double boundU = ext.halfU + tShell + tWrap;
    G4double boundV = ext.halfV + tShell + tWrap;
    if (outsideHasSheet && tTyv > 2.0*um && sheetStart == 0.0) {
      const G4double cornerExtension = std::min(tWrap, tTyv) - kCollarCornerClearance;
      boundU = ext.halfU + tShell + cornerExtension;
      boundV = ext.halfV + tShell + cornerExtension;
    } else {
      // Stagger perpendicular faces along shared edges so corners stay disjoint.
      if (face == kPlusZ || face == kMinusZ) {
        boundU = rx + tWrap;
        boundV = hasUpperY ? ry : (ry + tWrap);
      } else if (face == kPlusX || face == kMinusX) {
        boundU = hasUpperZ ? rz : (rz + tWrap);
        boundV = hasUpperY ? ry : (ry + tWrap);
      } else {
        boundU = rx + tWrap;
        boundV = rz + tWrap;
      }
    }

    AppendCollarLayerToUnion(
        wrapUnion, "CouplingWrap_F" + std::to_string(face), coords,
        halfCU, halfCV, tWrap, tWrap, boundU, boundV,
        surfaceDistance + zStartOffset + 0.5*hUpper, 0.5*hUpper, rot, hasSolids);
  }

  if (!hasSolids) {
    delete wrapUnion;
    return nullptr;
  }

  wrapUnion->Voxelize();
  fLogicCouplingWrap = new G4LogicalVolume(
      wrapUnion, fOptics.DummyTyvek(), "CouplingWrapLogic");
  RegisterVolume(fLogicCouplingWrap, 8, "CouplingWrap");
  new G4PVPlacement(nullptr, G4ThreeVector(), fLogicCouplingWrap,
                    "CouplingWrapPhysical", fLogicWorld, false, 0, fCheckOverlaps);
  new G4LogicalSkinSurface("CouplingWrapSkin", fLogicCouplingWrap, tyvekSurface);
  return tyvekSurface;
}

G4VPhysicalVolume* DetectorConstruction::Construct() {
  ValidateConfiguration();

  for (auto* rot : fRotations) delete rot;
  fRotations.clear();
  fChannels.clear();
  fVolumeIds.clear();
  fVolumeDescriptors.clear();

  fLogicWorld = nullptr;
  fLogicCore = nullptr;
  fLogicOuterShell = nullptr;
  fLogicScintTop = nullptr;
  fLogicScintBottom = nullptr;
  fLogicTyvek = nullptr;
  fLogicCoupling = nullptr;
  fLogicCouplingWrap = nullptr;
  fLogicSensor = nullptr;

  const G4double hx = fCoreHalf.x();
  const G4double hy = fCoreHalf.y();
  const G4double hz = fCoreHalf.z();
  const G4double tShell = fUseOuterShell ? fOuterShellThickness : 0.0;
  const G4double tTyv = std::max(0.0, fTyvekThickness);
  const G4bool insideTyvek = fTyvekConfig == "Inside";
  const G4double tyvekClearance = insideTyvek ? kInsideTyvekClearance : 0.0;
  const G4double tyvekGap = GetTyvekAirGap();
  const G4double tGel = fCouplingSize.z();
  const G4double tSensor = fReadoutSize.z();
  const G4double tWrap = fWrapCouplingSides ? EffectiveCouplingWrapThickness() : 0.0;

  const G4double maxReach = std::max({hx, hy, hz}) + tShell + tyvekGap + tTyv + tGel + tSensor + tWrap;
  constexpr G4double worldMargin = 100.0*mm;
  const G4double defaultWorldHalf = 3.0*maxReach + fScintGap +
      fScintSize.y() + fSourceDist + worldMargin;
  const G4double worldHalfX = std::max({defaultWorldHalf, 0.5*fScintSize.x() + worldMargin, fWorldMinHalf.x()});
  const G4double worldHalfY = std::max({defaultWorldHalf, GetGunPosY() + worldMargin, fWorldMinHalf.y()});
  const G4double worldHalfZ = std::max({defaultWorldHalf, 0.5*fScintSize.z() + worldMargin, fWorldMinHalf.z()});

  fWorldHalf = G4ThreeVector(worldHalfX, worldHalfY, worldHalfZ);
  auto* solidWorld = new G4Box("World", worldHalfX, worldHalfY, worldHalfZ);
  fLogicWorld = new G4LogicalVolume(solidWorld, fOptics.Air(), "World");
  RegisterVolume(fLogicWorld, 2, "World");
  fLogicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());
  auto* physWorld = new G4PVPlacement(nullptr, G4ThreeVector(), fLogicWorld,
                                      "World", nullptr, false, 0, fCheckOverlaps);

  const G4double scintY = ComputeScintTopY();
  auto* solidScint = new G4Box("ScintBox", 0.5*fScintSize.x(),
                               0.5*fScintSize.y(), 0.5*fScintSize.z());
  fLogicScintTop = new G4LogicalVolume(solidScint, fOptics.Scintillator(), "ScintTopLogic");
  fLogicScintBottom = new G4LogicalVolume(solidScint, fOptics.Scintillator(), "ScintBottomLogic");
  RegisterVolume(fLogicScintTop, 5, "ScintTop");
  RegisterVolume(fLogicScintBottom, 6, "ScintBottom");
  new G4PVPlacement(nullptr, G4ThreeVector(0, scintY, 0), fLogicScintTop,
                    "ScintTop", fLogicWorld, false, 0, fCheckOverlaps);
  new G4PVPlacement(nullptr, G4ThreeVector(0, -scintY, 0), fLogicScintBottom,
                    "ScintBottom", fLogicWorld, false, 1, fCheckOverlaps);

  auto* solidCore = new G4Box("CoreBox", hx, hy, hz);
  fLogicCore = new G4LogicalVolume(solidCore, fCoreMat, "CoreBox");
  RegisterVolume(fLogicCore, 0, "Core");
  auto* coreVis = new G4VisAttributes(G4Colour(0.0, 0.4, 1.0, 0.2));
  coreVis->SetForceSolid(true);
  fLogicCore->SetVisAttributes(coreVis);
  auto* physCore = new G4PVPlacement(nullptr, G4ThreeVector(), fLogicCore,
                                     "CorePhysical", fLogicWorld, false, 0, fCheckOverlaps);

  G4VPhysicalVolume* physOuterShell = nullptr;
  if (fUseOuterShell) {
    auto* solidOuterShell = new G4SubtractionSolid(
        "AcrylicShell",
        new G4Box("AcrOut", hx + tShell, hy + tShell, hz + tShell),
        new G4Box("AcrIn", hx, hy, hz));
    fLogicOuterShell = new G4LogicalVolume(solidOuterShell, fOuterShellMat, "AcrylicBox");
    RegisterVolume(fLogicOuterShell, 1, "Acrylic");
    physOuterShell = new G4PVPlacement(nullptr, G4ThreeVector(), fLogicOuterShell,
                                       "AcrylicPhysical", fLogicWorld, false, 0, fCheckOverlaps);
  }

  std::vector<BoxBounds> tyvekPieces;
  G4ThreeVector holeHalf;
  G4OpticalSurface* tyvekSurface = nullptr;
  if (tTyv > 0.0) {
    G4ThreeVector tyvIn, tyvOut;
    if (insideTyvek) {
      tyvIn  = G4ThreeVector(hx - tTyv, hy - tTyv, hz - tTyv);
      tyvOut = G4ThreeVector(hx - tyvekClearance, hy - tyvekClearance, hz - tyvekClearance);
    } else {
      tyvIn = G4ThreeVector(hx + tShell + tyvekGap, hy + tShell + tyvekGap, hz + tShell + tyvekGap);
      tyvOut = tyvIn + G4ThreeVector(tTyv, tTyv, tTyv);
    }

    // Build only the surviving shell material. A Boolean subtraction with
    // tiled apertures can leave an empty or very thin solid that cannot sample
    // its surface reliably during Geant4's overlap check.
    tyvekPieces.push_back(Bounds(G4ThreeVector(), tyvOut));
    SubtractBox(tyvekPieces, Bounds(G4ThreeVector(), tyvIn));
    holeHalf = G4ThreeVector(0.5*fTyvekHoleSize.x(), 0.5*fTyvekHoleSize.y(),
                            0.5*(tTyv - tyvekClearance) + kTyvekHolePadding);
    tyvekSurface = BuildTyvekSurface();
  }

  auto* sensorSurface = BuildSensorSurface();

  if (!fGelInterface) {
    fGelInterface = new G4OpticalSurface("RadiatorGelSurface");
    fGelInterface->SetType(dielectric_dielectric);
    fGelInterface->SetModel(unified);
    fGelInterface->SetFinish(polished);
  }

  auto* solidCoupling = new G4Box("CouplingBox", 0.5*fCouplingSize.x(),
                                  0.5*fCouplingSize.y(), 0.5*tGel);
  fLogicCoupling = new G4LogicalVolume(solidCoupling, fCouplingMat, "CouplingBox");
  RegisterVolume(fLogicCoupling, 3, "Coupling");

  auto* solidSensor = new G4Box("SensorBox", 0.5*fReadoutSize.x(),
                                0.5*fReadoutSize.y(), 0.5*tSensor);
  auto* readoutBulk = (fSensorMode == "ConcentratorInput") ? fOptics.Air() : fOptics.Sensor();
  fLogicSensor = new G4LogicalVolume(solidSensor, readoutBulk, "SensorBox");
  RegisterVolume(fLogicSensor, 4, "Readout");

  G4int channelID = 0;
  std::array<std::vector<std::pair<G4double, G4double>>, 6> faceCoords;

  for (G4int face = 0; face < 6; ++face) {
    faceCoords[face] = BuildPlaneCoordinates(face);
    const auto& coords = faceCoords[face];
    const auto ext = GetFaceExtents(face);

    const G4double surfaceDistance = ext.halfNormal + tShell;
    const G4double tyvekCenter = insideTyvek
        ? ext.halfNormal - 0.5*(tTyv + tyvekClearance) : surfaceDistance + tyvekGap + 0.5*tTyv;

    std::vector<G4double> uniqueU;
    std::vector<G4double> uniqueV;
    for (const auto& uv : coords) {
      if (std::find(uniqueU.begin(), uniqueU.end(), uv.first) == uniqueU.end()) {
        uniqueU.push_back(uv.first);
      }
      if (std::find(uniqueV.begin(), uniqueV.end(), uv.second) == uniqueV.end()) {
        uniqueV.push_back(uv.second);
      }
    }
    std::sort(uniqueU.begin(), uniqueU.end());
    std::sort(uniqueV.begin(), uniqueV.end());

    for (const auto& uv : coords) {
      const G4double u = uv.first;
      const G4double v = uv.second;

      auto* rot = BuildFaceRotation(face);
      const G4ThreeVector posGel  = (*rot) * G4ThreeVector(u, v, surfaceDistance + 0.5*tGel);
      const G4ThreeVector posSen  = (*rot) * G4ThreeVector(u, v, surfaceDistance + tGel + 0.5*tSensor);

      if (!tyvekPieces.empty()) {
        const auto posHole = (*rot) * G4ThreeVector(u, v, tyvekCenter);
        // Face rotations only permute or flip the world axes.
        SubtractBox(tyvekPieces, Bounds(posHole, (*rot) * holeHalf));
      }

      auto* physC = new G4PVPlacement(G4Transform3D(*rot, posGel), fLogicCoupling,
                                      "CouplingPhys", fLogicWorld, false,
                                      channelID, fCheckOverlaps);
      auto* physS = new G4PVPlacement(G4Transform3D(*rot, posSen), fLogicSensor,
                                      "SensorPhys", fLogicWorld, false,
                                      channelID, fCheckOverlaps);

      if (fUseOuterShell) {
        new G4LogicalBorderSurface("AcrylicToGel_" + std::to_string(channelID),
                                   physOuterShell, physC, fGelInterface);
      } else {
        new G4LogicalBorderSurface("CoreToGel_" + std::to_string(channelID),
                                   physCore, physC, fGelInterface);
      }
      new G4LogicalBorderSurface("GelToSensor_" + std::to_string(channelID),
                                 physC, physS, sensorSurface);

      ChannelDescriptor desc;
      desc.channelID = channelID;
      desc.faceID = face;
      desc.localU = u;
      desc.localV = v;
      desc.center = posSen;
      desc.normal = FaceNormal(face);
      desc.entranceCenter = posSen - 0.5*tSensor*desc.normal;
      desc.sizeU = fReadoutSize.x();
      desc.sizeV = fReadoutSize.y();
      desc.gridU = static_cast<G4int>(std::distance(uniqueU.begin(),
          std::lower_bound(uniqueU.begin(), uniqueU.end(), u)));
      desc.gridV = static_cast<G4int>(std::distance(uniqueV.begin(),
          std::lower_bound(uniqueV.begin(), uniqueV.end(), v)));

      fChannels.push_back(desc);
      ++channelID;
    }
  }

  if (auto* tyvekSolid = BuildTyvekSolid(tyvekPieces)) {
    fLogicTyvek = new G4LogicalVolume(tyvekSolid, fOptics.DummyTyvek(), "TyvekLogic");
    RegisterVolume(fLogicTyvek, 7, "Tyvek");
    G4LogicalVolume* mother = insideTyvek ? fLogicCore : fLogicWorld;
    new G4PVPlacement(nullptr, G4ThreeVector(), fLogicTyvek,
                      "TyvekPhysical", mother, false, 0, fCheckOverlaps);
    new G4LogicalSkinSurface("TyvekSkin", fLogicTyvek, tyvekSurface);
  }

  BuildCouplingWrapIfEnabled(faceCoords, tyvekSurface);

  ++fGeometryVersion;
  return physWorld;
}

void DetectorConstruction::ConstructSDandField() {}
