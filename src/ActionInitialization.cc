#include "ActionInitialization.hh"
#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "PrimaryGeneratorMessenger.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"
#include "TrackingAction.hh"

ActionInitialization::ActionInitialization() : G4VUserActionInitialization() {}
ActionInitialization::~ActionInitialization() {}

void ActionInitialization::BuildForMaster() const {
  // The master validates gun vectors and records the CRY source bounds
  // before opening the shared ROOT output.
  fMasterGeneratorMessenger = std::make_unique<PrimaryGeneratorMessenger>(nullptr);
  SetUserAction(new RunAction);
}

void ActionInitialization::Build() const {
  auto* generator = new PrimaryGeneratorAction;
  SetUserAction(generator);

  RunAction* runAction = new RunAction(generator);
  SetUserAction(runAction);

  EventAction* eventAction = new EventAction(runAction);
  SetUserAction(eventAction);

  SetUserAction(new TrackingAction(eventAction));
  SetUserAction(new SteppingAction(eventAction));
}
