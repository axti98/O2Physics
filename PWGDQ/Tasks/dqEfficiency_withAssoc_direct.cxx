// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.
//
/// \author Contact: iarsene@cern.ch, i.c.arsene@fys.uio.no
/// \file dqEfficiency_withAssoc_direct.cxx
/// \brief Configurable workflow for running several DQ or other PWG analyses

#include "PWGDQ/Core/AnalysisCompositeCut.h"
#include "PWGDQ/Core/AnalysisCut.h"
#include "PWGDQ/Core/CutsLibrary.h"
#include "PWGDQ/Core/DQConstants.h"
#include "PWGDQ/Core/HistogramManager.h"
#include "PWGDQ/Core/HistogramsLibrary.h"
#include "PWGDQ/Core/MCSignal.h"
#include "PWGDQ/Core/MCSignalLibrary.h"
#include "PWGDQ/Core/VarManager.h"
#include "PWGDQ/DataModel/ReducedInfoTables.h"

#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/PID/PIDTOFParamService.h"
#include "Common/Core/TableHelper.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/McCollisionExtra.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonUtils/ConfigurableParam.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/GeometryManager.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <DetectorsVertexing/PVertexer.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Track.h>

#include <THashList.h>
#include <TList.h>
#include <TObjString.h>
#include <TString.h>

#include <RtypesCore.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using std::string;

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod;
using namespace o2::common::core;

// Some definitions
namespace o2::aod
{
namespace dqanalysisflags
{
DECLARE_SOA_COLUMN(MixingHash, mixingHash, int);                 //! Hash used in event mixing
DECLARE_SOA_BITMAP_COLUMN(IsEventSelected, isEventSelected, 32); //! Event decision

DECLARE_SOA_BITMAP_COLUMN(IsBarrelSelected, isBarrelSelected, 32);                   //! Barrel track decisions
DECLARE_SOA_COLUMN(BarrelAmbiguityInBunch, barrelAmbiguityInBunch, int8_t);          //! Barrel track in-bunch ambiguity
DECLARE_SOA_COLUMN(BarrelAmbiguityOutOfBunch, barrelAmbiguityOutOfBunch, int8_t);    //! Barrel track out of bunch ambiguity
DECLARE_SOA_BITMAP_COLUMN(IsBarrelSelectedPrefilter, isBarrelSelectedPrefilter, 32); //! Barrel prefilter decisions (joinable to o2::aod::ReducedTracksAssoc)

DECLARE_SOA_BITMAP_COLUMN(IsMuonSelected, isMuonSelected, 32);                //! Muon track decisions (joinable to o2::aod::ReducedMuonsAssoc)
DECLARE_SOA_COLUMN(MuonAmbiguityInBunch, muonAmbiguityInBunch, int8_t);       //! Muon track in-bunch ambiguity
DECLARE_SOA_COLUMN(MuonAmbiguityOutOfBunch, muonAmbiguityOutOfBunch, int8_t); //! Muon track out of bunch ambiguity

// Bcandidate columns
DECLARE_SOA_COLUMN(RunNumber, runNumber, uint64_t);
DECLARE_SOA_COLUMN(EventIdx, eventIdx, uint64_t);
DECLARE_SOA_COLUMN(EventTimestamp, eventTimestamp, uint64_t);
DECLARE_SOA_COLUMN(MassBcandidate, massBcandidate, float);
DECLARE_SOA_COLUMN(MassDileptonCandidate, massDileptonCandidate, float);
DECLARE_SOA_COLUMN(DeltaMassBcandidate, deltaMassBcandidate, float);
DECLARE_SOA_COLUMN(PtBCandidate, ptBCandidate, float);
DECLARE_SOA_COLUMN(EtaBcandidate, etaBcandidate, float);
DECLARE_SOA_COLUMN(PhiBcandidate, phiBcandidate, float);
DECLARE_SOA_COLUMN(RapBcandidate, rapBcandidate, float);
DECLARE_SOA_COLUMN(LxyBcandidate, lxyBcandidate, float);
DECLARE_SOA_COLUMN(LxyBcandidateErr, lxyBcandidateErr, float);
DECLARE_SOA_COLUMN(LxyzBcandidate, lxyzBcandidate, float);
DECLARE_SOA_COLUMN(LxyzBcandidateErr, lxyzBcandidateErr, float);
DECLARE_SOA_COLUMN(LzBcandidate, lzBcandidate, float);
DECLARE_SOA_COLUMN(LzBcandidateErr, lzBcandidateErr, float);
DECLARE_SOA_COLUMN(TauxyBcandidate, tauxyBcandidate, float);
DECLARE_SOA_COLUMN(TauxyBcandidateErr, tauxyBcandidateErr, float);
DECLARE_SOA_COLUMN(TauzBcandidate, tauzBcandidate, float);
DECLARE_SOA_COLUMN(TauzBcandidateErr, tauzBcandidateErr, float);
DECLARE_SOA_COLUMN(CosPBcandidate, cosPBcandidate, float);
DECLARE_SOA_COLUMN(Chi2Bcandidate, chi2Bcandidate, float);
DECLARE_SOA_COLUMN(GlobalIndexassoc, globalIndexassoc, uint64_t);
DECLARE_SOA_COLUMN(GlobalIndexleg1, globalIndexleg1, uint64_t);
DECLARE_SOA_COLUMN(GlobalIndexleg2, globalIndexleg2, uint64_t);
DECLARE_SOA_COLUMN(Ptassoc, ptassoc, float);
DECLARE_SOA_COLUMN(PINassoc, pINassoc, float);
DECLARE_SOA_COLUMN(Etaassoc, etaassoc, float);
DECLARE_SOA_COLUMN(Phiassoc, phiassoc, float);
DECLARE_SOA_COLUMN(Ptpair, ptpair, float);
DECLARE_SOA_COLUMN(Etapair, etapair, float);
DECLARE_SOA_COLUMN(Ptleg1, ptleg1, float);
DECLARE_SOA_COLUMN(PINleg1, pINleg1, float);
DECLARE_SOA_COLUMN(Etaleg1, etaleg1, float);
DECLARE_SOA_COLUMN(Phileg1, phileg1, float);
DECLARE_SOA_COLUMN(Ptleg2, ptleg2, float);
DECLARE_SOA_COLUMN(PINleg2, pINleg2, float);
DECLARE_SOA_COLUMN(Etaleg2, etaleg2, float);
DECLARE_SOA_COLUMN(Phileg2, phileg2, float);
DECLARE_SOA_COLUMN(TpcNSigmaKaAssoc, tpcNSigmaKaAssoc, float);
DECLARE_SOA_COLUMN(TpcNSigmaPiAssoc, tpcNSigmaPiAssoc, float);
DECLARE_SOA_COLUMN(TpcNSigmaPrAssoc, tpcNSigmaPrAssoc, float);
DECLARE_SOA_COLUMN(TofNSigmaKaAssoc, tofNSigmaKaAssoc, float);
DECLARE_SOA_COLUMN(TpcNSigmaElLeg1, tpcNSigmaElLeg1, float);
DECLARE_SOA_COLUMN(TpcNSigmaPiLeg1, tpcNSigmaPiLeg1, float);
DECLARE_SOA_COLUMN(TpcNSigmaPrLeg1, tpcNSigmaPrLeg1, float);
DECLARE_SOA_COLUMN(TpcNSigmaElLeg2, tpcNSigmaElLeg2, float);
DECLARE_SOA_COLUMN(TpcNSigmaPiLeg2, tpcNSigmaPiLeg2, float);
DECLARE_SOA_COLUMN(TpcNSigmaPrLeg2, tpcNSigmaPrLeg2, float);
DECLARE_SOA_COLUMN(ItsClusterMapAssoc, itsClusterMapAssoc, uint8_t);
DECLARE_SOA_COLUMN(ItsClusterMapLeg1, itsClusterMapLeg1, uint8_t);
DECLARE_SOA_COLUMN(ItsClusterMapLeg2, itsClusterMapLeg2, uint8_t);
DECLARE_SOA_COLUMN(ItsChi2Assoc, itsChi2Assoc, float);
DECLARE_SOA_COLUMN(ItsChi2Leg1, itsChi2Leg1, float);
DECLARE_SOA_COLUMN(ItsChi2Leg2, itsChi2Leg2, float);
DECLARE_SOA_COLUMN(TpcNclsAssoc, tpcNclsAssoc, float);
DECLARE_SOA_COLUMN(TpcNclsLeg1, tpcNclsLeg1, float);
DECLARE_SOA_COLUMN(TpcNclsLeg2, tpcNclsLeg2, float);
DECLARE_SOA_COLUMN(TpcChi2Assoc, tpcChi2Assoc, float);
DECLARE_SOA_COLUMN(TpcChi2Leg1, tpcChi2Leg1, float);
DECLARE_SOA_COLUMN(TpcChi2Leg2, tpcChi2Leg2, float);
DECLARE_SOA_BITMAP_COLUMN(IsJpsiFromBSelected, isJpsiFromBSelected, 32);
DECLARE_SOA_COLUMN(DeltaEta, deltaEta, float);
DECLARE_SOA_COLUMN(DeltaPhi, deltaPhi, float);

DECLARE_SOA_COLUMN(Massee, massee, float);
DECLARE_SOA_COLUMN(Etaee, etaee, float);
DECLARE_SOA_COLUMN(Rapee, rapee, float);
DECLARE_SOA_COLUMN(Phiee, phiee, float);
DECLARE_SOA_COLUMN(Ptee, ptee, float);
DECLARE_SOA_COLUMN(Lxyee, lxyee, float);
DECLARE_SOA_COLUMN(LxyeePoleMass, lxyeePoleMass, float);
DECLARE_SOA_COLUMN(Lzee, lzee, float);
DECLARE_SOA_COLUMN(LxyeePoleMassPVrecomputed, lxyeePoleMassPVrecomputed, float);
DECLARE_SOA_COLUMN(Vx, vx, float);
DECLARE_SOA_COLUMN(Vy, vy, float);
DECLARE_SOA_COLUMN(Vz, vz, float);
DECLARE_SOA_COLUMN(DcaXY1, dcaXY1, float);
DECLARE_SOA_COLUMN(DcaZ1, dcaZ1, float);
DECLARE_SOA_COLUMN(DcaXY2, dcaXY2, float);
DECLARE_SOA_COLUMN(DcaZ2, dcaZ2, float);
DECLARE_SOA_COLUMN(MultiplicityFT0A, multiplicityFT0A, float);
DECLARE_SOA_COLUMN(MultiplicityFT0C, multiplicityFT0C, float);
DECLARE_SOA_COLUMN(PercentileFT0M, percentileFT0M, float);
DECLARE_SOA_COLUMN(MultiplicityNContrib, multiplicityNContrib, float);
DECLARE_SOA_COLUMN(AmbiguousInBunchPairs, ambiguousInBunchPairs, bool);
DECLARE_SOA_COLUMN(AmbiguousOutOfBunchPairs, ambiguousOutOfBunchPairs, bool);

// Candidate columns efficiency calculation for prompt-non-prompt JPsi separation
DECLARE_SOA_COLUMN(OniaPt, oniaPt, float);
DECLARE_SOA_COLUMN(OniaY, oniaY, float);
DECLARE_SOA_COLUMN(OniaEta, oniaEta, float);
DECLARE_SOA_COLUMN(OniaPhi, oniaPhi, float);
DECLARE_SOA_COLUMN(OniaVz, oniaVz, float);
DECLARE_SOA_COLUMN(OniaVtxZ, oniaVtxZ, float);

// MC specific columns
DECLARE_SOA_COLUMN(CorrAssoc, corrAssoc, bool);
DECLARE_SOA_COLUMN(McLxyBCandidate, mcLxyBCandidate, float);
DECLARE_SOA_COLUMN(McLxyzBCandidate, mcLxyzBCandidate, float);
DECLARE_SOA_COLUMN(McLzBCandidate, mcLzBCandidate, float);
DECLARE_SOA_COLUMN(McTauxyBCandidate, mcTauxyBCandidate, float);
DECLARE_SOA_COLUMN(McTauzBCandidate, mcTauzBCandidate, float);
DECLARE_SOA_COLUMN(McCosPBCandidate, mcCosPBCandidate, float);
DECLARE_SOA_COLUMN(McFlag, mcFlag, int8_t);
} // namespace dqanalysisflags

DECLARE_SOA_TABLE(EventCuts, "AOD", "DQANAEVCUTS", dqanalysisflags::IsEventSelected);                                                            //!  joinable to ReducedEvents                                                           //!  joinable to ReducedEvents
DECLARE_SOA_TABLE(BarrelTrackCuts, "AOD", "DQANATRKCUTS", dqanalysisflags::IsBarrelSelected);                                                    //!  joinable to ReducedTracksAssoc
DECLARE_SOA_TABLE(BarrelAmbiguities, "AOD", "DQBARRELAMB", dqanalysisflags::BarrelAmbiguityInBunch, dqanalysisflags::BarrelAmbiguityOutOfBunch); //!  joinable to ReducedBarrelTracks
DECLARE_SOA_TABLE(Prefilter, "AOD", "DQPREFILTER", dqanalysisflags::IsBarrelSelectedPrefilter);                                                  //!  joinable to ReducedTracksAssoc
DECLARE_SOA_TABLE(JPsieeCandidates, "AOD", "DQPSEUDOPROPER",
                  dqanalysisflags::Massee, dqanalysisflags::Ptee, dqanalysisflags::Etaee, dqanalysisflags::Rapee, dqanalysisflags::Phiee,
                  dqanalysisflags::Lxyee, dqanalysisflags::LxyeePoleMass, dqanalysisflags::Lzee, dqanalysisflags::LxyeePoleMassPVrecomputed,
                  dqanalysisflags::Vx, dqanalysisflags::Vy, dqanalysisflags::Vz, dqanalysisflags::DcaXY1, dqanalysisflags::DcaZ1, dqanalysisflags::ItsClusterMapLeg1, dqanalysisflags::TpcNSigmaElLeg1, dqanalysisflags::DcaXY2, dqanalysisflags::DcaZ2,
                  dqanalysisflags::ItsClusterMapLeg2, dqanalysisflags::TpcNSigmaElLeg2, dqanalysisflags::AmbiguousInBunchPairs, dqanalysisflags::AmbiguousOutOfBunchPairs, dqanalysisflags::CorrAssoc,
                  dqanalysisflags::MultiplicityFT0A, dqanalysisflags::MultiplicityFT0C, dqanalysisflags::PercentileFT0M, dqanalysisflags::MultiplicityNContrib);

DECLARE_SOA_TABLE(BmesonCandidates, "AOD", "DQBMESONS",
                  dqanalysisflags::RunNumber, dqanalysisflags::EventIdx, dqanalysisflags::EventTimestamp,
                  dqanalysisflags::MassBcandidate, dqanalysisflags::MassDileptonCandidate, dqanalysisflags::DeltaMassBcandidate,
                  dqanalysisflags::PtBCandidate, dqanalysisflags::EtaBcandidate, dqanalysisflags::PhiBcandidate, dqanalysisflags::RapBcandidate,
                  dqanalysisflags::LxyBcandidate, dqanalysisflags::LxyBcandidateErr, dqanalysisflags::LxyzBcandidate, dqanalysisflags::LxyzBcandidateErr,
                  dqanalysisflags::LzBcandidate, dqanalysisflags::LzBcandidateErr, dqanalysisflags::TauxyBcandidate, dqanalysisflags::TauxyBcandidateErr,
                  dqanalysisflags::TauzBcandidate, dqanalysisflags::TauzBcandidateErr, dqanalysisflags::CosPBcandidate, dqanalysisflags::Chi2Bcandidate,
                  dqanalysisflags::GlobalIndexassoc, dqanalysisflags::GlobalIndexleg1, dqanalysisflags::GlobalIndexleg2,
                  dqanalysisflags::PINassoc, dqanalysisflags::Etaassoc, dqanalysisflags::Ptpair, dqanalysisflags::Etapair,
                  dqanalysisflags::PINleg1, dqanalysisflags::Etaleg1, dqanalysisflags::PINleg2, dqanalysisflags::Etaleg2,
                  dqanalysisflags::TpcNSigmaKaAssoc, dqanalysisflags::TpcNSigmaPiAssoc, dqanalysisflags::TpcNSigmaPrAssoc, dqanalysisflags::TofNSigmaKaAssoc,
                  dqanalysisflags::TpcNSigmaElLeg1, dqanalysisflags::TpcNSigmaPiLeg1, dqanalysisflags::TpcNSigmaPrLeg1,
                  dqanalysisflags::TpcNSigmaElLeg2, dqanalysisflags::TpcNSigmaPiLeg2, dqanalysisflags::TpcNSigmaPrLeg2,
                  dqanalysisflags::ItsClusterMapAssoc, dqanalysisflags::ItsClusterMapLeg1, dqanalysisflags::ItsClusterMapLeg2,
                  dqanalysisflags::ItsChi2Assoc, dqanalysisflags::ItsChi2Leg1, dqanalysisflags::ItsChi2Leg2,
                  dqanalysisflags::TpcNclsAssoc, dqanalysisflags::TpcNclsLeg1, dqanalysisflags::TpcNclsLeg2,
                  dqanalysisflags::TpcChi2Assoc, dqanalysisflags::TpcChi2Leg1, dqanalysisflags::TpcChi2Leg2,
                  dqanalysisflags::IsJpsiFromBSelected, dqanalysisflags::IsBarrelSelected,
                  dqanalysisflags::McLxyBCandidate, dqanalysisflags::McLxyzBCandidate, dqanalysisflags::McLzBCandidate,
                  dqanalysisflags::McTauxyBCandidate, dqanalysisflags::McTauzBCandidate, dqanalysisflags::McCosPBCandidate, dqanalysisflags::McFlag);

DECLARE_SOA_TABLE(OniaMCTruth, "AOD", "MCTRUTHONIA", dqanalysisflags::OniaPt, dqanalysisflags::OniaEta, dqanalysisflags::OniaY, dqanalysisflags::OniaPhi, dqanalysisflags::OniaVz, dqanalysisflags::OniaVtxZ, dqanalysisflags::MultiplicityFT0A, dqanalysisflags::MultiplicityFT0C, dqanalysisflags::PercentileFT0M, dqanalysisflags::MultiplicityNContrib);
} // namespace o2::aod

using MyEvents = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::MultsExtra, aod::McCollisionLabels>;
using MyEventsGlobalMult = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::MultsExtra, aod::GlobalTrackMultiplicity, aod::McCollisionLabels>;
using MyEventsSelected = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::MultsExtra, aod::McCollisionLabels, aod::EventCuts>;
using MyEventsWithCentAndMults = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::CentFT0As, aod::CentFT0Ms, aod::Mults, aod::MultsExtra, aod::McCollisionLabels>;
using MyEventsSelectedWithCentAndMults = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::CentFT0As, aod::CentFT0Ms, aod::Mults, aod::MultsExtra, aod::McCollisionLabels, aod::EventCuts>;
using MyEventsGlobalMultSelected = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::MultsExtra, aod::GlobalTrackMultiplicity, aod::McCollisionLabels, aod::EventCuts>;
using MyBarrelTracksWithCov = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA,
                                        aod::pidTPCFullEl, aod::pidTPCFullMu, aod::pidTPCFullPi,
                                        aod::pidTPCFullKa, aod::pidTPCFullPr,
                                        aod::pidTOFFullEl, aod::pidTOFFullMu, aod::pidTOFFullPi,
                                        aod::pidTOFFullKa, aod::pidTOFFullPr, aod::pidTOFbeta,
                                        aod::McTrackLabels>;
using MyBarrelTracksWithCovNoTOF = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA,
                                             aod::pidTPCFullEl, aod::pidTPCFullMu, aod::pidTPCFullPi,
                                             aod::pidTPCFullKa, aod::pidTPCFullPr,
                                             aod::McTrackLabels>;
using MyBarrelTracksWithDalitzBits = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA,
                                               aod::pidTPCFullEl, aod::pidTPCFullMu, aod::pidTPCFullPi,
                                               aod::pidTPCFullKa, aod::pidTPCFullPr,
                                               aod::McTrackLabels, aod::DalitzBits>;
using MyBarrelTracksWithCovWithAmbiguities = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA,
                                                       aod::pidTPCFullEl, aod::pidTPCFullMu, aod::pidTPCFullPi,
                                                       aod::pidTPCFullKa, aod::pidTPCFullPr,
                                                       aod::McTrackLabels, aod::BarrelAmbiguities>;
using MyDielectronCandidates = soa::Join<aod::Dielectrons, aod::DielectronsExtra>;

// bit maps used for the Fill functions of the VarManager
constexpr static uint32_t GkEventFillMapWithMults = VarManager::ObjTypes::BC | VarManager::ObjTypes::Collision | VarManager::ObjTypes::CollisionMult | VarManager::ObjTypes::CollisionMultExtra;
constexpr static uint32_t GkEventFillMapWithCentAndMults = VarManager::ObjTypes::BC | VarManager::ObjTypes::Collision | VarManager::ObjTypes::CollisionCent | VarManager::ObjTypes::CollisionMult | VarManager::ObjTypes::CollisionMultExtra;
constexpr static uint32_t GkTrackFillMapWithCov = VarManager::ObjTypes::Track | VarManager::ObjTypes::TrackExtra | VarManager::ObjTypes::TrackDCA | VarManager::ObjTypes::TrackCov | VarManager::ObjTypes::TrackPID;
constexpr static uint32_t GkTrackFillMapWithDalitzBits = VarManager::ObjTypes::Track | VarManager::ObjTypes::TrackExtra | VarManager::ObjTypes::TrackDCA | VarManager::ObjTypes::TrackTPCPID | VarManager::ObjTypes::DalitzBits;
constexpr static uint32_t GkTrackFillMapWithCovNoTOF = VarManager::ObjTypes::Track | VarManager::ObjTypes::TrackExtra | VarManager::ObjTypes::TrackDCA | VarManager::ObjTypes::TrackCov | VarManager::ObjTypes::TrackTPCPID | VarManager::ObjTypes::TrackTOFService;
constexpr static uint32_t GkDileptonFillMap = VarManager::ObjTypes::ReducedTrack | VarManager::ObjTypes::Pair; // fill map

namespace dqefficiency_helpers
{
inline float* varValues() { return static_cast<float*>(VarManager::fgValues); }
inline TString* varNames() { return static_cast<TString*>(VarManager::fgVariableNames); }
inline TString* varUnits() { return static_cast<TString*>(VarManager::fgVariableUnits); }
} // namespace dqefficiency_helpers

// Global function used to define needed histogram classes
void defineHistograms(HistogramManager* histMan, const TString& histClasses, const char* histGroups); // defines histograms for all tasks

// Analysis task that produces event decisions and the Hash table used in event mixing
struct AnalysisEventSelection {
  Produces<aod::EventCuts> eventSel;
  OutputObj<THashList> fOutputList{"output"};
  Configurable<std::string> cfgEventCuts{"cfgEventCuts", "eventStandard", "Event selection"};
  Configurable<std::string> cfgEventCutsJSON{"cfgEventCutsJSON", "", "Additional event cuts specified in JSON format"};
  Configurable<std::string> cfgEventMCCuts{"cfgEventMCCuts", "", "Event selection for MC Truth"};
  Configurable<std::string> cfgEventMCCutsJSON{"cfgEventMCCutsJSON", "", "Additional MC event cuts specified in JSON format"};
  Configurable<bool> cfgQA{"cfgQA", false, "If true, fill QA histograms"};
  Configurable<std::string> cfgAddEventHistogram{"cfgAddEventHistogram", "", "Comma separated list of histograms"};
  Configurable<std::string> cfgAddEventMCHistogram{"cfgAddEventMCHistogram", "generator", "Comma separated list of histograms"};
  Configurable<std::string> cfgAddJSONHistograms{"cfgAddJSONHistograms", "", "Add event histograms defined via JSON formatting (see HistogramsLibrary)"};

  Configurable<float> cfgSplitCollisionsDeltaZ{"cfgSplitCollisionsDeltaZ", 1.0, "maximum delta-z (cm) between two collisions to consider them as split candidates"};
  Configurable<unsigned int> cfgSplitCollisionsDeltaBC{"cfgSplitCollisionsDeltaBC", 100, "maximum delta-BC between two collisions to consider them as split candidates; do not apply if value is negative"};
  Configurable<bool> cfgCheckSplitCollisions{"cfgCheckSplitCollisions", false, "If true, run the split collision check and fill histograms"};

  // RCT selection
  struct : ConfigurableGroup {
    Configurable<bool> cfgUseRCT{"cfgUseRCT", false, "Enable event selection with RCT flags"};
    Configurable<bool> cfgCheckZDC{"cfgCheckZDC", false, "Check ZDC quality in the RCT flag checker"};
    Configurable<std::string> cfgRCTLabel{"cfgRCTLabel", "CBT", "RCT flag labels : CBT, CBT_hadronPID, CBT_electronPID, CBT_calo, CBT_muon, CBT_muon_glo"};
  } fConfigRCT;

  Configurable<std::string> cfgCcdbUrl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};                                                                                                                                  // o2-linter: disable=name/configurable (Backward compatibility)
  Configurable<int64_t> fConfigNoLaterThan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"}; // o2-linter: disable=name/configurable (Backward compatibility)

  HistogramManager* fHistMan = nullptr;

  AnalysisCompositeCut* fEventCut = nullptr;
  AnalysisCompositeCut* fMCEventCut = nullptr;

  Service<o2::ccdb::BasicCCDBManager> fCCDB{};
  o2::ccdb::CcdbApi fCCDBApi;

  std::map<int64_t, bool> fSelMap;                     // key: reduced event global index, value: event selection decision
  std::map<uint64_t, std::vector<int64_t>> fBCCollMap; // key: global BC, value: vector of reduced event global indices
  int fCurrentRun = 0;

  o2::aod::rctsel::RCTFlagsChecker rctChecker{"CBT"};

  void init(o2::framework::InitContext& context)
  {
    bool isDummyEnabled = context.mOptions.get<bool>("processDummy");
    bool isAnyProcessEnabled = context.mOptions.get<bool>("processDirect") || context.mOptions.get<bool>("processDirectGlobalMult") || context.mOptions.get<bool>("processPbPbDirect");

    if (isDummyEnabled && isAnyProcessEnabled) {
      LOG(fatal) << o2::dqconstants::messages::DummyAndProcessError;
    }

    if (isDummyEnabled) {
      LOG(info) << o2::dqconstants::messages::DummyEnabled;
      return;
    }

    VarManager::SetDefaultVarNames();

    fEventCut = new AnalysisCompositeCut(true);
    TString eventCutStr = cfgEventCuts.value;
    if (eventCutStr != "") {
      AnalysisCut* cut = dqcuts::getAnalysisCut(eventCutStr.Data());
      if (cut != nullptr) {
        fEventCut->addCut(cut);
      }
    }
    // Additional cuts via JSON
    TString eventCutJSONStr = cfgEventCutsJSON.value;
    if (eventCutJSONStr != "") {
      std::vector<AnalysisCut*> jsonCuts = dqcuts::getCutsFromJSON(eventCutJSONStr.Data());
      for (const auto& cutIt : jsonCuts) {
        fEventCut->addCut(cutIt);
      }
    }

    const auto firstMCVariable = AnalysisCut::fgUsedVars.size();

    fMCEventCut = new AnalysisCompositeCut(true);
    TString eventMCCutStr = cfgEventMCCuts.value;
    if (eventMCCutStr != "") {
      AnalysisCut* cut = dqcuts::getAnalysisCut(eventMCCutStr.Data());
      if (cut != nullptr) {
        fMCEventCut->addCut(cut);
      }
    }

    TString eventMCCutJSONStr = cfgEventMCCutsJSON.value;
    if (eventMCCutJSONStr != "") {
      std::vector<AnalysisCut*> jsonCuts = dqcuts::getCutsFromJSON(eventMCCutJSONStr.Data());
      for (const auto& cutIt : jsonCuts) {
        fMCEventCut->addCut(cutIt);
      }
    }

    for (auto i = firstMCVariable; i < AnalysisCut::fgUsedVars.size(); ++i) {
      const auto var = AnalysisCut::fgUsedVars[i];

      if (!o2::dqconstants::IsValidMCEventCutVariable<VarManager>(var)) {
        LOGF(fatal, "Variable %d is not supported in MC event cuts", var);
      }
    }

    VarManager::SetUseVars(AnalysisCut::fgUsedVars); // provide the list of required variables so that VarManager knows what to fill

    if (cfgQA) {
      fHistMan = new HistogramManager("analysisHistos", "", VarManager::kNVars);
      fHistMan->SetUseDefaultVariableNames(true);
      fHistMan->SetDefaultVarNames(dqefficiency_helpers::varNames(), dqefficiency_helpers::varUnits());
      defineHistograms(fHistMan, "TimeFrameStats;Event_BeforeCuts;Event_AfterCuts;", cfgAddEventHistogram.value.data());
      if (cfgCheckSplitCollisions) {
        defineHistograms(fHistMan, "OutOfBunchCorrelations;SameBunchCorrelations;", "");
      }
      defineHistograms(fHistMan, "EventsMC;EventsMC_AfterCuts", cfgAddEventMCHistogram.value.data());

      fHistMan->AddHistClass("EventMC_BeforeCuts");
      fHistMan->AddHistClass("EventMC_AfterCuts");

      dqhistograms::AddHistogramsFromJSON(fHistMan, cfgAddJSONHistograms.value.c_str()); // aditional histograms via JSON
      VarManager::SetUseVars(fHistMan->GetUsedVars());
      fOutputList.setObject(fHistMan->GetMainHistogramList());
    }

    if (!cfgQA && (!cfgEventMCCuts.value.empty() || !cfgEventMCCutsJSON.value.empty())) {
      LOG(warn) << "MC event cuts are configured, but QA histogram filling is disabled. The MC event cuts will have no effect.";
    }

    fCurrentRun = -1;
    fCCDB->setURL(cfgCcdbUrl.value);
    fCCDB->setCaching(true);
    fCCDB->setLocalObjectValidityChecking();
    fCCDB->setCreatedNotAfter(fConfigNoLaterThan.value);
    fCCDBApi.init(cfgCcdbUrl.value);

    if (fConfigRCT.cfgUseRCT.value) {
      rctChecker.init(fConfigRCT.cfgRCTLabel, fConfigRCT.cfgCheckZDC.value);
    }
  }

  template <uint32_t TEventFillMap, typename TEvents, typename TEventsMC>
  void runEventSelection(TEvents const& events, BCsWithTimestamps const& bcs, TEventsMC const& mcEvents)
  {
    LOG(info) << "AnalysisEventSelection::runEventSelection() called with " << events.size() << " events and " << bcs.size() << " BCs";
    if (bcs.size() > 0 && bcs.begin().runNumber() != fCurrentRun) {
      std::map<std::string, std::string> metadataRCT, header;
      header = fCCDBApi.retrieveHeaders(Form("RCT/Info/RunInformation/%i", bcs.begin().runNumber()), metadataRCT, -1);
      uint64_t sor = std::strtol(header["SOR"].c_str(), nullptr, 10);
      uint64_t eor = std::strtol(header["EOR"].c_str(), nullptr, 10);
      VarManager::SetSORandEOR(sor, eor);
    }

    VarManager::ResetValues(0, VarManager::kNEventWiseVariables);
    VarManager::FillTimeFrame(bcs);
    VarManager::FillTimeFrame(events);
    VarManager::FillTimeFrame(mcEvents);
    if (cfgQA) {
      fHistMan->FillHistClass("TimeFrameStats", dqefficiency_helpers::varValues());
    }

    fSelMap.clear();
    fBCCollMap.clear();
    // int iEvent = 0;

    for (const auto& event : events) {

      auto bc = event.template bc_as<BCsWithTimestamps>();
      // check if there is a mismatch between the collision associated BC and the recomputed one in event selection
      // auto bcEvSel = event.template foundBC_as<BCsWithTimestamps>();

      //  Reset the fValues array and fill event observables
      VarManager::ResetValues(VarManager::kNTFWiseVariables, VarManager::kNEventWiseVariables);
      VarManager::FillBC(bc);
      VarManager::FillEvent<TEventFillMap>(event);

      bool mcDecision = false;

      if (event.has_mcCollision()) {
        auto mcCollision = event.template mcCollision_as<TEventsMC>();
        VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(mcCollision);
        VarManager::FillEventMCMatch(event, mcCollision);

        if (cfgQA) {
          mcDecision = fMCEventCut->isSelected(dqefficiency_helpers::varValues());
        }
      }

      bool decision = false;
      // if QA is requested fill histograms before event selections
      if (cfgQA) {
        fHistMan->FillHistClass("Event_BeforeCuts", dqefficiency_helpers::varValues()); // automatically fill all the histograms in the class Event

        if (mcDecision) {
          fHistMan->FillHistClass("EventMC_BeforeCuts", dqefficiency_helpers::varValues());
        }
      }
      if (fEventCut->isSelected(dqefficiency_helpers::varValues()) && (!fConfigRCT.cfgUseRCT.value || rctChecker(event))) {
        if (cfgQA) {
          fHistMan->FillHistClass("Event_AfterCuts", dqefficiency_helpers::varValues());

          if (mcDecision) {
            fHistMan->FillHistClass("EventMC_AfterCuts", dqefficiency_helpers::varValues());
          }
        }
        decision = true;
      }
      fSelMap[event.globalIndex()] = decision;
      if (fBCCollMap.find(bc.globalBC()) == fBCCollMap.end()) {
        std::vector<int64_t> evIndices = {event.globalIndex()};
        fBCCollMap[bc.globalBC()] = evIndices;
      } else {
        auto& evIndices = fBCCollMap[bc.globalBC()];
        evIndices.push_back(event.globalIndex());
      }
    }

    for (const auto& event : mcEvents) {
      // Reset the fValues array and fill event observables
      VarManager::ResetValues(0, VarManager::kNEventWiseVariables);
      VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(event);
      if (cfgQA) {
        fHistMan->FillHistClass("EventsMC", dqefficiency_helpers::varValues());
        if (fMCEventCut->isSelected(dqefficiency_helpers::varValues())) {
          fHistMan->FillHistClass("EventsMC_AfterCuts", dqefficiency_helpers::varValues());
        }
      }
    }
  }

  template <uint32_t TEventFillMap, typename TEvents>
  void publishSelections(TEvents const& events)
  {
    std::map<int64_t, bool> collisionSplittingMap; // key: event global index, value: whether pileup event is a possible splitting

    // Reset the fValues array and fill event observables
    VarManager::ResetValues(0, VarManager::kNEventWiseVariables);
    // loop over the BC map, get the collision vectors and make in-bunch and out of bunch 2-event correlations
    for (auto bc1It = fBCCollMap.begin(); bc1It != fBCCollMap.end(); ++bc1It) {
      uint64_t bc1 = bc1It->first;
      auto const& bc1Events = bc1It->second;

      // same bunch event correlations, if more than 1 collisions in this bunch
      if (bc1Events.size() > 1) {
        for (auto ev1It = bc1Events.begin(); ev1It != bc1Events.end(); ++ev1It) {
          auto ev1 = events.rawIteratorAt(*ev1It);
          for (auto ev2It = std::next(ev1It); ev2It != bc1Events.end(); ++ev2It) {
            auto ev2 = events.rawIteratorAt(*ev2It);
            // compute 2-event quantities and mark the candidate split collisions
            VarManager::FillTwoEvents(ev1, ev2);
            if (std::fabs(VarManager::fgValues[VarManager::kTwoEvDeltaZ]) < cfgSplitCollisionsDeltaZ) { // this is a possible collision split
              collisionSplittingMap[*ev1It] = true;
              collisionSplittingMap[*ev2It] = true;
            }
            if (cfgQA) {
              fHistMan->FillHistClass("SameBunchCorrelations", dqefficiency_helpers::varValues());
            }
          } // end second event loop
        } // end first event loop
      } // end if BC1 events > 1

      // loop over the following BCs in the TF
      for (auto bc2It = std::next(bc1It); bc2It != fBCCollMap.end(); ++bc2It) {
        uint64_t bc2 = bc2It->first;
        if ((bc2 > bc1 ? bc2 - bc1 : bc1 - bc2) > cfgSplitCollisionsDeltaBC) {
          break;
        }
        auto const& bc2Events = bc2It->second;

        // loop over events in the first BC
        for (const auto& ev1It : bc1Events) {
          auto ev1 = events.rawIteratorAt(ev1It);
          // loop over events in the second BC
          for (const auto& ev2It : bc2Events) {
            auto ev2 = events.rawIteratorAt(ev2It);
            // compute 2-event quantities and mark the candidate split collisions
            VarManager::FillTwoEvents(ev1, ev2);
            if (std::fabs(VarManager::fgValues[VarManager::kTwoEvDeltaZ]) < cfgSplitCollisionsDeltaZ) { // this is a possible collision split
              collisionSplittingMap[ev1It] = true;
              collisionSplittingMap[ev2It] = true;
            }
            if (cfgQA) {
              fHistMan->FillHistClass("OutOfBunchCorrelations", dqefficiency_helpers::varValues());
            }
          }
        }
      }
    }

    // publish the table
    auto evSel = static_cast<uint32_t>(0);
    for (const auto& event : events) {
      evSel = 0;
      if (fSelMap[event.globalIndex()]) { // event passed the user cuts
        evSel |= (1u << 0u);
      }
      auto bc = event.template bc_as<BCsWithTimestamps>();
      std::vector<int64_t> sameBunchEvents = fBCCollMap[bc.globalBC()];
      if (sameBunchEvents.size() > 1) { // event with in-bunch pileup
        evSel |= (1u << 1u);
      }
      if (collisionSplittingMap.find(event.globalIndex()) != collisionSplittingMap.end()) { // event with possible fake in-bunch pileup (collision splitting)
        evSel |= (1u << 2u);
      }
      eventSel(evSel);
    }
  }

  void processDirect(MyEvents const& events, BCsWithTimestamps const& bcs, soa::Join<aod::McCollisions, aod::McCollsExtra, aod::MultMCExtras> const& mcEvents)
  {
    runEventSelection<GkEventFillMapWithMults>(events, bcs, mcEvents);
    publishSelections<GkEventFillMapWithMults>(events);
  }

  void processDirectGlobalMult(MyEventsGlobalMult const& events, BCsWithTimestamps const& bcs, soa::Join<aod::McCollisions, aod::McCollsExtra, aod::MultMCExtras, aod::McGlobalMultiplicities> const& mcEvents)
  {
    runEventSelection<GkEventFillMapWithMults>(events, bcs, mcEvents);
    publishSelections<GkEventFillMapWithMults>(events);
  }

  void processPbPbDirect(MyEventsWithCentAndMults const& events, BCsWithTimestamps const& bcs, soa::Join<aod::McCollisions, aod::McCollsExtra, aod::MultMCExtras> const& mcEvents)
  {
    runEventSelection<GkEventFillMapWithCentAndMults>(events, bcs, mcEvents);
    publishSelections<GkEventFillMapWithCentAndMults>(events);
  }

  void processDummy(const aod::Collisions&)
  {
    // do nothing
  }

  PROCESS_SWITCH(AnalysisEventSelection, processDirect, "Run event selection on framework AO2Ds", false);
  PROCESS_SWITCH(AnalysisEventSelection, processDirectGlobalMult, "Run event selection on framework AO2Ds with global tracking counter", false);
  PROCESS_SWITCH(AnalysisEventSelection, processPbPbDirect, "Run PbPb event selection on framework AO2Ds", false);
  PROCESS_SWITCH(AnalysisEventSelection, processDummy, "Dummy function", true);
};

struct AnalysisTrackSelection {
  Produces<aod::BarrelTrackCuts> trackSel;
  Produces<aod::BarrelAmbiguities> trackAmbiguities;
  OutputObj<THashList> fOutputList{"output"};

  Configurable<std::string> cfgTrackCuts{"cfgTrackCuts", "jpsiO2MCdebugCuts2", "Comma separated list of barrel track cuts"};
  Configurable<std::string> cfgBarrelTrackCutsJSON{"cfgBarrelTrackCutsJSON", "", "Additional list of barrel track cuts in JSON format"};
  Configurable<bool> cfgQA{"cfgQA", false, "If true, fill QA histograms"};
  Configurable<std::string> cfgAddTrackHistogram{"cfgAddTrackHistogram", "", "Comma separated list of histograms"};
  Configurable<std::string> cfgAddJSONHistograms{"cfgAddJSONHistograms", "", "Histograms in JSON format"};
  Configurable<bool> cfgPublishAmbiguity{"cfgPublishAmbiguity", true, "If true, publish ambiguity table and fill QA histograms"};
  Configurable<std::string> cfgCcdbUrl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};                                                                                                                                  // o2-linter: disable=name/configurable (Backward compatibility)
  Configurable<std::string> fConfigCcdbPathTPC{"ccdb-path-tpc", "Users/z/zhxiong/TPCPID/PostCalib", "base path to the ccdb object"};                                                                                                            // o2-linter: disable=name/configurable (Backward compatibility)
  Configurable<int64_t> fConfigNoLaterThan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"}; // o2-linter: disable=name/configurable (Backward compatibility)
  Configurable<bool> cfgTPCpostCalib{"cfgTPCpostCalib", false, "If true, compute TPC post-calibrated n-sigmas"};
  Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};

  Configurable<std::string> cfgTrackMCSignals{"cfgTrackMCSignals", "", "Comma separated list of MC signals"};
  Configurable<std::string> cfgTrackMCsignalsJSON{"cfgTrackMCsignalsJSON", "", "Additional list of MC signals via JSON"};

  Service<o2::ccdb::BasicCCDBManager> fCCDB{};
  Service<o2::pid::tof::TOFResponse> fTofResponse{};

  HistogramManager* fHistMan = nullptr;
  std::vector<AnalysisCut*> fTrackCuts;
  std::vector<MCSignal*> fMCSignals; // list of signals to be checked
  std::vector<TString> fHistNamesReco;
  std::vector<TString> fHistNamesMCMatched;

  int fCurrentRun = 0; // current run (needed to detect run changes for loading CCDB parameters)

  std::map<int64_t, std::vector<int64_t>> fNAssocsInBunch;    // key: track global index, value: vector of global index for events associated in-bunch (events that have in-bunch pileup or splitting)
  std::map<int64_t, std::vector<int64_t>> fNAssocsOutOfBunch; // key: track global index, value: vector of global index for events associated out-of-bunch (events that have no in-bunch pileup)

  void init(o2::framework::InitContext& context)
  {
    bool isDummyEnabled = context.mOptions.get<bool>("processDummy");
    bool isAnyProcessEnabled = context.mOptions.get<bool>("processWithCov") || context.mOptions.get<bool>("processWithCovAndMultGlobal") || context.mOptions.get<bool>("processWithCent") || context.mOptions.get<bool>("processWithCovTOFService") || context.mOptions.get<bool>("processWithDalitzBits");

    if (isDummyEnabled && isAnyProcessEnabled) {
      LOG(fatal) << o2::dqconstants::messages::DummyAndProcessError;
    }

    if (isDummyEnabled) {
      LOG(info) << o2::dqconstants::messages::DummyEnabled;
      return;
    }

    VarManager::SetDefaultVarNames();

    fCurrentRun = 0;
    TString cutNamesStr = cfgTrackCuts.value;
    if (!cutNamesStr.IsNull()) {
      std::unique_ptr<TObjArray> objArray(cutNamesStr.Tokenize(","));
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        fTrackCuts.push_back(dqcuts::getCompositeCut(objArray->At(icut)->GetName()));
      }
    }
    // add extra cuts from JSON
    TString addTrackCutsStr = cfgBarrelTrackCutsJSON.value;
    if (addTrackCutsStr != "") {
      std::vector<AnalysisCut*> addTrackCuts = dqcuts::getCutsFromJSON(addTrackCutsStr.Data());
      for (const auto& t : addTrackCuts) {
        fTrackCuts.push_back(t);
      }
    }
    VarManager::SetUseVars(AnalysisCut::fgUsedVars); // provide the list of required variables so that VarManager knows what to fill

    TString configSigNamesStr = cfgTrackMCSignals.value;
    std::unique_ptr<TObjArray> sigNamesArray(configSigNamesStr.Tokenize(","));
    // Setting the MC signals
    for (int isig = 0; isig < sigNamesArray->GetEntries(); ++isig) {
      MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(sigNamesArray->At(isig)->GetName());
      if (sig) {
        if (sig->GetNProngs() != 1) { // NOTE: only 1 prong signals
          continue;
        }
        fMCSignals.push_back(sig);
      }
    }
    // Add the MCSignals from the JSON config
    TString addMCSignalsStr = cfgTrackMCsignalsJSON.value;
    if (addMCSignalsStr != "") {
      std::vector<MCSignal*> addMCSignals = dqmcsignals::GetMCSignalsFromJSON(addMCSignalsStr.Data());
      for (const auto& mcIt : addMCSignals) {
        if (mcIt->GetNProngs() != 1) { // NOTE: only 1 prong signals
          continue;
        }
        fMCSignals.push_back(mcIt);
      }
    }

    if (cfgQA) {
      fHistMan = new HistogramManager("analysisHistos", "aa", VarManager::kNVars);
      fHistMan->SetUseDefaultVariableNames(true);
      fHistMan->SetDefaultVarNames(dqefficiency_helpers::varNames(), dqefficiency_helpers::varUnits());

      // Configure histogram classes for each track cut;
      // Add histogram classes for each track cut and for each requested MC signal (reconstructed tracks with MC truth)
      TString histClasses = "TimeFrameStats;AssocsBarrel_BeforeCuts;";
      for (const auto& cut : fTrackCuts) {
        TString nameStr = Form("AssocsBarrel_%s", cut->GetName());
        fHistNamesReco.push_back(nameStr);
        histClasses += Form("%s;", nameStr.Data());
        for (const auto& sig : fMCSignals) {
          TString nameStr2 = Form("AssocsCorrectBarrel_%s_%s", cut->GetName(), sig->GetName());
          fHistNamesMCMatched.push_back(nameStr2);
          histClasses += Form("%s;", nameStr2.Data());
          nameStr2 = Form("AssocsIncorrectBarrel_%s_%s", cut->GetName(), sig->GetName());
          fHistNamesMCMatched.push_back(nameStr2);
          histClasses += Form("%s;", nameStr2.Data());
        }
      }

      defineHistograms(fHistMan, histClasses.Data(), cfgAddTrackHistogram.value.data());
      if (cfgPublishAmbiguity) {
        defineHistograms(fHistMan, "TrackBarrel_AmbiguityInBunch;TrackBarrel_AmbiguityOutOfBunch;", "ambiguity");
      }
      dqhistograms::AddHistogramsFromJSON(fHistMan, cfgAddJSONHistograms.value.c_str()); // ad-hoc histograms via JSON
      VarManager::SetUseVars(fHistMan->GetUsedVars());                                   // provide the list of required variables so that VarManager knows what to fill
      fOutputList.setObject(fHistMan->GetMainHistogramList());
    }

    fCCDB->setURL(cfgCcdbUrl.value);
    fCCDB->setCaching(true);
    fCCDB->setLocalObjectValidityChecking();
    fCCDB->setCreatedNotAfter(fConfigNoLaterThan.value);

    if (!context.mOptions.get<bool>("processWithDalitzBits")) {
      fTofResponse->initSetup(fCCDB, context);
    }

    LOG(info) << "AnalysisTrackSelection::init() completed";
  }

  template <uint32_t TEventFillMap, uint32_t TTrackFillMap, typename TEvents, typename TTracks>
  void runTrackSelection(TrackAssoc const& assocs, BCsWithTimestamps const& bcs, TEvents const& events, TTracks const& tracks, McCollisions const& /*eventsMC*/, McParticles const& tracksMC)
  {
    LOG(info) << "AnalysisTrackSelection::runTrackSelection() called with " << events.size() << " events, " << tracks.size() << " tracks and " << assocs.size() << " associations";
    // determine if TEvents table contains aod::Collisions
    // bool hasCollisions = std::is_same<typename TEvents::BaseType, aod::Collisions>::value;

    fNAssocsInBunch.clear();
    fNAssocsOutOfBunch.clear();

    VarManager::ResetValues(0, VarManager::kNVars);
    VarManager::FillTimeFrame(events);
    VarManager::FillTimeFrame(tracks);
    if (cfgQA) {
      fHistMan->FillHistClass("TimeFrameStats", dqefficiency_helpers::varValues());
    }

    //  TODO: Check if postcalibration needed for MC
    if (bcs.size() > 0 && fCurrentRun != bcs.begin().runNumber()) {
      if (cfgTPCpostCalib) {
        auto calibList = fCCDB->getForTimeStamp<TList>(fConfigCcdbPathTPC.value, bcs.begin().timestamp());
        VarManager::SetCalibrationObject(VarManager::kTPCElectronMean, calibList->FindObject("mean_map_electron"));
        VarManager::SetCalibrationObject(VarManager::kTPCElectronSigma, calibList->FindObject("sigma_map_electron"));
        VarManager::SetCalibrationObject(VarManager::kTPCPionMean, calibList->FindObject("mean_map_pion"));
        VarManager::SetCalibrationObject(VarManager::kTPCPionSigma, calibList->FindObject("sigma_map_pion"));
        VarManager::SetCalibrationObject(VarManager::kTPCProtonMean, calibList->FindObject("mean_map_proton"));
        VarManager::SetCalibrationObject(VarManager::kTPCProtonSigma, calibList->FindObject("sigma_map_proton"));
      }

      auto grpmag = fCCDB->getForTimeStamp<o2::parameters::GRPMagField>(grpmagPath, bcs.begin().timestamp());
      if (grpmag != nullptr) {
        VarManager::SetMagneticField(grpmag->getNominalL3Field());
      } else {
        LOGF(fatal, "GRP object is not available in CCDB at timestamp=%llu", bcs.begin().timestamp());
      }

      fCurrentRun = bcs.begin().runNumber();
    }

    trackSel.reserve(assocs.size());
    trackAmbiguities.reserve(tracks.size());

    // Loop over associations
    for (const auto& assoc : assocs) {
      auto event = assoc.template collision_as<TEvents>();
      if (!event.isEventSelected_bit(0)) {
        trackSel(0);
        continue;
      }
      ///
      auto track = tracks.rawIteratorAt(assoc.trackId());
      auto evFromTrack = events.rawIteratorAt(track.collisionId());
      if (!evFromTrack.isEventSelected_bit(0)) {
        trackSel(0);
        continue;
      }

      VarManager::ResetValues(VarManager::kNTFWiseVariables, VarManager::kNBarrelTrackVariables);
      // fill event information which might be needed in histograms/cuts that combine track and event properties
      VarManager::FillEvent<TEventFillMap>(event);
      if (event.has_mcCollision()) {
        VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(event.mcCollision());
        VarManager::FillEventMCMatch(event, event.mcCollision());
      }

      VarManager::FillTrack<TTrackFillMap>(track);
      // compute quantities which depend on the associated collision, such as DCA
      if (track.collisionId() != event.globalIndex()) {
        VarManager::FillTrackCollision<TTrackFillMap>(track, event);
      }

      bool isCorrectAssoc = false;
      if (track.has_mcParticle()) {
        auto trackMC = track.mcParticle();
        auto eventMCfromTrack = trackMC.mcCollision();
        if (event.has_mcCollision()) {
          isCorrectAssoc = (eventMCfromTrack.globalIndex() == event.mcCollision().globalIndex());
        }
        VarManager::FillTrackMC(tracksMC, trackMC);
      }

      if (cfgQA) {
        fHistMan->FillHistClass("AssocsBarrel_BeforeCuts", dqefficiency_helpers::varValues());
      }

      int iCut = 0;
      auto filterMap = static_cast<uint32_t>(0);
      for (auto cut = fTrackCuts.begin(); cut != fTrackCuts.end(); cut++, iCut++) {
        if ((*cut)->isSelected(dqefficiency_helpers::varValues())) {
          filterMap |= (1u << static_cast<uint32_t>(iCut));
          if (cfgQA) {
            fHistMan->FillHistClass(fHistNamesReco[iCut], dqefficiency_helpers::varValues());
          }
        }
      } // end loop over cuts
      trackSel(filterMap);

      // compute MC matching decisions and fill histograms for matched associations
      int isig = 0;
      if (cfgQA) {
        if (filterMap > 0 && track.has_mcParticle()) {
          // loop over all MC signals
          for (auto sig = fMCSignals.begin(); sig != fMCSignals.end(); sig++, isig++) {
            // check if this MC signal is matched
            if ((*sig)->CheckSignal(true, track.mcParticle())) {
              //  loop over cuts and fill histograms for the cuts that are fulfilled
              for (unsigned int icut = 0; icut < fTrackCuts.size(); icut++) {
                if (filterMap & (1u << icut)) {
                  if (isCorrectAssoc) {
                    fHistMan->FillHistClass(fHistNamesMCMatched[icut * 2 * fMCSignals.size() + 2 * isig].Data(), dqefficiency_helpers::varValues());
                  } else {
                    fHistMan->FillHistClass(fHistNamesMCMatched[icut * 2 * fMCSignals.size() + 2 * isig + 1].Data(), dqefficiency_helpers::varValues());
                  }
                }
              } // end loop over cuts
            }
          } // end loop over MC signals
        } // end if (filterMap > 0)
      } // end if (cfgQA)

      // count the number of associations per track
      if (cfgPublishAmbiguity && filterMap > 0) {
        if (event.isEventSelected_bit(1)) {
          // for this track, count the number of associated collisions with in-bunch pileup and out of bunch associations
          if (fNAssocsInBunch.find(track.globalIndex()) == fNAssocsInBunch.end()) {
            std::vector<int64_t> evVector = {event.globalIndex()};
            fNAssocsInBunch[track.globalIndex()] = evVector;
          } else {
            auto& evVector = fNAssocsInBunch[track.globalIndex()];
            evVector.push_back(event.globalIndex());
          }
        } else {
          if (fNAssocsOutOfBunch.find(track.globalIndex()) == fNAssocsOutOfBunch.end()) {
            std::vector<int64_t> evVector = {event.globalIndex()};
            fNAssocsOutOfBunch[track.globalIndex()] = evVector;
          } else {
            auto& evVector = fNAssocsOutOfBunch[track.globalIndex()];
            evVector.push_back(event.globalIndex());
          }
        }
      }
    } // end loop over associations

    //  QA the collision-track associations
    //  TODO: some tracks can be associated to both collisions that have in bunch pileup and collisions from different bunches
    //        So one could QA these tracks separately
    if (cfgPublishAmbiguity) {
      if (cfgQA) {
        for (const auto& [trackIdx, evIndices] : fNAssocsInBunch) {
          if (evIndices.size() == 1) {
            continue;
          }
          auto track = tracks.rawIteratorAt(trackIdx);
          VarManager::ResetValues(0, VarManager::kNBarrelTrackVariables);
          VarManager::FillTrack<TTrackFillMap>(track);
          VarManager::fgValues[VarManager::kBarrelNAssocsInBunch] = static_cast<float>(evIndices.size());
          fHistMan->FillHistClass("TrackBarrel_AmbiguityInBunch", dqefficiency_helpers::varValues());
        } // end loop over in-bunch ambiguous tracks

        for (const auto& [trackIdx, evIndices] : fNAssocsOutOfBunch) {
          if (evIndices.size() == 1) {
            continue;
          }
          auto track = tracks.rawIteratorAt(trackIdx);
          VarManager::ResetValues(0, VarManager::kNBarrelTrackVariables);
          VarManager::FillTrack<TTrackFillMap>(track);
          VarManager::fgValues[VarManager::kBarrelNAssocsOutOfBunch] = static_cast<float>(evIndices.size());
          fHistMan->FillHistClass("TrackBarrel_AmbiguityOutOfBunch", dqefficiency_helpers::varValues());
        } // end loop over out-of-bunch ambiguous tracks
      }

      // publish the ambiguity table
      for (const auto& track : tracks) {
        int8_t nInBunch = 0;
        if (fNAssocsInBunch.find(track.globalIndex()) != fNAssocsInBunch.end()) {
          nInBunch = fNAssocsInBunch[track.globalIndex()].size();
        }
        int8_t nOutOfBunch = 0;
        if (fNAssocsOutOfBunch.find(track.globalIndex()) != fNAssocsOutOfBunch.end()) {
          nOutOfBunch = fNAssocsOutOfBunch[track.globalIndex()].size();
        }
        trackAmbiguities(nInBunch, nOutOfBunch);
      }
    }
  } // end runTrackSelection()

  void processWithCov(TrackAssoc const& assocs, BCsWithTimestamps const& bcs, MyEventsSelected const& events, MyBarrelTracksWithCov const& tracks,
                      McCollisions const& eventsMC, McParticles const& tracksMC)
  {
    runTrackSelection<GkEventFillMapWithMults, GkTrackFillMapWithCov>(assocs, bcs, events, tracks, eventsMC, tracksMC);
  }
  void processWithCovAndMultGlobal(TrackAssoc const& assocs, BCsWithTimestamps const& bcs, MyEventsGlobalMultSelected const& events, MyBarrelTracksWithCov const& tracks,
                                   McCollisions const& eventsMC, McParticles const& tracksMC)
  {
    runTrackSelection<GkEventFillMapWithMults, GkTrackFillMapWithCov>(assocs, bcs, events, tracks, eventsMC, tracksMC);
  }
  void processWithCent(TrackAssoc const& assocs, BCsWithTimestamps const& bcs, MyEventsSelectedWithCentAndMults const& events, MyBarrelTracksWithCov const& tracks,
                       McCollisions const& eventsMC, McParticles const& tracksMC)
  {
    runTrackSelection<GkEventFillMapWithCentAndMults, GkTrackFillMapWithCov>(assocs, bcs, events, tracks, eventsMC, tracksMC);
  }
  void processWithCovTOFService(TrackAssoc const& assocs, BCsWithTimestamps const& bcs, MyEventsSelected const& events, MyBarrelTracksWithCovNoTOF const& tracks,
                                McCollisions const& eventsMC, McParticles const& tracksMC)
  {
    fTofResponse->processSetup(bcs.iteratorAt(0));
    auto tracksWithTOFservice = soa::Attach<MyBarrelTracksWithCovNoTOF, o2::aod::TOFNSigmaDynEl, o2::aod::TOFNSigmaDynPi, o2::aod::TOFNSigmaDynKa, o2::aod::TOFNSigmaDynPr>(tracks);
    runTrackSelection<GkEventFillMapWithMults, GkTrackFillMapWithCovNoTOF>(assocs, bcs, events, tracksWithTOFservice, eventsMC, tracksMC);
  }
  void processWithDalitzBits(TrackAssoc const& assocs, BCsWithTimestamps const& bcs, MyEventsSelected const& events, MyBarrelTracksWithDalitzBits const& tracks,
                             McCollisions const& eventsMC, McParticles const& tracksMC)
  {
    runTrackSelection<GkEventFillMapWithMults, GkTrackFillMapWithDalitzBits>(assocs, bcs, events, tracks, eventsMC, tracksMC);
  }
  void processDummy(const MyEvents&)
  {
    // do nothing
  }

  PROCESS_SWITCH(AnalysisTrackSelection, processWithCov, "Run barrel track selection on DQ skimmed tracks w/ cov matrix associations", false);
  PROCESS_SWITCH(AnalysisTrackSelection, processWithCovAndMultGlobal, "Run barrel track selection on DQ skimmed tracks w/ cov matrix associations and global track multiplicity", false);
  PROCESS_SWITCH(AnalysisTrackSelection, processWithCent, "Run barrel track selection on DQ skimmed tracks w/ centrality", false);
  PROCESS_SWITCH(AnalysisTrackSelection, processWithCovTOFService, "Run barrel track selection on DQ skimmed tracks w/ cov matrix associations, with TOF service", false);
  PROCESS_SWITCH(AnalysisTrackSelection, processWithDalitzBits, "Run barrel track selection on DQ skimmed tracks w/ dalitz bits obtained from DalitzSelection task", false);
  PROCESS_SWITCH(AnalysisTrackSelection, processDummy, "Dummy function", true);
};

struct AnalysisPrefilterSelection {
  Produces<aod::Prefilter> prefilter; // joinable with TracksAssoc

  // Configurables
  Configurable<std::string> cfgPrefilterTrackCut{"cfgPrefilterTrackCut", "", "Prefilter track cut"};
  Configurable<std::string> cfgPrefilterPairCut{"cfgPrefilterPairCut", "", "Prefilter pair cut"};
  Configurable<std::string> cfgTrackCuts{"cfgTrackCuts", "", "Track cuts for which to run the prefilter"};
  // Track related options
  Configurable<bool> cfgPropTrack{"cfgPropTrack", false, "Propagate tracks to associated collision to recalculate DCA and momentum vector"};

  struct : ConfigurableGroup {
    std::string prefix = "DCAFitterSettings";
    Configurable<float> cfgMagField{"cfgMagField", 5.0, "Magnetic field value in kG"};
    Configurable<bool> cfgPropToPCA{"cfgPropToPCA", true, "Propagate track to point of closes approach."};
    Configurable<float> cfgMaxRadius{"cfgMaxRadius", 200.0, "Maximum radius in cm."};
    Configurable<float> cfgMaxDZIni{"cfgMaxDZIni", 4.0, "Maximum DZIni."};
    Configurable<float> cfgMinParamChange{"cfgMinParamChange", 1e-3, "Minimum change in parameter."};
    Configurable<float> cfgMinRelChi2Change{"cfgMinRelChi2Change", 0.9, "Minimum relative change in chi2."};
    Configurable<bool> cfgUseAbsDCA{"cfgUseAbsDCA", true, "Use absolute DCA value."};
  } fConfigDCAFitter;

  std::map<uint32_t, uint32_t> fPrefilterMap;
  AnalysisCompositeCut* fPairCut = nullptr;
  uint32_t fPrefilterMask = 0;
  int fPrefilterCutBit = 0;

  Preslice<aod::TrackAssoc> trackAssocsPerCollision = aod::track_association::collisionId;

  void init(o2::framework::InitContext& context)
  {
    bool isDummyEnabled = context.mOptions.get<bool>("processDummy");
    bool isAnyProcessEnabled = context.mOptions.get<bool>("processBarrel");

    if (isDummyEnabled && isAnyProcessEnabled) {
      LOG(fatal) << o2::dqconstants::messages::DummyAndProcessError;
    }

    if (isDummyEnabled) {
      LOG(info) << o2::dqconstants::messages::DummyEnabled;
      return;
    }

    VarManager::SetDefaultVarNames();

    bool runPrefilter = true;
    // get the list of track cuts to be prefiltered
    TString trackCutsStr = cfgTrackCuts.value;
    TObjArray* objArrayTrackCuts = nullptr;
    if (!trackCutsStr.IsNull()) {
      objArrayTrackCuts = trackCutsStr.Tokenize(",");
      if (objArrayTrackCuts == nullptr) {
        runPrefilter = false;
      }
    } else {
      LOG(warn) << " No track cuts to prefilter! Prefilter will not be run";
      runPrefilter = false;
    }
    // get the cut to be used as loose selection
    TString prefilterTrackCutStr = cfgPrefilterTrackCut.value;
    if (prefilterTrackCutStr.IsNull()) {
      LOG(warn) << " No prefilter loose selection specified! Prefilter will not be run";
      runPrefilter = false;
    }

    fPrefilterMask = 0;
    fPrefilterCutBit = -1;
    if (runPrefilter) {
      // get the list of cuts that were computed in the barrel track-selection task and create a bit mask
      //  to mark just the ones we want to apply a prefilter on
      string trackCuts;
      getTaskOptionValue<string>(context, "analysis-track-selection", "cfgTrackCuts", trackCuts, false);
      TString allTrackCutsStr = trackCuts;
      // check also the cuts added via JSON and add them to the string of cuts
      getTaskOptionValue<string>(context, "analysis-track-selection", "cfgBarrelTrackCutsJSON", trackCuts, false);
      TString addTrackCutsStr = trackCuts;
      if (addTrackCutsStr != "") {
        std::vector<AnalysisCut*> addTrackCuts = dqcuts::getCutsFromJSON(addTrackCutsStr.Data());
        for (const auto& t : addTrackCuts) {
          allTrackCutsStr += Form(",%s", t->GetName());
        }
      }

      std::unique_ptr<TObjArray> objArray(allTrackCutsStr.Tokenize(","));
      if (objArray == nullptr) {
        LOG(fatal) << " Not getting any track cuts from the barrel-track-selection ";
      }
      if (objArray->FindObject(prefilterTrackCutStr.Data()) == nullptr) {
        LOG(fatal) << " Prefilter track cut not among the cuts calculated by the track-selection task! ";
      }
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        TString tempStr = objArray->At(icut)->GetName();
        if (objArrayTrackCuts->FindObject(tempStr.Data()) != nullptr) {
          fPrefilterMask |= (1u << static_cast<uint32_t>(icut));
        }
        if (tempStr.CompareTo(cfgPrefilterTrackCut.value) == 0) {
          fPrefilterCutBit = icut;
        }
      }
      // setup the prefilter pair cut
      fPairCut = new AnalysisCompositeCut(true);
      TString pairCutStr = cfgPrefilterPairCut.value;
      if (!pairCutStr.IsNull()) {
        fPairCut = dqcuts::getCompositeCut(pairCutStr.Data());
      }
    }
    if (fPrefilterMask == static_cast<uint32_t>(0) || fPrefilterCutBit < 0) {
      LOG(warn) << "No specified loose cut or track cuts for prefiltering. This task will do nothing.";
    }

    VarManager::SetUseVars(AnalysisCut::fgUsedVars);
    VarManager::SetupTwoProngDCAFitter(fConfigDCAFitter.cfgMagField.value, fConfigDCAFitter.cfgPropToPCA.value, fConfigDCAFitter.cfgMaxRadius.value, fConfigDCAFitter.cfgMaxDZIni.value, fConfigDCAFitter.cfgMinParamChange.value, fConfigDCAFitter.cfgMinRelChi2Change.value, fConfigDCAFitter.cfgUseAbsDCA.value);
    VarManager::SetupTwoProngFwdDCAFitter(fConfigDCAFitter.cfgMagField.value, fConfigDCAFitter.cfgPropToPCA.value, fConfigDCAFitter.cfgMaxRadius.value, fConfigDCAFitter.cfgMinParamChange.value, fConfigDCAFitter.cfgMinRelChi2Change.value, fConfigDCAFitter.cfgUseAbsDCA.value);
  }

  template <typename T>
  void runPrefilter(MyEvents::iterator const& event, soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts> const& assocs, T const& /*tracks*/)
  {
    if (fPrefilterCutBit < 0 || fPrefilterMask == 0) {
      return;
    }

    for (const auto& [assoc1, assoc2] : o2::soa::combinations(assocs, assocs)) {
      auto track1 = assoc1.template track_as<T>();
      auto track2 = assoc2.template track_as<T>();

      // NOTE: here we restrict to just pairs of opposite sign (conversions), but in principle this can be made
      // a configurable and check also same-sign pairs (track splitting)
      if (track1.sign() * track2.sign() > 0) {
        continue;
      }

      // here we check the cuts fulfilled by both tracks, for both the tight and loose selections
      uint32_t track1Candidate = (assoc1.isBarrelSelected_raw() & fPrefilterMask);
      uint32_t track2Candidate = (assoc2.isBarrelSelected_raw() & fPrefilterMask);
      bool track1Loose = assoc1.isBarrelSelected_bit(fPrefilterCutBit);
      bool track2Loose = assoc2.isBarrelSelected_bit(fPrefilterCutBit);

      if ((track1Candidate == 0 || !track2Loose) && (track2Candidate == 0 || !track1Loose)) {
        continue;
      }

      // compute pair quantities
      VarManager::FillPair<VarManager::kDecayToEE, GkTrackFillMapWithCov>(track1, track2);
      if (cfgPropTrack) {
        VarManager::FillPairCollision<VarManager::kDecayToEE, GkTrackFillMapWithCov>(event, track1, track2);
      }
      // if the pair fullfils the criteria, add an entry into the prefilter map for the two tracks
      if (fPairCut->isSelected(dqefficiency_helpers::varValues())) {
        if (fPrefilterMap.find(track1.globalIndex()) == fPrefilterMap.end() && track1Candidate > 0) {
          fPrefilterMap[track1.globalIndex()] = track1Candidate;
        }
        if (fPrefilterMap.find(track2.globalIndex()) == fPrefilterMap.end() && track2Candidate > 0) {
          fPrefilterMap[track2.globalIndex()] = track2Candidate;
        }
      }
    } // end loop over combinations
  }

  void processBarrel(MyEvents const& events, soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts> const& assocs, MyBarrelTracksWithCovNoTOF const& tracks)
  {
    fPrefilterMap.clear();

    for (const auto& event : events) {
      auto groupedAssocs = assocs.sliceBy(trackAssocsPerCollision, event.globalIndex());
      groupedAssocs.bindInternalIndicesTo(&assocs);

      if (groupedAssocs.size() > 1) {
        runPrefilter(event, groupedAssocs, tracks);
      }
    }

    uint32_t mymap = -1;
    // If cuts were not configured, then produce a map with all 1's and publish it for all associations
    if (fPrefilterCutBit < 0 || fPrefilterMask == 0) {
      for (int i = 0; i < assocs.size(); ++i) {
        prefilter(mymap);
      }
    } else {
      for (const auto& assoc : assocs) {
        // TODO: just use the index from the assoc (no need to cast the whole track)
        // auto track = assoc.template track_as<MyBarrelTracksWithCov>();
        mymap = -1;
        if (fPrefilterMap.contains(assoc.trackId())) {
          // NOTE: publish the bitwise negated bits (~), so there will be zeroes for cuts that failed the prefiltering and 1 everywhere else
          // mymap = ~fPrefilterMap[track.globalIndex()];
          mymap = ~fPrefilterMap[assoc.trackId()];
          prefilter(mymap);
        } else {
          prefilter(mymap); // track did not pass the prefilter selections, so publish just 1's
        }
      }
    }
  }

  void processDummy(const MyEvents&)
  {
    // do nothing
  }

  PROCESS_SWITCH(AnalysisPrefilterSelection, processBarrel, "Run Prefilter selection on barrel tracks", false);
  PROCESS_SWITCH(AnalysisPrefilterSelection, processDummy, "Do nothing", true);
};

struct AnalysisSameEventPairing {

  Produces<aod::Dielectrons> dielectronList;
  Produces<aod::DielectronsExtra> dielectronsExtraList;
  Produces<aod::DielectronsInfo> dielectronInfoList;
  Produces<aod::DielectronsAll> dielectronAllList;
  Produces<aod::DileptonInfo> dileptonInfoList;
  Produces<aod::DileptonsMiniTreeGen> dileptonMiniTreeGen;
  Produces<aod::DileptonsMiniTreeRec> dileptonMiniTreeRec;
  Produces<aod::JPsieeCandidates> promptNonPromptSepTable;
  Produces<aod::OniaMCTruth> mcTruthTableEffi;

  o2::base::MatLayerCylSet* fLUT = nullptr;
  int fCurrentRun = 0; // needed to detect if the run changed and trigger update of calibrations etc.

  OutputObj<THashList> fOutputList{"output"};

  struct : ConfigurableGroup {
    Configurable<std::string> cfgTrackCuts{"cfgTrackCuts", "jpsiO2MCdebugCuts2", "Comma separated list of barrel track cuts"};
    Configurable<std::string> cfgPairCuts{"cfgPairCuts", "", "Comma separated list of pair cuts, !!! Use only if you know what you are doing, otherwise leave empty"};
    Configurable<bool> cfgQA{"cfgQA", false, "If true, fill QA histograms"};
    Configurable<bool> cfgMCtruthQA{"cfgMCtruthQA", false, "If true, fill QA histograms with default"};
    Configurable<bool> cfgPseudoHEQA{"cfgPseudoHEQA", false, "If true, fill QA histograms with pseudo-proper decay length analysis with polarization HE"};
    Configurable<bool> cfgPseudoCSQA{"cfgPseudoCSQA", false, "If true, fill QA histograms with pseudo-proper decay length analysis with polarization CS"};
    Configurable<bool> cfgPseudoRMQA{"cfgPseudoRMQA", false, "If true, fill QA histograms with pseudo-proper decay length analysis with polarization RM"};
    Configurable<bool> cfgTruthPbPbmidyHE{"cfgTruthPbPbmidyHE", false, "If true, fill QA histograms with dielectron pairs in helicity frame"};
    Configurable<bool> cfgTruthPbPbmidyCS{"cfgTruthPbPbmidyCS", false, "If true, fill QA histograms with dielectron pairs in collion-soper frame"};
    Configurable<bool> cfgTruthPbPbmidyGJB1{"cfgTruthPbPbmidyGJB1", false, "If true, fill QA histograms with dielectron pairs in Gottfried-Jackson frame, beam 1 (+z)"};
    Configurable<bool> cfgTruthPbPbmidyGJB2{"cfgTruthPbPbmidyGJB2", false, "If true, fill QA histograms with dielectron pairs in Gottfried-Jackson frame, beam 2 (-z)"};
    Configurable<bool> cfgTruthPbPbmidyRM{"cfgTruthPbPbmidyRM", false, "If true, fill QA histograms with dielectron pairs in random frame (cos theta RM)"};
    Configurable<bool> cfgTruthPbPbmidyPhiTildeHE{"cfgTruthPbPbmidyPhiTildeHE", false, "If true, fill QA histograms with dielectron pairs in helicity frame (phi tilde HE)"};
    Configurable<std::string> cfgAddSEPHistogram{"cfgAddSEPHistogram", "", "Comma separated list of histograms"};
    Configurable<std::string> cfgAddJSONHistograms{"cfgAddJSONHistograms", "", "Histograms in JSON format"};
    Configurable<bool> cfgUseRemoteField{"cfgUseRemoteField", false, "Chose whether to fetch the magnetic field from ccdb or set it manually"};
    Configurable<float> cfgMagField{"cfgMagField", 5.0f, "Manually set magnetic field"};
    Configurable<bool> cfgFlatTables{"cfgFlatTables", false, "Produce a single flat tables with all relevant information of the pairs and single tracks"};
    Configurable<bool> cfgDisableVertexing{"cfgDisableVertexing", false, "Possibility to disable secondary vertexing wihtout creating a new process function"};
    Configurable<bool> cfgUseKFVertexing{"cfgUseKFVertexing", false, "Use KF Particle for secondary vertex reconstruction (DCAFitter is used by default)"};
    Configurable<bool> cfgRecomputePV{"cfgRecomputePV", false, "Recompute primary vertex using PVertexer to calculate unbiased pseudoproperDL"};
    Configurable<bool> cfgRemoveDiamondPV{"cfgRemoveDiamondPV", false, "remove diamond constrain for PV recomputation"};
    Configurable<bool> cfgUseAbsDCA{"cfgUseAbsDCA", false, "Use absolute DCA minimization instead of chi^2 minimization in secondary vertexing"};
    Configurable<bool> cfgPropToPCA{"cfgPropToPCA", false, "Propagate tracks to secondary vertex"};
    Configurable<bool> cfgCorrFullGeo{"cfgCorrFullGeo", false, "Use full geometry to correct for MCS effects in track propagation"};
    Configurable<bool> cfgNoCorrFwdProp{"cfgNoCorrFwdProp", false, "Do not correct for MCS effects in track propagation"};
    Configurable<std::string> syst{"syst", "pp", "Collision system, pp or PbPb"};
    Configurable<float> energy{"energy", 13600, "Center of mass energy in GeV"};
    Configurable<bool> cfgPropTrack{"cfgPropTrack", true, "Propgate tracks to associated collision to recalculate DCA and momentum vector"};
    Configurable<bool> cfgMiniTree{"cfgMiniTree", false, "Produce a single flat table with minimal information for analysis"};
    Configurable<float> cfgMiniTreeMinMass{"cfgMiniTreeMinMass", 2, "Min. mass cut for minitree"};
    Configurable<float> cfgMiniTreeMaxMass{"cfgMiniTreeMaxMass", 5, "Max. mass cut for minitree"};
  } fConfigOptions;

  struct : ConfigurableGroup {
    Configurable<std::string> cfgMCGenSignals{"cfgMCGenSignals", "", "Comma separated list of MC signals (generated)"};
    Configurable<std::string> cfgMCGenSignalsJSON{"cfgMCGenSignalsJSON", "", "Additional list of MC signals (generated) via JSON"};
    Configurable<std::string> cfgMCRecSignals{"cfgMCRecSignals", "", "Comma separated list of MC signals (reconstructed)"};
    Configurable<std::string> cfgMCRecSignalsJSON{"cfgMCRecSignalsJSON", "", "Comma separated list of MC signals (reconstructed) via JSON"};
    Configurable<bool> cfgSkimSignalOnly{"cfgSkimSignalOnly", false, "Configurable to select only matched candidates"};
    Configurable<std::string> cfgMCGenAccCuts{"cfgMCGenAccCuts", "", "Comma separated list of MC generated particles acceptance cuts, !!! Use only if you know what you are doing, otherwise leave empty"};
  } fConfigMC;

  struct : ConfigurableGroup {
    Configurable<std::string> url{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"}; // o2-linter: disable=name/configurable (Backward compatibility)
    Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
    Configurable<std::string> lutPath{"lutPath", "GLO/Param/MatLUT", "Path of the Lut parametrization"};
    Configurable<std::string> geoPath{"geoPath", "GLO/Config/GeometryAligned", "Path of the geometry file"};
  } fConfigCCDB;

  Service<o2::ccdb::BasicCCDBManager> fCCDB{};
  // PDG database
  Service<o2::framework::O2DatabasePDG> pdgDB{};

  HistogramManager* fHistMan = nullptr;

  // vectors needed for PV recomputation
  std::vector<int64_t> pvContribGlobIDs;
  std::vector<o2::track::TrackParCov> pvContribTrackPars;
  std::vector<bool> vecUseTrkPvRefit;

  // keep histogram class names in maps, so we don't have to buld their names in the pair loops
  std::map<int, std::vector<TString>> fTrackHistNames;
  std::map<int, std::vector<TString>> fBarrelHistNamesMCmatched;

  std::vector<MCSignal*> fRecMCSignals;
  std::vector<MCSignal*> fGenMCSignals;
  MCSignal* fEFromJpsiSignal = nullptr;

  std::vector<AnalysisCompositeCut> fPairCuts;
  std::vector<AnalysisCut*> fcfgMCGenAccCutsCuts;
  bool fUsecfgMCGenAccCutsCut = false;

  uint32_t fTrackFilterMask = 0; // mask for the track cuts required in this task to be applied on the barrel cuts produced upstream
  uint32_t fMuonFilterMask = 0;  // mask for the muon cuts required in this task to be applied on the muon cuts produced upstream
  int fNCutsBarrel = 0;
  int fNCutsMuon = 0;
  int fNPairCuts = 0;
  bool fHasTwoProngGenMCsignals = false;

  bool fEnableBarrelHistos = false;

  Preslice<soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts, aod::Prefilter>> trackAssocsPerCollision = aod::track_association::collisionId;

  void init(o2::framework::InitContext& context)
  {
    bool isDummyEnabled = context.mOptions.get<bool>("processDummy");
    fEnableBarrelHistos = context.mOptions.get<bool>("processBarrelOnly") || context.mOptions.get<bool>("processBarrelPbPbOnly") || context.mOptions.get<bool>("processBarrelOnlyWithGlobalMults");

    if (isDummyEnabled && fEnableBarrelHistos) {
      LOG(fatal) << o2::dqconstants::messages::DummyAndProcessError;
    }

    if (isDummyEnabled) {
      LOG(info) << o2::dqconstants::messages::DummyEnabled;
      return;
    }

    VarManager::SetDefaultVarNames();

    // Keep track of all the histogram class names to avoid composing strings in the pairing loop
    TString histNames = "";
    TString cutNamesStr = fConfigOptions.cfgPairCuts.value;
    if (!cutNamesStr.IsNull()) {
      std::unique_ptr<TObjArray> objArray(cutNamesStr.Tokenize(","));
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        fPairCuts.push_back(*dqcuts::getCompositeCut(objArray->At(icut)->GetName()));
      }
    }

    // get the list of cuts for tracks/muons, check that they were played by the barrel/muon selection tasks
    //   and make a mask for active cuts (barrel and muon selection tasks may run more cuts, needed for other analyses)
    TString trackCutsStr = fConfigOptions.cfgTrackCuts.value;
    TObjArray* objArrayTrackCuts = nullptr;
    if (!trackCutsStr.IsNull()) {
      objArrayTrackCuts = trackCutsStr.Tokenize(",");
    }

    // Setting the MC rec signal names
    TString sigNamesStr = fConfigMC.cfgMCRecSignals.value;
    std::unique_ptr<TObjArray> objRecSigArray(sigNamesStr.Tokenize(","));
    for (int isig = 0; isig < objRecSigArray->GetEntries(); ++isig) {
      MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(objRecSigArray->At(isig)->GetName());
      if (sig) {
        if (sig->GetNProngs() != o2::dqconstants::TwoProng) { // NOTE: 2-prong signals required
          continue;
        }
        fRecMCSignals.push_back(sig);
      }
    }

    // Add the MCSignals from the JSON config
    TString addMCSignalsStr = fConfigMC.cfgMCRecSignalsJSON.value;
    if (addMCSignalsStr != "") {
      std::vector<MCSignal*> addMCSignals = dqmcsignals::GetMCSignalsFromJSON(addMCSignalsStr.Data());
      for (const auto& mcIt : addMCSignals) {
        if (mcIt->GetNProngs() != o2::dqconstants::TwoProng) { // NOTE: only 2 prong signals
          continue;
        }
        fRecMCSignals.push_back(mcIt);
      }
    }
    // get the fEFromJpsiSignal from the library
    fEFromJpsiSignal = o2::aod::dqmcsignals::GetMCSignal("eFromJpsi");

    // get the barrel track selection cuts
    string tempCuts;
    getTaskOptionValue<string>(context, "analysis-track-selection", "cfgTrackCuts", tempCuts, false);
    TString tempCutsStr = tempCuts;
    // check also the cuts added via JSON and add them to the string of cuts
    getTaskOptionValue<string>(context, "analysis-track-selection", "cfgBarrelTrackCutsJSON", tempCuts, false);
    TString addTrackCutsStr = tempCuts;
    if (addTrackCutsStr != "") {
      std::vector<AnalysisCut*> addTrackCuts = dqcuts::getCutsFromJSON(addTrackCutsStr.Data());
      for (const auto& t : addTrackCuts) {
        tempCutsStr += Form(",%s", t->GetName());
      }
    }

    // get the mc generated acceptance cuts (for computing acceptance)
    TString mcgenCutsStr = fConfigMC.cfgMCGenAccCuts.value;
    if (!mcgenCutsStr.IsNull()) {
      std::unique_ptr<TObjArray> objArray(mcgenCutsStr.Tokenize(","));
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        AnalysisCut* cut = dqcuts::getAnalysisCut(objArray->At(icut)->GetName());
        if (cut != nullptr) {
          fcfgMCGenAccCutsCuts.push_back(cut);
        }
      }
      fUsecfgMCGenAccCutsCut = true;
    }

    // check that the barrel track cuts array required in this task is not empty
    if (!trackCutsStr.IsNull()) {
      // tokenize and loop over the barrel cuts produced by the barrel track selection task
      std::unique_ptr<TObjArray> objArray(tempCutsStr.Tokenize(","));
      fNCutsBarrel = objArray->GetEntries();
      for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
        TString tempStr = objArray->At(icut)->GetName();
        // if the current barrel selection cut is required in this task, then switch on the corresponding bit in the mask
        // and assign histogram directories
        if (objArrayTrackCuts->FindObject(tempStr.Data()) != nullptr) {
          fTrackFilterMask |= (1u << static_cast<uint32_t>(icut));

          if (fEnableBarrelHistos) {
            // assign the pair hist directories for the current cut
            std::vector<TString> names = {
              Form("PairsBarrelSEPM_%s", objArray->At(icut)->GetName()),
              Form("PairsBarrelSEPP_%s", objArray->At(icut)->GetName()),
              Form("PairsBarrelSEMM_%s", objArray->At(icut)->GetName())};
            if (fConfigOptions.cfgQA) {
              // assign separate hist directories for ambiguous tracks
              names.push_back(Form("PairsBarrelSEPM_ambiguousInBunch_%s", objArray->At(icut)->GetName()));
              names.push_back(Form("PairsBarrelSEPP_ambiguousInBunch_%s", objArray->At(icut)->GetName()));
              names.push_back(Form("PairsBarrelSEMM_ambiguousInBunch_%s", objArray->At(icut)->GetName()));
              names.push_back(Form("PairsBarrelSEPM_ambiguousOutOfBunch_%s", objArray->At(icut)->GetName()));
              names.push_back(Form("PairsBarrelSEPP_ambiguousOutOfBunch_%s", objArray->At(icut)->GetName()));
              names.push_back(Form("PairsBarrelSEMM_ambiguousOutOfBunch_%s", objArray->At(icut)->GetName()));
            }
            for (const auto& n : names) {
              histNames += Form("%s;", n.Data());
            }
            fTrackHistNames[icut] = names;

            // if there are pair cuts specified, assign hist directories for each barrel cut - pair cut combination
            // NOTE: This could possibly lead to large histogram outputs. It is strongly advised to use pair cuts only
            //   if you know what you are doing.
            // TString cutNamesStr = fConfigOptions.pair.value;
            if (!cutNamesStr.IsNull()) { // if pair cuts
              std::unique_ptr<TObjArray> objArrayPair(cutNamesStr.Tokenize(","));
              fNPairCuts = objArrayPair->GetEntries();
              for (int iPairCut = 0; iPairCut < fNPairCuts; ++iPairCut) { // loop over pair cuts
                names = {
                  Form("PairsBarrelSEPM_%s_%s", objArray->At(icut)->GetName(), objArrayPair->At(iPairCut)->GetName()),
                  Form("PairsBarrelSEPP_%s_%s", objArray->At(icut)->GetName(), objArrayPair->At(iPairCut)->GetName()),
                  Form("PairsBarrelSEMM_%s_%s", objArray->At(icut)->GetName(), objArrayPair->At(iPairCut)->GetName())};
                histNames += Form("%s;%s;%s;", names[0].Data(), names[1].Data(), names[2].Data());
                // NOTE: In the numbering scheme for the map key, we use the number of barrel cuts in the barrel-track selection task
                fTrackHistNames[fNCutsBarrel + icut * fNPairCuts + iPairCut] = names;
              } // end loop (pair cuts)
            } // end if (pair cuts)

            // assign hist directories for the MC matched pairs for each (track cut,MCsignal) combination
            if (!sigNamesStr.IsNull()) {
              for (unsigned int isig = 0; isig < fRecMCSignals.size(); isig++) {
                auto sig = fRecMCSignals.at(isig);
                names = {
                  Form("PairsBarrelSEPM_%s_%s", objArray->At(icut)->GetName(), sig->GetName()),
                  Form("PairsBarrelSEPP_%s_%s", objArray->At(icut)->GetName(), sig->GetName()),
                  Form("PairsBarrelSEMM_%s_%s", objArray->At(icut)->GetName(), sig->GetName())};
                if (fConfigOptions.cfgQA) {
                  names.push_back(Form("PairsBarrelSEPMCorrectAssoc_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                  names.push_back(Form("PairsBarrelSEPMIncorrectAssoc_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                  names.push_back(Form("PairsBarrelSEPM_ambiguousInBunch_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                  names.push_back(Form("PairsBarrelSEPM_ambiguousInBunchCorrectAssoc_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                  names.push_back(Form("PairsBarrelSEPM_ambiguousInBunchIncorrectAssoc_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                  names.push_back(Form("PairsBarrelSEPM_ambiguousOutOfBunch_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                  names.push_back(Form("PairsBarrelSEPM_ambiguousOutOfBunchCorrectAssoc_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                  names.push_back(Form("PairsBarrelSEPM_ambiguousOutOfBunchIncorrectAssoc_%s_%s", objArray->At(icut)->GetName(), sig->GetName()));
                }
                for (const auto& n : names) {
                  histNames += Form("%s;", n.Data());
                }
                fBarrelHistNamesMCmatched.try_emplace(icut * fRecMCSignals.size() + isig, names);
              } // end loop over MC signals
            }
          } // end if enableBarrelHistos
        }
      }
    }

    // Add histogram classes for each specified MCsignal at the generator level
    // TODO: create a std::vector of hist classes to be used at Fill time, to avoid using Form in the process function
    TString sigGenNamesStr = fConfigMC.cfgMCGenSignals.value;
    std::unique_ptr<TObjArray> objGenSigArray(sigGenNamesStr.Tokenize(","));
    for (int isig = 0; isig < objGenSigArray->GetEntries(); isig++) {
      MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(objGenSigArray->At(isig)->GetName());
      if (sig) {
        fGenMCSignals.push_back(sig);
      }
    }

    // Add the MCSignals from the JSON config
    TString addMCSignalsGenStr = fConfigMC.cfgMCGenSignalsJSON.value;
    if (addMCSignalsGenStr != "") {
      std::vector<MCSignal*> addMCSignals = dqmcsignals::GetMCSignalsFromJSON(addMCSignalsGenStr.Data());
      for (const auto& mcIt : addMCSignals) {
        if (mcIt->GetNProngs() > o2::dqconstants::TwoProng) { // NOTE: only 2 prong signals
          continue;
        }
        fGenMCSignals.push_back(mcIt);
      }
    }

    for (const auto& sig : fGenMCSignals) {
      if (sig->GetNProngs() == 1) {
        histNames += Form("MCTruthGen_%s;", sig->GetName()); // TODO: Add these names to a std::vector to avoid using Form in the process function
        histNames += Form("MCTruthGenSel_%s;", sig->GetName());
      } else if (sig->GetNProngs() == o2::dqconstants::TwoProng) {
        if (fConfigOptions.cfgMCtruthQA.value) {
          histNames += Form("MCTruthGenPairSel_%s;", sig->GetName()); // after event selection
        }
        if (fConfigOptions.cfgPseudoHEQA.value) {
          histNames += Form("MCTruthGenPseudoPolPairHESel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgPseudoCSQA.value) {
          histNames += Form("MCTruthGenPseudoPolPairCSSel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgPseudoRMQA.value) {
          histNames += Form("MCTruthGenPseudoPolPairRMSel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgTruthPbPbmidyHE.value) {
          histNames += Form("MCTruthGenPoldielectronPbPbPairHESel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgTruthPbPbmidyCS.value) {
          histNames += Form("MCTruthGenPoldielectronPbPbPairCSSel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgTruthPbPbmidyGJB1.value) {
          histNames += Form("MCTruthGenPoldielectronPbPbPairGJB1Sel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgTruthPbPbmidyGJB2.value) {
          histNames += Form("MCTruthGenPoldielectronPbPbPairGJB2Sel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgTruthPbPbmidyRM.value) {
          histNames += Form("MCTruthGenPoldielectronPbPbPairRMSel_%s;", sig->GetName());
        }
        if (fConfigOptions.cfgTruthPbPbmidyPhiTildeHE.value) {
          histNames += Form("MCTruthGenPoldielectronPbPbPairPhiTildeHESel_%s;", sig->GetName());
        }
        fHasTwoProngGenMCsignals = true;
      }
      // for these pair level signals, also add histograms for each cfgMCGenAccCuts cut if specified
      if (fUsecfgMCGenAccCutsCut) {
        for (const auto& cut : fcfgMCGenAccCutsCuts) {
          if (fConfigOptions.cfgMCtruthQA.value) {
            histNames += Form("MCTruthGenPairSel_%s_%s;", sig->GetName(), cut->GetName()); // after event selection and cfgMCGenAccCuts cut
          }
          if (fConfigOptions.cfgPseudoHEQA.value) {
            histNames += Form("MCTruthGenPseudoPolPairHESel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgPseudoCSQA.value) {
            histNames += Form("MCTruthGenPseudoPolPairCSSel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgPseudoRMQA.value) {
            histNames += Form("MCTruthGenPseudoPolPairRMSel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgTruthPbPbmidyHE.value) {
            histNames += Form("MCTruthGenPoldielectronPbPbPairHESel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgTruthPbPbmidyCS.value) {
            histNames += Form("MCTruthGenPoldielectronPbPbPairCSSel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgTruthPbPbmidyGJB1.value) {
            histNames += Form("MCTruthGenPoldielectronPbPbPairGJB1Sel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgTruthPbPbmidyGJB2.value) {
            histNames += Form("MCTruthGenPoldielectronPbPbPairGJB2Sel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgTruthPbPbmidyRM.value) {
            histNames += Form("MCTruthGenPoldielectronPbPbPairRMSel_%s_%s;", sig->GetName(), cut->GetName());
          }
          if (fConfigOptions.cfgTruthPbPbmidyPhiTildeHE.value) {
            histNames += Form("MCTruthGenPoldielectronPbPbPairPhiTildeHESel_%s_%s;", sig->GetName(), cut->GetName());
          }
        }
      }
    }

    fCurrentRun = 0;

    fCCDB->setURL(fConfigCCDB.url.value);
    fCCDB->setCaching(true);
    fCCDB->setLocalObjectValidityChecking();

    if (fConfigOptions.cfgNoCorrFwdProp) {
      VarManager::SetupFwdDCAFitterNoCorr();
    } else if (fConfigOptions.cfgCorrFullGeo || (fConfigOptions.cfgUseKFVertexing && fConfigOptions.cfgPropToPCA)) {
      if (!o2::base::GeometryManager::isGeometryLoaded()) {
        fCCDB->get<TGeoManager>(fConfigCCDB.geoPath);
      }
    } else {
      fLUT = o2::base::MatLayerCylSet::rectifyPtrFromFile(fCCDB->get<o2::base::MatLayerCylSet>(fConfigCCDB.lutPath));
      VarManager::SetupMatLUTFwdDCAFitter(fLUT);
    }

    fHistMan = new HistogramManager("analysisHistos", "aa", VarManager::kNVars);
    fHistMan->SetUseDefaultVariableNames(kTRUE);
    fHistMan->SetDefaultVarNames(dqefficiency_helpers::varNames(), dqefficiency_helpers::varUnits());

    VarManager::SetCollisionSystem(TString(fConfigOptions.syst), fConfigOptions.energy); // set collision system and center of mass energy

    defineHistograms(fHistMan, histNames.Data(), fConfigOptions.cfgAddSEPHistogram.value.data());     // define all histograms
    dqhistograms::AddHistogramsFromJSON(fHistMan, fConfigOptions.cfgAddJSONHistograms.value.c_str()); // ad-hoc histograms via JSON
    VarManager::SetUseVars(fHistMan->GetUsedVars());                                                  // provide the list of required variables so that VarManager knows what to fill
    fOutputList.setObject(fHistMan->GetMainHistogramList());

    LOG(info) << "AnalysisSameEventPairing::init() completed";
  }

  void initParamsFromCCDB(uint64_t timestamp, bool withTwoProngFitter = true)
  {
    LOG(info) << "AnalysisSameEventPairing::initParamsFromCCDB() called for timestamp " << timestamp;
    if (fConfigOptions.cfgUseRemoteField.value) {
      auto grpmag = fCCDB->getForTimeStamp<o2::parameters::GRPMagField>(fConfigCCDB.grpmagPath, timestamp);
      o2::base::MatLayerCylSet* lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(fCCDB->get<o2::base::MatLayerCylSet>(fConfigCCDB.lutPath));
      float cfgMagField = 0.0;
      if (grpmag != nullptr) {
        cfgMagField = grpmag->getNominalL3Field();
        o2::base::Propagator::initFieldFromGRP(grpmag);
        o2::base::Propagator::Instance()->setMatLUT(lut);
      } else {
        LOGF(fatal, "GRP object is not available in CCDB at timestamp=%llu", timestamp);
      }
      if (withTwoProngFitter) {
        if (fConfigOptions.cfgUseKFVertexing.value) {
          VarManager::SetupTwoProngKFParticle(cfgMagField);
        } else {
          VarManager::SetupTwoProngDCAFitter(cfgMagField, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, fConfigOptions.cfgUseAbsDCA.value); // TODO: get these parameters from Configurables
          VarManager::SetupTwoProngFwdDCAFitter(cfgMagField, true, 200.0f, 1.0e-3f, 0.9f, fConfigOptions.cfgUseAbsDCA.value);
        }
      } else {
        VarManager::SetupTwoProngDCAFitter(cfgMagField, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, fConfigOptions.cfgUseAbsDCA.value); // needed because take in varmanager Bz from fgFitterTwoProngBarrel for PhiV calculations
      }
    } else {
      if (withTwoProngFitter) {
        if (fConfigOptions.cfgUseKFVertexing.value) {
          VarManager::SetupTwoProngKFParticle(fConfigOptions.cfgMagField.value);
        } else {
          VarManager::SetupTwoProngDCAFitter(fConfigOptions.cfgMagField.value, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, fConfigOptions.cfgUseAbsDCA.value); // TODO: get these parameters from Configurables
          VarManager::SetupTwoProngFwdDCAFitter(fConfigOptions.cfgMagField.value, true, 200.0f, 1.0e-3f, 0.9f, fConfigOptions.cfgUseAbsDCA.value);
        }
      } else {
        VarManager::SetupTwoProngDCAFitter(fConfigOptions.cfgMagField.value, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, fConfigOptions.cfgUseAbsDCA.value); // needed because take in varmanager Bz from fgFitterTwoProngBarrel for PhiV calculations
      }
    }
    LOG(info) << "AnalysisSameEventPairing::initParamsFromCCDB() completed";
  }

  template <typename Events, typename TTracks, typename Tracks>
  bool refitPVWithPVertexer(Events const& collision, TTracks const& tracks, Tracks const& t1, Tracks const& t2, o2::dataformats::VertexBase& pvRefitted)
  {
    // --- build PV contributor list ---
    pvContribGlobIDs.clear();
    pvContribTrackPars.clear();
    // int nMyPVContrib = 0;  int nMyPVContribOrig = 0;
    for (auto const& trk : tracks) {
      // check if it is PV contributor
      if (!trk.isPVContributor()) {
        continue;
      }
      // check if it contributes to the vtx of this collision
      if (trk.collisionId() != collision.globalIndex()) {
        continue;
      }
      // nMyPVContribOrig++;
      // --- remove t1 and t2 if they are PV contributors ---
      if (trk.globalIndex() == t1.globalIndex() || trk.globalIndex() == t2.globalIndex()) {
        continue;
      }
      // add tracks and parameters to the list
      pvContribGlobIDs.push_back(trk.globalIndex());
      pvContribTrackPars.push_back(getTrackParCov(trk));
    }

    vecUseTrkPvRefit.assign(pvContribGlobIDs.size(), true);
    // --- build VertexBase from event collision ---
    o2::dataformats::VertexBase pVtx;
    pVtx.setX(collision.posX());
    pVtx.setY(collision.posY());
    pVtx.setZ(collision.posZ());
    pVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(),
                collision.covXZ(), collision.covYZ(), collision.covZZ());

    // --- configure vertexer ---
    o2::vertexing::PVertexer vertexer;
    if (fConfigOptions.cfgRemoveDiamondPV) {
      o2::conf::ConfigurableParam::updateFromString("pvertexer.useMeanVertexConstraint=false");
    }
    vertexer.init();

    bool pvRefitDoable = vertexer.prepareVertexRefit(pvContribTrackPars, pVtx);
    if (!pvRefitDoable) {
      return false;
    }

    // --- do the refit ---
    pvRefitted = vertexer.refitVertex(vecUseTrkPvRefit, pVtx);

    return true;
  }

  // Template function to run same event pairing (barrel-barrel, muon-muon, barrel-muon)
  template <bool TTwoProngFitter, int TPairType, uint32_t TEventFillMap, uint32_t TTrackFillMap, typename TEvents, typename TTracks, typename TEventsMC>
  void runSameEventPairing(TEvents const& events, BCsWithTimestamps const& bcs, Preslice<soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts, aod::Prefilter>>& preslice, soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts, aod::Prefilter> const& assocs, TTracks const& tracks, TEventsMC const& mcEvents, McParticles const& mcTracks)
  {
    if (events.size() == 0) {
      LOG(warning) << "No events in this TF, going to the next one ...";
      return;
    }
    if (fCurrentRun != bcs.begin().runNumber()) {
      initParamsFromCCDB(bcs.begin().timestamp(), TTwoProngFitter);
      fCurrentRun = bcs.begin().runNumber();
    }

    TString cutNames = fConfigOptions.cfgTrackCuts.value;
    std::map<int, std::vector<TString>> histNames = fTrackHistNames;
    std::map<int, std::vector<TString>> histNamesMC = fBarrelHistNamesMCmatched;
    int ncuts = fNCutsBarrel;

    auto twoTrackFilter = static_cast<uint32_t>(0);
    int sign1 = 0;
    int sign2 = 0;
    auto mcDecision = static_cast<uint32_t>(0);
    bool isCorrectAssocLeg1 = false;
    bool isCorrectAssocLeg2 = false;

    // estimate reserved size
    int64_t reserveSize = 0;
    int64_t reserveSizeGen = mcTracks.size();
    for (const auto& event : events) {
      if (event.isEventSelected_bit(0)) {
        auto groupedAssocs = assocs.sliceBy(preslice, event.globalIndex());
        size_t nGood = 0;
        for (auto const& t : groupedAssocs) {
          if constexpr (TPairType == VarManager::kDecayToEE) {
            if (t.isBarrelSelected_raw()) {
              nGood++;
            }
          }
        }
        reserveSize += nGood * (nGood - 1) / 2;
      }
    }

    dielectronList.reserve(reserveSize);
    dielectronsExtraList.reserve(reserveSize);
    dielectronInfoList.reserve(reserveSize);
    dileptonInfoList.reserve(reserveSize);
    if (fConfigOptions.cfgFlatTables.value) {
      dielectronAllList.reserve(reserveSize);
    }
    if (fConfigOptions.cfgMiniTree) {
      dileptonMiniTreeGen.reserve(reserveSizeGen);
      dileptonMiniTreeRec.reserve(reserveSize);
    }

    constexpr bool EventHasQvector = ((TEventFillMap & VarManager::ObjTypes::CollisionQvect) > 0);
    constexpr bool TrackHasCov = ((TTrackFillMap & VarManager::ObjTypes::TrackCov) > 0);

    for (const auto& event : events) {
      if (!event.isEventSelected_bit(0)) {
        continue;
      }
      // uint8_t evSel = event.isEventSelected_raw();
      //  Reset the fValues array
      VarManager::ResetValues(0, VarManager::kNVars);
      VarManager::FillEvent<TEventFillMap>(event, dqefficiency_helpers::varValues());
      // if (event.has_mcCollision()) {
      //   VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(event.mcCollision(), dqefficiency_helpers::varValues());
      // }
      if (event.has_mcCollision()) {
        auto mcEvent = mcEvents.rawIteratorAt(event.mcCollisionId());
        VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(mcEvent, dqefficiency_helpers::varValues());
        VarManager::FillEventMCMatch(event, mcEvent, dqefficiency_helpers::varValues());
      }

      auto groupedAssocs = assocs.sliceBy(preslice, event.globalIndex());
      if (groupedAssocs.size() == 0) {
        continue;
      }

      for (const auto& [a1, a2] : o2::soa::combinations(groupedAssocs, groupedAssocs)) {

        if constexpr (TPairType == VarManager::kDecayToEE) {
          twoTrackFilter = a1.isBarrelSelected_raw() & a2.isBarrelSelected_raw() & a1.isBarrelSelectedPrefilter_raw() & a2.isBarrelSelectedPrefilter_raw() & fTrackFilterMask;

          if (!twoTrackFilter) { // the tracks must have at least one filter bit in common to continue
            continue;
          }

          auto t1 = a1.template track_as<TTracks>();
          auto t2 = a2.template track_as<TTracks>();
          sign1 = t1.sign();
          sign2 = t2.sign();
          // store the ambiguity number of the two dilepton legs in the last 4 digits of the two-track filter
          if (t1.barrelAmbiguityInBunch() > 1) {
            twoTrackFilter |= (1u << 28u);
          }
          if (t2.barrelAmbiguityInBunch() > 1) {
            twoTrackFilter |= (1u << 29u);
          }
          if (t1.barrelAmbiguityOutOfBunch() > 1) {
            twoTrackFilter |= (1u << 30u);
          }
          if (t2.barrelAmbiguityOutOfBunch() > 1) {
            twoTrackFilter |= (1u << 31u);
          }

          // run MC matching for this pair
          int isig = 0;
          mcDecision = 0;
          for (auto sig = fRecMCSignals.begin(); sig != fRecMCSignals.end(); sig++, isig++) {
            if (t1.has_mcParticle() && t2.has_mcParticle()) {
              if ((*sig)->CheckSignal(true, t1.mcParticle(), t2.mcParticle())) {
                mcDecision |= (1u << static_cast<uint32_t>(isig));
              }
            }
          } // end loop over MC signals
          if (t1.has_mcParticle() && t2.has_mcParticle() && event.has_mcCollision()) {
            auto eventMcCollisionId = event.mcCollisionId();
            isCorrectAssocLeg1 = (t1.mcParticle().mcCollisionId() == eventMcCollisionId);
            isCorrectAssocLeg2 = (t2.mcParticle().mcCollisionId() == eventMcCollisionId);
          }

          VarManager::FillPair<TPairType, TTrackFillMap>(t1, t2);
          if (fConfigOptions.cfgPropTrack) {
            VarManager::FillPairCollision<TPairType, TTrackFillMap>(event, t1, t2);
          }
          if constexpr (TTwoProngFitter) {
            if (!fConfigOptions.cfgDisableVertexing) {
              VarManager::FillPairVertexing<TPairType, TEventFillMap, TTrackFillMap>(event, t1, t2);
            }
            if (fConfigOptions.cfgRecomputePV) {
              VarManager::SetPVrecalculationKF(false);
              VarManager::ResetValues(VarManager::kVertexingLxyProjectedRecalculatePV, VarManager::kVertexingLxyProjectedRecalculatePV + 1);
              VarManager::ResetValues(VarManager::kVertexingTauxyProjectedPoleJPsiMassRecalculatePV, VarManager::kVertexingTauxyProjectedPoleJPsiMassRecalculatePV + 1);
              o2::dataformats::VertexBase pvRefit;
              bool ok = refitPVWithPVertexer(event, tracks, t1, t2, pvRefit);
              if (ok) {
                VarManager::FillPairVertexingRecomputePV<TPairType, TEventFillMap, TTrackFillMap>(event, t1, t2, pvRefit);
              }
            }
          }
          if constexpr (EventHasQvector) {
            VarManager::FillPairVn<TPairType>(t1, t2);
          }
          if (!fConfigMC.cfgSkimSignalOnly || (mcDecision > 0)) {
            dielectronList(event.globalIndex(), VarManager::fgValues[VarManager::kMass],
                           VarManager::fgValues[VarManager::kPt], VarManager::fgValues[VarManager::kEta], VarManager::fgValues[VarManager::kPhi],
                           t1.sign() + t2.sign(), twoTrackFilter, mcDecision);

            dielectronInfoList(event.globalIndex(), t1.globalIndex(), t2.globalIndex());
            dileptonInfoList(event.globalIndex(), event.posX(), event.posY(), event.posZ());

            if constexpr (TrackHasCov && TTwoProngFitter) {
              dielectronsExtraList(t1.globalIndex(), t2.globalIndex(), VarManager::fgValues[VarManager::kVertexingTauzProjected], VarManager::fgValues[VarManager::kVertexingLzProjected], VarManager::fgValues[VarManager::kVertexingLxyProjected]);
              if (fConfigOptions.cfgFlatTables.value && t1.has_mcParticle() && t2.has_mcParticle()) {
                dielectronAllList(VarManager::fgValues[VarManager::kMass], VarManager::fgValues[VarManager::kPt], VarManager::fgValues[VarManager::kEta], VarManager::fgValues[VarManager::kPhi], t1.sign() + t2.sign(), twoTrackFilter, mcDecision,
                                  t1.pt(), t1.eta(), t1.phi(), t1.itsClusterMap(), t1.itsChi2NCl(), t1.tpcNClsCrossedRows(), t1.tpcNClsFound(), t1.tpcChi2NCl(), t1.dcaXY(), t1.dcaZ(), t1.tpcSignal(), t1.tpcNSigmaEl(), t1.tpcNSigmaPi(), t1.tpcNSigmaPr(), -999.0, -999.0, -999.0, -999.0,
                                  t2.pt(), t2.eta(), t2.phi(), t2.itsClusterMap(), t2.itsChi2NCl(), t2.tpcNClsCrossedRows(), t2.tpcNClsFound(), t2.tpcChi2NCl(), t2.dcaXY(), t2.dcaZ(), t2.tpcSignal(), t2.tpcNSigmaEl(), t2.tpcNSigmaPi(), t2.tpcNSigmaPr(), -999.0, -999.0, -999.0, -999.0,
                                  VarManager::fgValues[VarManager::kKFTrack0DCAxyz], VarManager::fgValues[VarManager::kKFTrack1DCAxyz], VarManager::fgValues[VarManager::kKFDCAxyzBetweenProngs], VarManager::fgValues[VarManager::kKFTrack0DCAxy], VarManager::fgValues[VarManager::kKFTrack1DCAxy], VarManager::fgValues[VarManager::kKFDCAxyBetweenProngs],
                                  VarManager::fgValues[VarManager::kKFTrack0DeviationFromPV], VarManager::fgValues[VarManager::kKFTrack1DeviationFromPV], VarManager::fgValues[VarManager::kKFTrack0DeviationxyFromPV], VarManager::fgValues[VarManager::kKFTrack1DeviationxyFromPV],
                                  VarManager::fgValues[VarManager::kKFMass], VarManager::fgValues[VarManager::kKFChi2OverNDFGeo], VarManager::fgValues[VarManager::kVertexingLxyz], VarManager::fgValues[VarManager::kVertexingLxyzOverErr], VarManager::fgValues[VarManager::kVertexingLxy], VarManager::fgValues[VarManager::kVertexingLxyOverErr], VarManager::fgValues[VarManager::kVertexingTauxy], VarManager::fgValues[VarManager::kVertexingTauxyErr], VarManager::fgValues[VarManager::kKFCosPA], VarManager::fgValues[VarManager::kKFJpsiDCAxyz], VarManager::fgValues[VarManager::kKFJpsiDCAxy],
                                  VarManager::fgValues[VarManager::kKFPairDeviationFromPV], VarManager::fgValues[VarManager::kKFPairDeviationxyFromPV],
                                  VarManager::fgValues[VarManager::kKFMassGeoTop], VarManager::fgValues[VarManager::kKFChi2OverNDFGeoTop],
                                  VarManager::fgValues[VarManager::kVertexingTauzProjected], VarManager::fgValues[VarManager::kVertexingTauxyProjected],
                                  VarManager::fgValues[VarManager::kVertexingLzProjected], VarManager::fgValues[VarManager::kVertexingLxyProjected]);
              }
            }
          }
        }

        // Fill histograms
        bool isAmbiInBunch = false;
        bool isAmbiOutOfBunch = false;
        bool isCorrectPair = false;
        if (isCorrectAssocLeg1 && isCorrectAssocLeg2) {
          isCorrectPair = true;
        }

        for (int icut = 0; icut < ncuts; icut++) {
          if (twoTrackFilter & (1u << static_cast<uint32_t>(icut))) {
            isAmbiInBunch = (twoTrackFilter & (1u << 28u)) || (twoTrackFilter & (1u << 29u));
            isAmbiOutOfBunch = (twoTrackFilter & (1u << 30u)) || (twoTrackFilter & (1u << 31u));
            if (sign1 * sign2 < 0) {                                                                 // +- pairs
              fHistMan->FillHistClass(histNames[icut][0].Data(), dqefficiency_helpers::varValues()); // reconstructed, unmatched
              for (unsigned int isig = 0; isig < fRecMCSignals.size(); isig++) {                     // loop over MC signals
                if (mcDecision & (1u << isig)) {
                  promptNonPromptSepTable(VarManager::fgValues[VarManager::kMass], VarManager::fgValues[VarManager::kPt], VarManager::fgValues[VarManager::kEta], VarManager::fgValues[VarManager::kRap], VarManager::fgValues[VarManager::kPhi],
                                          VarManager::fgValues[VarManager::kVertexingTauxyProjected], VarManager::fgValues[VarManager::kVertexingTauxyProjectedPoleJPsiMass], VarManager::fgValues[VarManager::kVertexingTauzProjected], VarManager::fgValues[VarManager::kVertexingTauxyProjectedPoleJPsiMassRecalculatePV],
                                          VarManager::fgValues[VarManager::kVtxX], VarManager::fgValues[VarManager::kVtxY], VarManager::fgValues[VarManager::kVtxZ], VarManager::fgValues[VarManager::kDCAxy1], VarManager::fgValues[VarManager::kDCAz1], VarManager::fgValues[VarManager::kITSclusterMap1],
                                          VarManager::fgValues[VarManager::kTPCnSigmaEl1], VarManager::fgValues[VarManager::kDCAxy2], VarManager::fgValues[VarManager::kDCAz2], VarManager::fgValues[VarManager::kITSclusterMap2], VarManager::fgValues[VarManager::kTPCnSigmaEl2],
                                          isAmbiInBunch, isAmbiOutOfBunch, isCorrectPair, VarManager::fgValues[VarManager::kMultFT0A], VarManager::fgValues[VarManager::kMultFT0C], VarManager::fgValues[VarManager::kCentFT0M], VarManager::fgValues[VarManager::kVtxNcontribReal]);

                  fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][0].Data(), dqefficiency_helpers::varValues()); // matched signal

                  if (fConfigOptions.cfgQA) {
                    if (isCorrectAssocLeg1 && isCorrectAssocLeg2) { // correct track-collision association
                      fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][3].Data(), dqefficiency_helpers::varValues());
                    } else { // incorrect track-collision association
                      fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][4].Data(), dqefficiency_helpers::varValues());
                    }
                    if (isAmbiInBunch) { // ambiguous in bunch
                      fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][5].Data(), dqefficiency_helpers::varValues());
                      if (isCorrectAssocLeg1 && isCorrectAssocLeg2) {
                        fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][6].Data(), dqefficiency_helpers::varValues());
                      } else {
                        fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][7].Data(), dqefficiency_helpers::varValues());
                      }
                    }
                    if (isAmbiOutOfBunch) { // ambiguous out of bunch
                      fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][8].Data(), dqefficiency_helpers::varValues());
                      if (isCorrectAssocLeg1 && isCorrectAssocLeg2) {
                        fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][9].Data(), dqefficiency_helpers::varValues());
                      } else {
                        fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][10].Data(), dqefficiency_helpers::varValues());
                      }
                    }
                  }
                }
                if (fConfigOptions.cfgQA) {
                  if (isAmbiInBunch) {
                    fHistMan->FillHistClass(histNames[icut][3].Data(), dqefficiency_helpers::varValues());
                  }
                  if (isAmbiOutOfBunch) {
                    fHistMan->FillHistClass(histNames[icut][3 + 3].Data(), dqefficiency_helpers::varValues());
                  }
                }
              }
            } else {
              if (sign1 > 0) { // ++ pairs
                fHistMan->FillHistClass(histNames[icut][1].Data(), dqefficiency_helpers::varValues());
                for (unsigned int isig = 0; isig < fRecMCSignals.size(); isig++) { // loop over MC signals
                  if (mcDecision & (1u << isig)) {
                    fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][1].Data(), dqefficiency_helpers::varValues());
                  }
                }
                if (fConfigOptions.cfgQA) {
                  if (isAmbiInBunch) {
                    fHistMan->FillHistClass(histNames[icut][4].Data(), dqefficiency_helpers::varValues());
                  }
                  if (isAmbiOutOfBunch) {
                    fHistMan->FillHistClass(histNames[icut][4 + 3].Data(), dqefficiency_helpers::varValues());
                  }
                }
              } else { // -- pairs
                fHistMan->FillHistClass(histNames[icut][2].Data(), dqefficiency_helpers::varValues());
                for (unsigned int isig = 0; isig < fRecMCSignals.size(); isig++) { // loop over MC signals
                  if (mcDecision & (1u << isig)) {
                    fHistMan->FillHistClass(histNamesMC[icut * fRecMCSignals.size() + isig][2].Data(), dqefficiency_helpers::varValues());
                  }
                }
                if (fConfigOptions.cfgQA) {
                  if (isAmbiInBunch) {
                    fHistMan->FillHistClass(histNames[icut][5].Data(), dqefficiency_helpers::varValues());
                  }
                  if (isAmbiOutOfBunch) {
                    fHistMan->FillHistClass(histNames[icut][5 + 3].Data(), dqefficiency_helpers::varValues());
                  }
                }
              }
            }
            for (unsigned int iPairCut = 0; iPairCut < fPairCuts.size(); iPairCut++) {
              AnalysisCompositeCut cut = fPairCuts.at(iPairCut);
              if (!(cut.isSelected(dqefficiency_helpers::varValues()))) { // apply pair cuts
                continue;
              }
              if (sign1 * sign2 < 0) {
                fHistMan->FillHistClass(histNames[ncuts + icut * fPairCuts.size() + iPairCut][0].Data(), dqefficiency_helpers::varValues());
              } else {
                if (sign1 > 0) {
                  fHistMan->FillHistClass(histNames[ncuts + icut * fPairCuts.size() + iPairCut][1].Data(), dqefficiency_helpers::varValues());
                } else {
                  fHistMan->FillHistClass(histNames[ncuts + icut * fPairCuts.size() + iPairCut][2].Data(), dqefficiency_helpers::varValues());
                }
              }
            } // end loop (pair cuts)
          }
        } // end loop (cuts)
      } // end loop over pairs of track associations
    } // end loop over events
  }

  PresliceUnsorted<aod::McParticles> perReducedMcEvent = aod::mcparticle::mcCollisionId;

  // template <int TPairType, typename TEventsMC>
  template <int TPairType, uint32_t TEventFillMap, typename TEvents, typename TEventsMC>
  void runMCGen(TEvents const& events, TEventsMC const& mcEvents, McParticles const& mcTracks)
  {
    uint32_t mcDecision = 0;
    int isig = 0;

    // Loop over all MC single particles to fill generator level histograms, disregarding of whether they belong to selected reconstructed events or not
    for (const auto& mctrack : mcTracks) {
      for (const auto& sig : fGenMCSignals) {
        if (sig->CheckSignal(true, mctrack)) {
          VarManager::FillTrackMC(mcTracks, mctrack);
          fHistMan->FillHistClass(Form("MCTruthGen_%s", sig->GetName()), dqefficiency_helpers::varValues());
        }
      }
    }

    // make a vector of global indices of mc particles which fulfill the eFromJpsi signal definition (to speed up the two mc particle combinatorics)
    std::vector<uint64_t> eFromJpsiMcParticleIndices;

    // Now loop over reconstructed events to select only MC particles belonging to the same MC collision as the reconstructed event
    for (const auto& event : events) {
      if (!event.isEventSelected_bit(0)) {
        continue;
      }
      if (!event.has_mcCollision()) {
        continue;
      }

      eFromJpsiMcParticleIndices.clear();

      auto mcCollisionGlobalIndex = event.mcCollisionId();
      auto mcEvent = mcEvents.rawIteratorAt(mcCollisionGlobalIndex);

      // fill event information
      VarManager::FillEvent<TEventFillMap>(event);
      VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(mcEvent);
      VarManager::FillEventMCMatch(event, mcEvent);

      auto groupedMCTracks = mcTracks.sliceBy(perReducedMcEvent, mcCollisionGlobalIndex);
      groupedMCTracks.bindInternalIndicesTo(&mcTracks);

      for (const auto& track : groupedMCTracks) {

        auto trackRaw = mcTracks.rawIteratorAt(track.globalIndex());
        mcDecision = 0;
        isig = 0;
        for (const auto& sig : fGenMCSignals) {
          if (sig->CheckSignal(true, trackRaw)) {
            // check that the mc track belongs to the same mc collision as the reconstructed event
            if (track.mcCollisionId() != mcCollisionGlobalIndex) {
              continue;
            }

            VarManager::FillTrackMC(mcTracks, track);

            mcDecision |= (1u << static_cast<uint32_t>(isig));
            fHistMan->FillHistClass(Form("MCTruthGenSel_%s", sig->GetName()), dqefficiency_helpers::varValues());
            mcTruthTableEffi(VarManager::fgValues[VarManager::kMCPt], VarManager::fgValues[VarManager::kMCEta], VarManager::fgValues[VarManager::kMCY], VarManager::fgValues[VarManager::kMCPhi], VarManager::fgValues[VarManager::kMCVz], VarManager::fgValues[VarManager::kMCVtxZ], VarManager::fgValues[VarManager::kMultFT0A], VarManager::fgValues[VarManager::kMultFT0C], VarManager::fgValues[VarManager::kCentFT0M], VarManager::fgValues[VarManager::kVtxNcontribReal]);

            if (fConfigOptions.cfgMiniTree) {
              auto mcEventFromTrack = mcEvents.rawIteratorAt(trackRaw.mcCollisionId());
              dileptonMiniTreeGen(mcDecision, mcEventFromTrack.impactParameter(), trackRaw.pt(), trackRaw.eta(), trackRaw.phi(), -999, -999, -999);
            }
          }
          isig++;
        }
        if (fEFromJpsiSignal->CheckSignal(true, trackRaw)) {
          eFromJpsiMcParticleIndices.push_back(track.globalIndex());
        }
      }

      if (fHasTwoProngGenMCsignals) {
        // loop over combinations of the selected mc particles to fill generator level pair histograms
        for (const auto& t1 : eFromJpsiMcParticleIndices) {
          auto t1Raw = mcTracks.rawIteratorAt(t1);
          for (const auto& t2 : eFromJpsiMcParticleIndices) {
            if (t2 <= t1) {
              continue; // avoid double counting and self-pairing
            }

            auto t2Raw = mcTracks.rawIteratorAt(t2);

            mcDecision = 0;
            isig = 0;
            for (const auto& sig : fGenMCSignals) {
              if (sig->GetNProngs() != o2::dqconstants::TwoProng) { // NOTE: 2-prong signals required here
                continue;
              }
              if (sig->CheckSignal(true, t1Raw, t2Raw)) {
                mcDecision |= (1u << static_cast<uint32_t>(isig));
                VarManager::FillPairMC<TPairType>(t1Raw, t2Raw);
                // check if t1Raw and t2Raw have same mother to compute decay length related variables
                if (t1Raw.has_mothers() && t2Raw.has_mothers()) {
                  auto motherMCParticleT1 = t1Raw.template mothers_first_as<McParticles>();
                  auto motherMCParticleT2 = t2Raw.template mothers_first_as<McParticles>();
                  if (motherMCParticleT1 == motherMCParticleT2) {
                    auto mcEventFromTrack = mcEvents.rawIteratorAt(motherMCParticleT1.mcCollisionId());
                    std::array<double, 3> collVtxPos = {mcEventFromTrack.posX(), mcEventFromTrack.posY(), mcEventFromTrack.posZ()};
                    VarManager::FillTrackCollisionMC<TPairType>(motherMCParticleT1, collVtxPos, pdgDB->Mass(motherMCParticleT1.pdgCode()));
                  }
                }
                if (fConfigOptions.cfgMCtruthQA.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPairSel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgPseudoHEQA.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPseudoPolPairHESel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgPseudoCSQA.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPseudoPolPairCSSel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgPseudoRMQA.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPseudoPolPairRMSel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgTruthPbPbmidyHE.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairHESel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgTruthPbPbmidyCS.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairCSSel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgTruthPbPbmidyGJB1.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairGJB1Sel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgTruthPbPbmidyGJB2.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairGJB2Sel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgTruthPbPbmidyRM.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairRMSel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }
                if (fConfigOptions.cfgTruthPbPbmidyPhiTildeHE.value) {
                  fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairPhiTildeHESel_%s", sig->GetName()), dqefficiency_helpers::varValues());
                }

                if (fUsecfgMCGenAccCutsCut) {
                  for (const auto& cut : fcfgMCGenAccCutsCuts) {
                    if (cut->isSelected(dqefficiency_helpers::varValues())) {
                      if (fConfigOptions.cfgMCtruthQA.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPairSel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgPseudoHEQA.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPseudoPolPairHESel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgPseudoCSQA.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPseudoPolPairCSSel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgPseudoRMQA.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPseudoPolPairRMSel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }

                      if (fConfigOptions.cfgTruthPbPbmidyHE.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairHESel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgTruthPbPbmidyCS.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairCSSel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgTruthPbPbmidyGJB1.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairGJB1Sel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgTruthPbPbmidyGJB2.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairGJB2Sel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgTruthPbPbmidyRM.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairRMSel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                      if (fConfigOptions.cfgTruthPbPbmidyPhiTildeHE.value) {
                        fHistMan->FillHistClass(Form("MCTruthGenPoldielectronPbPbPairPhiTildeHESel_%s_%s", sig->GetName(), cut->GetName()), dqefficiency_helpers::varValues());
                      }
                    }
                  }
                }
                if (fConfigOptions.cfgMiniTree) {
                  // WARNING! To be checked
                  dileptonMiniTreeGen(mcDecision, -999, t1Raw.pt(), t1Raw.eta(), t1Raw.phi(), t2Raw.pt(), t2Raw.eta(), t2Raw.phi());
                }
              }
              isig++;
            }
          } // end loop over second mc particle
        } // end loop over first mc particle
      }

    } // end loop over reconstructed events
  }

  void processBarrelOnly(MyEventsSelected const& events, BCsWithTimestamps const& bcs,
                         soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts, aod::Prefilter> const& barrelAssocs,
                         MyBarrelTracksWithCovWithAmbiguities const& barrelTracks, McCollisions const& mcEvents, McParticles const& mcTracks)
  {
    runSameEventPairing<true, VarManager::kDecayToEE, GkEventFillMapWithMults, GkTrackFillMapWithCov>(events, bcs, trackAssocsPerCollision, barrelAssocs, barrelTracks, mcEvents, mcTracks);
    runMCGen<VarManager::kDecayToEE, GkEventFillMapWithMults>(events, mcEvents, mcTracks);
  }

  void processBarrelOnlyWithGlobalMults(MyEventsGlobalMultSelected const& events, BCsWithTimestamps const& bcs,
                                        soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts, aod::Prefilter> const& barrelAssocs,
                                        MyBarrelTracksWithCovWithAmbiguities const& barrelTracks, McCollisions const& mcEvents, McParticles const& mcTracks)
  {
    runSameEventPairing<true, VarManager::kDecayToEE, GkEventFillMapWithMults, GkTrackFillMapWithCov>(events, bcs, trackAssocsPerCollision, barrelAssocs, barrelTracks, mcEvents, mcTracks);
    runMCGen<VarManager::kDecayToEE, GkEventFillMapWithMults>(events, mcEvents, mcTracks);
  }

  void processBarrelPbPbOnly(MyEventsSelectedWithCentAndMults const& events, BCsWithTimestamps const& bcs,
                             soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts, aod::Prefilter> const& barrelAssocs,
                             MyBarrelTracksWithCovWithAmbiguities const& barrelTracks, soa::Join<aod::McCollisions, aod::McCollsExtra, aod::MultMCExtras> const& mcEvents, McParticles const& mcTracks)
  {
    runSameEventPairing<true, VarManager::kDecayToEE, GkEventFillMapWithCentAndMults, GkTrackFillMapWithCov>(events, bcs, trackAssocsPerCollision, barrelAssocs, barrelTracks, mcEvents, mcTracks);
    runMCGen<VarManager::kDecayToEE, GkEventFillMapWithCentAndMults>(events, mcEvents, mcTracks);
  }

  void processDummy(const MyEvents&)
  {
    // do nothing
  }

  PROCESS_SWITCH(AnalysisSameEventPairing, processBarrelOnly, "Run barrel only pairing", false);
  PROCESS_SWITCH(AnalysisSameEventPairing, processBarrelOnlyWithGlobalMults, "Run barrel only pairing with global track estimation", false);
  PROCESS_SWITCH(AnalysisSameEventPairing, processBarrelPbPbOnly, "Run barrel PbPb only pairing", false);
  PROCESS_SWITCH(AnalysisSameEventPairing, processDummy, "Dummy function, enabled only if none of the others are enabled", true);
};

// Combines dileptons with barrel or muon tracks for either resonance or correlation analyses
// Dileptons produced with all the selection cuts specified in the same-event pairing task are combined with the
//   tracks passing the fConfigTrackCut cut. The dileptons cuts from the same-event pairing task are auto-detected
struct AnalysisDileptonTrack {
  Produces<aod::BmesonCandidates> tableBMesons;
  OutputObj<THashList> fOutputList{"output"};

  struct : ConfigurableGroup {
    Configurable<std::string> cfgTrackCuts{"cfgTrackCuts", "kaonPID", "Comma separated list of track cuts to be correlated with the dileptons"};
    Configurable<float> cfgDileptonLowMass{"cfgDileptonLowMass", 2.8, "Low mass cut for the dileptons used in analysis"};
    Configurable<float> cfgDileptonHighMass{"cfgDileptonHighMass", 3.2, "High mass cut for the dileptons used in analysis"};
    Configurable<float> cfgDileptonLxyCut{"cfgDileptonLxyCut", 0.0, "Lxy cut for dileptons used in the triplet vertexing"};
    Configurable<bool> cfgUseKFVertexing{"cfgUseKFVertexing", false, "Use KF Particle for secondary vertex reconstruction (DCAFitter is used by default)"};
    Configurable<float> cfgDileptonLowpTCut{"cfgDileptonLowpTCut", 0.0, "Low pT cut for dileptons used in the triplet vertexing"};
    Configurable<float> cfgDileptonHighpTCut{"cfgDileptonHighpTCut", 1E5, "High pT cut for dileptons used in the triplet vertexing"};
    Configurable<std::string> cfgDileptonTrackHistogramsSubgroups{"cfgDileptonTrackHistogramsSubgroups", "invmass,vertexing", "Comma separated list of dilepton-track histogram subgroups"};
    Configurable<std::string> cfgAddJSONHistograms{"cfgAddJSONHistograms", "", "Histograms in JSON format"};
    Configurable<bool> cfgPublishTripletTable{"cfgPublishTripletTable", false, "Publish the triplet tables, BmesonCandidates"};
  } fConfigOptions;

  struct : ConfigurableGroup {
    Configurable<bool> cfgUseRemoteField{"cfgUseRemoteField", false, "Chose whether to fetch the magnetic field from ccdb or set it manually"};
    Configurable<std::string> cfggrpmagPath{"cfggrpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
    Configurable<float> cfgMagField{"cfgMagField", 5.0f, "Manually set magnetic field"};
    Configurable<std::string> cfgCcdbUrl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};                                                                                                                                  // o2-linter: disable=name/configurable (Backward compatibility)
    Configurable<int64_t> fConfigNoLaterThan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"}; // o2-linter: disable=name/configurable (Backward compatibility)
    Configurable<std::string> geoPath{"geoPath", "GLO/Config/GeometryAligned", "Path of the geometry file"};
  } fConfigCCDBOptions;

  struct : ConfigurableGroup {
    Configurable<std::string> cfgMCRecSignals{"cfgMCRecSignals", "", "Comma separated list of MC signals (reconstructed)"};
    Configurable<std::string> cfgMCGenSignals{"cfgMCGenSignals", "", "Comma separated list of MC signals (generated)"};
    Configurable<std::string> cfgMCcfgMCRecSignalsJSON{"cfgMCcfgMCRecSignalsJSON", "", "Additional list of MC signals (reconstructed) via JSON"};
    Configurable<std::string> cfgMCGenSignalsJSON{"cfgMCGenSignalsJSON", "", "Comma separated list of MC signals (generated) via JSON"};
    Configurable<int> cfgMCGenSignalDileptonLegPos{"cfgMCGenSignalDileptonLegPos", 0, "generator level positive dilepton leg signal (bit number according to table-maker)"};
    Configurable<int> cfgMCGenSignalDileptonLegNeg{"cfgMCGenSignalDileptonLegNeg", 0, "generator level negative dilepton leg signal (bit number according to table-maker)"};
    Configurable<int> cfgMCGenSignalHadron{"cfgMCGenSignalHadron", 0, "generator level associated hadron signal (bit number according to table-maker)"};
    Configurable<float> cfgMCGenDileptonLegPtMin{"cfgMCGenDileptonLegPtMin", 1.0f, "minimum pt for the dilepton leg"};
    Configurable<float> cfgMCGenHadronPtMin{"cfgMCGenHadronPtMin", 1.0f, "minimum pt for the hadron"};
    Configurable<float> cfgMCGenDileptonLegEtaAbs{"cfgMCGenDileptonLegEtaAbs", 0.9f, "eta abs range for the dilepton leg"};
    Configurable<float> cfgMCGenHadronEtaAbs{"cfgMCGenHadronEtaAbs", 0.9f, "eta abs range for the hadron"};
    Configurable<bool> cfgUseMCRapcut{"cfgUseMCRapcut", false, "Use Rap cut for dileptons used in the triplet vertexing(reconstructed)"};
    Configurable<std::string> cfgMCGenSignalDileptonLegJSON{"cfgMCGenSignalDileptonLegJSON", "", "generator level dilepton leg signal (JSON format), used for MC level combinatorics"};
    Configurable<std::string> cfgMCGenSignalHadronJSON{"cfgMCGenSignalHadronJSON", "", "generator level hadron signal (JSON format), used for MC level combinatorics"};
  } fConfigMCOptions;

  int fCurrentRun = 0; // needed to detect if the run changed and trigger update of calibrations etc.
  int fNCuts = 0;
  int fNLegCuts = 0;
  int fNPairCuts = 0;
  int fNCommonTrackCuts = 0;
  std::map<int, int> fCommonTrackCutMap;
  uint32_t fTrackCutBitMap = 0; // track cut bit mask to be used in the selection of tracks associated with dileptons
  // vector for single-lepton and track cut names for easy access when calling FillHistogramList()
  std::vector<TString> fTrackCutNames;
  std::vector<TString> fLegCutNames;
  // vector for pair cut names, used mainly for pairs built via the asymmetric pairing task
  std::vector<TString> fPairCutNames;
  std::vector<TString> fCommonPairCutNames;

  Service<o2::ccdb::BasicCCDBManager> fCCDB{};

  // TODO: The filter expressions seem to always use the default value of configurables, not the values from the actual configuration file
  Filter eventFilter = aod::dqanalysisflags::isEventSelected > static_cast<uint32_t>(0);
  Filter dileptonFilter = aod::reducedpair::pt > fConfigOptions.cfgDileptonLowpTCut&& aod::reducedpair::pt<fConfigOptions.cfgDileptonHighpTCut && aod::reducedpair::mass> fConfigOptions.cfgDileptonLowMass&& aod::reducedpair::mass<fConfigOptions.cfgDileptonHighMass && aod::reducedpair::sign == 0 && aod::reducedpair::lxy> fConfigOptions.cfgDileptonLxyCut;
  Filter filterBarrel = aod::dqanalysisflags::isBarrelSelected > static_cast<uint32_t>(0);
  // Filter filterMuon = aod::dqanalysisflags::isMuonSelected > static_cast<uint32_t>(0);

  // use two values array to avoid mixing up the quantities
  float* fValuesDilepton = nullptr;
  float* fValuesHadron = nullptr;
  HistogramManager* fHistMan = nullptr;

  std::vector<MCSignal*> fRecMCSignals;
  std::vector<MCSignal*> fGenMCSignals;
  MCSignal* fDileptonLegSignal = nullptr;
  MCSignal* fHadronSignal = nullptr;

  void init(o2::framework::InitContext& context)
  {
    bool isBarrel = context.mOptions.get<bool>("processBarrel");
    // bool isBarrelAsymmetric = context.mOptions.get<bool>("processDstarToD0Pi");
    // bool isMuon = context.mOptions.get<bool>("processMuonSkimmed");
    bool isMCGen = context.mOptions.get<bool>("processMCGen");
    bool isDummy = context.mOptions.get<bool>("processDummy");
    bool isAnyProcessEnableed = isBarrel || isMCGen;

    if (isDummy && isAnyProcessEnableed) {
      LOG(fatal) << o2::dqconstants::messages::DummyAndProcessError;
    }

    if (isDummy) {
      LOG(info) << o2::dqconstants::messages::DummyEnabled;
      return;
    }

    fCurrentRun = 0;

    fCCDB->setURL(fConfigCCDBOptions.cfgCcdbUrl.value);
    fCCDB->setCaching(true);
    fCCDB->setLocalObjectValidityChecking();
    fCCDB->setCreatedNotAfter(fConfigCCDBOptions.fConfigNoLaterThan.value);
    if (!o2::base::GeometryManager::isGeometryLoaded()) {
      fCCDB->get<TGeoManager>(fConfigCCDBOptions.geoPath);
    }

    fValuesDilepton = new float[VarManager::kNVars];
    fValuesHadron = new float[VarManager::kNVars];
    fTrackCutBitMap = 0;
    VarManager::SetDefaultVarNames();
    fHistMan = new HistogramManager("analysisHistos", "aa", VarManager::kNVars);
    fHistMan->SetUseDefaultVariableNames(true);
    fHistMan->SetDefaultVarNames(dqefficiency_helpers::varNames(), dqefficiency_helpers::varUnits());

    TString sigNamesStr = fConfigMCOptions.cfgMCRecSignals.value;
    std::unique_ptr<TObjArray> objRecSigArray(sigNamesStr.Tokenize(","));
    if (!sigNamesStr.IsNull()) {
      for (int isig = 0; isig < objRecSigArray->GetEntries(); ++isig) {
        MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(objRecSigArray->At(isig)->GetName());
        if (sig) {
          if (sig->GetNProngs() != o2::dqconstants::ThreeProng) {
            LOG(fatal) << "Signal at reconstructed level requested (" << sig->GetName() << ") " << "does not have 3 prongs! Fix it";
          }
          fRecMCSignals.push_back(sig);
        } else {
          LOG(fatal) << "Signal at reconstructed level requested (" << objRecSigArray->At(isig)->GetName() << ") " << "could not be retrieved from the library! -> skipped";
        }
      }
    }

    // Add the reco MCSignals from the JSON config
    TString addMCSignalsStr = fConfigMCOptions.cfgMCcfgMCRecSignalsJSON.value;
    if (addMCSignalsStr != "") {
      std::vector<MCSignal*> addMCSignals = dqmcsignals::GetMCSignalsFromJSON(addMCSignalsStr.Data());
      for (const auto& mcIt : addMCSignals) {
        if (mcIt->GetNProngs() != o2::dqconstants::ThreeProng) {
          LOG(fatal) << "Signal at reconstructed level requested (" << mcIt->GetName() << ") " << "does not have 3 prongs! Fix it";
        }
        fRecMCSignals.push_back(mcIt);
      }
    }

    TString mcSignalStr = fConfigMCOptions.cfgMCGenSignalDileptonLegJSON.value;
    if (mcSignalStr != "") {
      std::vector<MCSignal*> addMCSignals = dqmcsignals::GetMCSignalsFromJSON(mcSignalStr.Data());
      fDileptonLegSignal = addMCSignals.at(0);
    } else {
      fDileptonLegSignal = nullptr;
    }
    mcSignalStr = fConfigMCOptions.cfgMCGenSignalHadronJSON.value;
    if (mcSignalStr != "") {
      std::vector<MCSignal*> addMCSignals = dqmcsignals::GetMCSignalsFromJSON(mcSignalStr.Data());
      fHadronSignal = addMCSignals.at(0);
    } else {
      fHadronSignal = nullptr;
    }

    // Add histogram classes for each specified MCsignal at the generator level
    // TODO: create a std::vector of hist classes to be used at Fill time, to avoid using Form in the process function
    TString sigGenNamesStr = fConfigMCOptions.cfgMCGenSignals.value;
    std::unique_ptr<TObjArray> objGenSigArray(sigGenNamesStr.Tokenize(","));
    for (int isig = 0; isig < objGenSigArray->GetEntries(); isig++) {
      MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(objGenSigArray->At(isig)->GetName());
      if (sig) {
        if (sig->GetNProngs() == 1) { // NOTE: 1-prong signals required
          fGenMCSignals.push_back(sig);
        }
      }
    }

    // Add the gen MCSignals from the JSON config
    addMCSignalsStr = fConfigMCOptions.cfgMCGenSignalsJSON.value;
    if (addMCSignalsStr != "") {
      std::vector<MCSignal*> addMCSignals = dqmcsignals::GetMCSignalsFromJSON(addMCSignalsStr.Data());
      for (const auto& mcIt : addMCSignals) {
        if (mcIt->GetNProngs() == 1) {
          fGenMCSignals.push_back(mcIt);
        }
      }
    }

    // For each track/muon selection used to produce dileptons, create a separate histogram directory using the
    // name of the track/muon cut.

    // Get the list of single track and muon cuts computed in the dedicated tasks upstream
    // We need this to know the order in which they were computed, and also to make sure that in this task we do not ask
    //   for cuts which were not computed (in which case this will trigger a fatal)
    string cfgTrackSelectionTrackCuts;
    if (isBarrel /*|| isBarrelAsymmetric*/) {
      getTaskOptionValue<string>(context, "analysis-track-selection", "cfgTrackCuts", cfgTrackSelectionTrackCuts, false);
    }
    TObjArray* cfgTrackSelectionObjArrayTrackCuts = nullptr;
    if (!cfgTrackSelectionTrackCuts.empty()) {
      cfgTrackSelectionObjArrayTrackCuts = TString(cfgTrackSelectionTrackCuts).Tokenize(",");
    }
    // get also the list of cuts specified via the JSON parameters
    if (isBarrel /*|| isBarrelAsymmetric*/) {
      getTaskOptionValue<string>(context, "analysis-track-selection", "cfgBarrelTrackCutsJSON", cfgTrackSelectionTrackCuts, false);
    }
    if (!cfgTrackSelectionTrackCuts.empty()) {
      if (cfgTrackSelectionObjArrayTrackCuts == nullptr) {
        cfgTrackSelectionObjArrayTrackCuts = new TObjArray();
      }
      std::vector<AnalysisCut*> addTrackCuts = dqcuts::getCutsFromJSON(cfgTrackSelectionTrackCuts.data());
      for (const auto& t : addTrackCuts) {
        auto tempObjStr = new TObjString(t->GetName());
        cfgTrackSelectionObjArrayTrackCuts->Add(tempObjStr);
      }
    }
    if (cfgTrackSelectionObjArrayTrackCuts->GetEntries() == 0) {
      LOG(fatal) << " No track cuts found in the barrel or muon upstream tasks";
    }
    // store all the computed track cut names in a vector
    for (int icut = 0; icut < cfgTrackSelectionObjArrayTrackCuts->GetEntries(); icut++) {
      fTrackCutNames.push_back(cfgTrackSelectionObjArrayTrackCuts->At(icut)->GetName());
    }
    // get the list of associated track cuts to be combined with the dileptons,
    //   check that these were computed upstream, and create a bit mask
    TObjArray* cfgDileptonTrackObjArrayTrackCuts = nullptr;
    if (!fConfigOptions.cfgTrackCuts.value.empty()) {
      cfgDileptonTrackObjArrayTrackCuts = TString(fConfigOptions.cfgTrackCuts.value).Tokenize(",");
    } else {
      LOG(fatal) << " No track cuts specified! Check it out!";
    }
    // loop over these cuts and check they were computed upstream (otherwise trigger a fatal)
    for (int icut = 0; icut < cfgDileptonTrackObjArrayTrackCuts->GetEntries(); icut++) {
      if (!cfgTrackSelectionObjArrayTrackCuts->FindObject(cfgDileptonTrackObjArrayTrackCuts->At(icut)->GetName())) {
        LOG(fatal) << "Specified track cut (" << cfgDileptonTrackObjArrayTrackCuts->At(icut)->GetName() << ") not found in the list of computed cuts by the single barrel / muon selection tasks";
      }
    }
    // loop over all the upstream cuts and make a bit mask for the track cuts specified in this task
    for (int icut = 0; icut < cfgTrackSelectionObjArrayTrackCuts->GetEntries(); icut++) {
      if (cfgDileptonTrackObjArrayTrackCuts->FindObject(cfgTrackSelectionObjArrayTrackCuts->At(icut)->GetName())) {
        fTrackCutBitMap |= (1u << static_cast<uint32_t>(icut));
      }
    }
    // finally, store the total number of upstream tasks, for easy access
    fNCuts = fTrackCutNames.size();

    // get the cuts employed for same-event pairing
    // NOTE: The track/muon cuts in analysis-same-event-pairing are used to select electrons/muons to build dielectrons/dimuons
    // NOTE: The cfgPairCuts in analysis-same-event-pairing are used to apply an additional selection on top of the already produced dileptons
    //        but this is only used for histograms, not for the produced dilepton tables
    string cfgPairingTrackCuts;
    string cfgPairingPairCuts;
    string cfgPairingCommonTrackCuts;

    if (isBarrel) {
      getTaskOptionValue<string>(context, "analysis-same-event-pairing", "cfgTrackCuts", cfgPairingTrackCuts, false);
      getTaskOptionValue<string>(context, "analysis-same-event-pairing", "cfgPairCuts", cfgPairingPairCuts, false);
    }

    if (cfgPairingTrackCuts.empty()) {
      LOG(fatal) << "There are no dilepton cuts specified in the upstream in the same-event-pairing or asymmetric-pairing";
    }

    // If asymmetric pair is used, it may have common track cuts
    TString cfgPairingStrCommonTrackCuts = cfgPairingCommonTrackCuts;
    if (!cfgPairingStrCommonTrackCuts.IsNull()) { // if common track cuts
      std::unique_ptr<TObjArray> objArrayCommon(cfgPairingStrCommonTrackCuts.Tokenize(","));
      fNCommonTrackCuts = objArrayCommon->GetEntries();
      for (int icut = 0; icut < fNCommonTrackCuts; ++icut) {
        for (int iicut = 0; iicut < cfgTrackSelectionObjArrayTrackCuts->GetEntries(); iicut++) {
          if (std::strcmp(cfgTrackSelectionObjArrayTrackCuts->At(iicut)->GetName(), objArrayCommon->At(icut)->GetName()) == 0) {
            fCommonTrackCutMap[icut] = iicut;
            fCommonPairCutNames.push_back(objArrayCommon->At(icut)->GetName());
          }
        }
      }
    } // end if (common cuts)

    // Get also the pair cuts specified via the JSON parameters
    /*if (isBarrelAsymmetric) {
      getTaskOptionValue<string>(context, "analysis-asymmetric-pairing", "cfgPairCutsJSON", cfgPairingPairCutsJSON, false);
      TString addPairCutsStr = cfgPairingPairCutsJSON;
      if (addPairCutsStr != "") {
        std::vector<AnalysisCut*> addPairCuts = dqcuts::getCutsFromJSON(addPairCutsStr.Data());
        for (const auto& t : addPairCuts) {
          cfgPairingPairCuts += Form(",%s", t->GetName());
        }
      }
    }*/

    std::unique_ptr<TObjArray> objArrayPairCuts(TString(cfgPairingPairCuts).Tokenize(","));
    fNPairCuts = objArrayPairCuts->GetEntries();
    for (int j = 0; j < fNPairCuts; j++) {
      fPairCutNames.push_back(objArrayPairCuts->At(j)->GetName());
    }

    // array of single lepton cuts specified in the same-analysis-pairing task
    std::unique_ptr<TObjArray> cfgPairingObjArrayTrackCuts(TString(cfgPairingTrackCuts).Tokenize(","));
    fNLegCuts = fNCuts;

    // loop over single lepton cuts
    if (isBarrel) {
      for (int icut = 0; icut < fNLegCuts; ++icut) {

        TString pairLegCutName;

        // here we check that this cut is one of those used for building the dileptons
        if (!cfgPairingObjArrayTrackCuts->FindObject(fTrackCutNames[icut].Data())) {
          continue;
        }

        pairLegCutName = fTrackCutNames[icut].Data();
        fLegCutNames.push_back(pairLegCutName);

        // define dilepton histograms
        defineHistograms(fHistMan, Form("DileptonsSelected_%s", pairLegCutName.Data()), "barrel,vertexing");

        // loop over track cuts and create dilepton - track histogram directories
        for (int iCutTrack = 0; iCutTrack < fNCuts; iCutTrack++) {

          // here we check that this track cut is one of those required to associate with the dileptons
          if ((fTrackCutBitMap & (1u << static_cast<uint32_t>(iCutTrack))) == 0) {
            continue;
          }

          defineHistograms(fHistMan, Form("DileptonTrack_%s_%s", pairLegCutName.Data(), fTrackCutNames[iCutTrack].Data()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
          for (const auto& sig : fRecMCSignals) {
            defineHistograms(fHistMan, Form("DileptonTrackMCMatched_%s_%s_%s", pairLegCutName.Data(), fTrackCutNames[iCutTrack].Data(), sig->GetName()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
          }

          if (!cfgPairingStrCommonTrackCuts.IsNull()) {
            std::unique_ptr<TObjArray> objArrayCommon(cfgPairingStrCommonTrackCuts.Tokenize(","));
            for (int iCommonCut = 0; iCommonCut < fNCommonTrackCuts; ++iCommonCut) {
              defineHistograms(fHistMan, Form("DileptonsSelected_%s_%s", pairLegCutName.Data(), fCommonPairCutNames[iCommonCut].Data()), "barrel,vertexing");
              defineHistograms(fHistMan, Form("DileptonTrack_%s_%s_%s", pairLegCutName.Data(), fCommonPairCutNames[iCommonCut].Data(), fTrackCutNames[iCutTrack].Data()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
              for (const auto& sig : fRecMCSignals) {
                defineHistograms(fHistMan, Form("DileptonTrackMCMatched_%s_%s_%s_%s", pairLegCutName.Data(), fCommonPairCutNames[iCommonCut].Data(), fTrackCutNames[iCutTrack].Data(), sig->GetName()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
              }
            }
          }

          if (fNPairCuts != 0) {

            for (int iPairCut = 0; iPairCut < fNPairCuts; ++iPairCut) {
              defineHistograms(fHistMan, Form("DileptonsSelected_%s_%s", pairLegCutName.Data(), fPairCutNames[iPairCut].Data()), "barrel,vertexing");
              defineHistograms(fHistMan, Form("DileptonTrack_%s_%s_%s", pairLegCutName.Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iCutTrack].Data()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
              for (const auto& sig : fRecMCSignals) {
                defineHistograms(fHistMan, Form("DileptonTrackMCMatched_%s_%s_%s_%s", pairLegCutName.Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iCutTrack].Data(), sig->GetName()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
              }

              if (!cfgPairingStrCommonTrackCuts.IsNull()) {
                std::unique_ptr<TObjArray> objArrayCommon(cfgPairingStrCommonTrackCuts.Tokenize(","));
                for (int iCommonCut = 0; iCommonCut < fNCommonTrackCuts; ++iCommonCut) {
                  defineHistograms(fHistMan, Form("DileptonsSelected_%s_%s_%s", pairLegCutName.Data(), fCommonPairCutNames[iCommonCut].Data(), fPairCutNames[iPairCut].Data()), "barrel,vertexing");
                  defineHistograms(fHistMan, Form("DileptonTrack_%s_%s_%s_%s", pairLegCutName.Data(), fCommonPairCutNames[iCommonCut].Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iCutTrack].Data()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
                  for (const auto& sig : fRecMCSignals) {
                    defineHistograms(fHistMan, Form("DileptonTrack_%s_%s_%s_%s_%s", pairLegCutName.Data(), fCommonPairCutNames[iCommonCut].Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iCutTrack].Data(), sig->GetName()), fConfigOptions.cfgDileptonTrackHistogramsSubgroups.value.data());
                  }
                }
              }
            }
          }
        } // end loop over track cuts to be combined with dileptons / di-tracks
      } // end loop over pair leg track cuts
    } // end if (isBarrel || isBarrelAsymmetric || isMuon)

    if (isMCGen) {
      for (const auto& sig : fGenMCSignals) {
        defineHistograms(fHistMan, Form("MCTruthGen_%s", sig->GetName()), "");
        defineHistograms(fHistMan, Form("MCTruthGenSel_%s", sig->GetName()), "");
      }
      for (const auto& sig : fRecMCSignals) {
        defineHistograms(fHistMan, Form("MCTruthGenSelBR_%s", sig->GetName()), "");
        defineHistograms(fHistMan, Form("MCTruthGenSelBRAccepted_%s", sig->GetName()), "");
      }
    }

    TString addHistsStr = fConfigOptions.cfgAddJSONHistograms.value;
    if (addHistsStr != "") {
      dqhistograms::AddHistogramsFromJSON(fHistMan, addHistsStr.Data());
    }
    VarManager::SetUseVars(fHistMan->GetUsedVars());
    fOutputList.setObject(fHistMan->GetMainHistogramList());
    LOG(info) << "AnalysisDileptonTrack::init() completed";
  }

  // init parameters from CCDB
  void initParamsFromCCDB(uint64_t timestamp)
  {
    LOG(info) << "AnalysisDileptonTrack::initParamsFromCCDB() called for timestamp=" << timestamp;
    if (fConfigCCDBOptions.cfgUseRemoteField.value) {
      auto grpmag = fCCDB->getForTimeStamp<o2::parameters::GRPMagField>(fConfigCCDBOptions.cfggrpmagPath.value, timestamp);
      float cfgMagField = 0.0;
      if (grpmag != nullptr) {
        cfgMagField = grpmag->getNominalL3Field();
      } else {
        LOGF(fatal, "GRP object is not available in CCDB at timestamp=%llu", timestamp);
      }
      if (fConfigOptions.cfgUseKFVertexing.value) {
        VarManager::SetupThreeProngKFParticle(cfgMagField);
      } else {
        VarManager::SetupThreeProngDCAFitter(cfgMagField, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, false); // TODO: get these parameters from Configurables
      }
    } else {
      if (fConfigOptions.cfgUseKFVertexing.value) {
        VarManager::SetupThreeProngKFParticle(fConfigCCDBOptions.cfgMagField.value);
      } else {
        VarManager::SetupThreeProngDCAFitter(fConfigCCDBOptions.cfgMagField.value, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, false); // TODO: get these parameters from Configurables
      }
    }
    LOG(info) << "AnalysisDileptonTrack::initParamsFromCCDB() completed";
  }

  // Template function to run pair - hadron combinations
  template <int TCandidateType, uint32_t TEventFillMap, uint32_t TTrackFillMap, typename TEvent, typename TBCs, typename TTracks, typename TDileptons>
  void runDileptonHadron(TEvent const& event, TBCs const& /*bcs*/, soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts> const& assocs, TTracks const& tracks, TDileptons const& dileptons, McCollisions const& /*mcEvents*/, McParticles const& mcTracks)
  {
    VarManager::ResetValues(0, VarManager::kNVars, fValuesHadron);
    VarManager::ResetValues(0, VarManager::kNVars, fValuesDilepton);
    VarManager::FillEvent<TEventFillMap>(event, fValuesHadron);
    VarManager::FillEvent<TEventFillMap>(event, fValuesDilepton);
    if (event.has_mcCollision()) {
      auto mcEvent = event.mcCollision();
      VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(mcEvent, fValuesHadron);
      VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(mcEvent, fValuesDilepton);

      VarManager::FillEventMCMatch(event, mcEvent, fValuesHadron);
      VarManager::FillEventMCMatch(event, mcEvent, fValuesDilepton);
    }

    auto mcDecision = static_cast<uint32_t>(0);
    size_t isig = 0;

    auto bc = event.template bc_as<TBCs>();

    for (const auto& dilepton : dileptons) {
      // get full track info of tracks based on the index
      auto lepton1 = tracks.rawIteratorAt(dilepton.index0Id());
      auto lepton2 = tracks.rawIteratorAt(dilepton.index1Id());
      if (!lepton1.has_mcParticle() || !lepton2.has_mcParticle()) {
        continue;
      }
      auto lepton1MC = lepton1.mcParticle();
      auto lepton2MC = lepton2.mcParticle();
      // Check that the dilepton has zero charge
      if (dilepton.sign() != 0) {
        continue;
      }

      VarManager::FillTrack<GkDileptonFillMap>(dilepton, fValuesDilepton);

      // fill selected dilepton histograms for each specified selection
      for (int icut = 0; icut < fNLegCuts; icut++) {

        if (!dilepton.filterMap_bit(icut)) {
          continue;
        }

        // regular dileptons
        fHistMan->FillHistClass(Form("DileptonsSelected_%s", fLegCutNames[icut].Data()), fValuesDilepton);
        // other pairs, e.g.: D0s
        if constexpr (TCandidateType == VarManager::kDstarToD0KPiPi) { // Dielectrons and Dimuons don't have the PairFilterMap column
          for (int iCommonCut = 0; iCommonCut < fNCommonTrackCuts; iCommonCut++) {
            if (dilepton.commonFilterMap_bit(fCommonTrackCutMap[iCommonCut])) {
              fHistMan->FillHistClass(Form("DileptonsSelected_%s_%s", fLegCutNames[icut].Data(), fCommonPairCutNames[iCommonCut].Data()), fValuesDilepton);
            }
          }
          for (int iPairCut = 0; iPairCut < fNPairCuts; iPairCut++) {
            if (dilepton.pairFilterMap_bit(iPairCut)) {
              fHistMan->FillHistClass(Form("DileptonsSelected_%s_%s", fLegCutNames[icut].Data(), fPairCutNames[icut].Data()), fValuesDilepton);
              for (int iCommonCut = 0; iCommonCut < fNCommonTrackCuts; iCommonCut++) {
                if (dilepton.commonFilterMap_bit(fCommonTrackCutMap[iCommonCut])) {
                  fHistMan->FillHistClass(Form("DileptonsSelected_%s_%s_%s", fLegCutNames[icut].Data(), fCommonPairCutNames[iCommonCut].Data(), fPairCutNames[icut].Data()), fValuesDilepton);
                }
              }
            }
          }
        }
      }

      // loop over track associations
      for (const auto& assoc : assocs) {
        VarManager::ResetValues(0, VarManager::kNVars, fValuesHadron);
        // VarManager::ResetValues(0, VarManager::kNVars, fValuesDilepton);

        uint32_t trackSelection = 0;
        if constexpr (TCandidateType == VarManager::kBtoJpsiEEK) {
          // check the cuts fulfilled by this candidate track; if none just continue
          trackSelection = (assoc.isBarrelSelected_raw() & fTrackCutBitMap);
          if (!trackSelection) {
            continue;
          }
          // get the track from this association
          // auto track = assoc.template track_as<TTracks>();
          auto track = tracks.rawIteratorAt(assoc.trackId());
          // check that this track is not included in the current dilepton
          if (track.globalIndex() == dilepton.index0Id() || track.globalIndex() == dilepton.index1Id()) {
            continue;
          }
          // compute needed quantities
          VarManager::FillDileptonHadron(dilepton, track, fValuesHadron);
          VarManager::FillDileptonTrackVertexing<TCandidateType, TEventFillMap, TTrackFillMap>(event, lepton1, lepton2, track, fValuesHadron);
          if (!track.has_mcParticle()) {
            continue;
          }
          auto trackMC = track.mcParticle();
          mcDecision = 0;
          isig = 0;
          for (auto sig = fRecMCSignals.begin(); sig != fRecMCSignals.end(); sig++, isig++) {
            if ((*sig)->CheckSignal(true, lepton1MC, lepton2MC, trackMC)) {
              mcDecision |= (1u << isig);
            }
          }

          // Find and fill MC truth values for the B hadron corresponding to this MC triplet (lepton1MC, lepton2MC, trackMC)
          // The assumption is that the triplet was created by the decay of a B hadron, and the trackMC is one of
          //  its daughters, same as the two leptons.
          auto currentMCParticle = trackMC;
          if (mcDecision > 0) {
            while (true) {
              if (currentMCParticle.has_mothers()) {
                currentMCParticle = currentMCParticle.template mothers_first_as<McParticles>();
                if (std::abs(currentMCParticle.pdgCode()) > o2::dqconstants::defaults::BMesonsMin && std::abs(currentMCParticle.pdgCode()) < o2::dqconstants::defaults::BMesonsMax) {
                  VarManager::FillTrackMC(mcTracks, currentMCParticle, fValuesHadron);
                  break;
                }
              } else {
                break;
              }
            }
            // fill mc truth vertexing (for the associated track as this will have a displaced vertex, while the B hadron is produced in the PV)
            VarManager::FillTrackCollisionMC<VarManager::kBtoJpsiEEK, GkEventFillMapWithMults>(trackMC, currentMCParticle, event.mcCollision(), fValuesHadron);
          }

          // table to be written out for ML analysis
          if (mcDecision > 0 && fConfigOptions.cfgPublishTripletTable.value) {
            tableBMesons(bc.runNumber(), event.globalIndex(), bc.timestamp(), fValuesHadron[VarManager::kPairMass], dilepton.mass(), fValuesHadron[VarManager::kDeltaMass], fValuesHadron[VarManager::kPairPt], fValuesHadron[VarManager::kPairEta], fValuesHadron[VarManager::kPairPhi], fValuesHadron[VarManager::kPairRap],
                         fValuesHadron[VarManager::kVertexingLxy], fValuesHadron[VarManager::kVertexingLxyErr],
                         fValuesHadron[VarManager::kVertexingLxyz], fValuesHadron[VarManager::kVertexingLxyzErr],
                         fValuesHadron[VarManager::kVertexingLz], fValuesHadron[VarManager::kVertexingLzErr],
                         fValuesHadron[VarManager::kVertexingTauxy], fValuesHadron[VarManager::kVertexingTauxyErr],
                         fValuesHadron[VarManager::kVertexingTauz], fValuesHadron[VarManager::kVertexingTauzErr],
                         fValuesHadron[VarManager::kCosPointingAngle], fValuesHadron[VarManager::kVertexingChi2PCA],
                         track.globalIndex(), lepton1.globalIndex(), lepton2.globalIndex(),
                         track.tpcInnerParam(), track.eta(), dilepton.pt(), dilepton.eta(), lepton1.tpcInnerParam(), lepton1.eta(), lepton2.tpcInnerParam(), lepton2.eta(),
                         track.tpcNSigmaKa(), track.tpcNSigmaPi(), track.tpcNSigmaPr(), track.tofNSigmaKa(),
                         lepton1.tpcNSigmaEl(), lepton1.tpcNSigmaPi(), lepton1.tpcNSigmaPr(),
                         lepton2.tpcNSigmaEl(), lepton2.tpcNSigmaPi(), lepton2.tpcNSigmaPr(),
                         track.itsClusterMap(), lepton1.itsClusterMap(), lepton2.itsClusterMap(),
                         track.itsChi2NCl(), lepton1.itsChi2NCl(), lepton2.itsChi2NCl(),
                         track.tpcNClsFound(), lepton1.tpcNClsFound(), lepton2.tpcNClsFound(),
                         track.tpcChi2NCl(), lepton1.tpcChi2NCl(), lepton2.tpcChi2NCl(),
                         dilepton.filterMap_raw(), trackSelection,
                         fValuesHadron[VarManager::kMCVertexingLxy], fValuesHadron[VarManager::kMCVertexingLxyz], fValuesHadron[VarManager::kMCVertexingLz],
                         fValuesHadron[VarManager::kMCVertexingTauxy], fValuesHadron[VarManager::kMCVertexingTauz], fValuesHadron[VarManager::kMCCosPointingAngle],
                         mcDecision);
          }
        }

        if constexpr (TCandidateType == VarManager::kDstarToD0KPiPi) {
          trackSelection = (assoc.isBarrelSelected_raw() & fTrackCutBitMap);
          if (!trackSelection) {
            continue;
          }

          auto track = assoc.template track_as<TTracks>();
          if (track.globalIndex() == dilepton.index0Id() || track.globalIndex() == dilepton.index1Id()) {
            continue;
          }
          // Check that the charge combination makes sense for D*+ -> D0 pi+ or D*- -> D0bar pi-
          if (!((track.sign() == 1 && lepton1.sign() == -1 && lepton2.sign() == 1) || (track.sign() == -1 && lepton1.sign() == 1 && lepton2.sign() == -1))) {
            continue;
          }

          VarManager::FillDileptonHadron(dilepton, track, fValuesHadron);
          VarManager::FillDileptonTrackVertexing<TCandidateType, TEventFillMap, TTrackFillMap>(event, lepton1, lepton2, track, fValuesHadron);

          if (!track.has_mcParticle()) {
            continue;
          }

          auto trackMC = track.mcParticle();
          mcDecision = 0;
          isig = 0;

          for (auto sig = fRecMCSignals.begin(); sig != fRecMCSignals.end(); sig++, isig++) {
            if ((*sig)->CheckSignal(true, lepton1MC, lepton2MC, trackMC)) {
              mcDecision |= (1u << isig);
            }
          }
        }

        // Fill histograms for the triplets
        // loop over dilepton / ditrack cuts and MC signals
        for (int icut = 0; icut < fNCuts; icut++) {

          if (!dilepton.filterMap_bit(icut)) {
            continue;
          }

          // loop over specified track cuts (the tracks to be combined with the dileptons)
          for (int iTrackCut = 0; iTrackCut < fNCuts; iTrackCut++) {

            if (!(trackSelection & (1u << static_cast<uint32_t>(iTrackCut)))) {
              continue;
            }

            fHistMan->FillHistClass(Form("DileptonTrack_%s_%s", fLegCutNames[icut].Data(), fTrackCutNames[iTrackCut].Data()), fValuesHadron);
            for (uint32_t isignal = 0; isignal < fRecMCSignals.size(); isignal++) {
              if (mcDecision & (1u << isignal)) {
                fHistMan->FillHistClass(Form("DileptonTrackMCMatched_%s_%s_%s", fLegCutNames[icut].Data(), fTrackCutNames[iTrackCut].Data(), fRecMCSignals[isignal]->GetName()), fValuesHadron);
              }
            }

            if constexpr (TCandidateType == VarManager::kDstarToD0KPiPi) { // Dielectrons and Dimuons don't have the PairFilterMap column
              for (int iCommonCut = 0; iCommonCut < fNCommonTrackCuts; iCommonCut++) {
                if (dilepton.commonFilterMap_bit(fCommonTrackCutMap[iCommonCut])) {
                  fHistMan->FillHistClass(Form("DileptonTrack_%s_%s_%s", fLegCutNames[icut].Data(), fCommonPairCutNames[iCommonCut].Data(), fTrackCutNames[iTrackCut].Data()), fValuesHadron);
                  for (uint32_t isignal = 0; isignal < fRecMCSignals.size(); isignal++) {
                    if (mcDecision & (1u << isignal)) {
                      fHistMan->FillHistClass(Form("DileptonTrackMCMatched_%s_%s_%s_%s", fLegCutNames[icut].Data(), fCommonPairCutNames[iCommonCut].Data(), fTrackCutNames[iTrackCut].Data(), fRecMCSignals[isignal]->GetName()), fValuesHadron);
                    }
                  }
                }
              }
              for (int iPairCut = 0; iPairCut < fNPairCuts; iPairCut++) {
                if (dilepton.pairFilterMap_bit(iPairCut)) {
                  fHistMan->FillHistClass(Form("DileptonTrack_%s_%s_%s", fLegCutNames[icut].Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iTrackCut].Data()), fValuesHadron);
                  for (uint32_t isignal = 0; isignal < fRecMCSignals.size(); isignal++) {
                    if (mcDecision & (1u << isignal)) {
                      fHistMan->FillHistClass(Form("DileptonTrackMCMatched_%s_%s_%s_%s", fLegCutNames[icut].Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iTrackCut].Data(), fRecMCSignals[isignal]->GetName()), fValuesHadron);
                    }
                  }
                  for (int iCommonCut = 0; iCommonCut < fNCommonTrackCuts; iCommonCut++) {
                    if (dilepton.commonFilterMap_bit(fCommonTrackCutMap[iCommonCut])) {
                      fHistMan->FillHistClass(Form("DileptonTrack_%s_%s_%s_%s", fLegCutNames[icut].Data(), fCommonPairCutNames[iCommonCut].Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iTrackCut].Data()), fValuesHadron);
                      for (uint32_t isignal = 0; isignal < fRecMCSignals.size(); isignal++) {
                        if (mcDecision & (1u << isignal)) {
                          fHistMan->FillHistClass(Form("DileptonTrackMCMatched_%s_%s_%s_%s_%s", fLegCutNames[icut].Data(), fCommonPairCutNames[iCommonCut].Data(), fPairCutNames[iPairCut].Data(), fTrackCutNames[iTrackCut].Data(), fRecMCSignals[isignal]->GetName()), fValuesHadron);
                        }
                      }
                    }
                  }
                }
              }
            }
          } // end loop over track cuts
        } // end loop over dilepton cuts
      } // end loop over associations
    } // end loop over dileptons
  }

  Preslice<soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts>> trackAssocsPerCollision = aod::track_association::collisionId;
  Preslice<MyDielectronCandidates> dielectronsPerCollision = aod::reducedpair::reducedeventId;

  void processBarrel(soa::Filtered<MyEventsSelected> const& events, BCsWithTimestamps const& bcs,
                     soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts> const& assocs,
                     MyBarrelTracksWithCov const& tracks, soa::Filtered<MyDielectronCandidates> const& dileptons,
                     McCollisions const& mcEvents, McParticles const& mcTracks)
  {
    //  set up KF or DCAfitter
    if (events.size() == 0) {
      return;
    }
    if (fCurrentRun != bcs.begin().runNumber()) { // start: runNumber
      initParamsFromCCDB(bcs.begin().timestamp());
      fCurrentRun = bcs.begin().runNumber();
    } // end: runNumber
    for (const auto& event : events) {
      if (!event.isEventSelected_bit(0)) {
        continue;
      }

      auto groupedBarrelAssocs = assocs.sliceBy(trackAssocsPerCollision, event.globalIndex());
      auto groupedDielectrons = dileptons.sliceBy(dielectronsPerCollision, event.globalIndex());

      runDileptonHadron<VarManager::kBtoJpsiEEK, GkEventFillMapWithMults, GkTrackFillMapWithCov>(event, bcs, groupedBarrelAssocs, tracks, groupedDielectrons, mcEvents, mcTracks);
    }
  }

  PresliceUnsorted<McParticles> perReducedMcEvent = aod::mcparticle::mcCollisionId;

  void processMCGen(soa::Filtered<MyEventsSelected> const& events, McCollisions const& /*mcEvents*/, McParticles const& mcTracks)
  {
    //  first loop over MC particles to fill generator level histograms for one prong MC signals (e.g. the B meson)
    for (const auto& mctrack : mcTracks) {
      for (const auto& sig : fGenMCSignals) {
        if (sig->CheckSignal(true, mctrack)) {
          VarManager::FillTrackMC(mcTracks, mctrack);
          fHistMan->FillHistClass(Form("MCTruthGen_%s", sig->GetName()), dqefficiency_helpers::varValues());
        }
      }
    }

    // create a list of MC particles to be used in the triplet combinations
    // then loop over events and their MC particles to fill generator level histograms for three prong MC signals (e.g. B -> J/psi + K)
    std::vector<uint64_t> mcParticleListDileptonLegs;
    std::vector<uint64_t> mcParticleListHadron;

    for (const auto& event : events) {
      if (!event.isEventSelected_bit(0)) {
        continue;
      }
      if (!event.has_mcCollision()) {
        continue;
      }
      mcParticleListDileptonLegs.clear();
      mcParticleListHadron.clear();

      auto groupedMCTracks = mcTracks.sliceBy(perReducedMcEvent, event.mcCollisionId());
      groupedMCTracks.bindInternalIndicesTo(&mcTracks);
      for (const auto& track : groupedMCTracks) {
        auto trackRaw = mcTracks.rawIteratorAt(track.globalIndex());
        for (const auto& sig : fGenMCSignals) {
          if (sig->CheckSignal(true, trackRaw)) {
            VarManager::FillTrackMC(mcTracks, track);
            fHistMan->FillHistClass(Form("MCTruthGenSel_%s", sig->GetName()), dqefficiency_helpers::varValues());
          }
        }
        if (fDileptonLegSignal->CheckSignal(true, trackRaw)) {
          mcParticleListDileptonLegs.push_back(track.globalIndex());
        }
        if (fHadronSignal->CheckSignal(true, trackRaw)) {
          mcParticleListHadron.push_back(track.globalIndex());
        }
      }

      // construct all possible triplets of MC tracks in this MC collision to fill generator level histograms
      // for three prong MC signals (e.g. B -> J/psi + K)
      for (const auto& t1 : mcParticleListDileptonLegs) {
        auto t1Raw = mcTracks.rawIteratorAt(t1);
        for (const auto& t2 : mcParticleListDileptonLegs) {
          if (t2 <= t1) {
            continue; // avoid double counting and self-pairing
          }
          auto t2Raw = mcTracks.rawIteratorAt(t2);

          for (const auto& t3 : mcParticleListHadron) {
            if (t3 == t1 || t3 == t2) {
              continue; // avoid self-pairing
            }
            auto t3Raw = mcTracks.rawIteratorAt(t3);

            for (const auto& sig : fRecMCSignals) {

              if (sig->CheckSignal(true, t1Raw, t2Raw, t3Raw)) {
                VarManager::FillTripleMC<VarManager::kBtoJpsiEEK>(t1Raw, t2Raw, t3Raw, dqefficiency_helpers::varValues()); // nb! hardcoded for jpsiK
                fHistMan->FillHistClass(Form("MCTruthGenSelBR_%s", sig->GetName()), dqefficiency_helpers::varValues());

                // apply kinematic cuts
                if (t1Raw.pt() < fConfigMCOptions.cfgMCGenDileptonLegPtMin.value || std::abs(t1Raw.eta()) > fConfigMCOptions.cfgMCGenDileptonLegEtaAbs.value) {
                  continue;
                }
                if (t2Raw.pt() < fConfigMCOptions.cfgMCGenDileptonLegPtMin.value || std::abs(t2Raw.eta()) > fConfigMCOptions.cfgMCGenDileptonLegEtaAbs.value) {
                  continue;
                }
                if (t3Raw.pt() < fConfigMCOptions.cfgMCGenHadronPtMin.value || std::abs(t3Raw.eta()) > fConfigMCOptions.cfgMCGenHadronEtaAbs.value) {
                  continue;
                }
                fHistMan->FillHistClass(Form("MCTruthGenSelBRAccepted_%s", sig->GetName()), dqefficiency_helpers::varValues());
              }
            }
          }
        }
      }
    } // end loop over reconstructed events
  }

  void processDummy(const MyEvents&)
  {
    // do nothing
  }

  PROCESS_SWITCH(AnalysisDileptonTrack, processBarrel, "Run barrel dilepton-track pairing, using skimmed data", false);
  PROCESS_SWITCH(AnalysisDileptonTrack, processMCGen, "Loop over MC particle stack and fill generator level histograms", false);
  PROCESS_SWITCH(AnalysisDileptonTrack, processDummy, "Dummy function", true);
};

struct AnalysisDileptonTrackTrack {
  OutputObj<THashList> fOutputList{"output"};

  Configurable<std::string> cfgTrackCut1{"cfgTrackCut1", "pionPIDCut1", "track1 cut"}; // used for select the tracks from SelectedTracks
  Configurable<std::string> cfgTrackCut2{"cfgTrackCut2", "pionPIDCut2", "track2 cut"}; // used for select the tracks from SelectedTracks
  Configurable<std::string> cfgDileptonCut{"cfgDileptonCut", "pairJpsi2", "Dilepton cut"};
  Configurable<std::string> cfgQuadrupletCuts{"cfgQuadrupletCuts", "pairX3872Cut1", "Comma separated list of Dilepton-Track-Track cut"};
  Configurable<std::string> cfgMCRecSignals{"cfgMCRecSignals", "", "Comma separated list of MC signals (reconstructed)"};
  Configurable<std::string> cfgMCGenSignals{"cfgMCGenSignals", "", "Comma separated list of MC signals (generated)"};
  Configurable<std::string> cfgDileptonMCRecSignal{"cfgDileptonMCRecSignal", "", "Comma separated list of MC signals (reconstructed)"};
  Configurable<float> cfgTrackPtMin{"cfgTrackPtMin", 0.15f, "Minimum pt of tracks to be used in the quadruplet"};
  Configurable<float> cfgTrackEtaAbs{"cfgTrackEtaAbs", 0.9f, "Maximum absolute eta of tracks to be used in the quadruplet"};
  Configurable<float> cfgDileptonPtMin{"cfgDileptonPtMin", 1.0f, "Minimum pt of dileptons to be used in the quadruplet"};
  Configurable<float> cfgDileptonEtaAbs{"cfgDileptonEtaAbs", 0.9f, "Maximum absolute eta of dileptons to be used in the quadruplet"};
  Configurable<std::string> cfgAddDileptonHistogram{"cfgAddDileptonHistogram", "barrel", "Comma separated list of histograms"};
  Configurable<std::string> cfgAddQuadrupletHistogram{"cfgAddQuadrupletHistogram", "xtojpsipipi", "Comma separated list of histograms"};

  Configurable<bool> cfgUseKFVertexing{"cfgUseKFVertexing", false, "Use KF Particle for secondary vertex reconstruction (DCAFitter is used by default)"};
  Configurable<bool> cfgSetupFourProngFitter{"cfgSetupFourProngFitter", false, "Use DCA for secondary vertex reconstruction (DCAFitter is used by default)"};
  Configurable<float> cfgDileptonLxyCut{"cfgDileptonLxyCut", -999.f, "Dilepton Lxy cut for secondary vertex"};

  struct : ConfigurableGroup {
    Configurable<bool> cfgUseRemoteField{"cfgUseRemoteField", false, "Chose whether to fetch the magnetic field from ccdb or set it manually"};
    Configurable<std::string> cfggrpmagPath{"cfggrpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
    Configurable<float> cfgMagField{"cfgMagField", 5.0f, "Manually set magnetic field"};
    Configurable<std::string> cfgCcdbUrl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};                                                                                                                                  // o2-linter: disable=name/configurable (Backward compatibility)
    Configurable<int64_t> fConfigNoLaterThan{"ccdb-no-later-than", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"}; // o2-linter: disable=name/configurable (Backward compatibility)
    Configurable<std::string> geoPath{"geoPath", "GLO/Config/GeometryAligned", "Path of the geometry file"};
  } fConfigCCDBOptions;

  Produces<aod::DileptonTrackTrackCandidates> dileptonTrackTrackTable;

  int fCurrentRun = -1; // needed to detect if the run changed and trigger update of calibrations etc.

  TString fTrackCutName1;
  TString fTrackCutName2;
  std::vector<TString> fTrackCutNames;
  uint32_t fTrackCutBitMap1 = 0;
  uint32_t fTrackCutBitMap2 = 0;
  bool fIsSameTrackCut = false;
  AnalysisCompositeCut fDileptonCut{}; // NOLINT(readability-redundant-member-init) (explicit single-argument constructor)
  std::vector<TString> fQuadrupletCutNames;
  std::vector<AnalysisCompositeCut> fQuadrupletCuts;

  Service<o2::ccdb::BasicCCDBManager> fCCDB{};
  o2::ccdb::CcdbApi fCCDBApi;

  Filter eventFilter = aod::dqanalysisflags::isEventSelected > static_cast<uint32_t>(0);
  Filter dileptonFilter = aod::reducedpair::sign == 0 && aod::reducedpair::lxy > cfgDileptonLxyCut;
  Filter filterBarrelTrackSelected = aod::dqanalysisflags::isBarrelSelected > static_cast<uint32_t>(0);

  constexpr static uint32_t FgDileptonFillMap = VarManager::ObjTypes::ReducedTrack | VarManager::ObjTypes::Pair; // fill map

  float* fValuesQuadruplet = nullptr;
  HistogramManager* fHistMan = nullptr;

  std::vector<MCSignal*> fRecMCSignals;
  std::vector<MCSignal*> fGenMCSignals;

  void init(o2::framework::InitContext& context)
  {
    bool isX3872 = context.mOptions.get<bool>("processX3872");
    bool isPsi2S = context.mOptions.get<bool>("processPsi2S");
    bool isMCGen = context.mOptions.get<bool>("processMCGen") || context.mOptions.get<bool>("processMCGenWithEventSelection");
    bool isDummy = context.mOptions.get<bool>("processDummy");
    bool isAnyProcessEnabled = isX3872 || isPsi2S || isMCGen;

    if (isDummy && isAnyProcessEnabled) {
      LOG(fatal) << o2::dqconstants::messages::DummyAndProcessError;
    }

    if (isDummy) {
      LOG(info) << o2::dqconstants::messages::DummyEnabled;
      return;
    }

    fCurrentRun = 0;

    fCCDB->setURL(fConfigCCDBOptions.cfgCcdbUrl.value);
    fCCDB->setCaching(true);
    fCCDB->setLocalObjectValidityChecking();
    fCCDB->setCreatedNotAfter(fConfigCCDBOptions.fConfigNoLaterThan.value);
    if (!o2::base::GeometryManager::isGeometryLoaded()) {
      fCCDB->get<TGeoManager>(fConfigCCDBOptions.geoPath);
    }

    fValuesQuadruplet = new float[VarManager::kNVars];
    VarManager::SetDefaultVarNames();
    fHistMan = new HistogramManager("analysisHistos", "aa", VarManager::kNVars);
    fHistMan->SetUseDefaultVariableNames(true);
    fHistMan->SetDefaultVarNames(dqefficiency_helpers::varNames(), dqefficiency_helpers::varUnits());

    TString sigNamesStr = cfgMCRecSignals.value;
    std::unique_ptr<TObjArray> objRecSigArray(sigNamesStr.Tokenize(","));
    if (!sigNamesStr.IsNull()) {
      for (int isig = 0; isig < objRecSigArray->GetEntries(); ++isig) {
        MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(objRecSigArray->At(isig)->GetName());
        if (sig) {
          if (sig->GetNProngs() != o2::dqconstants::FourProng) {
            LOG(fatal) << "Signal at reconstructed level requested (" << sig->GetName() << ") " << "does not have 4 prongs! Fix it";
          }
          fRecMCSignals.push_back(sig);
        } else {
          LOG(fatal) << "Signal at reconstructed level requested (" << objRecSigArray->At(isig)->GetName() << ") " << "could not be retrieved from the library! -> skipped";
        }
      }
    }

    TString sigGenNamesStr = cfgMCGenSignals.value;
    std::unique_ptr<TObjArray> objGenSigArray(sigGenNamesStr.Tokenize(","));
    for (int isig = 0; isig < objGenSigArray->GetEntries(); ++isig) {
      MCSignal* sig = o2::aod::dqmcsignals::GetMCSignal(objGenSigArray->At(isig)->GetName());
      if (sig) {
        if (sig->GetNProngs() == 1) { // NOTE: 1-prong signals required
          fGenMCSignals.push_back(sig);
        }
      }
    }

    string cfgTrackSelectionTrackCuts;
    getTaskOptionValue<string>(context, "analysis-track-selection", "cfgTrackCuts", cfgTrackSelectionTrackCuts, false);
    TObjArray* cfgTrackSelectionObjArrayTrackCuts = nullptr;
    if (!cfgTrackSelectionTrackCuts.empty()) {
      cfgTrackSelectionObjArrayTrackCuts = TString(cfgTrackSelectionTrackCuts).Tokenize(",");
    }
    getTaskOptionValue<string>(context, "analysis-track-selection", "cfgBarrelTrackCutsJSON", cfgTrackSelectionTrackCuts, false);
    if (!cfgTrackSelectionTrackCuts.empty()) {
      if (cfgTrackSelectionObjArrayTrackCuts == nullptr) {
        cfgTrackSelectionObjArrayTrackCuts = new TObjArray();
      }
      std::vector<AnalysisCut*> addTrackCuts = dqcuts::getCutsFromJSON(cfgTrackSelectionTrackCuts.data());
      for (const auto& t : addTrackCuts) {
        auto tempObjStr = new TObjString(t->GetName());
        cfgTrackSelectionObjArrayTrackCuts->Add(tempObjStr);
      }
    }
    for (int icut = 0; icut < cfgTrackSelectionObjArrayTrackCuts->GetEntries(); ++icut) {
      TString cutName = cfgTrackSelectionObjArrayTrackCuts->At(icut)->GetName();
      fTrackCutNames.push_back(cutName);
    }

    fTrackCutName1 = cfgTrackCut1.value;
    fTrackCutName2 = cfgTrackCut2.value;
    if (fTrackCutName1 == fTrackCutName2) {
      fIsSameTrackCut = true;
    }
    if (!cfgTrackSelectionObjArrayTrackCuts->FindObject(fTrackCutName1.Data())) {
      LOGF(fatal, "Track cut name %s in cfgTrackCut1 is not found in analysis-track-selection:cfgTrackCuts", fTrackCutName1.Data());
    }
    if (!cfgTrackSelectionObjArrayTrackCuts->FindObject(fTrackCutName2.Data())) {
      LOGF(fatal, "Track cut name %s in cfgTrackCut2 is not found in analysis-track-selection:cfgTrackCuts", fTrackCutName2.Data());
    }
    LOGP(info, "track cut name 1: {}", fTrackCutName1.Data());
    for (int icut = 0; icut < cfgTrackSelectionObjArrayTrackCuts->GetEntries(); ++icut) {
      LOGP(info, "Available track cut: {}", cfgTrackSelectionObjArrayTrackCuts->At(icut)->GetName());
      TString fTrackSelectionCutName = cfgTrackSelectionObjArrayTrackCuts->At(icut)->GetName();
      if (fTrackSelectionCutName.CompareTo(fTrackCutName1) == 0) {
        LOGP(info, "Found track cut: {}", fTrackCutName1.Data());
        fTrackCutBitMap1 |= (1u << static_cast<uint32_t>(icut));
      }
      if (fTrackSelectionCutName.CompareTo(fTrackCutName2) == 0) {
        LOGP(info, "Found track cut: {}", fTrackCutName2.Data());
        fTrackCutBitMap2 |= (1u << static_cast<uint32_t>(icut));
      }
    }
    LOGP(info, "Track cut bitmap 1: {}", fTrackCutBitMap1);

    TString configDileptonCutNamesStr = cfgDileptonCut.value;
    fDileptonCut = *dqcuts::getCompositeCut(configDileptonCutNamesStr.Data());
    TString configQuadruletCutNamesStr = cfgQuadrupletCuts.value;
    std::unique_ptr<TObjArray> objArray(configQuadruletCutNamesStr.Tokenize(","));
    for (int icut = 0; icut < objArray->GetEntries(); ++icut) {
      TString cutName = objArray->At(icut)->GetName();
      fQuadrupletCutNames.push_back(cutName);
      fQuadrupletCuts.push_back(*dqcuts::getCompositeCut(cutName.Data()));
    }

    if (isPsi2S || isX3872) {
      defineHistograms(fHistMan, Form("Pairs_%s", configDileptonCutNamesStr.Data()), cfgAddDileptonHistogram.value.data());
      if (!configQuadruletCutNamesStr.IsNull()) {
        for (std::size_t icut = 0; icut < fQuadrupletCutNames.size(); ++icut) {
          if (fIsSameTrackCut) {
            defineHistograms(fHistMan, Form("QuadrupletSEPM_%s", fQuadrupletCutNames[icut].Data()), cfgAddQuadrupletHistogram.value.data());
          } else {
            defineHistograms(fHistMan, Form("QuadrupletSEPM_%s", fQuadrupletCutNames[icut].Data()), cfgAddQuadrupletHistogram.value.data());
            defineHistograms(fHistMan, Form("QuadrupletSEMP_%s", fQuadrupletCutNames[icut].Data()), cfgAddQuadrupletHistogram.value.data());
          }
          defineHistograms(fHistMan, Form("QuadrupletSEPP_%s", fQuadrupletCutNames[icut].Data()), cfgAddQuadrupletHistogram.value.data());
          defineHistograms(fHistMan, Form("QuadrupletSEMM_%s", fQuadrupletCutNames[icut].Data()), cfgAddQuadrupletHistogram.value.data());
          for (const auto& sig : fRecMCSignals) {
            defineHistograms(fHistMan, Form("QuadrupletMCMatched_%s_%s", fQuadrupletCutNames[icut].Data(), sig->GetName()), cfgAddQuadrupletHistogram.value.data());
          }
        }
      }
    }

    if (isMCGen) {
      for (const auto& sig : fGenMCSignals) {
        defineHistograms(fHistMan, Form("MCTruthGenQuad_%s", sig->GetName()), "");
        defineHistograms(fHistMan, Form("MCTruthGenQuadAccepted_%s", sig->GetName()), "");
      }
      // defineHistograms(fHistMan, "MCTruthGenQuadAccepted", "");
    }

    VarManager::SetUseVars(fHistMan->GetUsedVars());
    fOutputList.setObject(fHistMan->GetMainHistogramList());
  }

  // init parameters from CCDB
  void initParamsFromCCDB(uint64_t timestamp)
  {
    if (fConfigCCDBOptions.cfgUseRemoteField.value) {
      auto* grpmag = fCCDB->getForTimeStamp<o2::parameters::GRPMagField>(fConfigCCDBOptions.cfggrpmagPath.value, timestamp);
      float cfgMagField = 0.0;
      if (grpmag != nullptr) {
        cfgMagField = grpmag->getNominalL3Field();
      } else {
        LOGF(fatal, "GRP object is not available in CCDB at timestamp=%llu", timestamp);
      }
      if (cfgUseKFVertexing.value) {
        VarManager::SetupTwoProngKFParticle(cfgMagField);
        VarManager::SetupFourProngKFParticle(cfgMagField);
      } else if (cfgSetupFourProngFitter.value) {
        VarManager::SetupTwoProngDCAFitter(cfgMagField, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, false);  // TODO: get these parameters from Configurables
        VarManager::SetupFourProngDCAFitter(cfgMagField, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, false); // TODO: get these parameters from Configurables
      }
    } else {
      if (cfgUseKFVertexing.value) {
        VarManager::SetupTwoProngKFParticle(fConfigCCDBOptions.cfgMagField.value);
        VarManager::SetupFourProngKFParticle(fConfigCCDBOptions.cfgMagField.value);
      } else if (cfgSetupFourProngFitter.value) {
        LOGP(info, "Setting up DCA fitter for two and four prong candidates");
        VarManager::SetupTwoProngDCAFitter(fConfigCCDBOptions.cfgMagField.value, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, false);  // TODO: get these parameters from Configurables
        VarManager::SetupFourProngDCAFitter(fConfigCCDBOptions.cfgMagField.value, true, 200.0f, 4.0f, 1.0e-3f, 0.9f, false); // TODO: get these parameters from Configurables
      }
    }
  }

  // Template function to run pair - hadron combinations
  template <int TCandidateType, uint32_t TEventFillMap, uint32_t TTrackFillMap, typename TEvent, typename TBCs, typename TTracks, typename TDileptons>
  void runDileptonTrackTrack(TEvent const& event, TBCs const& /*bcs*/, soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts> const& assocs, TTracks const& tracks, TDileptons const& dileptons, McCollisions const& /*mcEvents*/, McParticles const& /*mcTracks*/)
  {
    VarManager::ResetValues(0, VarManager::kNVars, fValuesQuadruplet);
    VarManager::FillEvent<TEventFillMap>(event, fValuesQuadruplet);
    // VarManager::FillEvent<VarManager::ObjTypes::ReducedEventMC>(event.reducedMCevent(), fValuesQuadruplet);
    if (event.has_mcCollision()) {
      VarManager::FillEvent<VarManager::ObjTypes::CollisionMC>(event.mcCollision(), fValuesQuadruplet);
      VarManager::FillEventMCMatch(event, event.mcCollision(), fValuesQuadruplet);
    }

    auto mcDecision = static_cast<uint32_t>(0);
    // size_t isig = 0;

    for (const auto& dilepton : dileptons) {
      // get full track info of tracks based on the index

      int indexLepton1 = dilepton.index0Id();
      int indexLepton2 = dilepton.index1Id();
      auto lepton1 = tracks.rawIteratorAt(dilepton.index0Id());
      auto lepton2 = tracks.rawIteratorAt(dilepton.index1Id());
      auto lepton1MC = lepton1.mcParticle();
      auto lepton2MC = lepton2.mcParticle();
      // Check that the dilepton has zero charge
      if (dilepton.sign() != 0) {
        continue;
      }
      VarManager::FillTrack<FgDileptonFillMap>(dilepton, fValuesQuadruplet);

      // apply the dilepton cut
      if (!fDileptonCut.isSelected(fValuesQuadruplet)) {
        continue;
      }

      fHistMan->FillHistClass(Form("Pairs_%s", fDileptonCut.GetName()), fValuesQuadruplet);

      // loop over hadrons pairs
      for (const auto& [a1, a2] : o2::soa::combinations(assocs, assocs)) {
        uint32_t trackSelection = 0;
        trackSelection = ((a1.isBarrelSelected_raw() & fTrackCutBitMap1) && (a2.isBarrelSelected_raw() & fTrackCutBitMap2));
        if (!trackSelection) {
          continue;
        }

        // get the track from this association
        auto track1 = tracks.rawIteratorAt(a1.trackId());
        auto track2 = tracks.rawIteratorAt(a2.trackId());
        if (track1.sign() < 0 && track2.sign() > 0) {
          std::swap(track1, track2);
        }
        // avoid self combinations
        if (track1.globalIndex() == indexLepton1 || track1.globalIndex() == indexLepton2 || track2.globalIndex() == indexLepton1 || track2.globalIndex() == indexLepton2) {
          continue;
        }

        // fill variables
        VarManager::FillDileptonTrackTrack<TCandidateType>(dilepton, track1, track2, fValuesQuadruplet);
        if (cfgSetupFourProngFitter || cfgUseKFVertexing) {
          VarManager::FillDileptonTrackTrackVertexing<TCandidateType, TEventFillMap, TTrackFillMap>(event, lepton1, lepton2, track1, track2, fValuesQuadruplet);
        }

        auto track1MC = track1.mcParticle();
        auto track2MC = track2.mcParticle();
        mcDecision = 0;
        for (size_t iSignal = 0; iSignal < fRecMCSignals.size(); ++iSignal) {
          if (fRecMCSignals[iSignal]->CheckSignal(true, lepton1MC, lepton2MC, track1MC, track2MC)) {
            mcDecision |= (1u << iSignal);
          }
        }
        int iCut = 0;
        uint32_t cutDecision = 0;
        for (auto cutname = fQuadrupletCutNames.begin(); cutname != fQuadrupletCutNames.end(); cutname++, iCut++) {
          // apply dilepton-track-track cut
          if (fQuadrupletCuts[iCut].isSelected(fValuesQuadruplet)) {
            cutDecision |= (1u << static_cast<uint32_t>(iCut));
            if (fIsSameTrackCut) {
              if (track1.sign() * track2.sign() < 0) {
                fHistMan->FillHistClass(Form("QuadrupletSEPM_%s", fQuadrupletCutNames[iCut].Data()), fValuesQuadruplet);
                for (uint32_t isig = 0; isig < fRecMCSignals.size(); isig++) {
                  if (mcDecision & (1u << isig)) {
                    fHistMan->FillHistClass(Form("QuadrupletMCMatched_%s_%s", fQuadrupletCutNames[iCut].Data(), fRecMCSignals[isig]->GetName()), fValuesQuadruplet);
                  }
                }
              }
            } else {
              if ((track1.sign() < 0) && (track2.sign() > 0)) {
                fHistMan->FillHistClass(Form("QuadrupletSEMP_%s", fQuadrupletCutNames[iCut].Data()), fValuesQuadruplet);
              } else if ((track1.sign() > 0) && (track2.sign() < 0)) {
                fHistMan->FillHistClass(Form("QuadrupletSEPM_%s", fQuadrupletCutNames[iCut].Data()), fValuesQuadruplet);
              }
            }
            if ((track1.sign() > 0) && (track2.sign() > 0)) {
              fHistMan->FillHistClass(Form("QuadrupletSEPP_%s", fQuadrupletCutNames[iCut].Data()), fValuesQuadruplet);
            } else if ((track1.sign() < 0) && (track2.sign() < 0)) {
              fHistMan->FillHistClass(Form("QuadrupletSEMM_%s", fQuadrupletCutNames[iCut].Data()), fValuesQuadruplet);
            }
          }
        } // end loop over quadruplet cuts

        // fill table
        if (!cutDecision) {
          continue;
        }

        if (!mcDecision) {
          continue;
        }
        // if (fConfigML.applyBDT)
        //   continue; // skip filling table when BDT is applied for now
        dileptonTrackTrackTable(fValuesQuadruplet[VarManager::kQuadDefaultDileptonMass], fValuesQuadruplet[VarManager::kQuadPt], fValuesQuadruplet[VarManager::kQuadEta], fValuesQuadruplet[VarManager::kQuadPhi], fValuesQuadruplet[VarManager::kRap],
                                fValuesQuadruplet[VarManager::kQ], fValuesQuadruplet[VarManager::kDeltaR1], fValuesQuadruplet[VarManager::kDeltaR2], fValuesQuadruplet[VarManager::kDeltaR],
                                dilepton.mass(), dilepton.pt(), dilepton.eta(), dilepton.phi(), dilepton.sign(), lepton1.sign(), lepton2.sign(),
                                lepton1.tpcNSigmaEl(), lepton1.tpcNSigmaPi(), lepton1.tpcNSigmaPr(), lepton1.tpcNClsFound(),
                                lepton2.tpcNSigmaEl(), lepton2.tpcNSigmaPi(), lepton2.tpcNSigmaPr(), lepton2.tpcNClsFound(),
                                fValuesQuadruplet[VarManager::kDitrackMass], fValuesQuadruplet[VarManager::kDitrackPt], track1.pt(), track2.pt(), track1.eta(), track2.eta(), track1.phi(), track2.phi(), track1.sign(), track2.sign(), track1.tpcNSigmaPi(), track2.tpcNSigmaPi(), track1.tpcNSigmaKa(), track2.tpcNSigmaKa(), track1.tpcNSigmaPr(), track2.tpcNSigmaPr(), track1.tpcNClsFound(), track2.tpcNClsFound(),
                                fValuesQuadruplet[VarManager::kKFMass], fValuesQuadruplet[VarManager::kVertexingProcCode], fValuesQuadruplet[VarManager::kVertexingChi2PCA], fValuesQuadruplet[VarManager::kCosPointingAngle], fValuesQuadruplet[VarManager::kKFDCAxyzBetweenProngs], fValuesQuadruplet[VarManager::kKFChi2OverNDFGeo],
                                fValuesQuadruplet[VarManager::kVertexingLz], fValuesQuadruplet[VarManager::kVertexingLxy], fValuesQuadruplet[VarManager::kVertexingLxyz], fValuesQuadruplet[VarManager::kVertexingTauz], fValuesQuadruplet[VarManager::kVertexingTauxy], fValuesQuadruplet[VarManager::kVertexingLzErr], fValuesQuadruplet[VarManager::kVertexingLxyzErr],
                                fValuesQuadruplet[VarManager::kVertexingTauzErr], fValuesQuadruplet[VarManager::kVertexingLzProjected], fValuesQuadruplet[VarManager::kVertexingLxyProjected], fValuesQuadruplet[VarManager::kVertexingLxyzProjected], fValuesQuadruplet[VarManager::kVertexingTauzProjected], fValuesQuadruplet[VarManager::kVertexingTauxyProjected]);
      } // end loop over associations
    } // end loop over dileptons
  }

  Preslice<soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts>> trackAssocsPerCollision = aod::track_association::collisionId;
  Preslice<MyDielectronCandidates> dielectronsPerCollision = aod::reducedpair::reducedeventId;
  // Preslice<MyDitrackCandidates> ditracksPerCollision = aod::reducedpair::reducedeventId;

  void processX3872(soa::Filtered<MyEventsSelected> const& events, BCsWithTimestamps const& bcs,
                    soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts> const& assocs,
                    MyBarrelTracksWithCov const& tracks, soa::Filtered<MyDielectronCandidates> const& dileptons,
                    McCollisions const& mcEvents, McParticles const& mcTracks)
  {
    // set up KF or DCAfitter
    if (events.size() == 0) {
      return;
    }
    if (fCurrentRun != bcs.begin().runNumber()) { // start: runNumber
      initParamsFromCCDB(bcs.begin().timestamp());
      fCurrentRun = bcs.begin().runNumber();
    } // end: runNumber
    for (const auto& event : events) {
      if (!event.isEventSelected_bit(0)) {
        continue;
      }
      auto groupedBarrelAssocs = assocs.sliceBy(trackAssocsPerCollision, event.globalIndex());
      auto groupedDielectrons = dileptons.sliceBy(dielectronsPerCollision, event.globalIndex());
      runDileptonTrackTrack<VarManager::kXtoJpsiPiPi, GkEventFillMapWithMults, GkTrackFillMapWithCov>(event, bcs, groupedBarrelAssocs, tracks, groupedDielectrons, mcEvents, mcTracks);
    }
  }

  void processPsi2S(soa::Filtered<MyEventsSelected> const& events, BCsWithTimestamps const& bcs,
                    soa::Join<aod::TrackAssoc, aod::BarrelTrackCuts> const& assocs,
                    MyBarrelTracksWithCov const& tracks, soa::Filtered<MyDielectronCandidates> const& dileptons,
                    McCollisions const& mcEvents, McParticles const& mcTracks)
  {
    // set up KF or DCAfitter
    if (events.size() == 0) {
      return;
    }
    if (fCurrentRun != bcs.begin().runNumber()) { // start: runNumber
      initParamsFromCCDB(bcs.begin().timestamp());
      fCurrentRun = bcs.begin().runNumber();
    } // end: runNumber
    for (const auto& event : events) {
      if (!event.isEventSelected_bit(0)) {
        continue;
      }
      auto groupedBarrelAssocs = assocs.sliceBy(trackAssocsPerCollision, event.globalIndex());
      auto groupedDielectrons = dileptons.sliceBy(dielectronsPerCollision, event.globalIndex());
      runDileptonTrackTrack<VarManager::kPsi2StoJpsiPiPi, GkEventFillMapWithMults, GkTrackFillMapWithCov>(event, bcs, groupedBarrelAssocs, tracks, groupedDielectrons, mcEvents, mcTracks);
    }
  }

  PresliceUnsorted<McParticles> perReducedMcEvent = aod::mcparticle::mcCollisionId;

  void processMCGen(McParticles const& mcTracks)
  {
    // loop over mc stack and fill histograms for pure MC truth signals
    // group all the MC tracks which belong to the MC event corresponding to the current reconstructed event
    // auto groupedMCTracks = tracksMC.sliceBy(aod::reducedtrackMC::reducedMCeventId, event.reducedMCevent().globalIndex());
    for (const auto& mctrack : mcTracks) {
      VarManager::FillTrackMC(mcTracks, mctrack);
      // NOTE: Signals are checked here mostly based on the skimmed MC stack, so depending on the requested signal, the stack could be incomplete.
      // NOTE: However, the working model is that the decisions on MC signals are precomputed during skimming and are stored in the mcReducedFlags member.
      // TODO:  Use the mcReducedFlags to select signals
      for (const auto& sig : fGenMCSignals) {
        if (sig->CheckSignal(true, mctrack)) {
          int daughterIdFirst = mctrack.daughtersIds()[0];
          int daughterIdEnd = mctrack.daughtersIds()[1];
          int nDaughters = daughterIdEnd - daughterIdFirst + 1;
          if (nDaughters == o2::dqconstants::ThreeProng) {
            auto dilepton = mcTracks.rawIteratorAt(daughterIdFirst);
            auto track1 = mcTracks.rawIteratorAt(daughterIdFirst + 1);
            auto track2 = mcTracks.rawIteratorAt(daughterIdFirst + 2);
            // LOGP(info, "PDG of dilepton: {}, track1: {}, track2: {}", dilepton.pdgCode(), track1.pdgCode(), track2.pdgCode());
            VarManager::FillQuadMC<VarManager::kPsi2StoJpsiPiPi>(dilepton, track1, track2);
            int daughterIdFirst2 = dilepton.daughtersIds()[0];
            int daughterIdEnd2 = dilepton.daughtersIds()[1];
            int nDaughters2 = daughterIdEnd2 - daughterIdFirst2 + 1;
            if (nDaughters2 == o2::dqconstants::TwoProng) {
              auto lepton1 = mcTracks.rawIteratorAt(daughterIdFirst2);
              auto lepton2 = mcTracks.rawIteratorAt(daughterIdFirst2 + 1);
              VarManager::FillPairMC<VarManager::kDecayToEE>(lepton1, lepton2);
              // LOGP(info, "PDG of lepton1: {}, lepton2: {}", lepton1.pdgCode(), lepton2.pdgCode());
              if (lepton1.pt() > cfgDileptonPtMin && lepton2.pt() > cfgDileptonPtMin) {
                if (std::abs(lepton1.eta()) < cfgDileptonEtaAbs && std::abs(lepton2.eta()) < cfgDileptonEtaAbs) {
                  if (track1.pt() > cfgTrackPtMin && track2.pt() > cfgTrackPtMin) {
                    if (std::abs(track1.eta()) < cfgTrackEtaAbs && std::abs(track2.eta()) < cfgTrackEtaAbs) {
                      fHistMan->FillHistClass(Form("MCTruthGenQuadAccepted_%s", sig->GetName()), VarManager::fgValues);
                    }
                  }
                }
              }
            }
          }
          fHistMan->FillHistClass(Form("MCTruthGen_%s", sig->GetName()), VarManager::fgValues);
        }
      }
    }
  }

  void processMCGenWithEventSelection(soa::Filtered<MyEventsSelected> const& events,
                                      McCollisions const& /*mcEvents*/, McParticles const& mcTracks)
  {
    for (const auto& event : events) {
      if (!event.isEventSelected_bit(0)) {
        continue;
      }
      if (!event.has_mcCollision()) {
        continue;
      }

      auto groupedMCTracks = mcTracks.sliceBy(perReducedMcEvent, event.mcCollisionId());
      groupedMCTracks.bindInternalIndicesTo(&mcTracks);
      for (const auto& track : groupedMCTracks) {

        VarManager::FillTrackMC(mcTracks, track);

        auto trackRaw = mcTracks.rawIteratorAt(track.globalIndex());
        for (const auto& sig : fGenMCSignals) {
          if (sig->CheckSignal(true, trackRaw)) {
            int daughterIdFirst = trackRaw.daughtersIds()[0];
            int daughterIdEnd = trackRaw.daughtersIds()[1];
            int nDaughters = daughterIdEnd - daughterIdFirst + 1;
            if (nDaughters == o2::dqconstants::ThreeProng) {
              auto dilepton = mcTracks.rawIteratorAt(daughterIdFirst);
              auto track1 = mcTracks.rawIteratorAt(daughterIdFirst + 1);
              auto track2 = mcTracks.rawIteratorAt(daughterIdFirst + 2);
              VarManager::FillQuadMC<VarManager::kPsi2StoJpsiPiPi>(dilepton, track1, track2);
            }
            fHistMan->FillHistClass(Form("MCTruthGenQuad_%s", sig->GetName()), VarManager::fgValues);
          }
        }
      }
    } // end loop over events
  }

  void processDummy(MyEvents const&)
  {
    // do nothing
  }

  PROCESS_SWITCH(AnalysisDileptonTrackTrack, processPsi2S, "Run psi(2S) -> e+ e- + pi+ pi- pairing, using skimmed data", false);
  PROCESS_SWITCH(AnalysisDileptonTrackTrack, processX3872, "Run X(3872) -> J/psi + pi+ pi- pairing, using skimmed data", false);
  PROCESS_SWITCH(AnalysisDileptonTrackTrack, processMCGen, "Loop over MC particle stack and fill generator level histograms", false);
  PROCESS_SWITCH(AnalysisDileptonTrackTrack, processMCGenWithEventSelection, "Loop over MC particle stack and fill generator level histograms with event selection", false);
  PROCESS_SWITCH(AnalysisDileptonTrackTrack, processDummy, "Dummy function", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  // Initialize metadata for TOF response
  o2::pid::tof::TOFResponseImpl::metadataInfo.initMetadata(cfgc);
  return WorkflowSpec{
    adaptAnalysisTask<AnalysisEventSelection>(cfgc),
    adaptAnalysisTask<AnalysisTrackSelection>(cfgc),
    adaptAnalysisTask<AnalysisPrefilterSelection>(cfgc),
    adaptAnalysisTask<AnalysisSameEventPairing>(cfgc),
    adaptAnalysisTask<AnalysisDileptonTrack>(cfgc),
    adaptAnalysisTask<AnalysisDileptonTrackTrack>(cfgc)};
}

void defineHistograms(HistogramManager* histMan, const TString& histClasses, const char* histGroups)
{
  //
  // Define here the histograms for all the classes required in analysis.
  //  The histogram classes are provided in the histClasses string, separated by semicolon ";"
  //  The histogram classes and their components histograms are defined below depending on the name of the histogram class
  //
  std::unique_ptr<TObjArray> objArray(histClasses.Tokenize(";"));
  for (int iclass = 0; iclass < objArray->GetEntries(); ++iclass) {
    TString classStr = objArray->At(iclass)->GetName();
    histMan->AddHistClass(classStr.Data());

    TString histName = histGroups;
    // NOTE: The level of detail for histogramming can be controlled via configurables
    if (classStr.Contains("TimeFrameStats")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "timeframe");
    }
    if (classStr.Contains("Event")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "event", histName);
    }

    if (classStr.Contains("SameBunchCorrelations") || classStr.Contains("OutOfBunchCorrelations")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "two-collisions", histName);
    }

    if ((classStr.Contains("Track") || classStr.Contains("Assoc")) && !classStr.Contains("Pairs")) {
      if (classStr.Contains("Barrel")) {
        dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", histName);
        if (classStr.Contains("PIDCalibElectron")) {
          dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", "postcalib_electron");
        }
        if (classStr.Contains("PIDCalibPion")) {
          dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", "postcalib_pion");
        }
        if (classStr.Contains("PIDCalibProton")) {
          dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", "postcalib_proton");
        }
        if (classStr.Contains("Ambiguity")) {
          dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", "ambiguity");
        }
      }
    }
    if (classStr.Contains("Muon") && !classStr.Contains("Pairs")) {
      if (!classStr.Contains("Ambiguity")) {
        dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", histName);
      } else {
        dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", "muon-ambiguity");
      }
    }

    if (classStr.Contains("Pairs")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "pair", histName);
    }

    if (classStr.Contains("Triplets")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "pair", histName);
    }

    if (classStr.Contains("MCTruthGenPair")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "mctruth_pair", histName);
    }
    if (classStr.Contains("MCTruthGenPseudoPolPairHE")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-pseudoproper-midy-he-gen", histName);
    }
    if (classStr.Contains("MCTruthGenPseudoPolPairCS")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-pseudoproper-midy-cs-gen", histName);
    }
    if (classStr.Contains("MCTruthGenPseudoPolPairRM")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-pseudoproper-midy-rand-gen", histName);
    }
    if (classStr.Contains("MCTruthGenPoldielectronPbPbPairHE")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-dielectron-pbpb-midy-he-gen", histName);
    }

    if (classStr.Contains("MCTruthGenPoldielectronPbPbPairCS")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-dielectron-pbpb-midy-cs-gen", histName);
    }
    if (classStr.Contains("MCTruthGenPoldielectronPbPbPairGJB1")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-dielectron-pbpb-midy-gjb1-gen", histName);
    }
    if (classStr.Contains("MCTruthGenPoldielectronPbPbPairGJB2")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-dielectron-pbpb-midy-gjb2-gen", histName);
    }
    if (classStr.Contains("MCTruthGenPoldielectronPbPbPairRM")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-dielectron-pbpb-midy-rm-gen", histName);
    }
    if (classStr.Contains("MCTruthGenPoldielectronPbPbPairPhiTildeHE")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "polarization-dielectron-pbpb-midy-he-thetaphi-gen", histName);
    }
    if (classStr.Contains("MCTruthGenSelBR")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "mctruth_triple");
    } else if (classStr.Contains("MCTruthGen")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "mctruth_track");
    }

    // if (classStr.Contains("MCTruthGen")) {
    //   dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "mctruth_track");
    // }

    if (classStr.Contains("MCTruthGenQuad")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "mctruth_quad", histName);
    }

    if (classStr.Contains("DileptonsSelected")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "pair", histName);
    }

    if (classStr.Contains("DileptonTrack") && !classStr.Contains("ME")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "dilepton-track", histName);
    }

    if (classStr.Contains("DileptonTrackME")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "dilepton-track", "mixedevent");
    }

    if (classStr.Contains("HadronsSelected")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "track", histName);
    }

    if (classStr.Contains("DileptonHadronInvMass")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "dilepton-hadron-mass");
    }

    if (classStr.Contains("DileptonHadronCorrelation")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "dilepton-hadron-correlation");
    }

    if (classStr.Contains("Quadruplet")) {
      dqhistograms::DefineHistograms(histMan, objArray->At(iclass)->GetName(), "dilepton-dihadron", histName);
    }
  } // end loop over histogram classes
}
