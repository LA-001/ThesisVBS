#include <iostream>
#include <map>
#include <vector>
#include "TString.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TF1.h"
#include "TRandom3.h"
#include "TMath.h"
#include <chrono>
#include <cmath>
#include "Math/Vector4D.h"

#include "MuPOG.C"

using namespace std;

#include "correction.h"
using correction::CorrectionSet;

#include "Utils.C"

void analyze(TString srcfile, int sample, float xsec_, int sampleevents_, TString extrainfo) {
  //TString filename = "root://cms-xrd-global.cern.ch/" + srcfile;
  TString filename = "root://xrootd-cms.infn.it/" + srcfile;
  TFile *f = TFile::Open(filename);
  if(f) cout<<"File has been opened!"<<endl;
  TTree* tree = (TTree*)f->Get("Events");
  TTree* runtree = (TTree*)f->Get("Runs");

  tree->SetBranchStatus("*", 0);	//Turn off all the Branches and after turn on only what i need

  tree->SetBranchStatus("genWeight", 1);
  Float_t genweight_;
  tree->SetBranchAddress("genWeight",&genweight_);

  tree->SetBranchStatus("run", 1);
  UInt_t run_;
  tree->SetBranchAddress("run",&run_);

  tree->SetBranchStatus("event", 1);
  ULong64_t event_;
  tree->SetBranchAddress("event",&event_);

  tree->SetBranchStatus("luminosityBlock", 1);
  UInt_t ls_;
  tree->SetBranchAddress("luminosityBlock",&ls_);

//-------------------------- ELECTRONS ------------------------------------------------------------------------------------

  tree->SetBranchStatus("Electron_pt", 1);
  Float_t ele_pt_[128];
  tree->SetBranchAddress("Electron_pt",&ele_pt_);

  tree->SetBranchStatus("Electron_eta", 1);
  Float_t ele_eta_[128];
  tree->SetBranchAddress("Electron_eta",&ele_eta_);

  tree->SetBranchStatus("Electron_cutBased", 1);
  UChar_t ele_id_[128];
  tree->SetBranchAddress("Electron_cutBased",&ele_id_);

  tree->SetBranchStatus("Electron_charge", 1);
  Int_t ele_charge_[128];
  tree->SetBranchAddress("Electron_charge",&ele_charge_);

  tree->SetBranchStatus("Electron_mass", 1);
  Float_t ele_mass_[128];
  tree->SetBranchAddress("Electron_mass",&ele_mass_);

  tree->SetBranchStatus("Electron_phi", 1);
  Float_t ele_phi_[128];
  tree->SetBranchAddress("Electron_phi",&ele_phi_);

  tree->SetBranchStatus("Electron_dxy", 1);
  Float_t ele_dxy_[128];
  tree->SetBranchAddress("Electron_dxy",&ele_dxy_);

  tree->SetBranchStatus("Electron_dz", 1);
  Float_t ele_dz_[128];
  tree->SetBranchAddress("Electron_dz",&ele_dz_);

  tree->SetBranchStatus("Electron_convVeto", 1);
  Bool_t ele_conv_[128];
  tree->SetBranchAddress("Electron_convVeto",&ele_conv_);
  
  tree->SetBranchStatus("Electron_mvaIso_WP80", 1);
  Bool_t ele_mvaid80_[128];
  tree->SetBranchAddress("Electron_mvaIso_WP80", &ele_mvaid80_);

  tree->SetBranchStatus("Electron_mvaIso_WP90", 1);
  Bool_t ele_mvaid90_[128];
  tree->SetBranchAddress("Electron_mvaIso_WP90", &ele_mvaid90_);

  tree->SetBranchStatus("Electron_mvaNoIso_WP90", 1);
  Bool_t ele_noisomvaid90_[128];
  tree->SetBranchAddress("Electron_mvaNoIso_WP90", &ele_noisomvaid90_);

  tree->SetBranchStatus("Electron_promptMVA",1);    // wp T > 0.9
  Float_t ele_promptmva_[128];
  tree->SetBranchAddress("Electron_promptMVA", &ele_promptmva_);

  tree->SetBranchStatus("Electron_r9", 1);
  Float_t ele_r9_[128];
  tree->SetBranchAddress("Electron_r9",&ele_r9_);

  tree->SetBranchStatus("Electron_seedGain", 1);
  UChar_t ele_gain_[128];
  tree->SetBranchAddress("Electron_seedGain",&ele_gain_);

  tree->SetBranchStatus("nElectron", 1);
  Int_t nelectrons_;
  tree->SetBranchAddress("nElectron",&nelectrons_);

//-------------------------- MUONS ----------------------------------------------------------------------------------------
  
  tree->SetBranchStatus("Muon_pt", 1);
  Float_t muon_pt_[128];
  tree->SetBranchAddress("Muon_pt",&muon_pt_);

  tree->SetBranchStatus("Muon_eta", 1);
  Float_t muon_eta_[128];
  tree->SetBranchAddress("Muon_eta",&muon_eta_);

  tree->SetBranchStatus("Muon_charge", 1);
  Int_t muon_charge_[128];
  tree->SetBranchAddress("Muon_charge",&muon_charge_);

  tree->SetBranchStatus("Muon_mass", 1);
  Float_t muon_mass_[128];
  tree->SetBranchAddress("Muon_mass",&muon_mass_);

  tree->SetBranchStatus("Muon_phi", 1);
  Float_t muon_phi_[128];
  tree->SetBranchAddress("Muon_phi",&muon_phi_);

  tree->SetBranchStatus("Muon_pfRelIso04_all", 1);
  Float_t muon_isoscore_[128];
  tree->SetBranchAddress("Muon_pfRelIso04_all",&muon_isoscore_);

  tree->SetBranchStatus("Muon_miniPFRelIso_all", 1);
  Float_t muon_iso_[128];
  tree->SetBranchAddress("Muon_miniPFRelIso_all", &muon_iso_);

  tree->SetBranchStatus("Muon_mediumId", 1);
  Bool_t muon_mediumid_[128];
  tree->SetBranchAddress("Muon_mediumId", &muon_mediumid_);

  tree->SetBranchStatus("Muon_promptMVA",1);    // wp T > 0.64
  Float_t muon_promptmva_[128];
  tree->SetBranchAddress("Muon_promptMVA", &muon_promptmva_);
  
  tree->SetBranchStatus("Muon_dxy", 1);
  Float_t muon_dxy_[128];
  tree->SetBranchAddress("Muon_dxy", &muon_dxy_);

  tree->SetBranchStatus("Muon_dz", 1);
  Float_t muon_dz_[128];
  tree->SetBranchAddress("Muon_dz", &muon_dz_);

  tree->SetBranchStatus("Muon_nTrackerLayers", 1);
  UChar_t muon_ntracklayers_[128];
  tree->SetBranchAddress("Muon_nTrackerLayers", &muon_ntracklayers_);

  tree->SetBranchStatus("nMuon", 1);
  Int_t nmuons_;
  tree->SetBranchAddress("nMuon",&nmuons_);

  tree->SetBranchStatus("Muon_looseId", 1);
  Bool_t muon_looseid_[128];
  tree->SetBranchAddress("Muon_looseId",&muon_looseid_);

//-------------------------- TAUS -----------------------------------------------------------------------------------------
  
  tree->SetBranchStatus("Tau_pt", 1);
  Float_t tau_pt_[128];
  tree->SetBranchAddress("Tau_pt",&tau_pt_);

  tree->SetBranchStatus("Tau_eta", 1);
  Float_t tau_eta_[128];
  tree->SetBranchAddress("Tau_eta",&tau_eta_);

  tree->SetBranchStatus("Tau_mass", 1);
  Float_t tau_mass_[128];
  tree->SetBranchAddress("Tau_mass",&tau_mass_);

  tree->SetBranchStatus("Tau_phi", 1);
  Float_t tau_phi_[128];
  tree->SetBranchAddress("Tau_phi",&tau_phi_);

  tree->SetBranchStatus("Tau_decayMode", 1);
  UChar_t tau_decay_[128];
  tree->SetBranchAddress("Tau_decayMode",&tau_decay_);

  tree->SetBranchStatus("Tau_idDeepTau2018v2p5VSe", 1);
  UChar_t tauidvse_[128];
  tree->SetBranchAddress("Tau_idDeepTau2018v2p5VSe",&tauidvse_);

  tree->SetBranchStatus("Tau_idDeepTau2018v2p5VSmu", 1);
  UChar_t tauidvsmu_[128];
  tree->SetBranchAddress("Tau_idDeepTau2018v2p5VSmu",&tauidvsmu_);

  tree->SetBranchStatus("Tau_idDeepTau2018v2p5VSjet", 1);
  UChar_t tauidvsjet_[128];
  tree->SetBranchAddress("Tau_idDeepTau2018v2p5VSjet",&tauidvsjet_);

  tree->SetBranchStatus("Tau_charge", 1);
  Short_t tau_charge_[128];
  tree->SetBranchAddress("Tau_charge",&tau_charge_);

  tree->SetBranchStatus("Tau_dxy", 1);
  Float_t tau_dxy_[128];
  tree->SetBranchAddress("Tau_dxy",&tau_dxy_);

  tree->SetBranchStatus("Tau_dz", 1);
  Float_t tau_dz_[128];
  tree->SetBranchAddress("Tau_dz",&tau_dz_);

  tree->SetBranchStatus("nTau", 1);
  Int_t ntaus_;
  tree->SetBranchAddress("nTau",&ntaus_);

//-------------------------- MC TRUTH -------------------------------------------------------------------------------------

  tree->SetBranchStatus("Tau_genPartFlav", 1);
  UChar_t tau_source_[128];
  tree->SetBranchAddress("Tau_genPartFlav",&tau_source_);

  tree->SetBranchStatus("Electron_genPartFlav", 1);
  UChar_t ele_source_[128];
  tree->SetBranchAddress("Electron_genPartFlav",&ele_source_);

  tree->SetBranchStatus("Muon_genPartFlav", 1);
  UChar_t muon_source_[128];
  tree->SetBranchAddress("Muon_genPartFlav",&muon_source_);

  tree->SetBranchStatus("nGenPart", 1);
  Int_t ngenparts_;
  tree->SetBranchAddress("nGenPart",&ngenparts_);

  tree->SetBranchStatus("GenPart_pdgId", 1);
  Int_t genpart_id_[1024];
  tree->SetBranchAddress("GenPart_pdgId",&genpart_id_);

  tree->SetBranchStatus("GenPart_statusFlags", 1);
  UShort_t genpart_statusFlags_[1024];
  tree->SetBranchAddress("GenPart_statusFlags",&genpart_statusFlags_);

  tree->SetBranchStatus("GenPart_pt", 1);
  Float_t genpart_pt_[1024];
  tree->SetBranchAddress("GenPart_pt",&genpart_pt_);

//-------------------------- JETS -----------------------------------------------------------------------------------------

  tree->SetBranchStatus("Jet_pt", 1);
  Float_t jet_pt_[128];
  tree->SetBranchAddress("Jet_pt",&jet_pt_);

  tree->SetBranchStatus("Jet_eta", 1);
  Float_t jet_eta_[128];
  tree->SetBranchAddress("Jet_eta",&jet_eta_);

  tree->SetBranchStatus("Jet_phi", 1);
  Float_t jet_phi_[128];
  tree->SetBranchAddress("Jet_phi",&jet_phi_);
  
  tree->SetBranchStatus("Jet_mass", 1);
  Float_t jet_mass_[128];
  tree->SetBranchAddress("Jet_mass",&jet_mass_);

  tree->SetBranchStatus("Jet_hadronFlavour", 1);
  UChar_t jet_flav_[128];
  tree->SetBranchAddress("Jet_hadronFlavour",&jet_flav_);

  tree->SetBranchStatus("Jet_btagUParTAK4B", 1); //Jet_btagUParTAK4B
  Float_t jet_btag_[128];
  tree->SetBranchAddress("Jet_btagUParTAK4B",&jet_btag_);

  tree->SetBranchStatus("Jet_rawFactor", 1);
  Float_t jet_raw_[128];
  tree->SetBranchAddress("Jet_rawFactor",&jet_raw_);

  tree->SetBranchStatus("nJet", 1);
  Int_t njets_;
  tree->SetBranchAddress("nJet",&njets_);

//-------------------------- HIGH LEVEL TRIGGER ---------------------------------------------------------------------------
  
  tree->SetBranchStatus("HLT_IsoMu24", 1);
  Bool_t mutri_;
  tree->SetBranchAddress("HLT_IsoMu24",&mutri_);

  tree->SetBranchStatus("HLT_IsoMu27", 1);
  Bool_t mutri2_;
  tree->SetBranchAddress("HLT_IsoMu27",&mutri2_);

  tree->SetBranchStatus("HLT_Ele30_WPTight_Gsf", 1);
  Bool_t eletri_;
  tree->SetBranchAddress("HLT_Ele30_WPTight_Gsf",&eletri_);

  tree->SetBranchStatus("HLT_Ele32_WPTight_Gsf", 1);
  Bool_t eletri2_;
  tree->SetBranchAddress("HLT_Ele32_WPTight_Gsf",&eletri2_);

//-------------------------- FLAGS ----------------------------------------------------------------------------------------

  tree->SetBranchStatus("Flag_goodVertices", 1);
  Bool_t flag1_;
  tree->SetBranchAddress("Flag_goodVertices",&flag1_);

  tree->SetBranchStatus("Flag_globalSuperTightHalo2016Filter", 1);
  Bool_t flag2_;
  tree->SetBranchAddress("Flag_globalSuperTightHalo2016Filter",&flag2_);

  tree->SetBranchStatus("Flag_EcalDeadCellTriggerPrimitiveFilter", 1);
  Bool_t flag3_;
  tree->SetBranchAddress("Flag_EcalDeadCellTriggerPrimitiveFilter",&flag3_);

  tree->SetBranchStatus("Flag_BadPFMuonFilter", 1);
  Bool_t flag4_;
  tree->SetBranchAddress("Flag_BadPFMuonFilter",&flag4_);

  tree->SetBranchStatus("Flag_BadPFMuonDzFilter", 1);
  Bool_t flag5_;
  tree->SetBranchAddress("Flag_BadPFMuonDzFilter",&flag5_);

  tree->SetBranchStatus("Flag_hfNoisyHitsFilter", 1);
  Bool_t flag6_;
  tree->SetBranchAddress("Flag_hfNoisyHitsFilter",&flag6_);

  tree->SetBranchStatus("Flag_eeBadScFilter", 1);
  Bool_t flag7_;
  tree->SetBranchAddress("Flag_eeBadScFilter",&flag7_);

  tree->SetBranchStatus("Flag_ecalBadCalibFilter", 1);
  Bool_t flag8_;
  tree->SetBranchAddress("Flag_ecalBadCalibFilter",&flag8_);

//-------------------------- RANDOM STUFF ---------------------------------------------------------------------------------

  tree->SetBranchStatus("Rho_fixedGridRhoFastjetCentralCalo", 1);
  Float_t rho_calo_;
  tree->SetBranchAddress("Rho_fixedGridRhoFastjetCentralCalo",&rho_calo_);
  
  tree->SetBranchStatus("Pileup_nTrueInt", 1);
  Float_t npu2_;
  tree->SetBranchAddress("Pileup_nTrueInt",&npu2_);

  runtree->SetBranchStatus("genEventSumw", 1);
  Double_t sumgenw_;
  runtree->SetBranchAddress("genEventSumw",&sumgenw_);

  tree->SetBranchStatus("PuppiMET_pt",  1);
  Float_t met_pt_;
  tree->SetBranchAddress("PuppiMET_pt", &met_pt_);

  tree->SetBranchStatus("PuppiMET_phi",  1);
  Float_t met_phi_;
  tree->SetBranchAddress("PuppiMET_phi", &met_phi_);

//-------------------------- JET ID ---------------------------------------------------------------------------------------

  tree->SetBranchStatus("Jet_neHEF", 1);
  Float_t jet_neHEF_[128];
  tree->SetBranchAddress("Jet_neHEF", &jet_neHEF_);

  tree->SetBranchStatus("Jet_chHEF", 1);
  Float_t jet_chHEF_[128];
  tree->SetBranchAddress("Jet_chHEF", &jet_chHEF_);

  tree->SetBranchStatus("Jet_neEmEF", 1);
  Float_t jet_neEmEF_[128];
  tree->SetBranchAddress("Jet_neEmEF", &jet_neEmEF_);

  tree->SetBranchStatus("Jet_chEmEF", 1);
  Float_t jet_chEmEF_[128];
  tree->SetBranchAddress("Jet_chEmEF", &jet_chEmEF_);

  tree->SetBranchStatus("Jet_muEF", 1);
  Float_t jet_muEF_[128];
  tree->SetBranchAddress("Jet_muEF", &jet_muEF_);

  tree->SetBranchStatus("Jet_neMultiplicity", 1);
  UChar_t jet_neMultiplicity_[128];
  tree->SetBranchAddress("Jet_neMultiplicity", &jet_neMultiplicity_);

  tree->SetBranchStatus("Jet_chMultiplicity", 1);
  UChar_t jet_chMultiplicity_[128];
  tree->SetBranchAddress("Jet_chMultiplicity", &jet_chMultiplicity_);

  runtree->GetEntry(0);

  Float_t weightscale_=1/sumgenw_;

  Long64_t numEntries = tree->GetEntries();

  string year = Run(extrainfo);
  Bool_t MC = isMC(extrainfo);

  cout<<"Year: "<<year<<", is MC data: "<<MC<<endl;
  if(YearConfig_map.find(year) == YearConfig_map.end()){
    cout << "ERROR: no configuration found for year: " << year << " (file: " << srcfile + extrainfo << ")" << endl;
    return;
  }
  YearConfig cfg = YearConfig_map[year];

  weightscale_*=numEntries/(float)sampleevents_;
  Float_t lumi = cfg.lumi_recorded; //(in fb^-1)
  cout<< "Luminosity: " << lumi << endl;
  weightscale_*=lumi*xsec_*1000;

//-------------------------- OUTPUT ---------------------------------------------------------------------------------------
  TFile *output = new TFile("testoutput.root","RECREATE");
  TDirectory *dir1 = output->mkdir("bveto");
  TDirectory *dir2 = output->mkdir("2b");

  dir1->cd();
  TTree *outtree_bveto = new TTree("outtree","outtree");
  dir2->cd();
  TTree *outtree_2b = new TTree("outtree","outtree");

  Int_t O_njets, O_nbjets, O_tausource, O_lepsource, O_vsjet;
  Bool_t  O_ismuon, O_islepT;
  Float_t O_taupt,  O_taueta,  O_tauphi,  O_taum,  O_tauDM;
  Float_t O_leppt,  O_lepeta,  O_lepphi,  O_lepm;
  Float_t O_jetspt[128], O_jetseta[128], O_jetsphi[128], O_jetsm[128];
  Float_t O_mjj, O_deltaRjj, O_mvis, O_metpt, O_metphi, O_weight;

  auto setBranches = [&](TTree* t){
    t->Branch("weight",   &O_weight,    "weight/F");
    t->Branch("ismuon",		&O_ismuon,		 "ismuon/O");
    t->Branch("islepT",		&O_islepT,		"islepT/O");

    t->Branch("taupt",		&O_taupt,		   "taupt/F");
    t->Branch("taueta",		&O_taueta,		 "taueta/F");
    t->Branch("tauphi",		&O_tauphi,		 "tauphi/F");
    t->Branch("taum",		  &O_taum,		   "taum/F");
    t->Branch("tauDM",		&O_tauDM,		   "tauDM/F");
    t->Branch("tausource", &O_tausource, "tausource/I");
    t->Branch("vsjet",    &O_vsjet,      "vsjet/I");

    t->Branch("leppt",		&O_leppt,		   "leppt/F");
    t->Branch("lepeta",		&O_lepeta,		 "lepeta/F");
    t->Branch("lepphi",		&O_lepphi,		 "lepphi/F");
    t->Branch("lepm",		  &O_lepm,		   "lepm/F");
    t->Branch("lepsource", &O_lepsource, "lepsource/I");

    t->Branch("njets",    &O_njets,      "njets/I"); 
    t->Branch("jetspt",   O_jetspt,      "jetspt[njets]/F");
    t->Branch("jetseta",  O_jetseta, 	   "jetseta[njets]/F");
    t->Branch("jetsphi", 	O_jetsphi, 	   "jetsphi[njets]/F");
    t->Branch("jetsm", 	  O_jetsm, 	     "jetsm[njets]/F");  

    t->Branch("metpt",   	&O_metpt,   	 "metpt/F");
    t->Branch("metphi",  	&O_metphi,  	 "metphi/F");
    t->Branch("mvis",     &O_mvis,       "mvis/F");
    t->Branch("nbjets",   &O_nbjets,     "nbjets/I");  
  };

  setBranches(outtree_bveto);
  setBranches(outtree_2b);

//-------------------------------------------------------------------------------------------------------------------------

  const int parity = (year == "2025") ? 1 : 0;

  for (Long64_t i = 0; i < numEntries; ++i) {

    if ((i % 2) != parity) continue;
    tree->GetEntry(i);

	  Float_t weight_=genweight_*weightscale_;
    if(year == "2024") weight_*=pu_SF_2024->evaluate({npu2_,"nominal"});
    else if(year == "2025") weight_*=pu_SF_2025->evaluate({npu2_,"nominal"});

    weight_ *= 2.;  // Divisione 2024/2025

    bool excflag = 0;
	  bool btagflag = 0;
    bool ismuon = false;
    Int_t ntaus=0, taucharge=0, nelectrons=0, nmuons=0, lepcharge=0, njets=0, nbjets=0;
    Float_t jetspt[128], jetseta[128], jetsphi[128], jetsm[128];

    Bool_t METfilters= (flag1_ && flag2_ && flag3_ && flag4_ && flag5_ && flag6_ && flag7_ && flag8_);
    if(!METfilters) excflag=1;

    ROOT::Math::PtEtaPhiMVector p4tau, p4lep;

    Bool_t istauL=false, islepL=false;
	  Bool_t istauT=false, islepT=false; 
	  Float_t taupt,taueta,leppt,lepeta;
    Float_t  fake_weight=1., fake_weight2=1., fake_weight3=1.;

    if(sample==3 || sample==4 || sample==5){
      Float_t O_topreweight=1.;
      Int_t ntops=0;

      for(int j=0; j<ngenparts_; j++){
        if(abs(genpart_id_[j])==6 && (genpart_statusFlags_[j]/8192)%2){
          ntops++;
          Float_t pt=genpart_pt_[j];
          O_topreweight*=0.103*exp(-0.0118*pt)-0.000134*pt+0.973;
          O_topreweight*=0.991+0.000075*pt;
        }
      }
      if(ntops>1){
        O_topreweight=sqrt(O_topreweight);
        weight_*=O_topreweight;
      }
    }

    //-------------------------- TAU ----------------------------------------------------------------
    
    int tauindex=0;
    for(int j=0; j<ntaus_; j++){
      int vsjet = static_cast<int>(tauidvsjet_[j]);
      Float_t pt = tau_pt_[j];
      Bool_t pass = TauSelector_FR(pt, tau_eta_[j], tauidvse_[j], tauidvsmu_[j], tauidvsjet_[j], tau_source_[j], tau_decay_[j], tau_dz_[j], weight_, fake_weight, year);

      if(pass){
	      ntaus++;
        tauindex = j;
		    taucharge = tau_charge_[j];
		    p4tau = ROOT::Math::PtEtaPhiMVector(pt,tau_eta_[j],tau_phi_[j],tau_mass_[j]);
	      istauL = true;
        taupt = pt;
		    taueta = tau_eta_[j];
      }
    }

    //-----------------------------------------------------------------------------------------------
        
    int typeevent=0; //1=mutauh, 2=eletauh
    int eleindex=200;
    int muindex=200;
      
    if(ntaus == 1){

    	for(int j=0; j<nelectrons_; j++){
          Float_t pt = ele_pt_[j];
          Bool_t pass = ElectronSelector_FR(pt, ele_eta_[j], ele_phi_[j], ele_noisomvaid90_[j], ele_dxy_[j], ele_dz_[j], ele_conv_[j], ele_r9_[j], ele_gain_[j], run_, weight_, fake_weight, year);        
          
          if(pass){
            if(year == "2024")  weight_ *= ele_HLT_2024->evaluate({"2024Prompt","sf","HLT_SF_Ele30_MVAiso80ID",ele_eta_[j],pt}); 
            else if(year == "2025") weight *= ele_HLT_2025->evaluate({"allEras",ele_eta_[j],pt});    
            nelectrons++;
            eleindex = j;
            lepcharge = ele_charge_[j];
            p4lep = ROOT::Math::PtEtaPhiMVector(pt,ele_eta_[j],ele_phi_[j],ele_mass_[j]);
            islepL = true;
            leppt = pt;
            lepeta = ele_eta_[j];
            if(ele_promptmva_[j] > 0.9)  islepT=true;
          }
    	}
      
    	for(int j=0; j<nmuons_; j++){
        Float_t pt = muon_pt_[j];
        Bool_t pass = MuonSelector_FR(pt, muon_eta_[j], muon_phi_[j], muon_looseid_[j], muon_dxy_[j], muon_dz_[j], muon_isoscore_[j], muon_charge_[j], muon_ntracklayers_[j], event_, ls_, weight_, fake_weight, year);

        if(pass){
          if(year == "2024") weight_ *= muon_HLT_SF_2024->evaluate({muon_eta_[j],pt,"nominal"});   // TRIG SF
          else if(year == "2025") weight_ *= muon_HLT_SF_2025->evaluate({muon_eta_[j],pt,"nominal"});
          nmuons++;
	  		  muindex = j;
	  	    lepcharge = muon_charge_[j];
	  		  p4lep = ROOT::Math::PtEtaPhiMVector(pt,muon_eta_[j],muon_phi_[j],muon_mass_[j]);
			    islepL = true;
		      leppt = pt;
			    lepeta = muon_eta_[j];
		      if(muon_promptmva_[j] > 0.64 && muon_isoscore_[j]<0.15) islepT = true;
        }
    	}

		//----------------------- Veto on additional Loose leptons -------------------------------------

      for(int i=0; i<nelectrons_; i++){
        if(i==eleindex) continue;
        if(ele_pt_[i] > 10 && abs(ele_eta_[i]) < 2.4 && static_cast<int>(ele_id_[i])>=1) excflag=1;
      }

      for(int i=0; i<nmuons_; i++){
        if(i==muindex) continue;
        if(muon_pt_[i] > 10 && abs(muon_eta_[i]) < 2.4 && muon_looseid_[i]) excflag=1;
      }

		//----------------------------------------------------------------------------------------------

      if(nmuons==1 && nelectrons==0){ 
        typeevent=1; //Mu-tauh events
        ismuon = true;
      }else if(nelectrons==1 && nmuons==0){ 
        typeevent=2; //E-tauh events
        ismuon = false;
      }

		  if(deltaR(p4tau,p4lep) < 0.4) excflag = 1; 

    	for(int j=0; j<njets_; j++){
        ROOT::Math::PtEtaPhiMVector p4jet(jet_pt_[j],jet_eta_[j],jet_phi_[j],jet_mass_[j]);
        if(deltaR(p4jet,p4tau)<0.4) continue;
        if(deltaR(p4jet,p4lep)<0.4) continue;

        Float_t jetpt = jet_pt_[j];
        Float_t jetphi = jet_phi_[j];
        Bool_t pass = JetSelector(jetpt,jet_eta_[j],jetphi,jet_raw_[j],rho_calo_, jet_neHEF_[j], jet_neEmEF_[j], jet_chEmEF_[j], jet_muEF_[j], jet_chHEF_[j], jet_neMultiplicity_[j], jet_chMultiplicity_[j]);
        if(pass) {
          njets++;

          bool isvetomap = cfg.jetvetomap->evaluate({"jetvetomap",jet_eta_[j],jetphi});
          if ((jet_chEmEF_[j] + jet_neEmEF_[j])<0.9 && isvetomap){
            excflag = 1;
            break;
          }

          if(TMath::Abs(jet_eta_[j]) < 2.5){
            if(btagSelector(jet_btag_[j])) nbjets++;
            btagSF(jet_btag_[j], jet_flav_[j], jetpt, jet_eta_[j], weight_, excflag);
          }

          if(nbjets>2) break;

          jetspt[njets-1] = jetpt;
          jetseta[njets-1] = jet_eta_[j];
          jetsphi[njets-1] = jet_phi_[j];
          jetsm[njets-1] = jet_mass_[j];
        }
    	}
    }
    
    bool trigpath=false; 
    if(typeevent==1) trigpath=mutri_; 
    else if(typeevent==2) trigpath=eletri_;
    if(!istauL || !islepL) excflag=1;
	
    if(trigpath and typeevent>0 and !excflag and njets>=2 and nbjets < 3 and nbjets != 1){

      ROOT::Math::PtEtaPhiMVector p4 = p4lep+p4tau;
      float mvis_ = p4.M(); 
	
      O_weight   = weight_;
      O_ismuon   = ismuon;
      O_islepT   = islepT;

      O_taupt    = p4tau.Pt();
	    O_taueta   = p4tau.Eta();
	    O_tauphi   = p4tau.Phi();
      O_taum     = p4tau.M();
      O_tauDM    = static_cast<int>(tau_decay_[tauindex]);
      O_tausource = static_cast<int>(tau_source_[tauindex]);
      O_vsjet = static_cast<int>(tauidvsjet_[tauindex]);

      O_leppt    = p4lep.Pt();
      O_lepeta   = p4lep.Eta();
      O_lepphi   = p4lep.Phi();
      O_lepm     = p4lep.M();
      if(ismuon) O_lepsource = static_cast<int>(muon_source_[muindex]);
      else O_lepsource = static_cast<int>(ele_source_[eleindex]);

      O_njets    = njets;
      for(int id=0; id<njets; id++){
        O_jetspt[id]  = jetspt[id];
        O_jetseta[id] = jetseta[id];
        O_jetsphi[id] = jetsphi[id];
        O_jetsm[id]   = jetsm[id];
      }

      O_mvis     = mvis_;
	    O_metpt    = met_pt_;
	    O_metphi   = met_phi_;
      O_nbjets   = nbjets;
      
      if(nbjets==0 && tau_charge_[tauindex]==lepcharge) outtree_bveto->Fill();
      if(nbjets==2 && tau_charge_[tauindex]!=lepcharge) outtree_2b->Fill();
    }
  }

  output->cd();

  dir1->cd(); 
  outtree_bveto->Write();
  dir2->cd(); 
  outtree_2b->Write();

  f->Close();
  output->Close();
}


int main(int argc, char* argv[]) {

  TString srcfile=argv[1];
  int sample= std::atoi(argv[2]);
  float xsec_= std::atof(argv[3]);
  int sampleevents_= std::atoi(argv[4]);
  TString extrainfo=argv[5];

  analyze(srcfile,sample,xsec_,sampleevents_,extrainfo);

  return 1;
}
