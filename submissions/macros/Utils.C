#include <iostream>
#include <string>
#include "TString.h"
#include <vector>
#include <array>
#include <map>
#include <fstream>
#include <algorithm>
#include <nlohmann/json.hpp>
#include <cmath>
#include <variant>
using json = nlohmann::json;

#include "Corrections.C"

string Run(TString file) {
    string year;
    
    if (file.Contains("2022"))      year = "2022";
    else if (file.Contains("2023")) year = "2023";
    else if (file.Contains("2024")) year = "2024";
    else if (file.Contains("2025")) year = "2025";
    else if (file.Contains("2026")) year = "2026";
    else year = "Run year wasn't found!";

    return year;
}

Bool_t isMC(TString file){
  if(file.Contains("MC")) return true;
  else return false;
}

struct YearConfig{
    string goldenjson;
    float lumi_recorded;
    decltype(JET_veto_2024) jetvetomap;
    array<float, 10> lumi_eff;
};

// lumi_eff array = {PFjet40,PFJet60,PFjet80,PFJet110,PFjet140,PFJet200,PFjet260,PFHT180,PFHT250,PFHT350}
map<string, YearConfig> YearConfig_map = {
    {"2024", {"jsons_2024/Cert_Collisions2024_378981_386951_Golden.json",
              109.82,
              JET_veto_2024,
              {0.000211039,0.00166,0.00640,0.02428,0.07285,0.31221,0.85371,0.00959,0.02665,0.42686}}
    },
    {"2025", {"jsons_2025/Cert_Collisions2025_391658_398903_Golden.json",
              110.37,
              JET_veto_2025,
              {0.000228216,0.001521439,0.004564318,0.020495411,0.061486234,0.257401072,0.864254208,0.008512316,0.024588725,0.432127104}}
    }
};

//Practical functions for some computations

Float_t deltaPhi(const Float_t& phi1, const Float_t &phi2) {
  Float_t result = phi1 - phi2;
  while (result > M_PI) result -= 2*M_PI;
  while (result <= -M_PI) result += 2*M_PI;
  return result;
}

void JetPhi(Float_t &phi){  // Safeguard against cases where the phi is not in the range of the vetomap corrections
  if(abs(phi)>3.141592653589793){ 
    if(std::signbit(phi)) phi+=6.2831853;
    else phi-=6.2831853;
  }
}

double deltaR(const ROOT::Math::PtEtaPhiMVector &a, const ROOT::Math::PtEtaPhiMVector &b){
  double dPhi = deltaPhi(a.Phi(), b.Phi());
  return sqrt( dPhi*dPhi + (a.Eta() - b.Eta())*(a.Eta() - b.Eta()) );
}

double get_rndm(double mean, double sigma, double n, double alpha, double phi, int evtNumber, int lumiNumber) {
  // instantiate CB and get random number following the CB
  CrystalBall cb(mean, sigma, alpha, n);
  int64_t phi_seed = static_cast<int64_t>((phi / M_PI) * ((1LL << 31) - 1)) & 0xFFF;
  SeedSequence seq{static_cast<uint32_t>(evtNumber), static_cast<uint32_t>(lumiNumber), static_cast<uint32_t>(phi_seed)};
  uint32_t seed;
  seq.generate(&seed, &seed + 1);
  TRandom3 rnd(seed);
  double rndm = rnd.Rndm();
  return cb.invcdf(rndm);
}


//Object selectors

Bool_t TauSelector(Float_t &pt, Float_t eta, UChar_t vse_, UChar_t vsmu_, UChar_t vsjet_, UChar_t source_, UChar_t DM_, Float_t dz, Float_t &weight, TString year){
  int DM = static_cast<int>(DM_);
  if(DM==2 or DM==5 or DM==6) return false;
  int vse = static_cast<int>(vse_);
  int vsmu = static_cast<int>(vsmu_);
  int vsjet = static_cast<int>(vsjet_);

  if(pt>20 and abs(eta)<2.3 and vse>=6 and vsmu>=4 and vsjet>=7 and abs(dz)<0.2){
    int source = static_cast<int>(source_);

    //Scale factor for genuine taus
    if(year == "2024") weight *= tau_SFvsjet_2024->evaluate({pt,DM,source,"VTight","Tight","nom","dm"});
    else if(year == "2025") weight *= tau_SFvsjet_2025->evaluate({pt,DM,source,"VTight","Tight","Tight","nom","dm"});

    //Scale factors for misidentified taus
    if(source==2 || source==4) {
      if(year == "2024") weight *= tau_SFvsmu_2024->evaluate({abs(eta),source,"Tight","Tight","Tight","nom"});
      else if(year == "2025") weight *= tau_SFvsmu_2025->evaluate({abs(eta),source,"Tight","Tight","VTight","nom"});     
    }
    else if(source==1 || source==3) {
      if(year == "2024") weight *= tau_SFvse_2024->evaluate({abs(eta),DM,source,"Tight","nom"});
      else if(year == "2025") weight *= tau_SFvse_2025->evaluate({abs(eta),DM,source,"Tight","nom"});
    }
    //Energy scale correction
    else if(source==5){
      if(year == "2024") pt *= tau_energyscale_2024->evaluate({pt,abs(eta),DM,source,"DeepTau2018v2p5","VTight","Tight","nom"});
      else if(year == "2025") pt *= tau_energyscale_2025->evaluate({pt,abs(eta),DM,source,"DeepTau2018v2p5","VTight","Tight","nom"});  
    }
    return true;
  }
  else return false;
}

/*
Bool_t ElectronSelector(Float_t &pt, Float_t eta, Float_t phi, Bool_t id, Float_t dxy, Float_t dz, Bool_t convveto, Float_t r9, UChar_t gain, UInt_t run, Float_t &weight){
  if(pt>30 and abs(eta)<2.5 and id and abs(dxy)<0.1 and abs(dz)<0.2 and convveto){
    weight *= ele_HLT->evaluate({"2024Prompt","sf","HLT_SF_Ele30_MVAiso80ID",eta,pt}); //Trigger SF
    weight *= ele_SF->evaluate({"2024Prompt","sf","wp80iso",eta,pt}); //ID SF

    if(pt<75) {
      weight *= ele_SF->evaluate({"2024Prompt","sf","Reco20to75",eta,pt}); //reco SF
    }
    else {
      weight *= ele_SF->evaluate({"2024Prompt","sf","RecoAbove75",eta,pt});
    }

    pt *= ele_scale->evaluate({pt,r9,eta}); //Momentum scale correction
    float sig_smear = ele_smearing->evaluate({"smear",pt,r9,eta});                                                                                                             
    float ran = gRandom->Gaus(1.,sig_smear);                                                                                                                                          
    pt *= ran; //Momentum smearing correction
    return true;
  }
  else return false;  
}
*/

Bool_t ElectronSelectorPromptMVA(Float_t &pt, Float_t eta, Float_t phi, Bool_t id, Float_t promptid, Float_t dxy, Float_t dz, Bool_t convveto, Float_t r9, UChar_t gain, UInt_t run, Float_t &weight, TString year){
  if(pt>30 && abs(eta)<2.5 && abs(dxy)<0.1 && abs(dz)<0.2 && convveto && promptid > 0.9 && id){
    if(year == "2024") weight *= ele_HLT_2024->evaluate({"2024Prompt","sf","HLT_SF_Ele30_MVAiso80ID",eta,pt}); //Trigger SF
    else if(year == "2025") weight *= ele_HLT_2025->evaluate({"allEras",eta,pt}); //Trigger SF

    if(year == "2024") weight *= ele_SF_2024->evaluate({"2024Prompt","sf","wp90iso",eta,pt}); //ID SF
    else if(year == "2025") weight *= ele_SF_2025->evaluate({"2025Prompt","sf","wp90iso",eta,pt}); //ID SF

    float eta_gap = eta, pt_gap = pt;
    if(eta_gap >= 1.4442 && eta_gap <= 1.505)        eta_gap = eta_gap - 0.2;
    else if(eta_gap <= -1.4442 && eta_gap >= -1.505) eta_gap = eta_gap + 0.2;
    else if(eta_gap > 1.505 && eta_gap <= 1.566)     eta_gap = eta_gap + 0.2;
    else if(eta_gap < -1.505 && eta_gap >= -1.566)   eta_gap = eta_gap - 0.2;

    if(year == "2024" && pt < 500.) weight *= ele_SF_2024->evaluate({"2024Prompt","sf","PromptMVA-Tight",eta_gap,pt_gap}); //ID SF
    else if(year == "2025" && pt < 500.) weight *= ele_SF_2025->evaluate({"2025Prompt","sf","PromptMVA-Tight",eta_gap,pt_gap}); //ID SF

    if(pt<75){ //reco SF
      if(year == "2024") weight *= ele_SF_2024->evaluate({"2024Prompt","sf","Reco20to75",eta,pt}); 
      else if(year == "2025") weight *= ele_SF_2025->evaluate({"2025Prompt","sf","Reco20to75",eta,pt}); 
    }
    else {
      if(year == "2024") weight *= ele_SF_2024->evaluate({"2024Prompt","sf","RecoAbove75",eta,pt}); 
      else if(year == "2025") weight *= ele_SF_2025->evaluate({"2025Prompt","sf","RecoAbove75",eta,pt}); 
    }

    if(year == "2024") pt *= ele_scale_2024->evaluate({pt,r9,eta}); //Momentum scale correction
    else if(year == "2025") pt *= ele_scale_2025->evaluate({pt,r9,eta}); //Momentum scale correction

    float sig_smear = 0.;
    if(year == "2024") sig_smear = ele_smearing_2024->evaluate({"smear",pt,r9,eta});
    else if(year == "2025") sig_smear = ele_smearing_2025->evaluate({"smear",pt,r9,eta});

    float ran = gRandom->Gaus(1.,sig_smear);                                                                                                                                          
    pt *= ran; //Momentum smearing correction
    return true;
  }
  else return false;  
}

/*
Bool_t MuonSelector(Float_t &pt, Float_t eta, Float_t phi, Bool_t id, Float_t dxy, Float_t dz, Float_t isoscore, Int_t charge, UChar_t tracklayers_char, ULong64_t event, UInt_t ls, Float_t &weight){
  if(pt > 30 && abs(eta) < 2.4 && id && abs(dxy)<0.1 && abs(dz)<0.2 && isoscore<0.15){
    weight *= muon_SF1->evaluate({eta,pt,"nominal"}); // ID SF
    weight *= muon_SF2->evaluate({eta,pt,"nominal"}); // ISO SF
    weight *= muon_HLT_SF->evaluate({eta,pt,"nominal"}); // TRIG SF
    float pt_in = pt;

    float aMC          = muon_amc->evaluate({eta,phi,"nom"});
    float MMC          = muon_Mmc->evaluate({eta,phi,"nom"});
    pt = 1/((MMC/pt)+aMC*charge); // Momentum scale correction 

    float ntracklayers = static_cast<float>(tracklayers_char);
    float mean         = muon_cbparams->evaluate({abs(eta),ntracklayers,0});
    float sigma        = muon_cbparams->evaluate({abs(eta),ntracklayers,1});
    float n            = muon_cbparams->evaluate({abs(eta),ntracklayers,2});
    float alpha        = muon_cbparams->evaluate({abs(eta),ntracklayers,3});
    float kDATA        = muon_kdata->evaluate({abs(eta),"nom"});
    float kMC          = muon_kmc->evaluate({abs(eta),"nom"});
    float polyparam0   = muon_polyparams->evaluate({abs(eta),ntracklayers,0});
    float polyparam1   = muon_polyparams->evaluate({abs(eta),ntracklayers,1});
    float polyparam2   = muon_polyparams->evaluate({abs(eta),ntracklayers,2});
    float std          = polyparam0+pt*polyparam1+pt*pt*polyparam2;
    float kfactor      = 0.;
    if(kDATA>kMC) kfactor = sqrt(kDATA*kDATA-kMC*kMC);
    float rndm         = get_rndm(mean, sigma, n, alpha, phi, static_cast<int>(event), ls);

    float energy_SF =(1+kfactor*std*rndm); // Momentum smearing correction
    if(pt < 0. || !std::isfinite(energy_SF)) pt = pt_in;
    else pt *= energy_SF;

    return true;
  }
  else return false;
}
*/

Bool_t MuonSelectorPromptMVA(Float_t &pt, Float_t eta, Float_t phi, Bool_t id, Float_t promptid, Float_t dxy, Float_t dz, Float_t isoscore, Int_t charge, UChar_t tracklayers_char, ULong64_t event, UInt_t ls, Float_t &weight, TString year){
  if(pt > 30 && abs(eta) < 2.4 && abs(dxy)<0.1 && abs(dz)<0.2 && isoscore<0.15 && promptid > 0.64 && id){
    if(year == "2024") weight *= muon_SF1den_2024->evaluate({eta,pt,"nominal"});   // ID SF Loose
    else if(year == "2025") weight *= muon_SF1den_2025->evaluate({eta,pt,"nominal"});

    if(year == "2024") weight *= muon_SFprompt_2024->evaluate({eta,pt,"nominal"}); // ID SF Tight
    else if(year == "2025") weight *= muon_SFprompt_2025->evaluate({eta,pt,"nominal"});

    if(year == "2024") weight *= muon_SF2_2024->evaluate({eta,pt,"nominal"});      // ISO SF
    else if(year == "2025") weight *= muon_SF2_2025->evaluate({eta,pt,"nominal"});

    if(year == "2024") weight *= muon_HLT_SF_2024->evaluate({eta,pt,"nominal"});   // TRIG SF
    else if(year == "2025") weight *= muon_HLT_SF_2025->evaluate({eta,pt,"nominal"});

    float pt_in = pt;
    float aMC, MMC;
    if(year == "2024"){  
      aMC          = muon_amc_2024->evaluate({eta,phi,"nom"});
      MMC          = muon_Mmc_2024->evaluate({eta,phi,"nom"});
    }else if(year == "2025"){
      aMC          = muon_amc_2025->evaluate({eta,phi,"nom"});
      MMC          = muon_Mmc_2025->evaluate({eta,phi,"nom"});    
    }

    pt = 1/((MMC/pt)+aMC*charge); // Momentum scale correction 

    float ntracklayers = static_cast<float>(tracklayers_char);
    float mean, sigma, n, alpha, kDATA, kMC, polyparam0, polyparam1, polyparam2;
    if(year == "2024"){
      mean         = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,0});
      sigma        = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,1});
      n            = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,2});
      alpha        = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,3});
      kDATA        = muon_kdata_2024->evaluate({abs(eta),"nom"});
      kMC          = muon_kmc_2024->evaluate({abs(eta),"nom"});
      polyparam0   = muon_polyparams_2024->evaluate({abs(eta),ntracklayers,0});
      polyparam1   = muon_polyparams_2024->evaluate({abs(eta),ntracklayers,1});
      polyparam2   = muon_polyparams_2024->evaluate({abs(eta),ntracklayers,2});
    }else if(year == "2025"){
      mean         = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,0});
      sigma        = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,1});
      n            = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,2});
      alpha        = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,3});
      kDATA        = muon_kdata_2025->evaluate({abs(eta),"nom"});
      kMC          = muon_kmc_2025->evaluate({abs(eta),"nom"});
      polyparam0   = muon_polyparams_2025->evaluate({abs(eta),ntracklayers,0});
      polyparam1   = muon_polyparams_2025->evaluate({abs(eta),ntracklayers,1});
      polyparam2   = muon_polyparams_2025->evaluate({abs(eta),ntracklayers,2});     
    }

    float std          = polyparam0+pt*polyparam1+pt*pt*polyparam2;
    float kfactor      = 0.;
    if(kDATA>kMC) kfactor = sqrt(kDATA*kDATA-kMC*kMC);
    float rndm         = get_rndm(mean, sigma, n, alpha, phi, static_cast<int>(event), ls);

    float energy_SF =(1+kfactor*std*rndm); // Momentum smearing correction
    if(pt < 0. || !std::isfinite(energy_SF)) pt = pt_in;
    else pt *= energy_SF;

    return true;
  }
  else return false;
}

Bool_t JetSelector(Float_t &pt, Float_t eta, Float_t &phi, Float_t rawfactor, Float_t rhocalo, Float_t neHEF, Float_t neEmEF, Float_t chEmEF, Float_t muEF, Float_t chHEF, Int_t neMultiplicity, Int_t chMultiplicity, TString year){
  if(abs(eta)<5.1){
    JetPhi(phi);

    pt *= (1-rawfactor);
    if(year == "2024") pt *= JEC_L2MC_2024->evaluate({eta,phi,pt}); // Jet pt scale correction
    else if(year == "2025") pt *= JEC_L2MC_2025->evaluate({eta,phi,pt}); // Jet pt scale correction

    float ran, JERSF; 
    if(year == "2024") ran = gRandom->Gaus(0,JER_2024->evaluate({eta,pt,rhocalo}));
    else if(year == "2025") ran = gRandom->Gaus(0,JER_2025->evaluate({eta,pt,rhocalo}));

    if(year == "2024") JERSF = JER_SF_2024->evaluate({eta,pt});
    else if(year == "2025") JERSF = JER_SF_2025->evaluate({eta,pt});

    pt *= 1+ran*sqrt(JERSF*JERSF-1);

    bool jetid = false;
    if(year == "2024") jetid = jet_id_tight_lepveto_2024->evaluate({abs(eta), chHEF, neHEF, chEmEF, neEmEF, muEF, chMultiplicity, neMultiplicity, chMultiplicity+neMultiplicity});
    else if(year == "2025") jetid = jet_id_tight_lepveto_2025->evaluate({abs(eta), chHEF, neHEF, chEmEF, neEmEF, muEF, chMultiplicity, neMultiplicity, chMultiplicity+neMultiplicity});

    if(!jetid) return false;
    if(pt<=50 && abs(eta)>2.5 && abs(eta)<3) return false;    // spikes in that abs(eta) range (for 2025 it should be resolved)    
    
    if(pt>30) return true;
    else return false;
  }
  else return false;
}

map<UInt_t, vector<pair<UInt_t,UInt_t>>> loadGoldenJSON(string filename){
    ifstream f(filename); 
    json data = json::parse(f);
    map<UInt_t, vector<pair<UInt_t,UInt_t>>> goldenMap;

    for (auto& [key, ranges] : data.items()) {
        UInt_t run = stoi(key);
        for (auto& ls : ranges) goldenMap[run].push_back({ls[0], ls[1]});
    }

    return goldenMap;
}

Bool_t is_valid_event(const std::map<UInt_t, std::vector<std::pair<UInt_t, UInt_t>>>& goldenMap, UInt_t run, UInt_t lumi) {
    auto it = goldenMap.find(run);
    if (it == goldenMap.end()) return false; // La run non esiste

    for (const auto& [in, fin] : it->second) {
        if (lumi >= in && lumi <= fin) {
            return true; // L'evento cade in un intervallo valido
        }
    }
    return false;
}

// Prescaled luminosity for the hadronic HLTs
Float_t trigpath_Jet(string year, const Bool_t HLT_PFJet40_, const Bool_t HLT_PFJet60_, const Bool_t HLT_PFJet80_, const Bool_t HLT_PFJet110_, const Bool_t HLT_PFJet140_, const Bool_t HLT_PFJet200_, const Bool_t HLT_PFJet260_, const Bool_t HLT_PFHT180_, const Bool_t HLT_PFHT250_, const Bool_t HLT_PFHT350_){
    vector<float> lumi = {-200.};
    if(HLT_PFJet40_)  lumi.push_back(YearConfig_map[year].lumi_eff[0]);
    if(HLT_PFJet60_)  lumi.push_back(YearConfig_map[year].lumi_eff[1]);
    if(HLT_PFJet80_)  lumi.push_back(YearConfig_map[year].lumi_eff[2]);
    if(HLT_PFJet110_) lumi.push_back(YearConfig_map[year].lumi_eff[3]);
    if(HLT_PFJet140_) lumi.push_back(YearConfig_map[year].lumi_eff[4]);
    if(HLT_PFJet200_) lumi.push_back(YearConfig_map[year].lumi_eff[5]);
    if(HLT_PFJet260_) lumi.push_back(YearConfig_map[year].lumi_eff[6]);
    if(HLT_PFHT180_)  lumi.push_back(YearConfig_map[year].lumi_eff[7]);
    if(HLT_PFHT250_)  lumi.push_back(YearConfig_map[year].lumi_eff[8]);
    if(HLT_PFHT350_)  lumi.push_back(YearConfig_map[year].lumi_eff[9]);

    Float_t max = *max_element(lumi.begin(), lumi.end());

    return max;
}

/*      Selector con i diversi wp vsJet
Bool_t TauSelector_FR(Float_t &pt, Float_t eta, UChar_t vse_, UChar_t vsmu_, UChar_t vsjet_, UChar_t source_, UChar_t DM_, Float_t dz, Float_t &weight_L, Float_t &weight_M, Float_t &weight_T, Float_t &weight_VT){
  int DM = static_cast<int>(DM_);
  if(DM==2 or DM==5 or DM==6) return false;
  int vse = static_cast<int>(vse_);
  int vsmu = static_cast<int>(vsmu_);
  int vsjet = static_cast<int>(vsjet_);
  
  if(pt>20 and abs(eta)<2.3 and vse>=6 and vsmu>=4 and vsjet>=4 and abs(dz)<0.2){
    int source = static_cast<int>(source_);

    //Scale factor for genuine taus
    weight_L *= tau_SFvsjet->evaluate({pt,DM,source,"Loose","Tight","nom","dm"});
    weight_M *= tau_SFvsjet->evaluate({pt,DM,source,"Medium","Tight","nom","dm"});
    weight_T *= tau_SFvsjet->evaluate({pt,DM,source,"Tight","Tight","nom","dm"});
    weight_VT *= tau_SFvsjet->evaluate({pt,DM,source,"VTight","Tight","nom","dm"});

    //Scale factors for misidentified taus
    if(source==2 || source==4) {
      weight_L *= tau_SFvsmu->evaluate({abs(eta),source,"Tight","Tight","Loose","nom"});
      weight_M *= tau_SFvsmu->evaluate({abs(eta),source,"Tight","Tight","Medium","nom"});
      weight_T *= tau_SFvsmu->evaluate({abs(eta),source,"Tight","Tight","Tight","nom"});
      weight_VT *= tau_SFvsmu->evaluate({abs(eta),source,"Tight","Tight","Tight","nom"});   // Non c'è il VT per il vsjet in vsmu, solo "Loose, Medium, Tight"
    }
    else if(source==1 || source==3) {
      weight_L *= tau_SFvse->evaluate({abs(eta),DM,source,"Tight","nom"});
      weight_M *= tau_SFvse->evaluate({abs(eta),DM,source,"Tight","nom"});
      weight_T *= tau_SFvse->evaluate({abs(eta),DM,source,"Tight","nom"});
      weight_VT *= tau_SFvse->evaluate({abs(eta),DM,source,"Tight","nom"});
    }
    //Energy scale correction
    else if(source==5){
      float energy_SF = tau_energyscale->evaluate({pt,abs(eta),DM,source,"DeepTau2018v2p5","Loose","Tight","nom"});
      if(!std::isfinite(energy_SF)) energy_SF = 1.;

      pt *= energy_SF;
    }

    return true;
  }
  else return false;
}
*/

Bool_t TauSelector_FR(Float_t &pt, Float_t eta, UChar_t vse_, UChar_t vsmu_, UChar_t vsjet_, UChar_t source_, UChar_t DM_, Float_t dz, Float_t &weight_den, Float_t &weight_num, TString year){
  int DM = static_cast<int>(DM_);
  if(DM==2 or DM==5 or DM==6) return false;
  int vse = static_cast<int>(vse_);
  int vsmu = static_cast<int>(vsmu_);
  int vsjet = static_cast<int>(vsjet_);
  
  if(pt>20 and abs(eta)<2.3 and vse>=6 and vsmu>=4 and vsjet>=4 and abs(dz)<0.2){
    int source = static_cast<int>(source_);

    //Scale factor for genuine taus
    if(year == "2024"){
      weight_den *= tau_SFvsjet_2024->evaluate({pt,DM,source,"Loose","Tight","nom","dm"});
      weight_num *= tau_SFvsjet_2024->evaluate({pt,DM,source,"VTight","Tight","nom","dm"});
    }else if(year == "2025"){
      weight_den *= tau_SFvsjet_2025->evaluate({pt,DM,source,"Loose","Tight","Tight","nom","dm"});
      weight_num *= tau_SFvsjet_2025->evaluate({pt,DM,source,"VTight","Tight","Tight","nom","dm"});
    }

    //Scale factors for misidentified taus
    if(source==2 || source==4) {
      if(year == "2024"){
        weight_den *= tau_SFvsmu_2024->evaluate({abs(eta),source,"Tight","Tight","Loose","nom"});
        weight_num *= tau_SFvsmu_2024->evaluate({abs(eta),source,"Tight","Tight","Tight","nom"});
      }else if(year == "2025"){
        weight_den *= tau_SFvsmu_2025->evaluate({abs(eta),source,"Tight","Tight","Medium","nom"});   //non ha il wp Loose per il vsjet
        weight_num *= tau_SFvsmu_2025->evaluate({abs(eta),source,"Tight","Tight","VTight","nom"}); 
      }
    }
    else if(source==1 || source==3) {
      if(year == "2024"){
        weight_den *= tau_SFvse_2024->evaluate({abs(eta),DM,source,"Tight","nom"});
        weight_num *= tau_SFvse_2024->evaluate({abs(eta),DM,source,"Tight","nom"});
      }else if(year == "2025"){
        weight_den *= tau_SFvse_2025->evaluate({abs(eta),DM,source,"Tight","nom"});
        weight_num *= tau_SFvse_2025->evaluate({abs(eta),DM,source,"Tight","nom"});       
      }
    }
    //Energy scale correction
    else if(source==5){
      float energy_SF = 0.;
      if(year == "2024"){
        energy_SF = tau_energyscale_2024->evaluate({pt,abs(eta),DM,source,"DeepTau2018v2p5","Loose","Tight","nom"});
      }else if(year == "2025"){
        energy_SF = tau_energyscale_2025->evaluate({pt,abs(eta),DM,source,"DeepTau2018v2p5","Loose","Tight","nom"});
      }
      if(!std::isfinite(energy_SF)) energy_SF = 1.;

      pt *= energy_SF;
    }

    return true;
  }
  else return false;
}

Bool_t ElectronSelector_FR(Float_t &pt, Float_t eta, Float_t phi, Bool_t id, Float_t dxy, Float_t dz, Bool_t convveto, Float_t r9, UChar_t gain, UInt_t run, Float_t &weight_den, Float_t &weight_num, TString year){  
  if(pt>30 and abs(eta)<2.5 and abs(dxy)<0.1 and abs(dz)<0.2 and convveto and id){
    if(year == "2024") weight_den *= ele_SF_2024->evaluate({"2024Prompt","sf","wp90iso",eta,pt}); //ID SF
    else if(year == "2025") weight_den *= ele_SF_2025->evaluate({"2025Prompt","sf","wp90iso",eta,pt}); //ID SF

    if(year == "2024") weight_num *= ele_SF_2024->evaluate({"2024Prompt","sf","wp90iso",eta,pt}); //ID SF
    else if(year == "2025") weight_num *= ele_SF_2025->evaluate({"2025Prompt","sf","wp90iso",eta,pt}); //ID SF

    float eta_gap = eta;
    if(eta_gap >= 1.4442 && eta_gap <= 1.505)        eta_gap = eta_gap - 0.2;
    else if(eta_gap <= -1.4442 && eta_gap >= -1.505) eta_gap = eta_gap + 0.2;
    else if(eta_gap > 1.505 && eta_gap <= 1.566)     eta_gap = eta_gap + 0.2;
    else if(eta_gap < -1.505 && eta_gap >= -1.566)   eta_gap = eta_gap - 0.2;

    if(year == "2024" && pt < 500.) weight_num *= ele_SF_2024->evaluate({"2024Prompt","sf","PromptMVA-Tight",eta_gap,pt}); //ID SF
    else if(year == "2025" && pt < 500.) weight_num *= ele_SF_2025->evaluate({"2025Prompt","sf","PromptMVA-Tight",eta_gap,pt}); //ID SF

    float pt_in = pt;

    if(!std::isfinite(pt) || !std::isfinite(eta) || !std::isfinite(dz)){
      cout << "ElectronSelector_FR: ingresso non finito pt=" << pt << " eta=" << eta << " dz=" << dz << endl;
    }

    if(pt<75) {
      if(year == "2024"){
        weight_den *= ele_SF_2024->evaluate({"2024Prompt","sf","Reco20to75",eta,pt}); //reco SF
        weight_num *= ele_SF_2024->evaluate({"2024Prompt","sf","Reco20to75",eta,pt}); //reco SF
      }else if(year == "2025"){
        weight_den *= ele_SF_2025->evaluate({"2025Prompt","sf","Reco20to75",eta,pt}); //reco SF
        weight_num *= ele_SF_2025->evaluate({"2025Prompt","sf","Reco20to75",eta,pt}); //reco SF
      }
    }
    else {
      if(year == "2024"){
        weight_den *= ele_SF_2024->evaluate({"2024Prompt","sf","RecoAbove75",eta,pt}); //reco SF
        weight_num *= ele_SF_2024->evaluate({"2024Prompt","sf","RecoAbove75",eta,pt}); //reco SF
      }else if(year == "2025"){
        weight_den *= ele_SF_2025->evaluate({"2025Prompt","sf","RecoAbove75",eta,pt}); //reco SF
        weight_num *= ele_SF_2025->evaluate({"2025Prompt","sf","RecoAbove75",eta,pt}); //reco SF
      }
    }

    float energy_SF = 0., sig_smear = 0., energy_smear = 0.;
    if(year == "2024") energy_SF = ele_scale_2024->evaluate({pt,r9,eta}); //Momentum scale correction
    else if(year == "2025") energy_SF = ele_scale_2025->evaluate({pt,r9,eta});
    pt *= energy_SF;

    if(year == "2024") sig_smear = ele_smearing_2024->evaluate({"smear",pt,r9,eta});                                                                                                             
    else if(year == "2025") sig_smear = ele_smearing_2025->evaluate({"smear",pt,r9,eta});

    energy_smear = gRandom->Gaus(1.,sig_smear);

    if(pt < 0. || !std::isfinite(energy_SF) || !std::isfinite(energy_smear)) pt = pt_in;
    else pt *= energy_smear;                                                                                                                                          

    return true;
  }
  else return false;   
}


Bool_t MuonSelector_FR(Float_t &pt, Float_t eta, Float_t phi, Bool_t id, Float_t dxy, Float_t dz, Float_t isoscore, Int_t charge, UChar_t tracklayers_char, ULong64_t event, UInt_t ls, Float_t &weight_den, Float_t &weight_num, TString year){
  if(pt > 30 && abs(eta) < 2.4 && abs(dxy)<0.1 && abs(dz)<0.2 && id && isoscore<0.4){
    if(year == "2024"){
      weight_den *= muon_SF1den_2024->evaluate({eta,pt,"nominal"}); // ID SF
      weight_den *= muon_SF2den_2024->evaluate({eta,pt,"nominal"}); // ISO SF

      weight_num *= muon_SF1den_2024->evaluate({eta,pt,"nominal"}); // ID SF
      weight_num *= muon_SFprompt_2024->evaluate({eta,pt,"nominal"}); // ID SF
      weight_num *= muon_SF2_2024->evaluate({eta,pt,"nominal"}); // ISO SF
    }else if(year == "2025"){
      weight_den *= muon_SF1den_2025->evaluate({eta,pt,"nominal"}); // ID SF
      weight_den *= muon_SF2den_2025->evaluate({eta,pt,"nominal"}); // ISO SF

      weight_num *= muon_SF1den_2025->evaluate({eta,pt,"nominal"}); // ID SF
      weight_num *= muon_SFprompt_2025->evaluate({eta,pt,"nominal"}); // ID SF
      weight_num *= muon_SF2_2025->evaluate({eta,pt,"nominal"}); // ISO SF
    }

    float pt_in = pt;
    float aMC, MMC;
    if(year == "2024"){  
      aMC          = muon_amc_2024->evaluate({eta,phi,"nom"});
      MMC          = muon_Mmc_2024->evaluate({eta,phi,"nom"});
    }else if(year == "2025"){
      aMC          = muon_amc_2025->evaluate({eta,phi,"nom"});
      MMC          = muon_Mmc_2025->evaluate({eta,phi,"nom"});    
    }

    pt = 1/((MMC/pt)+aMC*charge); // Momentum scale correction 

    float ntracklayers = static_cast<float>(tracklayers_char);
    float mean, sigma, n, alpha, kDATA, kMC, polyparam0, polyparam1, polyparam2;
    if(year == "2024"){
      mean         = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,0});
      sigma        = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,1});
      n            = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,2});
      alpha        = muon_cbparams_2024->evaluate({abs(eta),ntracklayers,3});
      kDATA        = muon_kdata_2024->evaluate({abs(eta),"nom"});
      kMC          = muon_kmc_2024->evaluate({abs(eta),"nom"});
      polyparam0   = muon_polyparams_2024->evaluate({abs(eta),ntracklayers,0});
      polyparam1   = muon_polyparams_2024->evaluate({abs(eta),ntracklayers,1});
      polyparam2   = muon_polyparams_2024->evaluate({abs(eta),ntracklayers,2});
    }else if(year == "2025"){
      mean         = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,0});
      sigma        = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,1});
      n            = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,2});
      alpha        = muon_cbparams_2025->evaluate({abs(eta),ntracklayers,3});
      kDATA        = muon_kdata_2025->evaluate({abs(eta),"nom"});
      kMC          = muon_kmc_2025->evaluate({abs(eta),"nom"});
      polyparam0   = muon_polyparams_2025->evaluate({abs(eta),ntracklayers,0});
      polyparam1   = muon_polyparams_2025->evaluate({abs(eta),ntracklayers,1});
      polyparam2   = muon_polyparams_2025->evaluate({abs(eta),ntracklayers,2});     
    }

    float std          = polyparam0+pt*polyparam1+pt*pt*polyparam2;
    float kfactor      = 0.;
    if(kDATA>kMC) kfactor = sqrt(kDATA*kDATA-kMC*kMC);
    float rndm         = get_rndm(mean, sigma, n, alpha, phi, static_cast<int>(event), ls);

    float energy_SF =(1+kfactor*std*rndm); // Momentum smearing correction
    if(pt < 0. || !std::isfinite(energy_SF)) pt = pt_in;
    else pt *= energy_SF;

    return true;
  }
  else return false;
}


Float_t m_T(Float_t leppt, Float_t metpt, Float_t lepphi, Float_t metphi){
    Float_t deltaphi = deltaPhi(lepphi,metphi);

    return TMath::Sqrt(2*leppt*metpt*(1 - TMath::Cos(deltaphi)));
}

Float_t getBTagEff(Float_t pt, Float_t eta, int flav){

  const Double_t ptlimits[]={20.0,30.0,50.0,70.0,100.0,140.0,200.0,300.0,600.0,1000.0};
  const Double_t etalimits[]={0.0,0.9,1.5,2.1,2.5};
  
  float mapb[9][4]={{0.783,0.765,0.742,0.710},{0.837,0.817,0.798,0.771},{0.869,0.849,0.834,0.811},{0.884,0.865,0.853,0.830},{0.891,0.874,0.863,0.844},{0.896,0.881,0.868,0.848},{0.893,0.878,0.861,0.837},{0.886,0.867,0.843,0.813},{0.878,0.853,0.824,0.766}};
  float mapc[9][4]={{0.119,0.136,0.144,0.154},{0.085,0.101,0.111,0.125},{0.072,0.085,0.095,0.107},{0.067,0.079,0.087,0.099},{0.064,0.076,0.083,0.098},{0.065,0.078,0.086,0.103},{0.075,0.090,0.098,0.117},{0.106,0.127,0.137,0.154},{0.173,0.194,0.202,0.189}};
  float maplight[9][4]={{0.013,0.016,0.021,0.028},{0.008,0.010,0.014,0.019},{0.006,0.008,0.011,0.014},{0.005,0.007,0.009,0.012},{0.005,0.006,0.009,0.012},{0.005,0.006,0.009,0.012},{0.005,0.007,0.010,0.015},{0.008,0.013,0.017,0.023},{0.019,0.028,0.033,0.038}};

  for(int i=0; i<9;i++){
    if(pt < ptlimits[i+1]){
      for(int j=0; j<4;j++){
        if(eta < etalimits[j+1]){
          if(flav==5) return mapb[i][j];
          else if(flav==4) return mapc[i][j];
          else if(flav==0) return maplight[i][j];
          break;
        }
      }
      break;
    }

  }
  return 0.;
}

void bvetoSelector(Float_t jet_btag, UChar_t flavour_, Float_t pt, Float_t eta, Float_t &weight, Bool_t &btagflag){
  Int_t flavour = static_cast<int>(flavour_);
  Float_t eff = 0.;
  Float_t SF = 0.;

  eff = getBTagEff(pt, abs(eta), flavour);
  if(eff == 0.){
    //cout<< "Error: Unknown jet flavour " << flavour << "|" << " or pt out of bounds " << pt << endl;
    btagflag = true;
    return;
  }

  if(jet_btag >= btag_thr_){
    btagflag = true;
    return;
  }else{
    if(flavour == 5 || flavour == 4){
      SF = bcjet_SF_2024->evaluate({"central","M",flavour,abs(eta),pt});
      weight *= (1 - SF*eff)/(1 - eff);
    }else if(flavour == 0){
      SF = lightjet_SF_2024->evaluate({"central","M",flavour,abs(eta),pt});
      weight *= (1 - SF*eff)/(1 - eff);
    }
    return;
  }
}

Bool_t btagSelector(Float_t jet_btag){

  if(jet_btag >= btag_thr_) return true;
  return false;
}

void btagSF(Float_t jet_btag, UChar_t flavour_, Float_t pt, Float_t eta, Float_t &weight, Bool_t &excflag, TString year){
  Int_t flavour = static_cast<int>(flavour_);
  Float_t eff = 0.;
  Float_t SF = 0.;

  eff = getBTagEff(pt, abs(eta), flavour);
  if(eff == 0.) excflag = true;

  if(flavour == 5 || flavour == 4){
    if(year == "2024")  SF = bcjet_SF_2024->evaluate({"central","M",flavour,abs(eta),pt});
    else if(year == "2025") SF = bcjet_SF_2025->evaluate({"central","M",flavour,abs(eta),pt});
  }
  else if(flavour == 0){
    if(year == "2024")  SF = lightjet_SF_2024->evaluate({"central","M",flavour,abs(eta),pt});
    else if(year == "2025") SF = lightjet_SF_2025->evaluate({"central","M",flavour,abs(eta),pt});
  }
  else excflag = true;

  if(jet_btag >= btag_thr_){
    weight *= SF;
    return;
  }else{
    weight *= (1 - SF*eff)/(1 - eff);
    return;
  }
}