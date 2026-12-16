#include <iostream>
#include <string>
#include "TString.h"

// Scale Factors for the analysis, where the year is not specified is for 2024 

//------------- JET VETO MAPS ---------------------------------------------------
//2024
    string JET_vetomap_2024 = "jsons_2024/jetvetomaps_2024.json.gz";
    auto JETveto_c_set_2024 = CorrectionSet::from_file(JET_vetomap_2024);
    auto JET_veto_2024      = JETveto_c_set_2024->at("Summer24Prompt24_RunBCDEFGHI_V1");

//2025
    string JET_vetomap_2025 = "jsons_2025/jetvetomaps_2025.json.gz";
    auto JETveto_c_set_2025 = CorrectionSet::from_file(JET_vetomap_2025);
    auto JET_veto_2025      = JETveto_c_set_2025->at("Summer24Prompt25_RunCDEFG_V1");


//------------- Jet SFs ---------------------------------------------------------
//2024
    string JEC_file_2024           = "jsons_2024/jet_jerc.json.gz";
    auto JEC_c_set_2024            = CorrectionSet::from_file(JEC_file_2024);
    auto JEC_L2MC_2024             = JEC_c_set_2024->at("Summer24Prompt24_V5_MC_L2Relative_AK4PFPuppi");
    auto JER_2024                  = JEC_c_set_2024->at("Summer24Prompt24_JRV2_MC_PtResolution_AK4PFPuppi");
    auto JER_SF_2024               = JEC_c_set_2024->at("Summer24Prompt24_JRV2_MC_ScaleFactor_AK4PFPuppi");

    string jet_idfile_2024         = "jsons_2024/jetid.json.gz";
    auto jet_id_c_set_2024         = CorrectionSet::from_file(jet_idfile_2024);
    auto jet_id_tight_lepveto_2024 = jet_id_c_set_2024->at("AK4PUPPI_TightLeptonVeto");
    auto jet_id_tight_2024         = jet_id_c_set_2024->at("AK4PUPPI_Tight");

//2025
    string JEC_file_2025           = "jsons_2024/jet_jerc.json.gz";
    auto JEC_c_set_2024            = CorrectionSet::from_file(JEC_file_2025);
    auto JEC_L2MC_2025             = JEC_c_set_2025->at("Summer24Prompt25_V3_MC_L2Relative_AK4PFPuppi");
    auto JER_2025                  = JEC_c_set_2025->at("Summer24Prompt25_JRV2_MC_PtResolution_AK4PFPuppi");
    auto JER_SF_2025               = JEC_c_set_2025->at("Summer24Prompt25_JRV2_MC_ScaleFactor_AK4PFPuppi");

    string jet_idfile_2025         = "jsons_2025/jetid.json.gz";
    auto jet_id_c_set_2025         = CorrectionSet::from_file(jet_idfile_2025);
    auto jet_id_tight_lepveto_2025 = jet_id_c_set_2025->at("AK4PUPPI_TightLeptonVeto");
    auto jet_id_tight_2025         = jet_id_c_set_2025->at("AK4PUPPI_Tight");

//------------- Pile-Up SFs -----------------------------------------------------
//2024
    string pu_file_2024 = "jsons_2024/puWeights_BCDEFGHI.json.gz";
    auto pu_c_set_2024  = CorrectionSet::from_file(pu_file_2024);
    auto pu_SF_2024     = pu_c_set_2024->at("Collisions24_BCDEFGHI_goldenJSON");

//2025
    string pu_file_2025 = "jsons_2025/puWeights_2025pp_Golden_Summer24_25ns_69200ub.json.gz";
    auto pu_c_set_2025  = CorrectionSet::from_file(pu_file_2025);
    auto pu_SF_2025     = pu_c_set_2025->at("Collisions25_goldenJSON");

//------------- B-Tagging SFs ---------------------------------------------------
//2024
    string bjet_file_2024     = "jsons_2024/btagging.json.gz";
    auto bjet_c_set_2024      = CorrectionSet::from_file(bjet_file_2024);                                                                                                                                                    
    auto bcjet_SF_2024        = bjet_c_set_2024->at("UParTAK4_comb");                                                                                                                                                    
    auto lightjet_SF_2024     = bjet_c_set_2024->at("UParTAK4_light");

    auto btag_thr_getter_2024 = bjet_c_set_2024->at("UParTAK4_wp_values"); 
    float btag_thr_2024_      = btag_thr_getter_2024->evaluate({"M"});

//2025
    string bjet_file_2025     = "jsons_2025/btagging.json.gz";
    auto bjet_c_set_2025      = CorrectionSet::from_file(bjet_file_2025);                                                                                                                                                    
    auto bcjet_SF_2025        = bjet_c_set_2025->at("UParTAK4_comb");                                                                                                                                                    
    auto lightjet_SF_2025     = bjet_c_set_2025->at("UParTAK4_light");

    auto btag_thr_getter_2025 = bjet_c_set_2025->at("UParTAK4_wp_values"); 
    float btag_thr_2025_      = btag_thr_getter_2025->evaluate({"M"});

//------------- Electron SFs ----------------------------------------------------
//2024
    string ele_idfile_2024  = "jsons_2024/electron.json.gz";
    auto ele_c_set_2024     = CorrectionSet::from_file(ele_idfile_2024);
    auto ele_SF_2024        = ele_c_set_2024->at("Electron-ID-SF");

    string ele_HLTfile_2024 = "jsons_2024/electronHlt.json.gz";
    auto ele_HLT_c_set_2024 = CorrectionSet::from_file(ele_HLTfile_2024);
    auto ele_HLT_2024       = ele_HLT_c_set_2024->at("Electron-HLT-SF");

    string ele_ssfile_2024  = "jsons_2024/electronSS_EtDependent.json.gz";
    auto ele_ss_c_set_2024  = CorrectionSet::from_file(ele_ssfile_2024);
    auto ele_scale_2024     = ele_ss_c_set_2024->at("EGMScale_ElePT_2024");    
    auto ele_smearing_2024  = ele_ss_c_set_2024->at("EGMSmearAndSyst_ElePT_2024");

    string ele_promptidfile_2024 = "jsons_2024/electron_promptMVA-EGM_2024.json.gz";
    auto ele_prompt_c_set_2024 = CorrectionSet::from_file(ele_promptidfile_2024);
    auto ele_promptSF_2024     = ele_prompt_c_set_2024->at("Electron-ID-SF");

//2025
    string ele_idfile_2025  = "jsons_2025/electron.json.gz";
    auto ele_c_set_2025     = CorrectionSet::from_file(ele_idfile_2025);
    auto ele_SF_2025        = ele_c_set_2025->at("Electron-ID-SF");

    string ele_HLTfile_2025 = "jsons_2025/electronHlt_pidikaka.json";
    auto ele_HLT_c_set_2025 = CorrectionSet::from_file(ele_HLTfile_2025);
    auto ele_HLT_2025       = ele_HLT_c_set_2025->at("HLT_Ele30_WPTight_Gsf_TightID_SF");

    string ele_ssfile_2025  = "jsons_2025/electronSS_EtDependent.json.gz";
    auto ele_ss_c_set_2025  = CorrectionSet::from_file(ele_ssfile_2025);
    auto ele_scale_2025     = ele_ss_c_set_2025->at("EGMScale_ElePT_2025");    
    auto ele_smearing_2025  = ele_ss_c_set_2025->at("EGMSmearAndSyst_ElePT_2025");

//------------- Muon SFs --------------------------------------------------------
//2024
    string muon_idfile_2024   = "jsons_2024/muon_Z.json.gz";
    auto muon_c_set_2024      = CorrectionSet::from_file(muon_idfile_2024);
    auto muon_SF1_2024        = muon_c_set_2024->at("NUM_MediumID_DEN_TrackerMuons");
    auto muon_SF2_2024        = muon_c_set_2024->at("NUM_TightPFIso_DEN_MediumID");
    auto muon_SFprompt_2024   = muon_c_set_2024->at("NUM_promptMVA_WP64ID_DEN_MediumID");
    auto muon_HLT_SF_2024     = muon_c_set_2024->at("NUM_IsoMu24_DEN_CutBasedIdMedium_and_PFIsoTight");
    auto muon_SF1den_2024     = muon_c_set_2024->at("NUM_LooseID_DEN_TrackerMuons");
    auto muon_SF2den_2024     = muon_c_set_2024->at("NUM_LoosePFIso_DEN_LooseID");

    string muon_ssfile_2024   = "jsons_2024/muon_scalesmearing.json.gz";
    auto muon_ss_c_set_2024   = CorrectionSet::from_file(muon_ssfile_2024);
    auto muon_adata_2024      = muon_ss_c_set_2024->at("a_data");
    auto muon_amc_2024        = muon_ss_c_set_2024->at("a_mc");
    auto muon_Mdata_2024      = muon_ss_c_set_2024->at("m_data");
    auto muon_Mmc_2024        = muon_ss_c_set_2024->at("m_mc");
    auto muon_cbparams_2024   = muon_ss_c_set_2024->at("cb_params");
    auto muon_kdata_2024      = muon_ss_c_set_2024->at("k_data");
    auto muon_kmc_2024        = muon_ss_c_set_2024->at("k_mc");
    auto muon_polyparams_2024 = muon_ss_c_set_2024->at("poly_params");

//2025
    string muon_idfile_2025   = "jsons_2025/muon_Z.json.gz";
    auto muon_c_set_2025      = CorrectionSet::from_file(muon_idfile);
    auto muon_SF1_2025        = muon_c_set_2025->at("NUM_MediumID_DEN_TrackerMuons");
    auto muon_SF2_2025        = muon_c_set_2025->at("NUM_TightPFIso_DEN_MediumID");
    auto muon_SFprompt_2025   = muon_c_set_2025->at("NUM_promptMVA_WP64ID_DEN_MediumID");
    auto muon_HLT_SF_2025     = muon_c_set_2025->at("NUM_IsoMu24_DEN_CutBasedIdTight_and_PFIsoTight");       
    auto muon_SF1den_2025     = muon_c_set_2025->at("NUM_LooseID_DEN_TrackerMuons");
    auto muon_SF2den_2025     = muon_c_set_2025->at("NUM_LoosePFIso_DEN_LooseID");

    string muon_ssfile_2025   = "jsons_2025/muon_scalesmearing.json.gz";
    auto muon_ss_c_set_2025   = CorrectionSet::from_file(muon_ssfile);
    auto muon_adata_2025      = muon_ss_c_set_2025->at("a_data");
    auto muon_amc_2025        = muon_ss_c_set_2025->at("a_mc");
    auto muon_Mdata_2025      = muon_ss_c_set_2025->at("m_data");
    auto muon_Mmc_2025        = muon_ss_c_set_2025->at("m_mc");
    auto muon_cbparams_2025   = muon_ss_c_set_2025->at("cb_params");
    auto muon_kdata_2025      = muon_ss_c_set_2025->at("k_data");
    auto muon_kmc_2025        = muon_ss_c_set_2025->at("k_mc");
    auto muon_polyparams_2025 = muon_ss_c_set_2025->at("poly_params");

//------------- Tau SFs ---------------------------------------------------------
//2024
    string tau_idfile_2024    = "jsons_2024/tau.json.gz";
    auto tau_c_set_2024       = CorrectionSet::from_file(tau_idfile_2024);
    auto tau_SFvsjet_2024     = tau_c_set_2024->at("DeepTau2018v2p5VSjet");
    auto tau_SFvse_2024       = tau_c_set_2024->at("DeepTau2018v2p5VSe");
    auto tau_SFvsmu_2024      = tau_c_set_2024->at("DeepTau2018v2p5VSmu");
    auto tau_energyscale_2024 = tau_c_set_2024->at("tau_energy_scale");

//2025
    string tau_idfile_2025    = "jsons_2025/tau.json.gz";
    auto tau_c_set_2025       = CorrectionSet::from_file(tau_idfile_2025);
    auto tau_SFvsjet_2025     = tau_c_set_2025->at("DeepTau2018v2p5VSjet");
    auto tau_SFvse_2025       = tau_c_set_2025->at("DeepTau2018v2p5VSe");
    auto tau_SFvsmu_2025      = tau_c_set_2025->at("DeepTau2018v2p5VSmu");
    auto tau_energyscale_2025 = tau_c_set_2025->at("tau_energy_scale");

//-----------------------------------------------------------------------------------------------------------------------------