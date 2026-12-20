function output = HBVmodel(source_HBsAg,...
    num_year_divisions,dt,ages,num_age_steps,i_natural_hist,i_sexes,i_care, ...
    start_year_simul,num_years_simul,...
    theta,ECofactor, ...
    treatment_rate_params, treat_start_year, ...
    params, PAP_VL_params, PAP_cov_params, ...
    Global_intervention_params, Global_intervention_time_params, Intervention_data_thiscountry, ...
    p_ChronicCarriage,Prog,Transitions, ...
    scenario_BDcoverage, scenario_BDcoverage_fromMAP, ...
    scenario_BDcoverage_fromCPAD, scenario_HepB3coverage, ...
    scenario_TxType, scenario_TxEligibility, scenario_data_ANCHBVtestingbyage_thiscountry, ...
    scenario_FunctCure, funct_cure_params, ...
    ISO, scenario_num, this_scenario, ...
    num_year_1980_2100, life_expectancy, ...
    stochas_run_str, sensitivity_analysis, basedir, store_results_as_text)

PRINT_VERBOSE = 0; %% Don't print debug info to screen

WARN_NEGATIVE = 1; %% Print warning if it is necessary to adjust any subtractions to avoid X() becoming negative.
ALREADY_WARNED_DxCov_above_ceiling=0;
ALREADY_WARNED_nobody_left_to_treat=0;
ALREADY_WARNED_n_move_to_diagnosed = 0; %% Warning that comes up frequently - print just once per run.
NEGATIVE_TOL = -0.01; %% When WARN_NEGATIVE==1 this i the largest (magnitude) negative number allowed before printing warning (i.e. if(y< NEGATIVE_TOL) print("Warning - y negative") end)
TOL = 1e-8; %% numerical tolerance for prop_remain_in_care_2016.
RUN_CHECKS = 1;    %% Run additional assert() checks (paranoid mode)
PARK_FOR_NOW = 0;  %% When set to 1, ignore stuff that breaks (eventually remove this).
DUMMY_VALUE = -99;  % Used in initialising arrays to a dummy value (-99 should be easy to spot).

MAX_COVERAGE_ANCtesting = 0.99; %% Maximum coverage in any specific compartment of ANC testing.
MAX_COVERAGE_diagnosis = 0.99; %% Maximum coverage of general diagnosis.

CURRENT_TIME = 2026;
PROPORTION_REMAIN_IN_CARE_2026 = -1; %% Stores (at t=CURRENT_TIME) % of tested who go to appropriate management/in care non-adherent states versus out-of-care.

%% Establish basic simulation parameters
agegroups_5yr = 1 + floor(ages / 5); % categorises the ages into age-groups of 5 year width; 1 x 1000 double; [1 1 ... 20 20], each number present 5*num_year_divisions times
agegroups_1yr = 1 + floor(ages); % categorises the ages into age-groups of 1 year width; 1 x 1000 double; [1 1 ... 100 100], each number present num_year_divisions times

%% This is the number of 1 year age groups (100):
num_1yr_age_gps = max(agegroups_1yr);

%% markers for key age boundaries
i6mo = find(ages >= 0.5, 1); 
i1y = find(ages >= 1, 1);
i5y = find(ages >= 5, 1);
i15y = find(ages >= 15, 1);
i30y = find(ages >= 30, 1); % age boundary for different treatment eligibility

end_year_simul = start_year_simul + num_years_simul; % 2101
TimeSteps = start_year_simul:dt:end_year_simul; % 1 x 2101 double; [1890 1890.1 1890.2 ... 2099.8 2099.9 2100 2100.1 ... 2100.8 2100.9 2101]


% X-stocks are (infection_state, age, sex(1=women, 2=men), accessible*)   {*accessible
% specifies whether this person can be reached by treatment progs, 1=no, 2=yes}
% So X() is 4D array of size num_disease_states *  num_age_steps * num_sexes * num_treat_blocks

num_sexes = i_sexes.n_sexes; % F=1, M=2.
i_female = i_sexes.F;
i_male = i_sexes.M;

% values for indices for 4th index (stratification as to whether would get tested/treated if needed)
% Code relating to this (providing a cap for treatment) is marked with LECZENIE.
%% ALPHA-1
num_treat_blocks = i_care.n_care_blocks; 
%%i_notseektreat = 1;
%%i_seektreat = 2;     % would get tested/treated
i_undiagnosed = i_care.undiagnosed;  % Undiagnosed (or never infected)
i_appropriate_management = i_care.appropriate_management;     % following diagnosis, gets appropriate management (monitoring if ineligible, on treatment and adherent if eligible)
i_incare_nonadherent = i_care.incare_nonadherent;         % following diagnosis, has sub-optimal management or goes on treatment but is non-adherent.
i_outofcare = i_care.outofcare;                  % following diagnosis, drops out of care. Would need new technology/guidelines to improve outcome to another compartment (e.g. treat-all

num_disease_states = i_natural_hist.n_nathist_states;
i_Susc = i_natural_hist.Susc;               % 'Susceptible', 
i_ImmTol = i_natural_hist.ImmTol;           % 'HBV: Immune Tolerant' : HBeAg+ with very high HBV DNA (>1e6IU/ml), normal ALT
i_ImmReact = i_natural_hist.ImmReact;       % 'HBV: Immune Reactive' :  HBeAg+ with high HBV DNA (>20000IU/ml), elevated ALT
i_AsymptCarr = i_natural_hist.AsymptCarr;   % 'HBV: Asymptomatic Carrier': HBeAg- low/undetectable HBV DNA, normal ALT
i_Chronic = i_natural_hist.Chronic;         % 'HBV: Chronic Hep B': HBeAg-, moderate to high HBV DNA levels, fluctuating/persistently elevated ALT 
i_CompCirr = i_natural_hist.CompCirr;       % 'HBV: Comp Cirrhosis',
i_DecompCirr = i_natural_hist.DecompCirr;   % 'HBV: Decomp Cirrhosis',
i_HCC = i_natural_hist.HCC;                 % 'HBV: Liver Cancer',
i_Immune = i_natural_hist.Immune;           % 'HBV: Immune (Rec. or vacc.)',
%% ALPHA - remove i_TDFtreat_LEGACY
i_TDFtreat_LEGACY = i_natural_hist.TDFtreat_LEGACY;    % 'HBV: TDF-Treatment',
i_HBVdeath = i_natural_hist.HBVdeath;       % 'Prematurely dead due to HBV', ... % 11
i_funct_cure_path = i_natural_hist.i_funct_cure_path;   % '3TC-Treatment', ... % 12
i_funct_cure = i_natural_hist.i_funct_cure; % 'Functional cure', ...  % 13
i_NonSevAcute = i_natural_hist.NonSevAcute; % 'Non-severe acute', ...  % 14
i_SevereAcute = i_natural_hist.SevereAcute; % 'Severe acute' ...  % 15
%% ALPHA - update these counters to make sure they don't include i_TDFtreat_LEGACY = 10.
i_alive = setdiff(1:num_disease_states, i_HBVdeath);
i_acute = [i_NonSevAcute, i_SevereAcute];
i_eAgpos_chronic = [i_ImmTol, i_ImmReact];  %% Immune Tolerant, Immune Reactive, Non-severe + severe acute.

i_eAgpos = sort([i_eAgpos_chronic, i_acute]);  %% Immune Tolerant, Immune Reactive, Non-severe + severe acute.

%% Asymptomatic carrier, Chronic, Comp+Decom Cirr, HCC - excluding TDF treatment (when that was a compartment in the natural history structure). 
%% Represents the infectious (but less infectious than eAg+) stages
i_sAgpos_notEagpos_excludingtreat = [i_AsymptCarr i_Chronic i_CompCirr i_DecompCirr i_HCC];

%% ALPHA - code no longer used
%%i_treateligible = [i_ImmReact i_Chronic i_CompCirr i_DecompCirr]; %% Immune Reactive, Chronic, Comp+Decomp Cirr
%%i_treat_legacy = [i_TDFtreat_LEGACY];  %% These are legacy states (likely to be repurposed for e.g. cure)

%% Includes 10 (TDFtreat) and 12 (3TCtreat) states
i_sAgpos_chronic = sort([i_sAgpos_notEagpos_excludingtreat, i_eAgpos_chronic]);
i_sAgpos = sort([i_sAgpos_chronic, i_acute]);

%i_sAgpos = [2:8 10 12:15];   %% Includes 10 (TDFtreat) and 12 (3TCtreat) states
%i_sAgpos_chronic = [2:8 10 12:13]; 


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% tags used in generating output files:
% Define all mappings (persistent for efficiency)

persistent filetag_mappings;
if isempty(filetag_mappings)
    %% BD mappings:
    filetag_mappings.BD = containers.Map(...
        {'ContImp', 'IFexpansion', 'OOFexpansion', 'IF_OOFexpansion', 'SQ',   'OOFexpansion90', 'IF_OOFexpansion90'}, ...
        {'BDCI_',     'BDIF_',     'BDOF_',        'BDIO_',           'BDSQ_', 'BDOF9',         'BDIO9'} ...
    );
    %% HepB3 mappings:
    filetag_mappings.HepB3 = containers.Map(...
        {'ContImp', 'WHOtarget', 'SQ'}, ...
        {'B3CI_',   'B3WH_',     'B3SQ_'} ...
    );
    % PAP mapping
    filetag_mappings.PAP = containers.Map(...
        {'HVL_ContImp', 'HVL_targeted', 'PoC',     'SQ'}, ...
        {'PAPCoI_',     'PAPHVL_',      'PAPPoC_', 'PAPStQ_'} ...
    );
    % ANC screening mapping
    filetag_mappings.ANCscreen = containers.Map(...
        {'No',    'Yes'}, ...
        {'ASN_', 'ASY_'} ...
    );
    % Birth cohort screening mapping
    filetag_mappings.BirthCohortScreen = containers.Map(...
        {'No',    'Yes'}, ...
        {'BSN_', 'BSY_'} ...
    );
    % Community screening mapping
    filetag_mappings.CommunityScreen = containers.Map(...
        {'No',    'Yes'}, ...
        {'CSN_', 'CSY_'} ...
    );
    % In-Facility Opt-out screening mapping
    filetag_mappings.InFacilityOptOutScreen = containers.Map(...
        {'No',    'Yes'}, ...
        {'IFSN_', 'IFSY_'} ...
    );
    % Decentralised services mapping
    filetag_mappings.DecentralisedServices = containers.Map(...
        {'No',     'Yes'}, ...
        {'DecSN_', 'DecSY_'} ...
    );
    % Integrated services mapping
    filetag_mappings.IntegratedServices = containers.Map(...
        {'No',     'Yes'}, ...
        {'IntSN_', 'IntSY_'} ...
    );
    % TxEligibility mapping
    filetag_mappings.TxEligibility = containers.Map(...
        {'Current', 'PoC'}, ...
        {'TxECur_', 'TxEPoC_'} ...
    );  
    % TxType mapping
    filetag_mappings.TxType = containers.Map(...
        {'TDF',    'LA',     'SQ'}, ...
        {'TxTTD_', 'TxTLA_', 'TxTSQ_'} ...
    );
    % Functional cure mapping
    filetag_mappings.FunctionalCure = containers.Map(...
        {'No',    'BepiLike',     'FutureCure'}, ...
        {'CurN_', 'CurB_', 'CurF_'} ...
    );

end








% else %% Current treatment:
%     RRtrans_effective_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'RRtrans_effective_TDFtreatment'),:).Value;
%     RRtrans_nonadherent_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'RRtrans_nonadherent_TDFtreatment'),:).Value;
% end


%% Note that params.dwvec is an external vector that (*SHOULD*) mimic the natural history states of the model. So we need to check that here:
%% There are three non-zero DALY weights (for *alive* states - the DALYs from death are dealt with separately in make_daly_mat.m).
%% **NEVER CHANGE THE 7,8,11,15 BELOW TO VARIABLES - THEY HAVE TO BE (MAGIC) NUMBERS***
assert(i_DecompCirr==7 && i_HCC==8 && i_SevereAcute==15)
assert(i_HBVdeath==11)
if ~isequal(find(params.dwvec>0),[7,8,15])
    disp("***ERROR - params.dwvec has been modified so that non-zero indices no longer correspond to 7,8,15. Exiting")
    return
end



%% Establish intervention parameters
% Definition of natural history model (number of stages)
% Definition of stocks (first dimension is age, second dimension is status)


% ---- Intervention Parameters ----

%% MP: note - I am using p_VerticalTransmission_HbSAg_NoBD instead of "p_VerticalTransmission_HbSAg_NoIntv" (similarly for EAg).
%% The "Intv" refers to birth-dose vaccination (either normal vaccination, microarray patches (MAPs), or compact prefilled auto-disable devices (CPAD)).
%% WLASNY - cut 11 April 2026 (as we move transmission to be by high/low VL):
%% p_VerticalTransmission_HbSAg_NoBD = params.p_VerticalTransmission_HbSAg_NoIntv; % probability of transmission from an HBeAg-, HBsAg+ mother to her baby without intervention
%% p_VerticalTransmission_HbEAg_NoBD = params.p_VerticalTransmission_HbEAg_NoIntv;

%% p_VerticalTransmission_HbSAg_BD = p_VerticalTransmission_HbSAg_NoBD * (1 - params.Efficacy_BirthDoseVacc_HbSAg);
%% p_VerticalTransmission_HbSAg_BirthDose_MAP_CPAD = p_VerticalTransmission_HbSAg_NoBD * (1 - efficacy_MAP_CPAD_HbSAg);
%% assert(p_VerticalTransmission_HbSAg_NoBD>=0 && p_VerticalTransmission_HbSAg_NoBD<=1)
%% mustBeBetween(p_VerticalTransmission_HbSAg_BD, 0, 1)
%% mustBeBetween(p_VerticalTransmission_HbSAg_BirthDose_MAP_CPAD, 0, 1)
% probability of transmission from an HBeAg+ mother to her baby after the baby is given BD vaccination
%%%p_VerticalTransmission_HbEAg_BD = p_VerticalTransmission_HbEAg_NoBD * (1 - params.Efficacy_BirthDoseVacc_HbEAg); 
%%%p_VerticalTransmission_HbEAg_BirthDose_MAP_CPAD = p_VerticalTransmission_HbEAg_NoBD * (1 - efficacy_MAP_CPAD_HbEAg); 
%%%p_VerticalTransmission_Tr_NoBD = p_VerticalTransmission_HbEAg_NoBD * (1 - Efficacy_Treatment_MTCT); % probability of transmission from an HBeAg+ mother on treatment to her baby without intervention


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% PAP chunk 1:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % PAP in addition to Birth dose (Fraction of those who have BD that also get PAP)
% cov_BirthDoseAndTDF_EAgHighVL = 0;
% cov_BirthDoseAndTDF_SAgHighVL = 0;
% cov_BirthDoseAndTDF_EAgLowVL = 0;
% cov_BirthDoseAndTDF_SAgLowVL = 0;
% % PAP instead of BD (Fraction of those who do not get BD that do get PAP)
% cov_TDFOnly_EAgHighVL = 0;
% cov_TDFOnly_SAgHighVL = 0;
% cov_TDFOnly_EAgLowVL = 0;
% cov_TDFOnly_SAgLowVL = 0;
% % This scale-up parameter pertains to both types of PAP usage (instantaneously)
% TScaleup_PAP = 2025;

% PMTCT Asssumptions
% IMPORT THE PAP_VL_params (Now mandatory to give a full set of parameters)
%%FracEPosHighVL = PAP_VL_params.FracEPosHighVL;
%%FracSPosHighVL = PAP_VL_params.FracSPosHighVL;
%%p_VerticalTransmission_HbSAg_NoIntv_Ratio_HighVL_to_LowVL = PAP_VL_params.p_VerticalTransmission_HbSAg_NoIntv_Ratio_HighVL_to_LowVL;
%%p_VerticalTransmission_HbEAg_NoIntv_Ratio_HighVL_to_LowVL = PAP_VL_params.PAP_VL_params.p_VerticalTransmission_HbEAg_NoIntv_Ratio_HighVL_to_LowVL;
%%pr_VerticalTransmission_HbSAgLowVL_BirthDoseVacc = PAP_VL_params.pr_VerticalTransmission_HbSAgLowVL_BirthDoseVacc;
%%pr_VerticalTransmission_HbSAgLowVL_BirthDoseVacc_PAP = PAP_VL_params.pr_VerticalTransmission_HbSAgLowVL_BirthDoseVacc_PAP;
%%pr_VerticalTransmission_HbSAgLowVL_PAP = PAP_VL_params.pr_VerticalTransmission_HbSAgLowVL_PAP;
%%pr_VerticalTransmission_HbSAgHighVL_BirthDoseVacc = PAP_VL_params.pr_VerticalTransmission_HbSAgHighVL_BirthDoseVacc;
%%pr_VerticalTransmission_HbSAgHighVL_BirthDoseVacc_PAP = PAP_VL_params.pr_VerticalTransmission_HbSAgHighVL_BirthDoseVacc_PAP;
%%pr_VerticalTransmission_HbSAgHighVL_PAP = PAP_VL_params.pr_VerticalTransmission_HbSAgHighVL_PAP;
%%pr_VerticalTransmission_HbEAgLowVL_BirthDoseVacc = PAP_VL_params.pr_VerticalTransmission_HbEAgLowVL_BirthDoseVacc;
%%pr_VerticalTransmission_HbEAgLowVL_BirthDoseVacc_PAP = PAP_VL_params.pr_VerticalTransmission_HbEAgLowVL_BirthDoseVacc_PAP;
%%pr_VerticalTransmission_HbEAgLowVL_PAP = PAP_VL_params.pr_VerticalTransmission_HbEAgLowVL_PAP;
%%pr_VerticalTransmission_HbEAgHighVL_BirthDoseVacc = PAP_VL_params.pr_VerticalTransmission_HbEAgHighVL_BirthDoseVacc;
%%pr_VerticalTransmission_HbEAgHighVL_BirthDoseVacc_PAP = PAP_VL_params.pr_VerticalTransmission_HbEAgHighVL_BirthDoseVacc_PAP;
%%pr_VerticalTransmission_HbEAgHighVL_PAP = PAP_VL_params.pr_VerticalTransmission_HbEAgHighVL_PAP;


% % Confirm that the correct PAP_VL_params have been entered:
% PAP_VL_params_required_params = {'FracEPosHighVL',...
%                             'FracSPosHighVL',...
%                             'p_VerticalTransmission_HbSAg_NoIntv_Ratio_HighVL_to_LowVL',...
%                             'p_VerticalTransmission_HbEAg_NoIntv_Ratio_HighVL_to_LowVL',...
%                             'pr_VerticalTransmission_HbSAgLowVL_BirthDoseVacc',...
%                             'pr_VerticalTransmission_HbSAgLowVL_BirthDoseVacc_PAP',...
%                             'pr_VerticalTransmission_HbSAgLowVL_PAP',...
%                             'pr_VerticalTransmission_HbSAgHighVL_BirthDoseVacc',...
%                             'pr_VerticalTransmission_HbSAgHighVL_BirthDoseVacc_PAP',...
%                             'pr_VerticalTransmission_HbSAgHighVL_PAP',...
%                             'pr_VerticalTransmission_HbEAgLowVL_BirthDoseVacc',...
%                             'pr_VerticalTransmission_HbEAgLowVL_BirthDoseVacc_PAP',...
%                             'pr_VerticalTransmission_HbEAgLowVL_PAP',...
%                             'pr_VerticalTransmission_HbEAgHighVL_BirthDoseVacc',...
%                             'pr_VerticalTransmission_HbEAgHighVL_BirthDoseVacc_PAP',...
%                             'pr_VerticalTransmission_HbEAgHighVL_PAP'};
% 
% for i=1:length(PAP_VL_params_required_params)
%     assert(exist(PAP_VL_params_required_params{i},'var')>0)
% end

% Compute p_VertTrans_HbSAgHighVL_NoIntv and p_VertTrans_HbSAgLowVL_NoIntv
p_HbSAg_av = params.p_VerticalTransmission_HbSAg_NoIntv; % From fitting (this average rate to be preserved)
%% These are now calculated in assign_PAP_VL_params:
p_VertTrans_HbSAgLowVL_NoIntv = PAP_VL_params.p_VertTrans_HbSAgLowVL_NoIntv;
p_VertTrans_HbSAgHighVL_NoIntv = PAP_VL_params.p_VertTrans_HbSAgHighVL_NoIntv;

% Check close to original p_HbSAg_av value:
assert(abs(p_HbSAg_av - (p_VertTrans_HbSAgLowVL_NoIntv*(1-PAP_VL_params.FracSPosHighVL) + p_VertTrans_HbSAgHighVL_NoIntv*PAP_VL_params.FracSPosHighVL))<0.001)
%mustBeBetween(p_VertTrans_HbSAgLowVL_NoIntv, 0, 1)
%mustBeBetween(p_VertTrans_HbSAgHighVL_NoIntv, 0, 1)
assert(p_VertTrans_HbSAgLowVL_NoIntv>=0 && p_VertTrans_HbSAgLowVL_NoIntv<=1)
assert(p_VertTrans_HbSAgHighVL_NoIntv>=0 && p_VertTrans_HbSAgHighVL_NoIntv<=1)

p_HbEAg_av = params.p_VerticalTransmission_HbEAg_NoIntv; % From assumption in the version of the model used in fitting  (this average rate to be preserved) [NB. if this varied in different region then specifiy that here!)]
%% These are now calculated in assign_PAP_VL_params:
p_VertTrans_HbEAgLowVL_NoIntv = PAP_VL_params.p_VertTrans_HbEAgLowVL_NoIntv;
p_VertTrans_HbEAgHighVL_NoIntv = PAP_VL_params.p_VertTrans_HbEAgHighVL_NoIntv;

% Check close to original p_HbEAg_av value:
assert(abs(p_HbEAg_av - (p_VertTrans_HbEAgLowVL_NoIntv*(1-PAP_VL_params.FracEPosHighVL) + p_VertTrans_HbEAgHighVL_NoIntv*PAP_VL_params.FracEPosHighVL))<0.001)
%mustBeBetween(p_VertTrans_HbEAgLowVL_NoIntv, 0, 1)
%mustBeBetween(p_VertTrans_HbEAgHighVL_NoIntv, 0, 1)
assert(p_VertTrans_HbEAgLowVL_NoIntv>=0 && p_VertTrans_HbEAgLowVL_NoIntv<=1)
assert(p_VertTrans_HbEAgHighVL_NoIntv>=0 && p_VertTrans_HbEAgHighVL_NoIntv<=1)

% Compute the transmission probabilities using probability ratios (i.e.
% (1-effectiveness)). Note that for now we do not assume independence
% between the different interventions.
p_VertTrans_HbSAgLowVL_BD         = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_BD * p_VertTrans_HbSAgLowVL_NoIntv;
p_VertTrans_HbSAgLowVL_PAP        = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_PAP * p_VertTrans_HbSAgLowVL_NoIntv;
p_VertTrans_HbSAgLowVL_MAP        = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_MAP * p_VertTrans_HbSAgLowVL_NoIntv;
p_VertTrans_HbSAgLowVL_CPAD       = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_CPAD * p_VertTrans_HbSAgLowVL_NoIntv;
p_VertTrans_HbSAgLowVL_BD_PAP     = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_BD_PAP * p_VertTrans_HbSAgLowVL_NoIntv;
p_VertTrans_HbSAgLowVL_MAP_PAP    = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_MAP_PAP * p_VertTrans_HbSAgLowVL_NoIntv;
p_VertTrans_HbSAgLowVL_CPAD_PAP   = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_CPAD_PAP * p_VertTrans_HbSAgLowVL_NoIntv;
%%p_VertTrans_HbSAgLowVL_Treat      = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_Treat * p_VertTrans_HbSAgLowVL_NoIntv;
%%p_VertTrans_HbSAgLowVL_BD_Treat   = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_BD_Treat * p_VertTrans_HbSAgLowVL_NoIntv;
%%p_VertTrans_HbSAgLowVL_MAP_Treat  = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_MAP_Treat * p_VertTrans_HbSAgLowVL_NoIntv;
%%p_VertTrans_HbSAgLowVL_CPAD_Treat = PAP_VL_params.pRatio_VertTrans_HbSAgLowVL_CPAD_Treat * p_VertTrans_HbSAgLowVL_NoIntv;

p_VertTrans_HbSAgHighVL_BD         = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_BD * p_VertTrans_HbSAgHighVL_NoIntv;
p_VertTrans_HbSAgHighVL_PAP        = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_PAP * p_VertTrans_HbSAgHighVL_NoIntv;
p_VertTrans_HbSAgHighVL_MAP        = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_MAP * p_VertTrans_HbSAgHighVL_NoIntv;
p_VertTrans_HbSAgHighVL_CPAD       = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_CPAD * p_VertTrans_HbSAgHighVL_NoIntv;
p_VertTrans_HbSAgHighVL_BD_PAP     = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_BD_PAP * p_VertTrans_HbSAgHighVL_NoIntv;
p_VertTrans_HbSAgHighVL_MAP_PAP    = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_MAP_PAP * p_VertTrans_HbSAgHighVL_NoIntv;
p_VertTrans_HbSAgHighVL_CPAD_PAP   = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_CPAD_PAP * p_VertTrans_HbSAgHighVL_NoIntv;
%%p_VertTrans_HbSAgHighVL_Treat      = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_Treat * p_VertTrans_HbSAgHighVL_NoIntv;
%%p_VertTrans_HbSAgHighVL_BD_Treat   = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_BD_Treat * p_VertTrans_HbSAgHighVL_NoIntv;
%%p_VertTrans_HbSAgHighVL_MAP_Treat  = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_MAP_Treat * p_VertTrans_HbSAgHighVL_NoIntv;
%%p_VertTrans_HbSAgHighVL_CPAD_Treat = PAP_VL_params.pRatio_VertTrans_HbSAgHighVL_CPAD_Treat * p_VertTrans_HbSAgHighVL_NoIntv;

p_VertTrans_HbEAgLowVL_BD         = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_BD * p_VertTrans_HbEAgLowVL_NoIntv;
p_VertTrans_HbEAgLowVL_PAP        = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_PAP * p_VertTrans_HbEAgLowVL_NoIntv;
p_VertTrans_HbEAgLowVL_MAP        = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_MAP * p_VertTrans_HbEAgLowVL_NoIntv;
p_VertTrans_HbEAgLowVL_CPAD       = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_CPAD * p_VertTrans_HbEAgLowVL_NoIntv;
p_VertTrans_HbEAgLowVL_BD_PAP     = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_BD_PAP * p_VertTrans_HbEAgLowVL_NoIntv;
p_VertTrans_HbEAgLowVL_MAP_PAP    = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_MAP_PAP * p_VertTrans_HbEAgLowVL_NoIntv;
p_VertTrans_HbEAgLowVL_CPAD_PAP   = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_CPAD_PAP * p_VertTrans_HbEAgLowVL_NoIntv;
%%p_VertTrans_HbEAgLowVL_Treat      = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_Treat * p_VertTrans_HbEAgLowVL_NoIntv;
%%p_VertTrans_HbEAgLowVL_BD_Treat   = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_BD_Treat * p_VertTrans_HbEAgLowVL_NoIntv;
%%p_VertTrans_HbEAgLowVL_MAP_Treat  = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_MAP_Treat * p_VertTrans_HbEAgLowVL_NoIntv;
%%p_VertTrans_HbEAgLowVL_CPAD_Treat = PAP_VL_params.pRatio_VertTrans_HbEAgLowVL_CPAD_Treat * p_VertTrans_HbEAgLowVL_NoIntv;


p_VertTrans_HbEAgHighVL_BD         = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_BD * p_VertTrans_HbEAgHighVL_NoIntv;
p_VertTrans_HbEAgHighVL_PAP        = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_PAP * p_VertTrans_HbEAgHighVL_NoIntv;
%%p_VertTrans_HbEAgHighVL_Treat      = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_Treat * p_VertTrans_HbEAgHighVL_NoIntv;
p_VertTrans_HbEAgHighVL_MAP        = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_MAP * p_VertTrans_HbEAgHighVL_NoIntv;
p_VertTrans_HbEAgHighVL_CPAD       = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_CPAD * p_VertTrans_HbEAgHighVL_NoIntv;
p_VertTrans_HbEAgHighVL_BD_PAP     = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_BD_PAP * p_VertTrans_HbEAgHighVL_NoIntv;
%%p_VertTrans_HbEAgHighVL_BD_Treat   = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_BD_Treat * p_VertTrans_HbEAgHighVL_NoIntv;
p_VertTrans_HbEAgHighVL_MAP_PAP    = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_MAP_PAP * p_VertTrans_HbEAgHighVL_NoIntv;
%%p_VertTrans_HbEAgHighVL_MAP_Treat  = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_MAP_Treat * p_VertTrans_HbEAgHighVL_NoIntv;
p_VertTrans_HbEAgHighVL_CPAD_PAP   = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_CPAD_PAP * p_VertTrans_HbEAgHighVL_NoIntv;
%%p_VertTrans_HbEAgHighVL_CPAD_Treat = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_CPAD_Treat * p_VertTrans_HbEAgHighVL_NoIntv;

%% Treatment:
%% By default, treatment is only for EAg+ individuals:
p_VertTrans_HbEAg_Treat      = PAP_VL_params.pRatio_VertTrans_Treat * params.p_VerticalTransmission_HbEAg_NoIntv;
p_VertTrans_HbEAg_Treat_BD   = PAP_VL_params.pRatio_VertTrans_Treat_BD * params.p_VerticalTransmission_HbEAg_NoIntv;
p_VertTrans_HbEAg_Treat_MAP  = PAP_VL_params.pRatio_VertTrans_Treat_MAP * params.p_VerticalTransmission_HbEAg_NoIntv;
p_VertTrans_HbEAg_Treat_CPAD = PAP_VL_params.pRatio_VertTrans_Treat_CPAD * params.p_VerticalTransmission_HbEAg_NoIntv;


    
%% Allow treatment for EAg- SAg+ individuals if needed (not currently used):
%%p_VertTrans_HbSAg_Treat      = PAP_VL_params.pRatio_VertTrans_Treat * params.p_VerticalTransmission_HbSAg_NoIntv;
%%p_VertTrans_HbSAg_Treat_BD   = PAP_VL_params.pRatio_VertTrans_Treat_BD * params.p_VerticalTransmission_HbSAg_NoIntv;
%%p_VertTrans_HbSAg_Treat_MAP  = PAP_VL_params.pRatio_VertTrans_Treat_MAP * params.p_VerticalTransmission_HbSAg_NoIntv;
%%p_VertTrans_HbSAg_Treat_CPAD = PAP_VL_params.pRatio_VertTrans_Treat_CPAD * params.p_VerticalTransmission_HbSAg_NoIntv;


% Check that all the the PAP VL parameters lie in expected ranges:
p_ratioSAg_HVL_LVL_noint = p_VertTrans_HbSAgHighVL_NoIntv/p_VertTrans_HbSAgLowVL_NoIntv;
p_ratioEAg_HVL_LVL_noint = p_VertTrans_HbEAgHighVL_NoIntv/p_VertTrans_HbEAgLowVL_NoIntv;
assert(p_ratioSAg_HVL_LVL_noint>=1.0)
assert(p_ratioEAg_HVL_LVL_noint>=1.0)
Snames_PAP_VL_params = fieldnames(PAP_VL_params);
% Many of these are probability ratios, but we expect them to be <=1 (because they relate to interventions that reduce transmission):
%%for i = [1, 2, 5:numel(Snames_PAP_VL_params)]
for i = 1:numel(Snames_PAP_VL_params)
    %mustBeBetween(PAP_VL_params.(Snames_PAP_VL_params{i}),0,1)
    assert(PAP_VL_params.(Snames_PAP_VL_params{i})>=0 && PAP_VL_params.(Snames_PAP_VL_params{i})<=1)
end
    
%   Within each e/vl cat, confirm appropriate ordering
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgLowVL_NoIntv,  p_VertTrans_HbSAgLowVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgLowVL_NoIntv,  p_VertTrans_HbSAgLowVL_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgLowVL_BD,      p_VertTrans_HbSAgLowVL_BD_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgHighVL_NoIntv, p_VertTrans_HbSAgHighVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgHighVL_NoIntv, p_VertTrans_HbSAgHighVL_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgHighVL_BD,     p_VertTrans_HbSAgHighVL_BD_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgLowVL_NoIntv,  p_VertTrans_HbEAgLowVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgLowVL_NoIntv,  p_VertTrans_HbEAgLowVL_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgLowVL_BD,      p_VertTrans_HbEAgLowVL_BD_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_NoIntv, p_VertTrans_HbEAgHighVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_NoIntv, p_VertTrans_HbEAgHighVL_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_BD,     p_VertTrans_HbEAgHighVL_BD_PAP))
    
%   That the high VL cat is always more transmissive than the low VL cat
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgHighVL_NoIntv, p_VertTrans_HbSAgLowVL_NoIntv))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_NoIntv, p_VertTrans_HbEAgLowVL_NoIntv))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgHighVL_BD,     p_VertTrans_HbSAgLowVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_BD,     p_VertTrans_HbEAgLowVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgHighVL_BD_PAP, p_VertTrans_HbSAgLowVL_BD_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_BD_PAP, p_VertTrans_HbEAgLowVL_BD_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbSAgHighVL_PAP,    p_VertTrans_HbSAgLowVL_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_PAP,    p_VertTrans_HbEAgLowVL_PAP))

%   That the 'e cat' is always the same or more transmissive the the s cat
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_NoIntv, p_VertTrans_HbSAgHighVL_NoIntv))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgLowVL_NoIntv,  p_VertTrans_HbSAgLowVL_NoIntv))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_BD,     p_VertTrans_HbSAgHighVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgLowVL_BD,      p_VertTrans_HbSAgLowVL_BD))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_BD_PAP, p_VertTrans_HbSAgHighVL_BD_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgLowVL_BD_PAP,  p_VertTrans_HbSAgLowVL_BD_PAP)  )  
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgHighVL_PAP,    p_VertTrans_HbSAgHighVL_PAP))
assert(safe_greater_or_equal_to(p_VertTrans_HbEAgLowVL_PAP,     p_VertTrans_HbSAgLowVL_PAP))
%% End of checks.
% ------------------------------------------------------------------------


    %% MP: PAP coverage is now done on a scenario-by-scenario basis in country_level_analyses.m
    % %% If no PAP, then set these to zero:
    %% Now replaced with e.g. PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL
    % % Coverage of PAP among those with BD
    % [cov_BirthDoseAndTDF_EAgHighVL_itt, ...
    %     cov_BirthDoseAndTDF_EAgLowVL_itt, ...
    %     cov_BirthDoseAndTDF_SAgHighVL_itt, ...
    %     cov_BirthDoseAndTDF_SAgLowVL_itt] = ...
    %     deal(zeros(size(TimeSteps)));

    % % Coverage of PAP among those not with BD
    %% Now e.g. PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgHighVL
    % [cov_TDFOnly_EAgHighVL_itt, ...
    %     cov_TDFOnly_EAgLowVL_itt, ...
    %     cov_TDFOnly_SAgHighVL_itt, ...
    %     cov_TDFOnly_SAgLowVL_itt] = ...
    %     deal(zeros(size(TimeSteps)));


%% MP: This is a little bit spaghetti code.
%% MP: Note - this deal(0) line is actually necessary. 
%% This code chunk initialises these variables to be zero.
%% These are then stored, and then finally updated for the next step.
%% This isn't ideal - not sure if there is an underlying logic making this order necessary 
%% but it means we are storing the previous timestep's value at each timestep.
[births_toHbEAgWomenHighVL, births_toHbEAgWomenLowVL, births_toHbSAgWomenHighVL, ...
    births_toHbSAgWomenLowVL, births_Total, ...
    babiesChronic_from_HbEAgWomenHighVL, babiesChronic_from_HbEAgWomenLowVL, ...
    babiesChronic_from_HbSAgWomenHighVL, babiesChronic_from_HbSAgWomenLowVL,...
    ratebirthdoses, ratebirthdoses_MAP, ratebirthdoses_CPAD,...
    pregnantWomenNeedToScreen,...
    num_mothers_PAP_HbEAg_HighVL, num_mothers_PAP_HbEAg_LowVL, num_mothers_PAP_HbSAg_HighVL, num_mothers_PAP_HbSAg_LowVL,...
    RateOfPAPInitiation, HBVPositivePregnantWomenAtANC,...
    num_starting_treatment_as_eligible_this_year] = deal(0);

  %% For now let's just count the number of people starting treatment (unstratified by age/sex):
  number_starting_treatment_to_print = 0;

  %% Also count number on treatment right now (*Note* for PoC test with sensitivity/specificity<1 this is an approximation as not all people in the non-eligible classes will have had a PoC test)
  number_on_Tx_adherent_to_print = 0;
  number_on_Tx_nonadherent_to_print = 0;
  
  number_Tx_eligible_to_print = 0;



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% End of PAP chunk 1
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



% ---- Load Epidemiological Parameters from fitting procedure ----

% beta_AGE are the (per-year) rate of horizontal transmission from an infected person (age gp AGE) who is sAg+ but 
% eAG- (for eAg+, this is multiplied by ECofactor, and capped at 1/yr), and a susceptible person
% (also in age gp AGE). 
% Note that for some age groups they will appear twice (e.g. 1-4 are both in the "U5" and "1to15" groups).
% This corresponds to them having 2 separate types of interactions (with other U5s, and with 1to15s).
% Finally, the code allows beta to be made time-dependent (so declines in future) via beta_scaler below - this is 
% currently not implemented.
beta_U5 = params.beta_U5; % Rate of horizontal transmission between susceptible and infected persons - UNDER FIVE
beta_1to15 = params.beta_1to15;                                % Rate of generation transmission between susceptible and infected persons - All Ages
beta_5plus = params.beta_5plus;




% ----- Infection-relate parameters -----

%% The following would make the horiontal transmission probability time-dependent (decreasing by some fraction beta_scaler.
%% However it is currently set (by the parameters) to be unused legacy code.
CalendarTimeReducInTransmission = params.ReducInTransmission;              % Fractional reduction in transmission. Currently set to 0
YearCalendarReducInTransmission = params.YearReducInTransmission;      % Turning point year for reduction. Currently set to 2100
DurCalendarTimeReducInTransmission = 15;                                  % Time taken to complete change (in years) - MP: note that this is not actually that. 
%% MP: beta_scaler seems to be legacy code. Currently CalendarTimeReducInTransmission is 0. Otherwise (even with YearCalendarReducInTransmission=2100)
%% we still get some reduction in beta, and quite a large reduction after 2080 (reaching 50% reduction in 2100).

%% Check the number of timesteps per year (num_year_divisions) is an integer (and not infinity/non-integer/NaN):
assert(mod(num_year_divisions, 1)==0)
beta_scaler = CalendarTimeReducInTransmission ./ (1 + exp( (TimeSteps - (YearCalendarReducInTransmission)) ./ (DurCalendarTimeReducInTransmission / num_year_divisions) ));

beta_U5_SAg = beta_U5 * (1 - CalendarTimeReducInTransmission) + beta_U5 * zeros(size(beta_scaler));  % NOT TIME DEPENDENT as no beta_scaler.
beta_U5_EAg = min(1.0, beta_U5_SAg * ECofactor); % probabilities have to be capped at 1.

beta_1to15_SAg = beta_1to15 * (1 - CalendarTimeReducInTransmission) + beta_1to15 * beta_scaler;  % TIME DEPENDENT as beta_scaler is.
beta_1to15_EAg = min(1.0, beta_1to15_SAg * ECofactor); % probabilities have to be capped at 1.

beta_5plus_SAg = beta_5plus * (1 - CalendarTimeReducInTransmission) + beta_5plus * beta_scaler;  % TIME DEPENDENT as beta_scaler is.
beta_5plus_EAg = min(1.0, beta_5plus_SAg * ECofactor); % probabilities have to be capped at 1.

% X-stocks are (infec, age, sex(1=women, 2=men), accessible*)   {*accessible
% specifies whether this person can be reached by treatment progs, 1=no, 2=yes}


% Demography
StartPop = params.Pop_byAgeGroups_1950(agegroups_1yr, :) * dt;
% params.Pop_byAgeGroups_1950 is a 100 x 2 double of 100 age groups and 2 genders
% agegroups_1yr is a 1 x 1000 double; [1 1 ... 100 100], each number present (1/dt) times
% start population size like 1950 population
% expanding params.Pop_byAgeGroups_1950 from 1 year age steps to 0.1 year age steps
% each age group repeated (10=1/dt) times therefore multiply each entry by
% dt.

X = zeros(num_disease_states, num_age_steps, num_sexes, num_treat_blocks);
% dimensions: disease states, age, gender, accessible to treatment


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Initialise prevalence using HBsAg data:
if strcmp(source_HBsAg,'Cui')
    StartPrev_byAgeGroups = params.HBsAg_prevs_middle_year_1;
    %% MP: Magic number 18
    assert(isequal(size(StartPrev_byAgeGroups),[18 num_sexes]))
    if any(isnan(StartPrev_byAgeGroups))
       nan_positions = isnan(StartPrev_byAgeGroups);
       %% MP: Magic number 1 (also line below)
       first_non_nan_pos = find(~nan_positions(:,1), 1);
       StartPrev_byAgeGroups(1:first_non_nan_pos,:) = repmat(StartPrev_byAgeGroups(first_non_nan_pos,:),first_non_nan_pos,1);
       last_non_nan_pos = find(~nan_positions(:,1), 1, 'last'); % find the last non NaN position
       StartPrev_byAgeGroups(last_non_nan_pos:end,:) = repmat(StartPrev_byAgeGroups(last_non_nan_pos,:),size(nan_positions,1)-last_non_nan_pos+1,1);
    end
    %% MP: Magic numbers 3 1
    % params.HBsAg_prevs_middle_year_1 is a 18 x 2 double of age group by gender
    % params.HBsAg_prevs_middle_year_1 age groups: 0--4 5--9 10--14 15--19 20--24 25--29 30--34 35--39 40--44 45--49 50--54 55--59 60--64 65--69 70--74 75--79 80--84 85+
    % So the "3" is because we replicate the 85+ prevalence (so in the
    % model it is the prevalence in 85-89, 90-94, 95-99)
    StartPrev_byAgeGroups = [StartPrev_byAgeGroups(1:end-1,:); repmat(StartPrev_byAgeGroups(end,:),3,1)];
    %% Magic number 20 - probably length(unique(agegroups_5yr))
    assert(isequal(size(StartPrev_byAgeGroups),[20 num_sexes]))

    NumSAg = StartPrev_byAgeGroups(agegroups_5yr, :) .* StartPop;
    % agegroups_5yr is a 1 x 1000 double; [1 1 ... 20 20], each number present 50 times
    % expanding StartPrev_byAgeGroups from 5 year age steps to 0.1 year age steps
    NumNotSAg = (1 - StartPrev_byAgeGroups(agegroups_5yr, :)) .* StartPop;
elseif strcmp(source_HBsAg,'CDA')
    %% MP: Magic numbers 99.9, 6, 1, 2
    StartPrev_byAgeGroups = [repmat(params.country_HBsAg_prevalences_by_ages_mid_1_young_old(1),num_year_divisions*((6.0-dt)-0.0)+1,2); ...
        repmat(params.country_HBsAg_prevalences_by_ages_mid_1_young_old(2),num_year_divisions*((100.0-dt)-6.0)+1, num_sexes)];
    % apply prevalence in 5-year-olds to 0 to 6 year olds; apply prevalence in all ages to 6 to 99 year olds
    assert(isequal(size(StartPrev_byAgeGroups),[num_age_steps num_sexes]))

    NumSAg = StartPrev_byAgeGroups .* StartPop;
    NumNotSAg = (1 - StartPrev_byAgeGroups) .* StartPop;
elseif strcmp(source_HBsAg,'WHO')
    under_5_pos_vec_len = length(find(ages<=5.0));
    over_5_pos_vec_len = length(find(ages>5.0));
    assert(under_5_pos_vec_len+over_5_pos_vec_len==num_age_steps)
    %% MP: Magic numbers 1, 2 (these correspond to the U5 prevalence and the >5 prevalences in the data).
    StartPrev_byAgeGroups = [ ...
        repmat(params.country_HBsAg_prevalences_by_ages_prevacc_young_old(1),under_5_pos_vec_len,num_sexes); ...
        repmat(params.country_HBsAg_prevalences_by_ages_prevacc_young_old(2),over_5_pos_vec_len,num_sexes) ...
        ];
    assert(isequal(size(StartPrev_byAgeGroups),[num_age_steps num_sexes]))

    NumSAg = StartPrev_byAgeGroups .* StartPop;
    NumNotSAg = (1 - StartPrev_byAgeGroups) .* StartPop;
end    

%% LECZENIE:

%% This is the initial distribution of people:
X(i_Susc, :, :, i_undiagnosed) = NumNotSAg;
X(i_ImmReact, :, :, i_undiagnosed) = 0.5 * NumSAg;
X(i_AsymptCarr, :, :, i_undiagnosed) = 0.5 * NumSAg;

%% Previously incorporated the stratification i_notseektreat/i_seektreat which determines if someone will not/will seek treatment (currently TDF) for chronic HBV in future.
%X(i_Susc, :, :, i_undiagnosed) = NumNotSAg * (1-(treatment_rate_params.prop_diagnosed_t0*treatment_rate_params.prop_treatifdiag_t0));
%X(i_Susc, :, :, i_seektreat) = NumNotSAg * (treatment_rate_params.prop_diagnosed_t0*treatment_rate_params.prop_treatifdiag_t0);

%% MP: Magic number 0.5 (and 1-0.5) - put in main_script.m
%X(i_ImmReact, :, :, i_undiagnosed) = 0.5 * NumSAg * (1-(treatment_rate_params.prop_diagnosed_t0*treatment_rate_params.prop_treatifdiag_t0));
%X(i_ImmReact, :, :, i_seektreat) = 0.5 * NumSAg * (treatment_rate_params.prop_diagnosed_t0*treatment_rate_params.prop_treatifdiag_t0);
%X(i_AsymptCarr, :, :, i_undiagnosed) = 0.5 * NumSAg * (1-(treatment_rate_params.prop_diagnosed_t0*treatment_rate_params.prop_treatifdiag_t0));
%X(i_AsymptCarr, :, :, i_seektreat) = 0.5 * NumSAg * (treatment_rate_params.prop_diagnosed_t0*treatment_rate_params.prop_treatifdiag_t0);


% Demography
% Prepare an index that will allow quick population of the mu vector from
% the demographic data input (uneven age-groupings)

%% MP: Magic numbers 2:21, 5. There are 21 age groups (0-0, 1-4, 5-9, 10-14,... 95-99). The "2" is because we first pretend
%% the 0-0 and 1-4 age groups are a single age group (index 2 as it will correspond to 1-4). We later set age gp 0-0 by hand.
%% The 5 is so that overall we cover the 1000 timesteps (dt=0.1) from 0-99.9 (num_year_divisions=1/dt; when pretending the 0-0 
%% and 1-4 age groups are a single group, we have 20 of these groups, so need a multiplier of 5=1000/(10*20). 
MappingFromDataToParam = repmat(2:21,5*num_year_divisions,1);
MappingFromDataToParam = MappingFromDataToParam(:);
MappingFromDataToParam(1:num_year_divisions) = 1; %% MP: now set age group 0-0 by hand.
% MappingFromDataToParam gives the value in the mortality vectors (21 values
% corresponding to age groups 0--0, 1--4, 5--9, 10--14, ..., 80--84, 85--89, 90--94, 95--99) that should be
% used for the age groups 0, 0.1, 0.2, ..., 99.9

 
%% MP: removed %% cov_InfantVacc_itt = params.InfantVacc;
%% MP: removed %% cov_BirthDose_itt = params.scenario_BirthDose_coverage;
%% MP: dead code - can remove these as they are now checked in country_level_analyses.m:
%%assert(all(params.InfantVacc >= 0) && all(params.InfantVacc <= 1), "HepB3 coverage needs to be 0-1")
%%assert(all(params.scenario_BirthDose_coverage >= 0) && all(params.scenario_BirthDose_coverage <= 1), "BD coverage needs to be 0-1")
%%assert(isequal(size(params.InfantVacc),size(TimeSteps)))
%%assert(isequal(size(params.scenario_BirthDose_coverage),size(TimeSteps)))


assert(isequal(size(Prog),size(zeros(num_disease_states, num_disease_states)))); % Non-Age Specific Prog parameters stored as (from, to)


% Prepare for simulation

% prepare storage containers, for outputs once per year
% breakdowns by age/sex

[NumSAg_5yr, PrevEAg_of_SAg_5yr] = deal(-99 * ones(2, max(agegroups_5yr), (num_years_simul+1))); 

%% Note that this excludes Vertical transmission
Incid_chronic_all_5yr_approx_no_VertTrans = zeros(2, max(agegroups_5yr), num_years_simul+1);
%% end of mini-chunk

[...
    Tot_Pop_1yr, Prev_treatment_eligible_1yr, ...
    Prev_Liver_Cancer_1yr, Prev_Decomp_Cirr_1yr, Prev_TDF_treat_1yr, NumSAg_1yr, NumSAg_chronic_1yr, yld_1yr, Prev_Deaths_1yr...
    ] = deal(DUMMY_VALUE * ones(num_sexes, max(agegroups_1yr), num_years_simul+1));
[...
    Incid_chronic_all_1yr_approx,...
    Incid_Deaths_1yr_approx...
    ] = deal(DUMMY_VALUE * ones(num_sexes, max(agegroups_1yr), num_years_simul + 1));

[Prev_HCC_1yr,  NumEAg_chronic_1yr, NumEAg_chronic_acute_1yr] ...
    = deal(DUMMY_VALUE * ones(num_sexes, max(agegroups_1yr), num_years_simul + 1));


%% MP: used as a store 
if(store_results_as_text==1)
    %% Store the following:
    %% - state variables each year (max(agegroups_5yr) * num_disease_states * num_sexes* num_treat_blocks)
    
    nstates_deaths = length(unique(agegroups_5yr)); %% - deaths per year - 5 yr age groups = 20
    nstates_newcases_chroniccarriage = length(unique(agegroups_5yr)) + 1; %% - new cases of chronic carriage/yr (neonates, plus 5 yr age gps) = 21
    ncol_X_to_print_byage = num_disease_states*  num_sexes* num_treat_blocks;
    %% The final 18 are "resources_to_print" outputs (note that the below has 17 outputs - but DALYs are dealt with outside of "results_to_print" and are appended when writing the output via writematrix()):
    %% NBirthDose,NBD_MAP,NBD_CPAD,N_InfantVacc,N_PAP_EAgHVL,N_PAP_EAgLVL,N_PAP_SAgHVL,N_PAP_SAgLVL,N_screen_PAP,N_Tx_eligible_to_print,N_starting_treatment,number_on_Tx_adherent_to_print,number_on_Tx_nonadherent_to_print,n_becoming_functionally_cured_to_print, n_funct_cure_pathway_birthcohort, n_funct_cure_pathway_ANC, n_funct_cure_pathway_integratedtest, n_funct_cure_pathway_commscreen,DALYs
    n_resource_cols = 20;
    ncol_results_to_print = max(agegroups_5yr) * ncol_X_to_print_byage + nstates_newcases_chroniccarriage + nstates_deaths + n_resource_cols;
    results_to_print = DUMMY_VALUE * ones(ncol_results_to_print, num_years_simul + 1);
    
    %%X_to_print = DUMMY_VALUE * ones(max(agegroups_5yr)*ncol_X_to_print, num_years_simul + 1);
end

%% Get HepB3:
%% Infection stage susceptible (so x1), Age gp - age 6m (so x1), by sex (so x2), by treatment stratum:
%% ALPHA (DONE) - changed for new treatment structure. Previously was transfer_to_HepB3vacc = zeros(1, 1, num_sexes, 2);
%% transfer_to_HepB3vacc is the proportion of infants getting HepB3 who become immune.

transfer_to_HepB3vacc = zeros(1, 1, num_sexes, num_treat_blocks);


%% MP: Magic number 1 is because arrays NewChronicCarriage, moving_btw_states should have same number of dimensions as X()
%% but the first index is single (because not indexing over natural history states).
%% Note - both of these will be across all treatment blocks (though in practice we're assuming infections won't occur if adherent).
[...
    NewChronicCarriage, moving_btw_states, ...
    ] = deal(zeros(1, num_age_steps, num_sexes, num_treat_blocks));


% single output per year
%% PAP - extra PAP-model-specific outputs included here:
[Time, RateInfantVacc, RateBirthDoseVacc, RatePeripartumTreatment, ...
    num_births_1yr, NumDecompCirr, NumLiverCancer, ...
    PregnantWomenNeedToScreen, HBVPregnantWomenNeedToEvaluate] = deal(DUMMY_VALUE * ones(1, num_years_simul+1));
 
[num_births_toHbEAgWomenHVL_1yr_approx, num_births_toHbEAgWomenLVL_1yr_approx, num_births_toHbSAgWomenHVL_1yr_approx, ...
    num_births_toHbSAgWomenLVL_1yr_approx, num_births_1yr_approx, ...
    num_births_chronic_HbEAgWomenHVL_1yr_approx, num_births_chronic_HbEAgWomenLVL_1yr_approx, ...
    num_births_chronic_HbSAgWomenHVL_1yr_approx, num_births_chronic_HbSAgWomenLVL_1yr_approx, ... 
    Incid_babies_chronic_1yr_approx, ...
    PeripartumTreatment_HbEAg_HighVL_approx, PeripartumTreatment_HbEAg_LowVL_approx, ...
    PeripartumTreatment_HbSAg_HighVL_approx, PeripartumTreatment_HbSAg_LowVL_approx...
    ] = deal(DUMMY_VALUE * ones(1, num_years_simul+1));


% ----- Simulation -----

i_dt = 1; % i_dt increase every time i.e. every 0.1 years; goes from 1 to 2101 (length of TimeSteps)
OutputEventNum = 1; % OutputEventNum increase every year; goes from 1 to 212
%% Number of people getting diagnosed/starting treatment each timestep (once treatment has started):
n_move_to_diagnosed = zeros(size(X));
n_move_to_treatment = zeros(size(X));

initiated_treatment = false;
num_babies = 0;

%% MP: This is a little bit spaghetti code.
%% Note that female_multiplier and male_multiplier are both updated later on. They depend on 
%% sex_ratio which is defined below. It would make more sense to initialise them straight after
%% sex_ratio is initialised.
babies_ChronicCarriage = 0;
female_multiplier = 0;
male_multiplier = 0;

%% Counters for the number of people who start on the pathway to functional cure in this timestep:
n_funct_cure_pathway_birthcohort = 0;
n_funct_cure_pathway_commscreen = 0;
n_funct_cure_pathway_ANC = 0;
n_funct_cure_pathway_integratedtest = 0;


%%moving_to_diagnosed_by_birthcohort_testing = zeros(size(X));
%% ALPHA-3 - DONE. Renamed "treatment" "diagnosed".
%% The below move people to "diagnosed" - some of those will be out of care, some will start treatment.
moving_to_diagnosed_by_birthcohort_testing_per_timestep = zeros(size(X));
moving_to_diagnosed_by_community_screening_per_timestep = zeros(size(X));


%% Note that moving_to_diagnosed_by_ANC_testing_this_timestep is defined separately 
%% (as it's an ongoing intervention rather than a fixed-period one).

for time = TimeSteps 
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Modify treatment-related parameters if needed (natural history, transmission):
    %% Set effectiveness of treatemnt in reducing transmission (different for long-acting treatment):
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %% Firstly, sort out the natural history states that are eligble for treatment in the current scenario:
    if(strcmp(scenario_TxEligibility,"Current") || strcmp(scenario_TxEligibility,"PoC") || ...
            (strcmp(scenario_TxEligibility,"Universal") && (time<treatment_rate_params.t_treatment_universal_start)))
        i_sAgpos_not_eAgpos_treatelig = [i_Chronic i_CompCirr i_DecompCirr];
        i_sAgpos_not_eAgpos_treat_inelig = [i_AsymptCarr i_HCC]; % Just asymptomatic (4) and HCC (8). Exclude the TDF treatment, 3TC treatment/failed treatment compartments.
        i_eAgpos_treatelig_under30 = i_ImmReact;  %% Under 30, immune reactive is eligible but not immune tolerant.
        i_eAgpos_treat_inelig_under30 = [i_ImmTol, i_acute];
        i_eAgpos_treatelig_30plus  = [i_ImmTol i_ImmReact];  %% Only acute is ineligible when aged 30+.
        i_eAgpos_treat_inelig_30plus = i_acute; 
        i_bepi_eligible_at_Dx_under30 = [i_ImmReact i_Chronic];  
        i_bepi_eligible_at_Dx_30plus = [i_ImmTol i_ImmReact i_Chronic];
    elseif(strcmp(scenario_TxEligibility,"Universal") && (time>=treatment_rate_params.t_treatment_universal_start))
        i_sAgpos_not_eAgpos_treatelig = [i_Chronic i_CompCirr i_DecompCirr i_AsymptCarr];
        i_sAgpos_not_eAgpos_treat_inelig = i_HCC; % Just  HCC (8). 
        i_eAgpos_treatelig_under30 = [i_ImmTol, i_ImmReact];  %% Under 30, immune reactive is eligible but not immune tolerant.
        i_eAgpos_treat_inelig_under30 = i_acute;
        i_eAgpos_treatelig_30plus  = [i_ImmTol i_ImmReact];  %% Only acute is ineligible when aged 30+.
        i_eAgpos_treat_inelig_30plus = i_acute; 
        i_bepi_eligible_at_Dx_under30 = [i_ImmTol i_ImmReact i_Chronic];  
        i_bepi_eligible_at_Dx_30plus = [i_ImmTol i_ImmReact i_Chronic];
    else
        fprintf("***ERROR - unknown value for scenario_TxEligibility in HBVmodel.m at t=%6.4f. Exiting\n",time)
        return
    end

    i_treatelig_under30 = sort([i_sAgpos_not_eAgpos_treatelig i_eAgpos_treatelig_under30]);
    i_treat_inelig_under30 = sort([i_sAgpos_not_eAgpos_treat_inelig i_eAgpos_treat_inelig_under30]);
    i_treatelig_30plus = sort([i_sAgpos_not_eAgpos_treatelig i_eAgpos_treatelig_30plus]);
    i_treat_inelig_30plus = sort([i_sAgpos_not_eAgpos_treat_inelig i_eAgpos_treat_inelig_30plus]);
    
    %% Under PoC eligibility these states could potentially be mis-staged as Tx-eligible if PoC specificity<100%
    %% Note that these must *only* be called for scenario_TxEligibility=="PoC treatment" when t>treatment_rate_params.t_treatment_PoC_start (this is currently the case).
    i_potential_miseligibilityTx_under30 = [i_ImmTol i_AsymptCarr];
    i_potential_miseligibilityTx_30plus = i_AsymptCarr;
    
    %% Bepi functional cure eligibility - need to be eligible for NA treatment and non-cirrhotic.
    %% Note that bepi eligibility depends on whether the person is already on treatment (in which case they are automatically treatment eligible)
    %% or just got diagnosed but hasn't started treatment (in which case we need to consider age-specific eligibility for i_ImmTol - this is done in the code above).
    %% Bepi eligibility at diagnosis (pre-treatment) needs to be dealt with separately because it also requires TDF treatment eligibility.
    i_bepi_eligible_if_already_Tx = [i_ImmTol i_ImmReact i_Chronic];
    i_future_funct_cure_eligible = [i_ImmTol i_ImmReact i_AsymptCarr i_Chronic i_CompCirr i_DecompCirr];

    %%if((scenario_Treatment~=I_TREAT.LA && scenario_Treatment~=I_TREAT.LA_universal) || (time<treatment_rate_params.t_treatment_scaleup_LA_start))
    if(~strcmp(scenario_TxType,"LA") || (time<treatment_rate_params.t_treatment_scaleup_LA_start))
        %% Existing TDF treatment regimen:
        prop_adhere_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'prop_adhere_TDF'),:).Value;
        RRtrans_effective_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'RRtrans_effective_TDFtreatment'),:).Value;
        RRtrans_nonadherent_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'RRtrans_nonadherent_TDFtreatment'),:).Value;
    else %% LA treatment started - should change the proportions adhering:
        prop_adhere_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'prop_adhere_LAtreat'),:).Value;
        RRtrans_effective_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'RRtrans_effective_LAtreatment'),:).Value;
        RRtrans_nonadherent_treatment = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'RRtrans_nonadherent_LAtreatment'),:).Value;
    end
    

    %% Intervention-specific parameters - these are the proportion of people having a test who don't enter care:
    birthcohort_prop_Dx_outofcare = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'BirthCohort_prop_Dx_outofcare'),:).Value;
    ANCtesting_prop_Dx_outofcare = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'ANCtesting_prop_Dx_outofcare'),:).Value;
    IntegratedServices_prop_Dx_outofcare = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'IntegratedServices_prop_Dx_outofcare'),:).Value;
    communityscreening_prop_Dx_outofcare = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'CommunityScreening_prop_Dx_outofcare'),:).Value;

    % Update mortality and fertility rates
    mu = zeros(num_disease_states, num_age_steps, num_sexes, num_treat_blocks);
    % The "1"s below represent the one gender we are considering at a time
    % (we need it so that mu() has the correct dimensions),
    mu(:, :, i_female, :) = repmat(params.MortalityRate_Women(OutputEventNum, MappingFromDataToParam), [num_disease_states 1 num_treat_blocks]);
    mu(:, :, i_male, :) = repmat(params.MortalityRate_Men(OutputEventNum, MappingFromDataToParam), [num_disease_states 1 num_treat_blocks]);
    % params.MortalityRate_Women is a (num_years_simul+1=212) x 21 matrix of mortality rates of 21 age groups (0--0, 1--4, 5--9, 10--14, ..., 90--94, 95--99) for every year from 1890 to 2101
    % OutputEventNum ranges from 1 to (num_years_simul+1)
    % agegroups_1yr = [1 1 1 ... 100 100 100], each number 10 times
    % selected vector copied across disease states and treatments
    % params.fert is a 1000 x (num_years_simul+1) matrix; ages in 0.1 year jumps versus 212 years
    %% MP: Magic number 1:10:end - this is because the fertility parameters are stored using 0.1 year jumps.
    fert = params.fert(1:10:end, OutputEventNum);
    %% MP: Magic number 1 - in the previous step we converted fert to a num_1yr_age_gps (100) vector (the 1 is just because it is treating it as a 100x1 matrix):
    assert(isequal(size(fert), [num_1yr_age_gps 1]))
    %% MP: Magic number 1
    fert = repmat(fert',num_year_divisions,1);
    fert = fert(:);  % Reshape fert into a 1D vector from a matrix
    %% MP: Magic number 1
    assert(isequal(size(fert),[num_age_steps 1]))
    params.net_migration = params.net_migration(1:(num_years_simul+1));
    assert(length(params.net_migration)==(num_years_simul+1))
    net_migration = params.net_migration(OutputEventNum); %% Single number per year.
    sex_ratio = params.sex_ratios(OutputEventNum); %% Single number per year.
    assert(isscalar(net_migration))
    net_migration = repmat(net_migration, [num_disease_states num_age_steps num_sexes num_treat_blocks]);

    
    % Compute Outputs once per year
    if rem(time, 1) == 0 % Only saves variables in this "for" loop at the start of every year.
        Time(OutputEventNum) = time;
 
        
        % Rescale population sizes of each age group and gender
        if (time >= 1950)
            base_year_montagu = 1949; %% So 1950 corresponds to index 1.
            n_years_montagu_rescaling = end_year_simul - base_year_montagu; %% 152 years.
            %% Sum over first (natural history) and 4th (treatment) strata - so this is the current population divided by age and sex:
            ModelPop = squeeze(sum(sum(X(i_alive,:,:,:), 1), 4));
            assert(isequal(size(ModelPop),[num_age_steps num_sexes]))
            % sum over disease state of alive people and treatment; ModelPop is 1000 x 2 i.e. age groups versus gender
            params.total_pop_female = params.total_pop_female(:,1:n_years_montagu_rescaling);
            assert(isequal(size(params.total_pop_female),[101 n_years_montagu_rescaling]))
            % params.total_pop_female is a 101 x 152 matrix of n_years_montagu_rescaling years (1950 to 2101 inclusive) for 101 age groups (0--0, 1--1, 2--2,..., 98--98, 99--99, 100--100)
            params.total_pop_male = params.total_pop_male(:, 1:n_years_montagu_rescaling);
            assert(isequal(size(params.total_pop_male),[101 n_years_montagu_rescaling]))
            col_index = time - base_year_montagu;
            %% MP: magic numbers 1:num_1yr_age_gps represent indexes in params.total_pop for ages 0-99
            MontaguPopFemale = params.total_pop_female(1:num_1yr_age_gps,col_index);
            % only want ages 0--99
            MontaguPopMale = params.total_pop_male(1:num_1yr_age_gps,col_index);
            MontaguPop = [MontaguPopFemale MontaguPopMale];
            assert(isequal(size(MontaguPop),[num_1yr_age_gps num_sexes]))    %% MP: num_1yr_age_gps is number of 1-year age gps 0-99.
            MontaguPopExpand = MontaguPop(agegroups_1yr, :) * dt;
            % for dt=0.1, agegroups_1yr is a 1 x 1000 double; [1 1 ... 100 100], each number present 10 times
            % expanding MontaguPop from 1 year age steps to 0.1 year age steps
            % each age group repeated 10 times therefore divide each entry by 10
            assert(isequal(size(MontaguPopExpand),[num_age_steps num_sexes]))
            ScalerMat = MontaguPopExpand ./ ModelPop;
            ScalerMat(isnan(ScalerMat)) = 0;
            ScalerMat(isinf(ScalerMat)) = 0;
            pop_scaler = repmat(reshape(ScalerMat, [1 num_age_steps num_sexes]), [num_disease_states 1 1 num_treat_blocks]);
            % MontaguPopExpand is sizes of the current year's population over 0.1 year age steps; a 1000 x 2 matrix of ages versus gender
            % add an extra dimension and duplicate it for each disease
            % state and treatment stratum
            X = X .* pop_scaler;
            if(stochas_run_str=="1" && scenario_num==1)
                if(time==2025)  %% Arbitrary time just so the comment below is only printed once.
                %disp([min(ScalerMat),max(ScalerMat)])
                    disp("Uncomment the line below to show scalarmat")
                    %%disp("Scalarmat here:")
                    %%disp(ScalerMat)
                end
            end
            % scale all parts of X, including dead people i.e. State i_HBVdeath=11
        end


        


        for k = 1:num_sexes % genders

            for ag = 1:num_1yr_age_gps % 1:100
 
                if OutputEventNum > 1
                
                    %% MP: Magic numbers: sum over second (age) and 4th (treatment states):
                    state_prev_vec = squeeze(sum(sum(X(:, agegroups_1yr == ag, k, :), 2), 4)); % k is gender
                    assert(isequal(size(state_prev_vec),[num_disease_states 1]))

                    Tot_Pop_1yr(k, ag, OutputEventNum-1) = sum(state_prev_vec(i_alive));                
                    
                    Prev_Liver_Cancer_1yr(k, ag, OutputEventNum-1) = state_prev_vec(i_HCC);
                    Prev_Decomp_Cirr_1yr(k, ag, OutputEventNum-1) = state_prev_vec(i_DecompCirr);
                    
                    %% ALPHA - Prev_TDF_treat_1yr is now the sum over groups in care (note that this will depend on eligibility):
                    if(ag<30)
                        i_treatelig_thisage = i_treatelig_under30;
                    else
                        i_treatelig_thisage = i_treatelig_30plus;
                    end
                    %%i_treatelig_thisage = get_treatment_eligible_nathistindices(scenario_TxEligibility, ag, i_natural_hist, ages);
                    Prev_TDF_treat_1yr(k, ag, OutputEventNum-1) = squeeze(sum(sum(sum(X(i_treatelig_thisage, agegroups_1yr == ag, k, [i_appropriate_management,i_incare_nonadherent]), 1), 2), 4));
                    Prev_treatment_eligible_1yr(k, ag, OutputEventNum-1) = squeeze(sum(sum(sum(X(i_treatelig_thisage, agegroups_1yr == ag, k, :), 1), 2), 4));
                    
                    %%Prev_TDF_treat_1yr(k, ag, OutputEventNum-1) = state_prev_vec(i_TDFtreat_LEGACY);

                    %% MP TODO: Maybe remove this as the HBV deaths compartment has the same "edge of cliff" thing
                    %% where people aged 99 drop off the model once they turn 100 (so anyone who died age 99 is no longer counted).
                    %% Also HBV deaths is rescaled by ScalerMat, which is a bit funky in the older age groups.
                    %% It might be possible to patch it a bit (say truncate at age 95 to reduce the ScalerMat issue, then cumulatively count deaths
                    %% adding the new 95 yo dead people to an existing cumulative counter of people who are dead who would be 95+ now).
                    Prev_Deaths_1yr(k, ag, OutputEventNum-1) = state_prev_vec(i_HBVdeath);
                    NumSAg_1yr(k, ag, OutputEventNum-1) = sum(state_prev_vec(i_sAgpos));
                    NumSAg_chronic_1yr(k, ag, OutputEventNum-1) = sum(state_prev_vec(i_sAgpos_chronic));

                    %% params.dwvec is a length-15 vector (so contains states). For now this is OK (I've added an assert statement which will hopefully stop me making unwanted changes to the state variable indices). 
                    %% "yld" = "(disability-adjusted life-)years living with disease. Deaths (yll_spread) is calculated in make_daly_mat.m using Prev_Deaths_1yr.
                    yld_1yr(k, ag, OutputEventNum-1) = sum( state_prev_vec .* params.dwvec' );

                    %% MP: Magic numbers: sum over second (age) and 4th (treatment states):
                    %% The first index in NewChronicCarriage() has to be 1 (it does not represent susceptibles!) - NewChronicCarriage ...= deal(zeros(1, num_age_steps, num_sexes, num_treat_blocks));
                    Incid_chronic_all_1yr_approx(k,ag,OutputEventNum-1) = sum(sum(NewChronicCarriage(1, agegroups_1yr == ag, k, :), 2), 4);
                    Incid_Deaths_1yr_approx(k, ag, OutputEventNum-1) = sum(state_prev_vec .* Prog(:, i_HBVdeath));

                    Prev_HCC_1yr(k, ag, OutputEventNum-1) = state_prev_vec(i_HCC);
                    NumEAg_chronic_1yr(k, ag, OutputEventNum-1) = sum(state_prev_vec(i_eAgpos_chronic));
                    NumEAg_chronic_acute_1yr(k, ag, OutputEventNum-1) = sum(state_prev_vec(i_eAgpos));
                end
                
            end % end agegroups_1yr for loop
				
            if (OutputEventNum > 1)

                %% MP: Magic number: the second index "1" represents the age group (0-year-olds)
                assert(Incid_chronic_all_1yr_approx(k, 1, OutputEventNum-1)==0) % 0-year-olds cannot get horizontal chronic infection (see FOI)							
                Incid_chronic_all_1yr_approx(i_female, 1, OutputEventNum-1) = female_multiplier * babies_ChronicCarriage;
                Incid_chronic_all_1yr_approx(i_male, 1, OutputEventNum-1) = male_multiplier * babies_ChronicCarriage;

            end
            

            for ag = 1:max(agegroups_5yr) % 1:20
														
                if OutputEventNum > 1
                    % model results assigned to a particular year at the beginning of that year, after which they are zero'd
                    NumSAg_5yr(k, ag, OutputEventNum-1) = sum(sum(sum(X(i_sAgpos, agegroups_5yr == ag, k, :))));
                
                    if NumSAg_5yr(k, ag, OutputEventNum-1)>0
                        PrevEAg_of_SAg_5yr(k,ag,OutputEventNum-1) = sum(sum(sum(X(i_eAgpos_chronic, agegroups_5yr == ag, k, :)))) / NumSAg_5yr(k, ag, OutputEventNum-1);
                        % Note that this is prevalence of e+ among s+
                    else
                        if(NumSAg_5yr(k, ag, OutputEventNum-1)<0)
                            fprintf("NumSAg_5y=%6.4f negative for ag=%i k=%i at t=%6.4f \n",NumSAg_5yr(k, ag, OutputEventNum-1),ag,k,time)
                            %disp(NumSAg_5yr(k, ag, OutputEventNum-1))
                        end
                        %%assert(NumSAg_5yr(k, ag, OutputEventNum-1)==0)
                        assert(NumSAg_5yr(k, ag, OutputEventNum-1)>-10)
                        if(sum(sum(sum(X(i_eAgpos_chronic, agegroups_5yr == ag, k, :))))<0)
                            disp("sum(sum(sum(X(i_eAgpos_chronic, agegroups_5yr == ag, k, :)))) negative:")
                            disp(sum(sum(sum(X(i_eAgpos_chronic, agegroups_5yr == ag, k, :)))))
                        end
                        %%assert(sum(sum(sum(X(i_eAgpos_chronic, agegroups_5yr == ag, k, :))))==0)

                        assert(sum(sum(sum(X(i_eAgpos_chronic, agegroups_5yr == ag, k, :))))>-20)

                        PrevEAg_of_SAg_5yr(k,ag,OutputEventNum-1) = 0;
                    end
                    %% The first index in NewChronicCarriage() has to be 1 (it does not represent susceptibles!) - NewChronicCarriage ...= deal(zeros(1, num_age_steps, num_sexes, num_treat_blocks));
                    Incid_chronic_all_5yr_approx_no_VertTrans(k, ag, OutputEventNum-1) = sum(sum(NewChronicCarriage(1, agegroups_5yr == ag, k, :), 2), 4);

                end
            end

            %%if OutputEventNum > 1
                %% The second index in Incid_chronic_all_5yr_approx() is the age group (age 0-4).
                %% BUG: need to include incidence through child-child transmission:
                %% ORIGINAL CODE:
                %%Incid_chronic_all_5yr_approx(i_female, 1, OutputEventNum-1) = female_multiplier * babies_ChronicCarriage;
                %%Incid_chronic_all_5yr_approx(i_male, 1, OutputEventNum-1) = male_multiplier * babies_ChronicCarriage;
                
                %% FIXED CODE:
                %%Incid_chronic_all_5yr_approx(i_female, 1, OutputEventNum-1) = Incid_chronic_all_5yr_approx(i_female, 1, OutputEventNum-1) + female_multiplier * babies_ChronicCarriage;
                %%Incid_chronic_all_5yr_approx(i_male, 1, OutputEventNum-1) = Incid_chronic_all_5yr_approx(i_male, 1, OutputEventNum-1) + male_multiplier * babies_ChronicCarriage;
            %end
             
        end % end genders for loop


        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% PAP mini-chunk 2
        if OutputEventNum > 1
            %% Sum over all dimensions (2,3,4) except natural history:
            state_prev_vec = squeeze(sum(sum(sum(X,2),3),4)); % 15 x 1

            NumDecompCirr(OutputEventNum-1) = state_prev_vec(i_DecompCirr);
            NumLiverCancer(OutputEventNum-1) = state_prev_vec(i_HCC);
            num_births_toHbEAgWomenHVL_1yr_approx(OutputEventNum-1) = births_toHbEAgWomenHighVL;
            num_births_toHbEAgWomenLVL_1yr_approx(OutputEventNum-1) = births_toHbEAgWomenLowVL;
            num_births_toHbSAgWomenHVL_1yr_approx(OutputEventNum-1) = births_toHbSAgWomenHighVL;
            num_births_toHbSAgWomenLVL_1yr_approx(OutputEventNum-1) = births_toHbSAgWomenLowVL;
            num_births_1yr_approx(OutputEventNum-1) = births_Total;
            num_births_chronic_HbEAgWomenHVL_1yr_approx(OutputEventNum-1) = babiesChronic_from_HbEAgWomenHighVL;
            num_births_chronic_HbEAgWomenLVL_1yr_approx(OutputEventNum-1) = babiesChronic_from_HbEAgWomenLowVL;
            num_births_chronic_HbSAgWomenHVL_1yr_approx(OutputEventNum-1) = babiesChronic_from_HbSAgWomenHighVL;
            num_births_chronic_HbSAgWomenLVL_1yr_approx(OutputEventNum-1) = babiesChronic_from_HbSAgWomenLowVL;
            Incid_babies_chronic_1yr_approx(OutputEventNum-1) = babies_ChronicCarriage;
            RateBirthDoseVacc(OutputEventNum-1) = ratebirthdoses;
            %% transfer_to_HepB3vacc is a 4d array, but the first two dimensions are trivial (as only susceptible infants 6m get HepB3 vaccination). So we sum over sex and treatment cascade status (though in the current model infants are all in the "undiag" stratum).
            RateInfantVacc(OutputEventNum-1) = squeeze(sum(sum(transfer_to_HepB3vacc,3),4)) * num_year_divisions;
            PregnantWomenNeedToScreen(OutputEventNum-1) = pregnantWomenNeedToScreen;
            PeripartumTreatment_HbEAg_HighVL_approx(OutputEventNum-1) = num_mothers_PAP_HbEAg_HighVL;
            PeripartumTreatment_HbEAg_LowVL_approx(OutputEventNum-1) = num_mothers_PAP_HbEAg_LowVL;
            PeripartumTreatment_HbSAg_HighVL_approx(OutputEventNum-1) = num_mothers_PAP_HbSAg_HighVL;
            PeripartumTreatment_HbSAg_LowVL_approx(OutputEventNum-1) = num_mothers_PAP_HbSAg_LowVL;
            RatePeripartumTreatment(OutputEventNum-1) = RateOfPAPInitiation;
            HBVPregnantWomenNeedToEvaluate(OutputEventNum-1) = HBVPositivePregnantWomenAtANC;
            %%num_starting_treatment_as_eligible(OutputEventNum-1) = num_starting_treatment_as_eligible_this_year; 
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % MP: Use this to create a text file of all states (but summed into 5 yr age groups to make it tractable).
        % Create a 4D array of size num_disease_states *  20 (5yr age gps 0-99) * num_sexes * num_treat_blocks. 
        if(store_results_as_text==1)
            if OutputEventNum > 1
                % This is the (consolidated into 5 yr age gp) state variable at time t as
                % a 2D array. We want to store this as a row in 
                X_to_print_unshaped = DUMMY_VALUE * ones(max(agegroups_5yr), ncol_X_to_print_byage);
                deaths_to_print = DUMMY_VALUE * ones(1, max(agegroups_5yr));

                for ag = 1:max(agegroups_5yr) % 1:20
                    
                    temp_store = reshape(squeeze(sum(X(:, agegroups_5yr == ag, :, :),2)), [1,ncol_X_to_print_byage]); % k is gender
                    X_to_print_unshaped(ag,:) = temp_store;

                    %% Now store incident deaths:
                    %% The "(5*(ag-1)+1):(5*(ag-1)+5)" represents the indices converting from 1 year age gps to 5 yr age groups.
                    %% BUG FIX - was previously "(5*(ag-1)+1):(5*(ag-1)+4)"
                    death_age_group_indices = (5*(ag-1)+1):(5*(ag-1)+5);
                    temp_store_deaths = squeeze(sum(sum(Incid_Deaths_1yr_approx(:, death_age_group_indices, OutputEventNum-1),2),1));
                    
                    assert(isscalar(temp_store_deaths))
                    deaths_to_print(ag) = temp_store_deaths;
                end
                %% This is the state matrix (grouped into 5 yr age groups, and reshaped into a row vector):
                X_to_print = reshape(X_to_print_unshaped,[1, max(agegroups_5yr)*ncol_X_to_print_byage]);
                
                %% This gives the incidence in neonates (ie via vertical transmission), then in 5 yr age groups (summing over M+F)
                incidence_horizontal_transmission = squeeze(sum(Incid_chronic_all_5yr_approx_no_VertTrans(:, :, OutputEventNum-1),1));
                incidence_to_print = [babies_ChronicCarriage, incidence_horizontal_transmission];
                
                %% BD (standard/MAP/CPAD), infant vacc;
                %% PAP (by EAg+/- and VL), pregnantWomenNeedToScreen=number of women needed to screen to put women on PAP
                %% Treatment is done by state variable
                %% To do: testing to get people on treatment (both standard + birth cohort)
               
                resources_to_print = [ratebirthdoses, ratebirthdoses_MAP, ratebirthdoses_CPAD, RateInfantVacc(OutputEventNum-1),...
                    num_mothers_PAP_HbEAg_HighVL, num_mothers_PAP_HbEAg_LowVL, num_mothers_PAP_HbSAg_HighVL, num_mothers_PAP_HbSAg_LowVL, pregnantWomenNeedToScreen,...
                    number_Tx_eligible_to_print, number_starting_treatment_to_print, number_on_Tx_adherent_to_print, number_on_Tx_nonadherent_to_print,...
                    n_becoming_functionally_cured_to_print, n_funct_cure_pathway_birthcohort, n_funct_cure_pathway_ANC, n_funct_cure_pathway_integratedtest, n_funct_cure_pathway_commscreen, ...
                    squeeze(sum(sum(yld_1yr(:, :, OutputEventNum-1),1),2)),squeeze(sum(sum(Prev_Deaths_1yr(:, :, OutputEventNum-1),1),2))];




                results_to_print(:,OutputEventNum-1) = [X_to_print, incidence_to_print, deaths_to_print, resources_to_print]';
                

            end

        end

        %if((OutputEventNum>115 && OutputEventNum<120) || OutputEventNum==160) 
            %%fprintf("AYear %5d Time %5d X%10.8f D2 %10.8f age2 %10.8f age3 %10.8f M%10.8f Treat%10.8f Pop %12.6f\n",1889+OutputEventNum, time, sum(X(1, agegroups_5yr == 1, 1, 1)), sum(X(2, agegroups_5yr == 1, 1, 1)), sum(X(1, agegroups_5yr == 2, 1, 1)), sum(X(1, agegroups_5yr == 3, 1, 1)), sum(X(1, agegroups_5yr == 1, 2, 1)), sum(X(1, agegroups_5yr == 1, 1, 2)), sum(sum(sum(sum(X(i_alive, :, :, :), 2), 4),1),3));
        %    if(OutputEventNum==116)
        %        writematrix(squeeze(X(i_alive, 1, 1, 1)),fullfile(basedir,'temp.csv'));
        %    end
            %disp([1889+OutputEventNum, sum(sum(sum(sum(X(i_alive, :, :, :), 2), 4),1),3)])
        %end

        %%disp([1889+OutputEventNum, sum(sum(sum(sum(X(i_HBVdeath, :, :, :), 2), 4),1),3)])

        if OutputEventNum > 1
            
            assert(isscalar(num_babies))
            num_births_1yr(OutputEventNum-1) = num_babies;
            
        end
        
        num_babies = 0;
        
        % Update counter
        OutputEventNum = OutputEventNum + 1;
        % increases every year
    end % end "rem(time, 1) == 0" if statement
    
    
    
    % Horizontal Transmission (infection and Chronic Carriage)
    
    FOI = zeros(1, num_age_steps, num_sexes, num_treat_blocks);
    % Calculate number of people in different age groups for use in FOI
    % denominator:
    n_child_1y_5y  = sum(sum(sum(sum(X(i_alive, i1y:(i5y - 1), :, :)))));
    n_child_1y_15y = sum(sum(sum(sum(X(i_alive, i1y:(i15y - 1), :, :)))));
    n_pop_5y_andabove = sum(sum(sum(sum(X(i_alive, i5y:end, :, :)))));
    
    %% Children 1-5:
    FOI(1, i1y:(i5y - 1), :, :) = ...
        ... %% In care (either optimally or non-optimally) but ineligible for treatment:
        + beta_U5_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treat_inelig, i1y:(i5y - 1), :, [i_appropriate_management i_incare_nonadherent]))))) / n_child_1y_5y ...
        + beta_U5_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treat_inelig_under30, i1y:(i5y - 1), :, [i_appropriate_management i_incare_nonadherent]))))) / n_child_1y_5y ...
        ... %% Undiagnosed or out of care
        + beta_U5_SAg(i_dt) * sum(sum(sum(sum(X([i_sAgpos_not_eAgpos_treatelig i_sAgpos_not_eAgpos_treat_inelig], i1y:(i5y - 1), :, [i_undiagnosed, i_outofcare]))))) / n_child_1y_5y ...
        + beta_U5_EAg(i_dt) * sum(sum(sum(sum(X([i_eAgpos_treatelig_under30 i_eAgpos_treat_inelig_under30], i1y:(i5y - 1), :, [i_undiagnosed, i_outofcare]))))) / n_child_1y_5y ...
        ... %% On effective treatment:
        + RRtrans_effective_treatment * beta_U5_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treatelig, i1y:(i5y - 1), :, i_appropriate_management))))) / n_child_1y_5y ...
        + RRtrans_effective_treatment * beta_U5_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_under30, i1y:(i5y - 1), :, i_appropriate_management))))) / n_child_1y_5y ...
        ... %% On treatment but imperfectly:
        + RRtrans_nonadherent_treatment * beta_U5_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treatelig, i1y:(i5y - 1), :, i_incare_nonadherent))))) / n_child_1y_5y ...
        + RRtrans_nonadherent_treatment * beta_U5_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_under30, i1y:(i5y - 1), :, i_incare_nonadherent))))) / n_child_1y_5y;
    
    % ii: Transmission between 1-15 year olds
    FOI(1, i1y:(i15y - 1), :, :) = FOI(1, i1y:(i15y - 1), :, :) + ...
        ... %%  In care (either optimally or non-optimally) but ineligible for treatment:
        beta_1to15_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treat_inelig, i1y:(i15y - 1), :, [i_appropriate_management i_incare_nonadherent]))))) / n_child_1y_15y ...
        + beta_1to15_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treat_inelig_under30, i1y:(i15y - 1), :, [i_appropriate_management i_incare_nonadherent]))))) / n_child_1y_15y ...
        ... %% Undiagnosed or out of care
        + beta_1to15_SAg(i_dt) * sum(sum(sum(sum(X([i_sAgpos_not_eAgpos_treatelig i_sAgpos_not_eAgpos_treat_inelig], i1y:(i15y - 1), :, [i_undiagnosed i_outofcare]))))) / n_child_1y_15y ...
        + beta_1to15_EAg(i_dt) * sum(sum(sum(sum(X([i_eAgpos_treatelig_under30 i_eAgpos_treat_inelig_under30], i1y:(i15y - 1), :, [i_undiagnosed i_outofcare]))))) / n_child_1y_15y ...
        ... %% On effective treatment:
        + RRtrans_effective_treatment * beta_1to15_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treatelig, i1y:(i15y - 1), :, i_appropriate_management))))) / n_child_1y_15y ...
        + RRtrans_effective_treatment * beta_1to15_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_under30, i1y:(i15y - 1), :, i_appropriate_management))))) / n_child_1y_15y ...
        ... %% On treatment but imperfectly:
        + RRtrans_nonadherent_treatment * beta_1to15_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treatelig, i1y:(i15y - 1), :, i_incare_nonadherent))))) / n_child_1y_15y ...
        + RRtrans_nonadherent_treatment * beta_1to15_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_under30, i1y:(i15y - 1), :, i_incare_nonadherent))))) / n_child_1y_15y;
    
    % iii: Transmission Between 5+ and Adults (Assuming equal risks for all persons 5y-100y)
    %% ALPHA-4
    %% Note that we need to split the eAg+ transmission into <30 and >=30 as treatment eligibility differs:
    FOI(1, i5y:end, :, :) = FOI(1, i5y:end, :, :) + ...
        ... %%  In care (either optimally or non-optimally) but ineligible for treatment:
        beta_5plus_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treat_inelig, i5y:end, :, [i_appropriate_management, i_incare_nonadherent]))))) / n_pop_5y_andabove ...
        ... %% eAg positive eligibility differs by age group (>=30 immune tolerant are eligible):
        + beta_5plus_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treat_inelig_under30, i5y:(i30y-1), :, [i_appropriate_management, i_incare_nonadherent]))))) / n_pop_5y_andabove ...
        + beta_5plus_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treat_inelig_30plus, i30y:num_age_steps, :, [i_appropriate_management, i_incare_nonadherent]))))) / n_pop_5y_andabove ...
        ... %% Undiagnosed or out of care. Note that here we use i_eAgpos to mean all eAg+ (chronic+acute) because we don't need to split by age:
        + beta_5plus_SAg(i_dt) * sum(sum(sum(sum(X([i_sAgpos_not_eAgpos_treatelig i_sAgpos_not_eAgpos_treat_inelig], i5y:end, :, [i_undiagnosed, i_outofcare]))))) / n_pop_5y_andabove ...
        + beta_5plus_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos, i5y:end, :, [i_undiagnosed, i_outofcare]))))) / n_pop_5y_andabove ...   
        ... %% On effective treatment:
        + RRtrans_effective_treatment * beta_5plus_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treatelig, i5y:end, :, i_appropriate_management))))) / n_pop_5y_andabove ...
        ... %% eAg positive eligibility differs by age group (>=30 immune tolerant are eligible):
        + RRtrans_effective_treatment * beta_5plus_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_under30, i5y:(i30y-1), :, i_appropriate_management))))) / n_pop_5y_andabove ...   
        + RRtrans_effective_treatment * beta_5plus_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_30plus, i30y:num_age_steps, :, i_appropriate_management))))) / n_pop_5y_andabove ...   
        ... %% On treatment but imperfectly:
        + RRtrans_nonadherent_treatment * beta_5plus_SAg(i_dt) * sum(sum(sum(sum(X(i_sAgpos_not_eAgpos_treatelig, i5y:end, :, i_incare_nonadherent))))) / n_pop_5y_andabove ...
        ... %% eAg positive eligibility differs by age group (>=30 immune tolerant are eligible):
        + RRtrans_nonadherent_treatment * beta_5plus_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_under30, i5y:(i30y-1), :, i_incare_nonadherent))))) / n_pop_5y_andabove ...   
        + RRtrans_nonadherent_treatment * beta_5plus_EAg(i_dt) * sum(sum(sum(sum(X(i_eAgpos_treatelig_30plus, i30y:num_age_steps, :, i_incare_nonadherent))))) / n_pop_5y_andabove;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Infection process
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    NewInfections = X(i_Susc, :, :, :) .* FOI; %% Note we multiply by dt below - because NewChronicCarriage is an annualised incidence.
    % number of susceptibles times FOI i.e. number of new infections within population, excluding babies (since FOI is 0 for babies)
    % 1 x num_age_steps x 2 x 2 double i.e. 1 x 1000 x 2 x 2 double
    NewChronicCarriage = NewInfections .* p_ChronicCarriage;
    SevereAcute = NewInfections * theta;
    NonsevereAcute = NewInfections - SevereAcute;
    
    % Transition dependent on a state that does not have a number and is therefore not in Prog or Transitions
    % multiply by dt, since FOI is an annual rate
    next_X = X;
    assert(all(all(all(all(next_X>=0)))))

    if(RUN_CHECKS==1)
        assert(all(all(all(all(next_X(i_Susc,:,:,:)>=dt*NewInfections)))))
    end

    next_X(i_Susc, :, :, :) = next_X(i_Susc, :, :, :) - dt * NewInfections;
    next_X(i_NonSevAcute, :, :, :) = next_X(i_NonSevAcute, :, :, :) + dt * NonsevereAcute;
    next_X(i_SevereAcute, :, :, :) = next_X(i_SevereAcute, :, :, :) + dt * SevereAcute;

    assert(all(all(all(all(next_X>=0)))))
    % Disease Progression
    %% ALPHA-5. 
    %% There are now different progression matrices Transitions.Values_baseline/future (*TREATMENT STRATUM AND AGE-SPECIFIC* - as treatment eligibility is currently age-specific)
    starting_treatment_as_eligible = 0;
    n_becoming_functionally_cured_to_print = 0;
    for tr = 1:length(Transitions.From)
        %%transaction_vals = Transitions.Values{tr};
        %%transaction_vals = transaction_vals(:);
        if(strcmp(scenario_TxEligibility,"Current") || ...
                (strcmp(scenario_TxEligibility,"PoC") && (time<treatment_rate_params.t_treatment_PoC_start)) || ...
                (strcmp(scenario_TxEligibility,"Universal") && (time<treatment_rate_params.t_treatment_universal_start)))
            Current_transition_matrix = Transitions.Values_baseline{tr};
        elseif((strcmp(scenario_TxEligibility,"PoC") && (time>=treatment_rate_params.t_treatment_PoC_start)) || ...
                (strcmp(scenario_TxEligibility,"Universal") && (time>=treatment_rate_params.t_treatment_universal_start)))
           %% "Transitions.Values_future" is the scenario-specific transitions matrix (e.g. for universal Tx, 
            %% all disease compartments have slower progression; for PoC Tx the progression is weighted by test sensitivity)
            Current_transition_matrix = Transitions.Values_future{tr};
        else
            disp("***ERROR: Unknown treatment scenario when assigning Current_transition_matrix. Exiting")
            return
        end
        % else
        %     %% Interpolate - mimics effects of scale-up of treatment
        %     f = (time-treatment_rate_params.t_treatment_scaleup_start) / (treatment_rate_params.t_treatment_scaleup_end - treatment_rate_params.t_treatment_scaleup_start);
        %     assert(f>=0 & f<=1)
        %     Current_transition_matrix = (1-f)*Transitions.Values_baseline{tr} + f*Transitions.Values_future{tr};
        % end
        
        %%assert(all(all(all(Current_transition_matrix>=Transitions.Values_baseline{tr}))))

        % multiply by dt as Transitions.Values are annual rates.
        %% CIASTO - previously moving_btw_states(1, :, :, :) = X(Transitions.From(tr), :, :, :) .* Current_transition_matrix;
        moving_btw_states(1, :, :, :) = next_X(Transitions.From(tr), :, :, :) .* Current_transition_matrix;
        if(RUN_CHECKS==1)
            ab=next_X(Transitions.From(tr), :, :, :);
            ac=dt*moving_btw_states(1, :, :, :);
            assert(all(all(all(all(Current_transition_matrix>=0)))))
            assert(all(all(all(all(next_X>=0)))))
            if(time>2016)
                abb = ab(ab<ac);
                if(~isempty(abb))
                    fprintf("Warning: ABBTime=%6.4f %i %i\n",time,Transitions.From(tr),Transitions.To(tr))
                    [row, col, depth, channel] = ind2sub(size(ab), find(ab<ac,1));
                    fprintf("Indices are nat_hist=%i age=%i sex=%i treat=%i \n",row(1),col(1),depth(1),channel(1))
                    %%disp(abb(1))
                end
            end
            assert(all(all(all(all(next_X(Transitions.From(tr), :, :, :)>=dt*moving_btw_states(1, :, :, :))))))
        end
        
        next_X(Transitions.From(tr), :, :, :) = next_X(Transitions.From(tr), :, :, :) - dt * moving_btw_states(1, :, :, :); % move people out of "from" state
        next_X(Transitions.To(tr), :, :, :)   = next_X(Transitions.To(tr), :, :, :)   + dt * moving_btw_states(1, :, :, :); % move people into "to" state

        %% Check if this is a treatment initiation (only after 2016):
        if(time>=2016)
            if(ismember(Transitions.From(tr),i_treat_inelig_under30) && ismember(Transitions.To(tr), i_treatelig_under30))
                starting_treatment_as_eligible = starting_treatment_as_eligible + ...
                    dt * sum(sum(sum(sum(moving_btw_states(1,1:(i30y-1),:,[i_appropriate_management i_incare_nonadherent])))));
            end
            if(ismember(Transitions.From(tr),i_treat_inelig_30plus) && ismember(Transitions.To(tr), i_treatelig_30plus))
                starting_treatment_as_eligible = starting_treatment_as_eligible +...
                    dt * sum(sum(sum(sum(moving_btw_states(1,i30y:num_age_steps,:,[i_appropriate_management i_incare_nonadherent])))));
            end
        end

        %% Count the number of people moving from functional cure pathway to functional cure - i.e. how many people are cured at this timestep.
        if(Transitions.To(tr)==i_funct_cure)
            if((strcmp(scenario_FunctCure,"BepiLike") && time>=funct_cure_params.T_Bepi_start) || ...
                (strcmp(scenario_FunctCure,"FutureCure") && time>=funct_cure_params.T_future_functcure_start))
                if(strcmp(scenario_FunctCure,"BepiLike"))
                    i_care_temp = i_appropriate_management;
                elseif(strcmp(scenario_FunctCure,"FutureCure"))
                    i_care_temp = [i_appropriate_management i_incare_nonadherent];
                else
                    disp("Unknown functional cure scenario. Exiting")
                    return;
                end
                %% Functional cure only in i_appropriate_management or i_incare_nonadherent (future_funct_cure only) treatment strata.
                n_becoming_functionally_cured_to_print = n_becoming_functionally_cured_to_print ...
                    + dt * sum(sum(sum(sum(moving_btw_states(1,:,:,i_care_temp)))));
                % if(time==round(time) && time>2030 && time<2032)
                %     fprintf("Number becoming functionally cured at t=%6.4f is %6.4f \n",time,n_becoming_functionally_cured_to_print)
                % end
            end
        end

    end % end Disease Progression for loop

    assert(all(all(all(all(next_X>=0)))))

    % Check - TDF treatment is now dealt with separately, so right now this *must* be zero.
    assert(squeeze(sum(sum(sum(sum(X(i_TDFtreat_LEGACY, :, :, 1),1),2),3),4))==0)
    %% When no functional cure available, these must be zero as well:
    if(strcmp(scenario_FunctCure,"No"))
        assert(squeeze(sum(sum(sum(sum(X([i_funct_cure_path i_funct_cure], :, :, 1),1),2),3),4))==0)
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Functional cure start: In scenarios with functional cure, when functional cure is first available,
    %% put a % of functional cure eligibles onto the functional cure pathway
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% BEPI
    %% If we are in a functional cure scenario, and that functional cure has just become available:
    if((strcmp(scenario_FunctCure,"BepiLike") && (time>=funct_cure_params.T_Bepi_start) && (time<(funct_cure_params.T_Bepi_start+dt))) || ...
            (strcmp(scenario_FunctCure,"FutureCure") && (time>=funct_cure_params.T_future_functcure_start) && (time<(funct_cure_params.T_future_functcure_start+dt))))
        immediate_move_to_functional_cure_pathway = zeros(size(X));
        if(strcmp(scenario_FunctCure,"BepiLike"))
            i_cure_elig_temp = i_bepi_eligible_if_already_Tx;  %% Considering those already on TDF Tx, so no need to worry about TDF age eligbility.
            p_cure_temp = funct_cure_params.p_Bepi;
            i_care_temp = i_appropriate_management;
        elseif(strcmp(scenario_FunctCure,"FutureCure"))
            i_cure_elig_temp = i_future_funct_cure_eligible;
            p_cure_temp = funct_cure_params.p_futurefunctcure;
            i_care_temp = [i_appropriate_management i_incare_nonadherent];
        else
            disp("Unknown functional cure scenario. Exiting")
            return;
        end
        immediate_move_to_functional_cure_pathway(i_cure_elig_temp,:,:,i_care_temp) = p_cure_temp ...
            * next_X(i_cure_elig_temp,:,:,i_care_temp);
        %% Move those people from treatment to the cure pathway (note that we don't have to deal with varying treatment eligibility by age
        %% because all these people are already on treatment (so are eligible):
        next_X(i_cure_elig_temp, :, :, i_care_temp) = ...
            next_X(i_cure_elig_temp, :, :, i_care_temp) ...
            - immediate_move_to_functional_cure_pathway(i_cure_elig_temp,:,:,i_care_temp);
        %% By convention, move all the functional cure pathway people into "appropriate management
        next_X(i_funct_cure_path, :, :, i_appropriate_management) = ...
            next_X(i_funct_cure_path, :, :, i_appropriate_management) ...
            + sum(sum(immediate_move_to_functional_cure_pathway(i_cure_elig_temp,:,:,i_care_temp),1),4);
        %%fprintf("Moving n=%6.4f of those already on treatment (elig=%6.4f) onto functional cure pathway at t=%6.4f \n",sum(sum(sum(sum(immediate_move_to_functional_cure_pathway,1),4),2),3),sum(sum(sum(sum(next_X(i_cure_elig_temp,:,:,i_appropriate_management))))),time)
    end
    %% End of block initiating those already on TDF treatment and adherent (so virally suppressed) to functional cure pathway.

    assert(all(all(all(all(next_X>=0)))))

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% ADDITIONAL TESTING (BIRTH COHORT, ANC, COMMUNITY SCREENING)
    %% ALPHA-6 - make this the testing section:
    birth_cohort_testing_start = Global_intervention_time_params(strcmp(Global_intervention_time_params.Parameter,'Dx_T_birthcohort'),:).StartValue;
    birth_cohort_testing_end = Global_intervention_time_params(strcmp(Global_intervention_time_params.Parameter,'Dx_T_birthcohort'),:).EndValue;
   

    %% Check if any additional screening needed:
    if(strcmp(this_scenario.BirthCohortScreen,"Yes"))
        if (time >= birth_cohort_testing_start && time <= birth_cohort_testing_end)
            %%case I_NO_COHORT_TEST
            %%fprintf("Running birth cohort testing and treatment at t=%6.4f",time)
            BirthCohort_extrayears = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'BirthCohort_extrayears'),:).Value;

            BirthCohort_youngest_birth_year = Intervention_data_thiscountry.BirthCohortTest_year_first_BD + BirthCohort_extrayears;
            %%case I_BIRTHCOHORT_SCREENING
            %% Here we set up the number of people to test at each timestep for birth cohort testing:
            if(time == birth_cohort_testing_start)
                % This is the index corresponding to the minumum age.
                % Note that we add 1 as an offset (as age 0 <-> index=1).
                i_cohortage_min = round((birth_cohort_testing_start-BirthCohort_youngest_birth_year)/dt) + 1; 
                i_cohortage_max = num_age_steps; % All individuals born before 1992 (no upper age limit).
                % Check I haven't accidentally made the min age>max age:
                assert(i_cohortage_max>i_cohortage_min)
                %% This is the diagnosis coverage we want to achieve in the birth cohort as a whole:
                birth_cohort_coverage = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'Dx_birthcohort_coverage'),:).Value;
                %% Duration of birth cohort testing intervention (in years - note we multiply ):
                duration_birth_cohort_testing = birth_cohort_testing_end-birth_cohort_testing_start;
                %% Check the duration of testing is OK:
                assert(duration_birth_cohort_testing>0 && duration_birth_cohort_testing<num_years_simul)
                
                %% Note we should use next_X rather than X here:
                
                %% Note - the commented code below can be used if we want to set a treatment coverage target rather than a diagnosis target.
                %% To use - replace N_currentDx_in_birth_cohort with N_current_treatment_in_birth_cohort; with N_treateligible_in_birth_cohort.
                % if(i_cohortage_min<i30y)
                %     N_current_treatment_in_birth_cohort = squeeze(sum(sum(sum(sum(next_X(i_treatelig_under30, i_cohortage_min:(i30y-1), :, [i_appropriate_management i_incare_nonadherent]) ...
                %         + next_X(i_treatelig_30plus, i30y:i_cohortage_max, :, [i_appropriate_management i_incare_nonadherent]))))));
                %     N_treateligible_in_birth_cohort = squeeze(sum(sum(sum(sum(next_X(i_treatelig_under30, i_cohortage_min:(i30y-1), :, :) ...
                %         + next_X(i_treatelig_30plus, i30y:i_cohortage_max, :, :))))));
                % else
                %    %% Only age30+ in cohort, so eligibility is the same for all:
                %     N_current_treatment_in_birth_cohort = squeeze(sum(sum(sum(sum(next_X(i_treatelig_30plus, i_cohortage_min:i_cohortage_max, :, [i_appropriate_management i_incare_nonadherent]))))));
                %      N_treateligible_in_birth_cohort = squeeze(sum(sum(sum(sum(next_X(i_treatelig_30plus, i_cohortage_min:i_cohortage_max, :, :))))));
                % end

                %% Diagnosis if sAG positive chronic infection:
                N_currentDx_in_birth_cohort = squeeze(sum(sum(sum(sum(next_X(i_sAgpos_chronic, i_cohortage_min:i_cohortage_max, :, [i_appropriate_management i_incare_nonadherent i_outofcare]))))));
                N_sAgpos_in_birth_cohort = squeeze(sum(sum(sum(sum(next_X(i_sAgpos_chronic, i_cohortage_min:i_cohortage_max, :, :))))));
                
                assert(N_currentDx_in_birth_cohort>=0)
                assert(N_sAgpos_in_birth_cohort>0)
                assert(N_sAgpos_in_birth_cohort>=N_currentDx_in_birth_cohort)
                
                %% This is the percentage point increase required (among those not currently on treatment) to reach coverage target.
                %% *Note* - if functional cure is also available, some of these newly Dx will end up in functional cure.
                proportion_notcurrentlyDx_toDx = ((N_sAgpos_in_birth_cohort*birth_cohort_coverage) - N_currentDx_in_birth_cohort) / ...
                    (N_sAgpos_in_birth_cohort - N_currentDx_in_birth_cohort);
                if(proportion_notcurrentlyDx_toDx<0)
                    %% No birth cohort testing if Dx too high - e.g. in China
                    proportion_notcurrentlyDx_toDx = 0;
                end
                
                fprintf("Birth cohort: proportion_notcurrentlyDx_toDx = %6.4f, current Dx=%6.4f at t=%6.4f \n",proportion_notcurrentlyDx_toDx, N_currentDx_in_birth_cohort/N_sAgpos_in_birth_cohort, time)
                assert(proportion_notcurrentlyDx_toDx<1)
                %% assert(proportion_notcurrentlyDx_toDx>0) %% This doesn't hold for China
                
                %% Note that "diagnosis" here means either diagnosing undiagnosed, or finding those out of care and potentially supporting them into care (the cascade is leaky so they may still not reenter care).
                %% As for proportion_notcurrentlyDx_toDx, some of these can go to functional cure pathway if available.
                moving_to_diagnosed_by_birthcohort_testing_per_timestep(i_sAgpos_chronic, i_cohortage_min:i_cohortage_max, :, [i_undiagnosed i_outofcare]) ...
                    = dt * proportion_notcurrentlyDx_toDx * next_X(i_sAgpos_chronic, i_cohortage_min:i_cohortage_max, :, [i_undiagnosed i_outofcare])/duration_birth_cohort_testing;
                if(RUN_CHECKS==1)
                    assert(all(all(all(all(moving_to_diagnosed_by_birthcohort_testing_per_timestep>=0)))))
                end
                %disp("Eligible for cohort treatment")
                %disp(squeeze(sum(sum(sum(sum(moving_to_diagnosed_by_birthcohort_testing_per_timestep,1),2),3),4)))
                %disp("At time")
                %disp(time)
            end
            
            %% These are the steps carried out every timestep while the birth cohort testing is happening:

            %% This is the adjustment factor for the age index to account for the time that has passed since the birth cohort started.
            i_birth_cohort_offset = round((time-birth_cohort_testing_start)/dt);
            moving_to_diagnosed_by_birthcohort_testing_this_timestep = zeros(size(X));
            moving_to_diagnosed_by_birthcohort_testing_this_timestep(:, (i_cohortage_min+i_birth_cohort_offset):i_cohortage_max, :, :) ...
                = moving_to_diagnosed_by_birthcohort_testing_per_timestep(:, i_cohortage_min:(i_cohortage_max-i_birth_cohort_offset), :, :);
            %% Set the earlier age group elements to zero if needed:
            if(i_birth_cohort_offset>0)
                moving_to_diagnosed_by_birthcohort_testing_this_timestep(:, i_cohortage_min:(i_cohortage_min+i_birth_cohort_offset-1), :, :) ...
                    = zeros(num_disease_states, i_birth_cohort_offset, num_sexes, num_treat_blocks);
            end
            %% Cap the number of people to move from a given compartment to be at most the number of people in that compartment right now:
            %% CIASTO - removed MAX_COVERAGE_BIRTHCOHORT = 0.9
            if(WARN_NEGATIVE==1)
                temp = next_X-moving_to_diagnosed_by_birthcohort_testing_this_timestep;
                if(min(min(min(min(temp))))<NEGATIVE_TOL)
                    fprintf("Warning: moving_to_diagnosed_by_birthcohort_testing_this_timestep is bigger than next_X at t=%6.4f. The biggest difference is=%6.4f \n",time,min(min(min(min(temp)))))
                end
            end

            moving_to_diagnosed_by_birthcohort_testing_this_timestep(moving_to_diagnosed_by_birthcohort_testing_this_timestep>next_X) = ...
                 next_X(moving_to_diagnosed_by_birthcohort_testing_this_timestep>next_X);


            %% Now deal with functional cure and birth cohort testing:
            if((strcmp(scenario_FunctCure,"BepiLike") && time>=funct_cure_params.T_Bepi_start) || ...
                (strcmp(scenario_FunctCure,"FutureCure") && time>=funct_cure_params.T_future_functcure_start))

                moving_to_functcure_pathway_by_birthcohort_testing_this_dt = zeros(size(X));
                if(strcmp(scenario_FunctCure,"BepiLike"))
                    %% For Bepi we need to take into account TDF eligibility and adherence:
                    moving_to_functcure_pathway_by_birthcohort_testing_this_dt(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-birthcohort_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_birthcohort_testing_this_timestep(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed);
                    moving_to_functcure_pathway_by_birthcohort_testing_this_dt(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-birthcohort_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_birthcohort_testing_this_timestep(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed);
                else
                    %% Unlike the Bepi-like functional cure, we don't need adherence (note also the missing "prop_adhere_treatment" in moving_to_functcure_pathway_by_birthcohort_testing_this_dt).
                    moving_to_functcure_pathway_by_birthcohort_testing_this_dt(i_future_funct_cure_eligible,:,:,i_undiagnosed) = ...
                        funct_cure_params.p_futurefunctcure * (1-birthcohort_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_birthcohort_testing_this_timestep(i_future_funct_cure_eligible,:,:,i_undiagnosed);
                end
                %% Remove people going to functional cure from the other newly diagnosed individuals as they go a separate pathway:
                moving_to_diagnosed_by_birthcohort_testing_this_timestep = moving_to_diagnosed_by_birthcohort_testing_this_timestep...
                    - moving_to_functcure_pathway_by_birthcohort_testing_this_dt;
                
                if(RUN_CHECKS==1)
                    assert(all(all(all(all(moving_to_functcure_pathway_by_birthcohort_testing_this_dt>=0)))))
                    assert(all(all(all(all(moving_to_functcure_pathway_by_birthcohort_testing_this_dt<=next_X)))))
                    assert(all(all(all(all(moving_to_diagnosed_by_birthcohort_testing_this_timestep>=0)))))
                end                    

                %% By convention, move all the functional cure pathway people into "appropriate management
                next_X = next_X - moving_to_functcure_pathway_by_birthcohort_testing_this_dt;
                next_X(i_funct_cure_path, :, :, i_appropriate_management) = ...
                    next_X(i_funct_cure_path, :, :, i_appropriate_management) ...
                    + sum(sum(moving_to_functcure_pathway_by_birthcohort_testing_this_dt,1),4);

                n_funct_cure_pathway_birthcohort = sum(sum(sum(sum(moving_to_functcure_pathway_by_birthcohort_testing_this_dt,1),2),3),4);
                if(time==floor(time) && time<2035)
                    fprintf("Birth cohort funct cure starters =%6.4f at t=%6.4f \n",n_funct_cure_pathway_birthcohort,time)
                end
            else
                n_funct_cure_pathway_birthcohort = 0;
            end
            %% End of functional cure block.


            %% Now move people who were diagnosed (or linked back into care) via birth cohort testing:
            %% This is the number of people who are getting Dx/linked to care (regardless of whether they are undiagnosed or out of care):
            moving_to_Dx_by_birthcohorttest_this_tstep_by_nathist_age_sex = sum(moving_to_diagnosed_by_birthcohort_testing_this_timestep, 4);
            next_X(:, :, :, [i_undiagnosed i_outofcare]) = next_X(:, :, :, [i_undiagnosed i_outofcare]) - moving_to_diagnosed_by_birthcohort_testing_this_timestep(:, :, :, [i_undiagnosed i_outofcare]);
            next_X(:, :, :, i_appropriate_management) = next_X(:, :, :, i_appropriate_management) + prop_adhere_treatment*(1-birthcohort_prop_Dx_outofcare)*moving_to_Dx_by_birthcohorttest_this_tstep_by_nathist_age_sex;
            next_X(:, :, :, i_incare_nonadherent) = next_X(:, :, :, i_incare_nonadherent) + (1-prop_adhere_treatment)*(1-birthcohort_prop_Dx_outofcare)*moving_to_Dx_by_birthcohorttest_this_tstep_by_nathist_age_sex;
            next_X(:, :, :, i_outofcare) = next_X(:, :, :, i_outofcare) + birthcohort_prop_Dx_outofcare*moving_to_Dx_by_birthcohorttest_this_tstep_by_nathist_age_sex;
            
            %% Count the number of tests done. 
            ntests = sum(sum(sum(moving_to_Dx_by_birthcohorttest_this_tstep_by_nathist_age_sex))) + n_funct_cure_pathway_birthcohort;
        end 
    end %% End of birth cohort screening
    if(strcmp(this_scenario.ANCscreen,"Yes"))
        t_ANC = Global_intervention_time_params(strcmp(Global_intervention_time_params.Parameter,'Dx_ANCtesting_T_start'),:).StartValue;
        if (time>=t_ANC)
            %% This is the % of women undergoing ANC testing this timestep in each age group:                

            %% scenario_data_ANCHBVtestingbyage_thiscountry has % of women (by 5 yr age group, 15-49) who would go to ANC and would get a test (using HIV testing as a proxy for HBV).
            %% The denominator is all women. This is outputted every 5 years (the original dataset is 1950-2095 but I cut it to 2025-2100 - alter ANC_testing_analysis.R if extra years needed).
            %% Firstly we need to work out what two timepoints (every 5 yrs) we need to interpolate between:
            
            %% For time after 2095 we use the 2095 value.
            if(time<=2095)
                delta_t = mod(time,5); %% How much time has passed since last multiple of 5 yrs.
                t0 = time - delta_t;
                %%t1 = t0 + 5; %% Next multiple of 5.
                %% columns 3-end have the ANC testing data:
                temp_y0 = table2array(scenario_data_ANCHBVtestingbyage_thiscountry(scenario_data_ANCHBVtestingbyage_thiscountry.Year==t0,3:end));
                temp_y1 = table2array(scenario_data_ANCHBVtestingbyage_thiscountry(scenario_data_ANCHBVtestingbyage_thiscountry.Year==t0,3:end));
                annual_ANC_test_acceptHBVtest_15_49 = temp_y1*delta_t/5.0 + temp_y0*(5-delta_t)/5.0;
            else
                annual_ANC_test_acceptHBVtest_15_49 = table2array(scenario_data_ANCHBVtestingbyage_thiscountry(scenario_data_ANCHBVtestingbyage_thiscountry.Year==2095,3:end));
            end

            assert(length(annual_ANC_test_acceptHBVtest_15_49)==7)
            %%annual_ANC_test_acceptHBVtest_15_49 = [0.02,0.04,0.05,0.05,0.02,0.01,0.005];

            %% Add in the 0-14 and 50+ age groups:
            annual_ANC_test_acceptHBVtest = [0,0,0,annual_ANC_test_acceptHBVtest_15_49,0,0,0,0,0,0,0,0,0,0];
            %% Check that this is 20 (0-99 in 5 year age groups)
            assert(length(annual_ANC_test_acceptHBVtest)==20)

            ANC_testing_by_age = annual_ANC_test_acceptHBVtest(agegroups_5yr);
            %% Percentage of people (by age and sex) getting ANC tested - men + women not going to ANC are zero.
            ANC_testing = zeros(num_disease_states, num_age_steps, num_sexes, num_treat_blocks);
            %% Testing over chronic stages:
            ANC_testing(i_ImmTol, : ,i_female, i_undiagnosed) = ANC_testing_by_age;
            ANC_testing(i_ImmReact,:,i_female,i_undiagnosed) = ANC_testing_by_age;
            ANC_testing(i_AsymptCarr,:,i_female,i_undiagnosed) = ANC_testing_by_age;
            ANC_testing(i_Chronic,:,i_female,i_undiagnosed) = ANC_testing_by_age;
            ANC_testing(i_CompCirr,:,i_female,i_undiagnosed) = ANC_testing_by_age;
            ANC_testing(i_DecompCirr,:,i_female,i_undiagnosed) = ANC_testing_by_age;
            ANC_testing(i_HCC,:,i_female,i_undiagnosed) = ANC_testing_by_age;
            %% Assume ANC testing also reaches those previously diagnosed but out of care:
            ANC_testing(i_ImmTol, : ,i_female, i_outofcare) = ANC_testing_by_age;
            ANC_testing(i_ImmReact,:,i_female,i_outofcare) = ANC_testing_by_age;
            ANC_testing(i_AsymptCarr,:,i_female,i_outofcare) = ANC_testing_by_age;
            ANC_testing(i_Chronic,:,i_female,i_outofcare) = ANC_testing_by_age;
            ANC_testing(i_CompCirr,:,i_female,i_outofcare) = ANC_testing_by_age;
            ANC_testing(i_DecompCirr,:,i_female,i_outofcare) = ANC_testing_by_age;
            ANC_testing(i_HCC,:,i_female,i_outofcare) = ANC_testing_by_age;


            %% Note we should use next_X rather than X here:
            moving_to_diagnosed_by_ANC_testing_this_timestep = dt * ANC_testing .* next_X; 

            if(WARN_NEGATIVE==1)
                temp = next_X-moving_to_diagnosed_by_ANC_testing_this_timestep;
                if(min(min(min(min(temp))))<NEGATIVE_TOL)
                    fprintf("Warning: moving_to_diagnosed_by_ANC_testing_this_timestep is bigger than next_X at t=%6.4f. The biggest difference is=%6.4f \n",time,min(min(min(min(temp)))))
                end
            end


            %% This line caps the number of people moving at this timestep in a given compartment to be at most next_X in that compartment.
            moving_to_diagnosed_by_ANC_testing_this_timestep(moving_to_diagnosed_by_ANC_testing_this_timestep>(MAX_COVERAGE_ANCtesting*next_X)) = ... 
                MAX_COVERAGE_ANCtesting * next_X(moving_to_diagnosed_by_ANC_testing_this_timestep>(MAX_COVERAGE_ANCtesting*next_X));

            if(RUN_CHECKS==1)
                assert(all(all(all(all(moving_to_diagnosed_by_ANC_testing_this_timestep(:,:,i_female,:)>=0)))))
                assert(all(all(all(all(moving_to_diagnosed_by_ANC_testing_this_timestep(:,:,i_male,:)==0)))))
            end


            %% Now deal with functional cure and ANC screening:
            if((strcmp(scenario_FunctCure,"BepiLike") && time>=funct_cure_params.T_Bepi_start) || ...
                (strcmp(scenario_FunctCure,"FutureCure") && time>=funct_cure_params.T_future_functcure_start))

                moving_to_functcure_pathway_by_ANC_testing_this_dt = zeros(size(X));
                if(strcmp(scenario_FunctCure,"BepiLike"))
                    %% For Bepi we need to take into account TDF eligibility and adherence:
                    moving_to_functcure_pathway_by_ANC_testing_this_dt(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-ANCtesting_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_ANC_testing_this_timestep(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed);
                    moving_to_functcure_pathway_by_ANC_testing_this_dt(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-ANCtesting_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_ANC_testing_this_timestep(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed);
                else
                    %% Unlike the Bepi-like functional cure, we don't need adherence (note also the missing "prop_adhere_treatment" in moving_to_functcure_pathway_by_birthcohort_testing_this_dt).
                    moving_to_functcure_pathway_by_ANC_testing_this_dt(i_future_funct_cure_eligible,:,:,i_undiagnosed) = ...
                        funct_cure_params.p_futurefunctcure * (1-ANCtesting_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_ANC_testing_this_timestep(i_future_funct_cure_eligible,:,:,i_undiagnosed);
                end
                %% Remove people going to functional cure from the other newly diagnosed individuals as they go a separate pathway:
                moving_to_diagnosed_by_ANC_testing_this_timestep = moving_to_diagnosed_by_ANC_testing_this_timestep...
                    - moving_to_functcure_pathway_by_ANC_testing_this_dt;

                if(RUN_CHECKS==1)
                    assert(all(all(all(all(moving_to_functcure_pathway_by_ANC_testing_this_dt>=0)))))
                    assert(all(all(all(all(moving_to_functcure_pathway_by_ANC_testing_this_dt<=next_X)))))
                    assert(all(all(all(all(moving_to_diagnosed_by_ANC_testing_this_timestep>=0)))))
                end

                %% By convention, move all the functional cure pathway people into "appropriate management
                next_X = next_X - moving_to_functcure_pathway_by_ANC_testing_this_dt;
                next_X(i_funct_cure_path, :, :, i_appropriate_management) = ...
                    next_X(i_funct_cure_path, :, :, i_appropriate_management) ...
                    + sum(sum(moving_to_functcure_pathway_by_ANC_testing_this_dt,1),4);
                n_funct_cure_pathway_ANC = sum(sum(sum(sum(moving_to_functcure_pathway_by_ANC_testing_this_dt,1),2),3),4);
                if(time==floor(time) && time<2035)
                    fprintf("ANC screening funct cure starters =%6.4f at t=%6.4f \n",n_funct_cure_pathway_ANC,time)
                end
            else
                n_funct_cure_pathway_ANC = 0;
            end
            %% End of ANC screening functional cure block.


            % if(time<2028)
            %     fprintf("Eligible for ANC treatment: %6.4f at time %6.4f\n",sum(sum(sum(sum(moving_to_diagnosed_by_ANC_testing_this_timestep,1),2),3),4), time)
            % end
            %disp("Eligible for ANC treatment")
            %disp(sum(sum(sum(sum(moving_to_diagnosed_by_ANC_testing_per_timestep,1),2),3),4))
            %disp("At time")
            %disp(time)
            %fprintf("Eligible for ANC treatment %d at time %d",sum(sum(sum(sum(moving_to_diagnosed_by_ANC_testing_this_timestep,1),2),3),4),time)

            %% Now move people who were diagnosed (or linked back into care) via ANC testing:
            %% This is the number of people who are getting Dx/linked to care (regardless of whether they are undiagnosed or out of care):
            sum_moving_to_diagnosed_by_ANC_testing_this_timestep = sum(moving_to_diagnosed_by_ANC_testing_this_timestep, 4);
            next_X(:, :, :, [i_undiagnosed i_outofcare]) = next_X(:, :, :, [i_undiagnosed i_outofcare]) - moving_to_diagnosed_by_ANC_testing_this_timestep(:, :, :, [i_undiagnosed i_outofcare]);
            next_X(:, :, :, i_appropriate_management) = next_X(:, :, :, i_appropriate_management) + prop_adhere_treatment*(1-ANCtesting_prop_Dx_outofcare)*sum_moving_to_diagnosed_by_ANC_testing_this_timestep;
            next_X(:, :, :, i_incare_nonadherent) = next_X(:, :, :, i_incare_nonadherent) + (1-prop_adhere_treatment)*(1-ANCtesting_prop_Dx_outofcare)*sum_moving_to_diagnosed_by_ANC_testing_this_timestep;
            %% We allow some people who are "re-diagnosed" (i.e. previously Dx but out-of-care) to be re-tested but end up out of care again.
            %% Also some people previously undiagnosed end up out-of-care.
            next_X(:, :, :, i_outofcare) = next_X(:, :, :, i_outofcare) + ANCtesting_prop_Dx_outofcare*sum_moving_to_diagnosed_by_ANC_testing_this_timestep;
        end
    end %% End of ANC screening
    if(strcmp(this_scenario.CommunityScreen,"Yes") || strcmp(this_scenario.CommunityScreen,"Perfect"))
    %%if (contains(scenario_AddScreenIntervention,"Community screening") || contains(scenario_AddScreenIntervention,"Perfect community screening"))

        %% Load community screening parameters:
        if(strcmp(this_scenario.CommunityScreen,"Yes"))
            community_screening_coverage = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'DX_community_screening_coverage'),:).Value;
        elseif(strcmp(this_scenario.CommunityScreen,"Perfect"))
            community_screening_coverage = 1.0;
        else
            disp("***ERROR - Unknown screening scenario. Exiting")
            return
        end
        community_screening_start = Global_intervention_time_params(strcmp(Global_intervention_time_params.Parameter,'Dx_T_community_screening'),:).StartValue;
        community_screening_end = Global_intervention_time_params(strcmp(Global_intervention_time_params.Parameter,'Dx_T_community_screening'),:).EndValue;
        community_screening_min_age = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'Dx_community_screening_min_age'),:).Value;
        community_screening_max_age = Global_intervention_params(strcmp(Global_intervention_params.Parameter,'Dx_community_screening_max_age'),:).Value;
        i_screeningage_min = round(community_screening_min_age/dt); % Individuals born before 1992
        i_screeningage_max = round(community_screening_max_age/dt); % All individuals born before 1992 (no upper age limit).
        % Check I haven't accidentally made the min age>max age:
        assert(i_screeningage_max>i_screeningage_min)
        assert(i_screeningage_max<=num_age_steps)
        
        if (time>=community_screening_start && time<=community_screening_end)        
            %% At the beginning work out how many people need to move each timestep:
            if(time==community_screening_start)
                duration_community_screening = community_screening_end-community_screening_start;
                %% Check the duration of testing is OK:
                assert(duration_community_screening>0 && community_screening_end<end_year_simul)
                
                %% Use this code if the target for community screening is % on treatment rather than % diagnosed.
                % if(i_screeningage_min<i30y)
                %     N_current_treatment_by_community_screening = squeeze(sum(sum(sum(sum(next_X(i_treatelig_under30, i_screeningage_min:(i30y-1), :, [i_appropriate_management i_incare_nonadherent]) ...
                %         + next_X(i_treatelig_30plus, i30y:i_screeningage_max, :, [i_appropriate_management i_incare_nonadherent]))))));
                %     N_treateligible_by_community_screening = squeeze(sum(sum(sum(sum(next_X(i_treatelig_under30, i_screeningage_min:(i30y-1), :, :) ...
                %         + next_X(i_treatelig_30plus, i30y:i_screeningage_max, :, :))))));
                % else
                %     %% Only age30+ in cohort, so eligibility is the same for all:
                %     N_current_treatment_by_community_screening = squeeze(sum(sum(sum(sum(next_X(i_treatelig_30plus, i_screeningage_min:i_screeningage_max, :, [i_appropriate_management i_incare_nonadherent]))))));
                %     N_treateligible_by_community_screening = squeeze(sum(sum(sum(sum(next_X(i_treatelig_30plus, i_screeningage_min:i_screeningage_max, :, :))))));
                % end

                N_currentDx_in_community_screening = squeeze(sum(sum(sum(sum(next_X(i_sAgpos_chronic, i_screeningage_min:i_screeningage_max, :, [i_appropriate_management i_incare_nonadherent i_outofcare]))))));
                N_sAgpos_in_community_screening = squeeze(sum(sum(sum(sum(next_X(i_sAgpos_chronic, i_screeningage_min:i_screeningage_max, :, :))))));
                
                assert(N_currentDx_in_community_screening>=0)
                assert(N_sAgpos_in_community_screening>0)
                assert(N_sAgpos_in_community_screening>=N_currentDx_in_community_screening)

                %% This is the percentage point increase required (among those not currently diagnosed) to reach coverage target.
                proportion_notcurrentlyDx_toDx = ((N_sAgpos_in_community_screening*community_screening_coverage) - N_currentDx_in_community_screening) / ...
                    (N_sAgpos_in_community_screening - N_currentDx_in_community_screening);
                %% No community screening if Dx too high - e.g. in China
                if(proportion_notcurrentlyDx_toDx<0)
                    %% CIASTO
                    if(WARN_NEGATIVE==1)
                        if(~strcmp(ISO,"CHN"))  %% Exclude countries with existing high Dx (China)
                            fprintf("Warning - community screening proportion_notcurrentlyDx_toDx=%6.4f at t=%6.4f \n",proportion_notcurrentlyDx_toDx,time)
                        end
                    end
                    proportion_notcurrentlyDx_toDx = 0;
                end
                
                %% Note that "diagnosis" here means either diagnosing undiagnosed, or finding those out of care and potentially supporting them into care (the cascade is leaky so they may still not reenter care).
                %% Note we should use next_X rather than X here:
                moving_to_diagnosed_by_community_screening_per_timestep(i_sAgpos_chronic, i_screeningage_min:i_screeningage_max, :, [i_undiagnosed i_outofcare]) ...
                    = dt * proportion_notcurrentlyDx_toDx * next_X(i_sAgpos_chronic, i_screeningage_min:i_screeningage_max, :, [i_undiagnosed i_outofcare])/duration_community_screening;

                if(RUN_CHECKS==1)
                    assert(all(all(all(all(moving_to_diagnosed_by_community_screening_per_timestep>=0)))))
                end
                %disp("Community screening eligibles")
                %disp(squeeze(sum(sum(sum(sum(moving_to_diagnosed_by_community_screening_per_timestep,1),2),3),4)))
                %disp("At time")
                %disp(time)
            end
            
            assert(time<=community_screening_end);
            %% This is the adjustment factor for the age index to account for the time that has passed since the birth cohort started.
            i_community_screening = round((time-community_screening_start)/dt);
            i_max = min((i_screeningage_max+i_community_screening),num_age_steps);
            %% For interventions with no maximum, this ensures we don't exceed the highest index:
            i_trunc = max((i_screeningage_max+i_community_screening-i_max),0);
            
            %% Copy the number of people who need to be screened this timestep (taking into account the fact that they have aged):
            moving_to_diagnosed_by_community_screening_this_timestep = zeros(size(X));
            moving_to_diagnosed_by_community_screening_this_timestep(:, (i_screeningage_min+i_community_screening):i_max, :, :) ...
                = moving_to_diagnosed_by_community_screening_per_timestep(:, i_screeningage_min:(i_screeningage_max-i_trunc), :, :);


            %% Set the earlier age group elements to zero if needed:
            if(i_community_screening>0)
                moving_to_diagnosed_by_community_screening_this_timestep(:, i_screeningage_min:(i_screeningage_min+i_community_screening-1), :, :) ...
                    = zeros(num_disease_states, i_community_screening, num_sexes, num_treat_blocks);
            end

            %% Ensure we never go below 0:
            if(WARN_NEGATIVE==1)
                temp = next_X-moving_to_diagnosed_by_community_screening_this_timestep;
                if(min(min(min(min(temp))))<NEGATIVE_TOL)
                    fprintf("Warning: moving_to_diagnosed_by_community_screening_this_timestep is bigger than next_X at t=%6.4f. The biggest difference is=%6.4f \n",time,min(min(min(min(temp)))))
                end
            end
            %% For any elements of moving_to_diagnosed_by_community_screening_this_timestep which are > than the corresponding element in next_X, set that to be the value in next_X:
            moving_to_diagnosed_by_community_screening_this_timestep(moving_to_diagnosed_by_community_screening_this_timestep>next_X) ...
                = next_X(moving_to_diagnosed_by_community_screening_this_timestep>next_X);
            
            if(RUN_CHECKS==1)
                assert(all(all(all(all(moving_to_diagnosed_by_community_screening_this_timestep>=0)))))
            end

            %% Now deal with functional cure and community screening:
            if(strcmp(scenario_FunctCure,"BepiLike"))
                if(time>funct_cure_params.T_Bepi_start)
                    %% For Bepi we need to take into account TDF eligibility:
                    moving_to_functcure_pathway_by_community_screening_this_dt = zeros(size(X));
                    moving_to_functcure_pathway_by_community_screening_this_dt(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-communityscreening_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_community_screening_this_timestep(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed);
                    moving_to_functcure_pathway_by_community_screening_this_dt(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-communityscreening_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_community_screening_this_timestep(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed);

                    %% Remove people going to functional cure as they go a separate pathway:
                    moving_to_diagnosed_by_community_screening_this_timestep = moving_to_diagnosed_by_community_screening_this_timestep...
                        - moving_to_functcure_pathway_by_community_screening_this_dt;

                    if(RUN_CHECKS==1)
                        assert(all(all(all(all(moving_to_functcure_pathway_by_community_screening_this_dt>=0)))))
                        assert(all(all(all(all(moving_to_functcure_pathway_by_community_screening_this_dt<=next_X)))))
                        assert(all(all(all(all(moving_to_diagnosed_by_community_screening_this_timestep>=0)))))
                    end

                    next_X = next_X - moving_to_functcure_pathway_by_community_screening_this_dt;
                    %% By convention, move all the functional cure pathway people into "appropriate management
                    next_X(i_funct_cure_path, :, :, i_appropriate_management) = ...
                        next_X(i_funct_cure_path, :, :, i_appropriate_management) ...
                        + sum(sum(moving_to_functcure_pathway_by_community_screening_this_dt,1),4);
                    n_funct_cure_pathway_commscreen = sum(sum(sum(sum(moving_to_functcure_pathway_by_community_screening_this_dt,1),2),3),4);
                else
                    n_funct_cure_pathway_commscreen = 0;
                end
            elseif(strcmp(scenario_FunctCure,"FutureCure"))
                if(time>funct_cure_params.T_future_functcure_start)
                    moving_to_functcure_pathway_by_community_screening_this_dt = zeros(size(X));
                    %% Unlike the Bepi-like functional cure, we don't need adherence.
                    moving_to_functcure_pathway_by_community_screening_this_dt(i_future_funct_cure_eligible,:,:,i_undiagnosed) = ...
                        funct_cure_params.p_futurefunctcure * (1-communityscreening_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_community_screening_this_timestep(i_future_funct_cure_eligible,:,:,i_undiagnosed);

                    %% Remove people going to functional cure as they go a separate pathway:
                    moving_to_diagnosed_by_community_screening_this_timestep = moving_to_diagnosed_by_community_screening_this_timestep...
                        - moving_to_functcure_pathway_by_community_screening_this_dt;
                    next_X(i_funct_cure_path, :, :, i_appropriate_management) = next_X(i_funct_cure_path, :, :, i_appropriate_management) ...
                        + sum(sum(moving_to_functcure_pathway_by_community_screening_this_dt,1),4);
                    n_funct_cure_pathway_commscreen = sum(sum(sum(sum(moving_to_functcure_pathway_by_community_screening_this_dt,1),2),3),4);
                else
                    n_funct_cure_pathway_commscreen = 0;
                end
            else
                n_funct_cure_pathway_commscreen = 0;
            end
            %% End of functional cure block.

            
            %% Now move people who were diagnosed (or linked back into care) via community screening:
            %% This is the number of people who are getting Dx/linked to care (regardless of whether they are undiagnosed or out of care):
            moving_to_diagnosed_by_community_screening_this_timestep(moving_to_diagnosed_by_community_screening_this_timestep<0) = 0;
            moving_to_Dx_by_community_screening_this_dt_by_agesexnathist = sum(moving_to_diagnosed_by_community_screening_this_timestep, 4);
            next_X(:, :, :, [i_undiagnosed i_outofcare]) = next_X(:, :, :, [i_undiagnosed i_outofcare]) - moving_to_diagnosed_by_community_screening_this_timestep(:, :, :, [i_undiagnosed i_outofcare]);
            next_X(:, :, :, i_appropriate_management) = next_X(:, :, :, i_appropriate_management) + prop_adhere_treatment*(1-communityscreening_prop_Dx_outofcare)*moving_to_Dx_by_community_screening_this_dt_by_agesexnathist;
            next_X(:, :, :, i_incare_nonadherent) = next_X(:, :, :, i_incare_nonadherent) + (1-prop_adhere_treatment)*(1-communityscreening_prop_Dx_outofcare)*moving_to_Dx_by_community_screening_this_dt_by_agesexnathist;
            next_X(:, :, :, i_outofcare) = next_X(:, :, :, i_outofcare) + communityscreening_prop_Dx_outofcare*moving_to_Dx_by_community_screening_this_dt_by_agesexnathist;

            %%otherwise
            %%    disp("***ERROR: Unknown value for this_scenario.CommunityScreen. Exiting")
            %%    return

        end 
    end %% End of community screening

    %% For any scenario with integrated services:
    if(~strcmp(this_scenario.IntegratedServices,"No"))
        integrated_services_start = Global_intervention_time_params(strcmp(Global_intervention_time_params.Parameter,'Dx_integratedservice_T_start'),:).StartValue;
        if(time>=integrated_services_start)
            %% Load integrated servcies parameters:
            
            %% Annual proportion of the population who access the other service:
            integrated_services_coverage = Intervention_data_thiscountry.Integrated_service_coverage;
            service_to_integrate_to = Intervention_data_thiscountry.Integrated_service_type;
            integrated_services_endscaleup = Global_intervention_time_params(strcmp(Global_intervention_time_params.Parameter,'Dx_integratedservice_T_start'),:).EndValue;
            if(strcmp(service_to_integrate_to,"Hypertension"))
                integrated_services_min_age = 30;
                integrated_services_max_age = 79;
            elseif(strcmp(service_to_integrate_to,"HIV"))
                integrated_services_min_age = 15;
                integrated_services_max_age = 99;
            elseif(strcmp(service_to_integrate_to,"Diabetes"))
                integrated_services_min_age = 30;
                integrated_services_max_age = 99;
            else
                fprintf("***ERROR: Unknown integrated service at t=%6.4f \n",time)
            end

            if(time<integrated_services_endscaleup)
                %% Need to work out how many people Dx, then split by care type.
                Integrated_service_testing_perdt = dt * integrated_services_coverage / (integrated_services_endscaleup - integrated_services_start);
            else
                %% After scale-up the only *new* people accessing integrated services are people who are newly accessing services for the other condition (e.g. people newly diagnosed with hypertension who start going to a hypertension clinic).
                %% We make a simple assumption that the prevalence of attending services for the other condition is constant (and ignore pop growth) so roughly speaking the incidence of people newly accessing services is 1/(age range)
                %% Then multiply by dt to convert from annual to timestep.
                Integrated_service_testing_perdt = dt * integrated_services_coverage / (integrated_services_max_age - integrated_services_min_age);
            end
            
            moving_to_diagnosed_by_integrated_service_testing_this_dt = zeros(size(X));
            %% Testing over chronic stages:
            moving_to_diagnosed_by_integrated_service_testing_this_dt(i_sAgpos_chronic, integrated_services_min_age:integrated_services_max_age, :, [i_undiagnosed i_outofcare]) ...
                    =  Integrated_service_testing_perdt * next_X(i_sAgpos_chronic, integrated_services_min_age:integrated_services_max_age, :, [i_undiagnosed i_outofcare]);
            if(WARN_NEGATIVE==1)
                temp = next_X-moving_to_diagnosed_by_integrated_service_testing_this_dt;
                if(min(min(min(min(temp))))<NEGATIVE_TOL)
                    fprintf("Warning: moving_to_diagnosed_by_integrated_service_testing_this_dt is bigger than next_X at t=%6.4f. The biggest difference is=%6.4f \n",time,min(min(min(min(temp)))))
                end
            end


            %% This line caps the number of people moving at this timestep in a given compartment to be at most next_X in that compartment.
            moving_to_diagnosed_by_integrated_service_testing_this_dt(moving_to_diagnosed_by_integrated_service_testing_this_dt>next_X) = ... 
                next_X(moving_to_diagnosed_by_integrated_service_testing_this_dt>next_X);

            if(RUN_CHECKS==1)
                assert(all(all(all(all(moving_to_diagnosed_by_integrated_service_testing_this_dt(:,:,:,:)>=0)))))
            end

            %% Now deal with functional cure and integrated service testing:
            if((strcmp(scenario_FunctCure,"BepiLike") && time>=funct_cure_params.T_Bepi_start) || ...
                (strcmp(scenario_FunctCure,"FutureCure") && time>=funct_cure_params.T_future_functcure_start))

                moving_to_functcure_pathway_by_integrated_services_this_dt = zeros(size(X));
                if(strcmp(scenario_FunctCure,"BepiLike"))
                    %% For Bepi we need to take into account TDF eligibility and adherence:
                    moving_to_functcure_pathway_by_integrated_services_this_dt(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-IntegratedServices_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_integrated_service_testing_this_dt(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed);
                    moving_to_functcure_pathway_by_integrated_services_this_dt(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment * (1-IntegratedServices_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_integrated_service_testing_this_dt(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed);
                else
                    %% Unlike the Bepi-like functional cure, we don't need adherence (note also the missing "prop_adhere_treatment" in moving_to_functcure_pathway_by_birthcohort_testing_this_dt).
                    moving_to_functcure_pathway_by_integrated_services_this_dt(i_future_funct_cure_eligible,:,:,i_undiagnosed) = ...
                        funct_cure_params.p_futurefunctcure * (1-IntegratedServices_prop_Dx_outofcare) * ...
                        moving_to_diagnosed_by_integrated_service_testing_this_dt(i_future_funct_cure_eligible,:,:,i_undiagnosed);
                end
                %% Remove people going to functional cure from the other newly diagnosed individuals as they go a separate pathway:
                moving_to_diagnosed_by_integrated_service_testing_this_dt = moving_to_diagnosed_by_integrated_service_testing_this_dt ...
                    - moving_to_functcure_pathway_by_integrated_services_this_dt;

                if(RUN_CHECKS==1)
                    assert(all(all(all(all(moving_to_functcure_pathway_by_integrated_services_this_dt>=0)))))
                    assert(all(all(all(all(moving_to_functcure_pathway_by_integrated_services_this_dt<=next_X)))))
                    assert(all(all(all(all(moving_to_diagnosed_by_integrated_service_testing_this_dt>=0)))))
                end

                %% By convention, move all the functional cure pathway people into "appropriate management
                next_X = next_X - moving_to_functcure_pathway_by_integrated_services_this_dt;
                next_X(i_funct_cure_path, :, :, i_appropriate_management) = ...
                    next_X(i_funct_cure_path, :, :, i_appropriate_management) ...
                    + sum(sum(moving_to_functcure_pathway_by_integrated_services_this_dt,1),4);
                n_funct_cure_pathway_integratedtest = sum(sum(sum(sum(moving_to_functcure_pathway_by_integrated_services_this_dt,1),2),3),4);
                if(time==floor(time) && time<2035)
                    fprintf("Integrated test funct cure starters =%6.4f at t=%6.4f \n",n_funct_cure_pathway_integratedtest,time)
                end
            else
                n_funct_cure_pathway_integratedtest = 0;
            end  %% End of integrated services functional cure block.

            % if(time<=CURRENT_TIME)
            %     temp_n_everDx = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management i_incare_nonadherent i_outofcare]),1),2),3),4);
            %     temp_n_incare = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management i_incare_nonadherent]),1),2),3),4);
            %     prop_remain_in_care_integrated_services = temp_n_incare/temp_n_everDx;
            % else
            %     prop_remain_in_care_integrated_services = PROPORTION_REMAIN_IN_CARE_2026;
            % end

            sum_moving_to_diagnosed_by_integratedservice_this_timestep = sum(moving_to_diagnosed_by_integrated_service_testing_this_dt, 4);
            next_X(:, :, :, [i_undiagnosed i_outofcare]) = next_X(:, :, :, [i_undiagnosed i_outofcare]) - moving_to_diagnosed_by_integrated_service_testing_this_dt(:, :, :, [i_undiagnosed i_outofcare]);
            next_X(:, :, :, i_appropriate_management) = next_X(:, :, :, i_appropriate_management) + prop_adhere_treatment*(1-IntegratedServices_prop_Dx_outofcare)*sum_moving_to_diagnosed_by_integratedservice_this_timestep;
            next_X(:, :, :, i_incare_nonadherent) = next_X(:, :, :, i_incare_nonadherent) + (1-prop_adhere_treatment)*(1-IntegratedServices_prop_Dx_outofcare)*sum_moving_to_diagnosed_by_integratedservice_this_timestep;

        end 

    end %% End of integrated services

    assert(all(all(all(all(next_X>=0)))))

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% DIAGNOSIS/TREATMENT:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% if (time >= treat_start_year && scenario_Treatment>0)
    if (time>=treat_start_year)
        % 2016 must be the first year with nonzero treatment  
        % therefore start treating from (2016-dt) onwards since prevalence is recorded at the top of the loop        
        %%if ~initiated_treatment
        if(time==treat_start_year) %% treat_start_year=2016-dt
            %% Count up the number of people on treatment in 2016 and check this is zero:
            check_num_in_treatment = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, [i_appropriate_management i_incare_nonadherent]),1),2),3),4) + ...
                                    sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, [i_appropriate_management i_incare_nonadherent]),1),2),3),4);
            assert(check_num_in_treatment==0) % no one is in treatment

            %% Now we move the number of people on treatment (using the MJdV 2016 data on treatment) and diagnosed (using Polaris 2016 data):

            % %% Number of chronic sAg+ (this is the denominator for diagnosis). 
            % n_sAgpos_chronic_2016 = sum(sum(sum(sum(X(i_sAgpos_chronic, :, :, :),1),2),3),4); 
            % %% Number who are Dx by 2016 (includes both those Tx and not Tx - later on we have to remove those Tx)
            % n_diagnosed_by_2016 = treatment_rate_params.Dx_coverage_2016 * n_sAgpos_chronic_2016;

            %% If data says treatment coverage is >0 in 2016, work out how many people need to be on treatment (and transfer them).
            %% Note that the denom for treatment_rate_params.Tx_coverage_2016 is all sAgpos (including acute!):
            %% in the MJdV code the line is prev_pop = sum(sum(sum(sum(X([2:8 10 12:15], :, :, :),1),2),3),4); - so includes TDF treatment (10) and acute (14:15)
            %% (note - I renamed prev_pop -> n_sAgpos_2016)
            if(treatment_rate_params.Tx_coverage_2016>0)  %% We only need to do this if there is treatment in 2016.
                %% Whole pop of sAg+ (including those not on treatment/never diagnosed) - this is the denominator for the pre-2016 Tx coverage data we use:
                %% Note that later on we rescale the coverage to be "of those eligible".
                n_sAgpos_2016 = sum(sum(sum(sum(next_X(i_sAgpos, :, :, :),1),2),3),4);
                %% Note - n_sAgpos_2016 is whole pop, so that treatment_rate_params.Tx_coverage_2016 is coverage in the whole population of sAg+.
                n_initialised_Tx_by_2016 = treatment_rate_params.Tx_coverage_2016 * n_sAgpos_2016;
                
                %% TX_eligible_pop_2016 is undiagnosed (in 2016 this should be everyone as we haven't modelled testing pre-2016):
                TX_eligible_pop_2016 = squeeze(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed),1),2),3)) + ...
                    squeeze(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed),1),2),3));
                assert(n_initialised_Tx_by_2016<=TX_eligible_pop_2016)

                %% Convert treatment_rate_params.Tx_coverage_2016 to be prop_eligible_treatedby2016, the the proportion of eligibles who are on Tx in 2016:
                %% - in other words we use the denominator TX_eligible_pop_2016 rather than all sAg+:
                %  (note we ignore the complications around slightly different eligibility in 2016):
                if(TX_eligible_pop_2016>0)
                    prop_eligible_treatedby2016 = n_initialised_Tx_by_2016 / TX_eligible_pop_2016;
                else
                    fprintf("Warning - no Tx-eligible in 2016 = %6.4f \n",TX_eligible_pop_2016)
                    prop_eligible_treatedby2016 = 0;
                end

            else 
                n_initialised_Tx_by_2016 = 0;
                prop_eligible_treatedby2016 = 0;
            end
            %%assert(treatment_rate_params.Dx_coverage_2016>prop_eligible_treatedby2016)


            %% Number of people who get moved to diagnosis/treatment when treatment first starts (in 2016) to match data on coverage at that time:
            n_to_move_diagnosis_2016 = zeros(size(X));  %% Includes both those who are/are not on Tx
            n_to_move_treatment_2016 = zeros(size(X));
            n_Txeligible_dropout_2016 = zeros(size(X));

            %%fprintf("Dx_coverage_2016=%6.4f Tx_coverage_2016=%6.4f \n",treatment_rate_params.Dx_coverage_2016,treatment_rate_params.Tx_coverage_2016)
            %% Calculate the number of people to move to diagnosis:
            n_to_move_diagnosis_2016(i_sAgpos_chronic, :, :, i_undiagnosed) = ...
                treatment_rate_params.Dx_coverage_2016 * next_X(i_sAgpos_chronic, :, :, i_undiagnosed);
            %% Now calculate the number of people to move to treatment:
            n_to_move_treatment_2016(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                prop_eligible_treatedby2016 *next_X(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed);
            n_to_move_treatment_2016(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                prop_eligible_treatedby2016 * next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed);

            %% Ensure that everyone who is being moved to treatment is also diagnosed (there is a mis-match between the 2016 treatment and diagnosis data that means sometimes Dx coverage=0 but some people are on Tx)
            temp = sum(sum(sum(sum(n_to_move_treatment_2016(n_to_move_diagnosis_2016<n_to_move_treatment_2016)))));
            if(temp<0)
                fprintf("Addressing Dx/Tx mismatch in 2016 = %6.4f \n",temp)
            end
            assert(max(max(max(max(abs(next_X(:,:,:,[i_appropriate_management i_incare_nonadherent i_outofcare]))))))==0)

            n_to_move_diagnosis_2016(n_to_move_diagnosis_2016<n_to_move_treatment_2016) = n_to_move_treatment_2016(n_to_move_diagnosis_2016<n_to_move_treatment_2016);
            %% Now calculate the number of people diagnosed 
            n_to_move_diagnosis_butnotTx_2016 = n_to_move_diagnosis_2016 - n_to_move_treatment_2016;
            
            %% Split off the people who are diagnosed but not going onto Tx into those who are ineligible (they stay in n_to_move_diagnosis_butnotTx_2016) and those who are eligible (since they are not on Tx, they must drop out)
            n_Txeligible_dropout_2016(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed) = n_to_move_diagnosis_butnotTx_2016(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed);
            n_Txeligible_dropout_2016(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed) = n_to_move_diagnosis_butnotTx_2016(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed);

            n_to_move_diagnosis_butnotTx_2016(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed) = 0;
            n_to_move_diagnosis_butnotTx_2016(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed) = 0;

            %% Check that this is never negative:
            assert(all(all(all(all(n_to_move_diagnosis_butnotTx_2016>=0)))))

            %% We need to have a number for the % of people who remain in care (versus leave care) - for those who aren't treatment-eligible.
            %% We approximate this as the fraction of those diagnosed who are treatment-eligible who start treatment (so remain in care)
            %% **THIS IS THE SAME APPROACH AS WE USE POST-2016**
            %% Firstly store the number of people who are treatment-eligible who get diagnosed in 2016:
            n_treatelig_whoarediagnosed_2016 = sum(sum(sum(sum(n_to_move_diagnosis_2016(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed)))))...
                + sum(sum(sum(n_to_move_diagnosis_2016(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed))));
            
            if(n_treatelig_whoarediagnosed_2016>0)
                prop_remain_in_care_2016 = n_initialised_Tx_by_2016/n_treatelig_whoarediagnosed_2016;
            else
                prop_remain_in_care_2016 = 0;
            end
            
            %% Run checks:
            if(abs(prop_remain_in_care_2016-1.0)<TOL)
                prop_remain_in_care_2016 = 1.0;
            end
            assert(prop_remain_in_care_2016>=0 & prop_remain_in_care_2016<=1)

            %%assert(all(all(all(all(next_X(:,:,:,[i_appropriate_management i_incare_nonadherent i_outofcare])==0)))))


            if(RUN_CHECKS==1)
                temp = next_X(:, :, :, i_undiagnosed) - n_to_move_diagnosis_2016(:, :, :, i_undiagnosed);
                assert(all(all(all(all(temp>=0)))))
            end

            %%fprintf("Check2B - prop_remain_in_care_2016=%6.4f prop_adhere_treatment=%6.4f \n",prop_remain_in_care_2016,prop_adhere_treatment)

            %% Note - we do *not* multiply n_to_move_diagnosis_2016 by dt here (because this is a single-timestep shift to make the 2016 model coverage match data)
            next_X(:, :, :, i_undiagnosed)         = next_X(:, :, :, i_undiagnosed)...
                - n_to_move_diagnosis_2016(:, :, :, i_undiagnosed);
            next_X(:,:,:,i_appropriate_management) = next_X(:,:,:,i_appropriate_management) ...
                + prop_remain_in_care_2016 * prop_adhere_treatment * n_to_move_diagnosis_butnotTx_2016(:,:,:,i_undiagnosed) ...
                + prop_adhere_treatment * n_to_move_treatment_2016(:, :, :, i_undiagnosed);
            next_X(:,:,:,i_incare_nonadherent)     = next_X(:,:,:,i_incare_nonadherent) ...
                + prop_remain_in_care_2016 * (1-prop_adhere_treatment) * n_to_move_diagnosis_butnotTx_2016(:,:,:,i_undiagnosed) ...
                + (1-prop_adhere_treatment) * n_to_move_treatment_2016(:, :, :, i_undiagnosed);
            next_X(:,:,:,i_outofcare)              = next_X(:,:,:,i_outofcare) ...
                + (1-prop_remain_in_care_2016) * n_to_move_diagnosis_butnotTx_2016(:,:,:,i_undiagnosed) ...
                + n_Txeligible_dropout_2016(:,:,:,i_undiagnosed);

            % %% Remove people from undiagnosed to either appropriate_management (adheres to treatment) or incare_noadherent (doesn't adhere)
            % next_X(:,:,:,i_undiagnosed) = next_X(:,:,:,i_undiagnosed) - n_to_move_treatment_2016(:,:,:,i_undiagnosed);
            % next_X(:,:,:,i_appropriate_management) = next_X(:,:,:,i_appropriate_management) + prop_adhere_treatment*n_to_move_treatment_2016(:,:,:,i_undiagnosed);
            % next_X(:,:,:,i_incare_nonadherent)     = next_X(:,:,:,i_incare_nonadherent) + (1-prop_adhere_treatment)*n_to_move_treatment_2016(:,:,:,i_undiagnosed);

            %% This represents the number of people starting treatment at this timestep (as noone is on treatment in the model before 2016).
            num_on_Tx_adh_2016 = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), : , i_appropriate_management),1),2),3),4) ...
                + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_appropriate_management),1),2),3),4);
            num_on_Tx_nonadh_2016 = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), : , i_incare_nonadherent),1),2),3),4) ...
                + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_incare_nonadherent),1),2),3),4);
            %% Note - we check below to make sure nobody is in functional cure stages.
            number_starting_treatment_to_print = num_on_Tx_adh_2016 + num_on_Tx_nonadh_2016;
            
            
            number_on_Tx_adherent_to_print = num_on_Tx_adh_2016;
            number_on_Tx_nonadherent_to_print = num_on_Tx_nonadh_2016;
            number_Tx_eligible_to_print = number_on_Tx_adherent_to_print + number_on_Tx_nonadherent_to_print ...
                + sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), : , i_undiagnosed),1),2),3),4) ...
                + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed),1),2),3),4) ...
                + sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), : , i_outofcare),1),2),3),4) ...
                + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_outofcare),1),2),3),4);

            % treatment coverage amongst treatment-eligible people will be greater than treatment coverage amongst HBsAg+ people, except if treatment coverage is 0

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% Checks on 2016 data:
            assert(all(all(all(all(next_X>=0)))))

            %% Check nobody is in functional cure (which is impossible in 2016 as no functional cure then):
            assert(sum(sum(sum(sum(next_X([i_funct_cure_path i_funct_cure], :, :, i_appropriate_management),1),2),3),4)==0)

            %% This is the number of people who are in the "treatment eligible" who *shouldn't be on Tx
            temp = sum(sum(sum(sum(n_to_move_diagnosis_butnotTx_2016(i_treatelig_under30, 1:(i30y-1), : , i_appropriate_management),1),2),3),4) ...
                + sum(sum(sum(sum(n_to_move_diagnosis_butnotTx_2016(i_treatelig_30plus, i30y:num_age_steps, :, i_appropriate_management),1),2),3),4) ...
                + sum(sum(sum(sum(n_to_move_diagnosis_butnotTx_2016(i_treatelig_under30, 1:(i30y-1), : , i_incare_nonadherent),1),2),3),4) ...
                + sum(sum(sum(sum(n_to_move_diagnosis_butnotTx_2016(i_treatelig_30plus, i30y:num_age_steps, :, i_incare_nonadherent),1),2),3),4);
            assert(temp==0)

            %% This is (almost) the same formula as TX_eligible_pop_2016, but with next_X updated (to the end of the timestep) - and summing over all 
            temp_TX_eligible_pop_2016 = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, :))))) + ...
                    sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, :)))));
            temp_sAgpos_chronic_pop_2016 = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, :)))));
            temp_sAgpos_pop_2016 = sum(sum(sum(sum(next_X(i_sAgpos, :, :, :)))));
            prop_eligible_on_Tx_CHECK = number_starting_treatment_to_print/temp_TX_eligible_pop_2016;
            prop_sAgpos_on_Tx_CHECK = number_starting_treatment_to_print/temp_sAgpos_pop_2016;
            %%n_incare2016_CHECK = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management i_incare_nonadherent]),1),2),3),4);
            n_everDx2016_CHECK = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management i_incare_nonadherent i_outofcare]),1),2),3),4);
            %% I have checked that prop_remain_in_careB is equal to n_incare2016_CHECK/n_everDx2016_CHECK.
            %% To print:  prop_remain_in_care_2016, Dx, Tx:
            if(scenario_num==1)
                fprintf("CHECKS2016: care=%6.4f vs target=%6.4f; Tx (of elig)=%6.4f vs target=%6.4f; Tx (of sAg+)=%6.4f vs target=%6.4f prop_in_care=%6.4f \n",n_everDx2016_CHECK/temp_sAgpos_chronic_pop_2016, ...
                    treatment_rate_params.Dx_coverage_2016, prop_eligible_on_Tx_CHECK, prop_eligible_treatedby2016, prop_sAgpos_on_Tx_CHECK, treatment_rate_params.Tx_coverage_2016, prop_remain_in_care_2016)
            end
            %% Breaks for country 70, 72 in scenario 1 run 1!
            assert(prop_sAgpos_on_Tx_CHECK >= 0.99 * treatment_rate_params.Tx_coverage_2016)
            assert(prop_sAgpos_on_Tx_CHECK <= 1.01 * treatment_rate_params.Tx_coverage_2016)
         



            % TX_eligible_pop_2016_CHECK = squeeze(sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, :),1),2),3),4)) + ...
            %                     squeeze(sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, :),1),2),3),4)); 
            % Sagpos_check = sum(sum(sum(sum(next_X(i_sAgpos, :, :, :),1),2),3),4);
            % fprintf("In 2016, number_starting_treatment_to_print=%6.4f TX_eligible_pop_2016_CHECK=%6.4f p=%6.4f data=%6.4f \n",...
            %     number_starting_treatment_to_print,TX_eligible_pop_2016_CHECK,...
            %     number_starting_treatment_to_print/Sagpos_check,treatment_rate_params.Tx_coverage_2016)


            initiated_treatment = true;
            %% End of block initialising treatment in 2016
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        else
            %% Treatment from 2016.0: (i.e. once initiated)
            assert(initiated_treatment) % ensure that, each time this code is encountered, treatment has already been initiated

            %% Total chronic HBV (denominator for Dx)
            n_chronic = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, :),1),2),3),4);
            %% Total diagnosed (denominator for TxifDx):
            n_diagnosed = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management, i_incare_nonadherent, i_outofcare])))));
            %% n_diagnosed = n_chronic - n_undiagnosed; %% Note - I tried comparing this with the calculation for n_diagnosed below, and they were different by 1e-11 - presumably numerical error.
            
            % if(time>2015 && scenario_Treatment==I_TREAT.IFscreening)
            %     fprintf("time=%6.4f n_diagnosed=%6.4f n_chronic=%6.4f \n",time,n_diagnosed,n_chronic)
            % end
            assert(n_chronic>0 & n_diagnosed>=0)            
            Dx_coverage_now = n_diagnosed/n_chronic;
            assert((Dx_coverage_now<1.0 && Dx_coverage_now>=0))

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            
            %% The assert below isn't essential - the subsequent if statement can be fixed by recoding - but I'm too lazy to deal with the case where it isn't true (and that shouldn't happen)
            assert(treatment_rate_params.t_default_Dx_Tx_scaleup_start>=treatment_rate_params.t_current_treat_data)
            
            if (time<=treatment_rate_params.t_default_Dx_Tx_scaleup_start)
                %% Because treat_start_year=(2016-dt) we adjust here by adding back the dt:
                increase_Dx_since_2016 = treatment_rate_params.Dx_coverage_current - treatment_rate_params.Dx_coverage_2016;
                
                target_Dx_coverage_now = treatment_rate_params.Dx_coverage_2016 ...
                    +  increase_Dx_since_2016 * (time - (treat_start_year+dt))/(treatment_rate_params.t_default_Dx_Tx_scaleup_start - (treat_start_year+dt)); 
                %% The increase in diagnosis is the difference between the target and actual Dx coverage.
                %% Ensure it is never negative:
                increment_Dx_coverage_this_dt = dt * max(target_Dx_coverage_now - Dx_coverage_now, 0);
                if(PRINT_VERBOSE==1)
                    fprintf("AC: t=%6.4f Dx_coverage_now=%6.4f target_Dx_coverage_now=%6.4f increment_Dx_coverage_this_dt=%6.4f \n",...
                        time,Dx_coverage_now,target_Dx_coverage_now,increment_Dx_coverage_this_dt);
                end
                %% PRZESZLOSC: annual_increase_Dx = treatment_rate_params.annual_increase_Dx_past;
            else
                %% Cap diagnosis at 90%
                if(Dx_coverage_now<MAX_COVERAGE_diagnosis)
                    %% Diagnosis rate is same as future Dx rate for simplicity:
                    increment_Dx_coverage_this_dt = dt * treatment_rate_params.annual_increase_Dx_future;
                else
                    if(WARN_NEGATIVE==1)
                        if(ALREADY_WARNED_DxCov_above_ceiling==0)
                            fprintf("***Warning - diagnosis coverage = %6.4f above ceiling at t=%6.4f \n",Dx_coverage_now,time)
                        end
                        ALREADY_WARNED_DxCov_above_ceiling=1;
                    end
                    increment_Dx_coverage_this_dt = 0;
                end
                %% PRZESZLOSC: annual_increase_Dx = treatment_rate_params.annual_increase_Dx_past + (treatment_rate_params.annual_increase_Dx_future - treatment_rate_params.annual_increase_Dx_past) * temp_tscale;
            end
            assert(increment_Dx_coverage_this_dt>=0 & increment_Dx_coverage_this_dt<1)
                        
            %% This is the number of people who aren't on treatment but are eligible (so the pool of people we could move onto treatment).
            %% Note - moving these people onto treatment is a mix of people getting diagnosed and treated immediately (as eligible) and people out of care getting linked back into care and starting Tx.
            n_eligible_notonTx = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, [i_undiagnosed, i_outofcare]),1),2),3),4) ...
                + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, [i_undiagnosed, i_outofcare]),1),2),3),4);
            
            assert(n_eligible_notonTx>=0)
            %% PRZESZLOSC: n_to_diagnose_thisyear = n_chronic*annual_increase_Dx;  %% This one needed to be multiplied by dt later on. 

            %% This is the total number of people to diagnose in this timestep (including those starting treatment directly, plus those going on the functional cure pathway after diagnosis)
            %% We then use this to calculate prop_undiagnosed_to_diagnose_thisdt - the proportion of *undiagnosed* to diagnose, and hence to 
            %% get n_move_to_diagnosed() - the array of people moving to diagnosed stages.
            %% We eventually split those n_move_to_diagnosed into different treatment strata (appropriate care, nonadherent, out of care, plus also functional cure pathway)
            n_to_diagnose_thisdt = n_chronic*increment_Dx_coverage_this_dt;

            n_undiagnosed = squeeze(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, i_undiagnosed),1),2),3));
            if(n_undiagnosed>0)
                prop_undiagnosed_to_diagnose_thisdt = n_to_diagnose_thisdt/n_undiagnosed;
                %%fprintf("prop_undiagnosed_to_diagnose_thisdt=%6.4f \n",prop_undiagnosed_to_diagnose_thisdt)
                if(prop_undiagnosed_to_diagnose_thisdt>1)
                    %% Cap diagnosis at 1;
                    prop_undiagnosed_to_diagnose_thisdt = 1;
                elseif(prop_undiagnosed_to_diagnose_thisdt<0)
                    fprintf("***ERROR: prop_undiagnosed_to_diagnose_thisdt=%6.4f is less than zero at t=%6.4f. Exiting \n",prop_undiagnosed_to_diagnose_thisdt,time)
                    return
                end
            else
                %% Hopefully this will never happen - if the warning appears, check what is causing this.
                fprintf("***Warning: Nobody left to diagnose! t=%6.4f \n",time)
                prop_undiagnosed_to_diagnose_thisdt = 0;
            end

            %% ***These are the total number of people to diagnose (including those that move directly to treatment/functional cure pathway following Dx) (both strat by age, sex, disease stage)***
            %% Note: We still need to divide them into who will remain in care/out of care, in appropriate care/nonadherent care.
            n_move_to_diagnosed(i_sAgpos_chronic, :, :, i_undiagnosed) = prop_undiagnosed_to_diagnose_thisdt * next_X(i_sAgpos_chronic, :, :, i_undiagnosed);


            %% This is the number of people who are diagnosed and (more or less) immediately start treatment.
            %% We have to remove those who were already in care and started treatment.
            
            %% PRZESZLOSC: Note that starting_treatment_as_eligible is in this timestep (hence divide by dt here), while annual_increase_TxifDx is an annual rate. We convert n_to_start_treatment_directly_thisyear to be per timestep later.
            %% PRZESZLOSC: n_to_start_treatment_directly_thisyear = n_diagnosed*annual_increase_TxifDx - (starting_treatment_as_eligible/dt);


            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% Now look at the number of people who will start treatment this timestep. This depends on the treatment eligibility scenario (and time):
            %% First current treatment eligibility scenario:
            if(strcmp(scenario_TxEligibility,"Current") || ...
                (strcmp(scenario_TxEligibility,"PoC") && (time<treatment_rate_params.t_treatment_PoC_start)) || ...
                (strcmp(scenario_TxEligibility,"Universal") && (time<treatment_rate_params.t_treatment_universal_start)))
                %% In "Current treatment" we have a fixed rate of Tx initiation among those newly diagnosed (we deal with Tx initiates among those in care who become eligible separately):
                if (time<=treatment_rate_params.t_default_Dx_Tx_scaleup_start)
                    increment_TxifDx_coverage_this_dt = dt * treatment_rate_params.annual_increase_TxifDx_past;
                    %% PRZESZLOSC: annual_increase_TxifDx = treatment_rate_params.annual_increase_TxifDx_past;
                elseif (time>=treatment_rate_params.t_default_Dx_Tx_scaleup_end)
                    increment_TxifDx_coverage_this_dt = dt * treatment_rate_params.annual_increase_TxifDx_future;
                    %% PRZESZLOSC: annual_increase_TxifDx = treatment_rate_params.annual_increase_TxifDx_future;
                else
                    temp_tscale = (time-treatment_rate_params.t_default_Dx_Tx_scaleup_start)/(treatment_rate_params.t_default_Dx_Tx_scaleup_end - treatment_rate_params.t_default_Dx_Tx_scaleup_start);
                    increment_TxifDx_coverage_this_dt = dt * (treatment_rate_params.annual_increase_TxifDx_past ...
                        + (treatment_rate_params.annual_increase_TxifDx_future - treatment_rate_params.annual_increase_TxifDx_past) ...
                        * temp_tscale);
                    %% PRZESZLOSC: annual_increase_TxifDx = treatment_rate_params.annual_increase_TxifDx_past + (treatment_rate_params.annual_increase_TxifDx_future - treatment_rate_params.annual_increase_TxifDx_past) * temp_tscale;
                end
                assert(increment_TxifDx_coverage_this_dt>=0 && increment_TxifDx_coverage_this_dt<1)

                %% This is the overall number who are diagnosed and start treatment immediately as they are eligible at diagnosis (in reality there will be a short delay which we ignore here):
                %% We then split it into n_move_to_treatment() later on which is this stratified (assuming it is not >90% 
                %%n_to_start_treatment_directly_thisdt = n_diagnosed*increment_TxifDx_coverage_this_dt - starting_treatment_as_eligible;
                n_to_start_treatment_directly_thisdt = n_diagnosed*increment_TxifDx_coverage_this_dt;
                %% SENSITIVITY/SPECIFICITY: n_to_start_treatment_directly_thisdt is the number of chronics to start Tx this timestep - if sens/spec<1 (ie PoC test), this includes some people who would be ineligble under gold standard testing
                assert(n_to_start_treatment_directly_thisdt>=0)

                if(n_to_start_treatment_directly_thisdt>0)
                    %% p_test is the probability that someone who would test positive gets tested (though this channel).
                    %% When specificity=sensitivity=100%:
                    p_test = n_to_start_treatment_directly_thisdt/n_eligible_notonTx;
                    if(PRINT_VERBOSE==1)
                        fprintf("p_test=%6.4f at time=%6.4f \n",p_test,time)
                    end
                    assert(p_test>=0)
                    if(p_test>1)
                        fprintf("Warning - diagnosis testing rate = %6.4f at t=%6.4f. Capping at 90% \n",p_test,time)
                        p_test = 0.9;   %% Cap diagnosis at 0.9;
                    end
                else
                    %% This always occurs for SQ scenario (as the number starting treatment is set to zero), but print warning if it happens at other times:
                    %%if(~scenario_Treatment==I_TREAT.SQ)
                    if(~strcmp(scenario_TxType,"SQ") & increment_TxifDx_coverage_this_dt>0)
                        if(ALREADY_WARNED_nobody_left_to_treat==0)
                            fprintf("***Warning: Nobody left to treat at t=%6.4f! %6.4f %6.4f \n", time,increment_TxifDx_coverage_this_dt,n_diagnosed)
                            ALREADY_WARNED_nobody_left_to_treat=1;
                        end
                        
                    end
                    p_test = 0;
                end

                %% n_move_to_treatment is the number going to treatment (or functional cure pathway if available) - adherence is sorted later
                n_move_to_treatment(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                    p_test * next_X(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed);
                n_move_to_treatment(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                    p_test * next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed);
    
   
                %% We need to have a number for the % of people who remain in care (versus leave care) - for those who aren't treatment-eligible.
                %% We assume that this is the proportion of people ever Dx (maybe from 2016?) who remain in care.
                n_everDx = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management i_incare_nonadherent i_outofcare]),1),2),3),4);
                if(n_everDx>0)
                    if(time<=CURRENT_TIME)
                        n_incare = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management i_incare_nonadherent]),1),2),3),4);
                        prop_remain_in_care = n_incare/n_everDx;
                        if(time==CURRENT_TIME)
                            PROPORTION_REMAIN_IN_CARE_2026 = prop_remain_in_care;
                            if(scenario_num==1)
                                fprintf("PROPORTION_REMAIN_IN_CARE_2026=%6.4f \n",PROPORTION_REMAIN_IN_CARE_2026)
                            end
                        end
                    else
                        prop_remain_in_care = PROPORTION_REMAIN_IN_CARE_2026;
                    end
                    %%prop_remain_in_care = prop_remain_in_care_2016;
                    if(PRINT_VERBOSE==1)
                        fprintf("**At t=%6.4f prop_remain_in_care = %6.4f \n",time,prop_remain_in_care)
                    end
                    assert(prop_remain_in_care>=0 & prop_remain_in_care<=1)
                else
                    fprintf("***Warning: nobody diagnosed at t=%6.4f \n", time)
                    prop_remain_in_care = 0;
                end

                %% Previously I used (# of those diagnosed in this timestep who started Tx) / (# of people who were diagnosed in this timestep). But that is (a) volitile and (b) makes strong assumptions.
                % n_treatelig_whoarediagnosed = sum(sum(sum(sum(n_move_to_diagnosed(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed))))) ...
                %     + sum(sum(sum(n_move_to_diagnosed(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed))));
                % if(n_treatelig_whoarediagnosed>0)
                %     prop_remain_in_care = n_starttreat_whoarediagnosed/n_treatelig_whoarediagnosed;
                %% This is the number of people who get diagnosed this timestep who start treatment:

                %%n_starttreat_whoarediagnosed = sum(sum(sum(sum(n_move_to_treatment(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed))))) ...
                %%    + sum(sum(sum(sum(n_move_to_treatment(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed)))));
                % if(n_treatelig_whoarediagnosed>0)
                %     prop_remain_in_care = n_starttreat_whoarediagnosed/n_treatelig_whoarediagnosed;
                %     prop_remain_in_care = 0.1;
                %     %%fprintf("prop_remain_in_care=%6.4f n_starttreat_whoarediagnosed=%6.4f n_treatelig_whoarediagnosed=%6.4f\n",prop_remain_in_care,n_starttreat_whoarediagnosed,n_treatelig_whoarediagnosed)
                %     assert(prop_remain_in_care>=0 & prop_remain_in_care<=1)
                % else
                %     prop_remain_in_care = 0;
                % end
            %% PoC test is available - improved linkage to (immediate) treatment
            elseif(strcmp(scenario_TxEligibility,"PoC") && (time>=treatment_rate_params.t_treatment_PoC_start))

                %% This determines what % of n_move_to_diagnosed (after removing those going to treatment/functional cure pathway) remain in care if not eligible for treatment yet.
                prop_remain_in_care = treatment_rate_params.Dx_remain_in_care_PoCeligibility;

                %% n_move_to_treatment is the number going to treatment (or functional cure pathway if available) - adherence is sorted later
                n_move_to_treatment(:, :, :, :) = 0; %% Set everything to zero
                %% True eligible who receive a positive eligibility result:
                n_move_to_treatment(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                    treatment_rate_params.treat_elig_sensitivity * prop_remain_in_care ...
                    * n_move_to_diagnosed(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed);
                n_move_to_treatment(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                    treatment_rate_params.treat_elig_sensitivity * prop_remain_in_care ...
                    * n_move_to_diagnosed(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed);
                %% False eligible who receive a positive eligibility result:
                n_move_to_treatment(i_potential_miseligibilityTx_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                    (1-treatment_rate_params.treat_elig_specificity) * prop_remain_in_care ...
                    * n_move_to_diagnosed(i_potential_miseligibilityTx_under30, 1:(i30y-1), :, i_undiagnosed);
                n_move_to_treatment(i_potential_miseligibilityTx_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                    (1-treatment_rate_params.treat_elig_specificity) * prop_remain_in_care ...
                    * n_move_to_diagnosed(i_potential_miseligibilityTx_30plus, i30y:num_age_steps, :, i_undiagnosed);


            %% Universal treatment - immediate start (with some drop out of care possible):
            elseif(strcmp(scenario_TxEligibility,"Universal") && (time>=treatment_rate_params.t_treatment_universal_start))
               n_move_to_treatment(:, :, :, :) = 0; %% Set everything to zero
                %% Note that i_treatelig_under30 and i_treatelig_30plus are updated in the Universal treatemnt scenario.
                assert(isequal(i_treatelig_under30,i_treatelig_30plus))
                i_treatelig_universal = i_treatelig_under30; %% These are the same
                %% CIASTO - check the following: 
                %% How do I deal with those who aren't moved to treatment under universal treat (do some end up in adherent/nonadherent states?)
                n_move_to_treatment(i_treatelig_universal, :, :, i_undiagnosed) = ...
                    treatment_rate_params.Dx_remain_in_care_universalTx ...
                    * n_move_to_diagnosed(i_treatelig_universal, :, :, i_undiagnosed);
                %% For universal treatment, if diagnosed but not going onto treatment, that means going out of care:
                prop_remain_in_care = 0;
            else
                disp("***ERROR: Unknown treatment option here. Exiting")
                return
            end

            
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %%% BEPI STUFF:
            %% At this point we determine which of the people starting treatment now will be eligible for Bepi and will achieve functional cure.
            %% (so anyone who won't be eligible for Bepi - either becuase they aren't adherent, or because they are cirrhotic - cannot go this route. 20% of those eligible will achieve functional cure)
            %% Note that the treatment eligibility under30/30 plus is already dealt with when we make n_move_to_treatment so I can assume that all immune tolerant in n_move_to_treatment are eligble for treatment (and hence Bepi).
            if(strcmp(scenario_FunctCure,"BepiLike"))
                if(time>funct_cure_params.T_Bepi_start)
                    %% Number of people who will end up on functional cure pathway (either Bepi or a future functional cure):
                    n_enter_functional_cure_pathway = zeros(size(X));
                    n_enter_functional_cure_pathway(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment ...
                        * n_move_to_treatment(i_bepi_eligible_at_Dx_under30, 1:(i30y-1), :,i_undiagnosed);
                    n_enter_functional_cure_pathway(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :, i_undiagnosed) = ...
                        funct_cure_params.p_Bepi * prop_adhere_treatment ...
                        * n_move_to_treatment(i_bepi_eligible_at_Dx_30plus, i30y:num_age_steps, :,i_undiagnosed);
                else 
                    n_enter_functional_cure_pathway = zeros(size(n_move_to_treatment));
                end
            elseif(strcmp(scenario_FunctCure,"FutureCure"))
                if(time>funct_cure_params.T_future_functcure_start)
                    %% Number of people who will end up on functional cure pathway (either Bepi or a future functional cure):
                    n_enter_functional_cure_pathway = zeros(size(X));
                    n_enter_functional_cure_pathway(i_future_funct_cure_eligible,:,:,i_undiagnosed) = ...
                        funct_cure_params.p_futurefunctcure * n_move_to_treatment(i_future_funct_cure_eligible,:,:,i_undiagnosed);
                    % if(round(time)-time==0 && time>=2026 && time<2051)
                    %     fprintf("AAA Number entering functional cure pathway at t=%6.4f = %12.8f \n",time, ...
                    %         sum(sum(sum(sum(n_enter_functional_cure_pathway)))))
                    % end

                else 
                    n_enter_functional_cure_pathway = zeros(size(X));
                end
            else
                    n_enter_functional_cure_pathway = zeros(size(X));
            end
            % if(round(time)-time==0 && time>=2026 && time<2051)
            %     fprintf("Number entering functional cure pathway at t=%6.4f = %6.4f \n",time, ...
            %         sum(sum(sum(sum(n_enter_functional_cure_pathway)))))
            % end
            %% End of Bepi/functional cure stuff.

            %% Now remove anyone who starts treatment but is on the functional cure pathway
            %% (so that, when functional cure is available, n_move_to_treatment represents those who start treatment who aren't on the functional cure pathway):
            n_move_to_treatment(i_treatelig_under30, 1:(i30y-1), :, :) = n_move_to_treatment(i_treatelig_under30, 1:(i30y-1), :, :) - n_enter_functional_cure_pathway(i_treatelig_under30, 1:(i30y-1), :, :);
            n_move_to_treatment(i_treatelig_30plus, i30y:num_age_steps, :, :) = n_move_to_treatment(i_treatelig_30plus, i30y:num_age_steps, :, :) - n_enter_functional_cure_pathway(i_treatelig_30plus, i30y:num_age_steps, :, :);
            %% Now remove anyone who goes from undiagnosed direct to treatment or functional cure:
            n_move_to_diagnosed = n_move_to_diagnosed - n_move_to_treatment - n_enter_functional_cure_pathway;


            %% Ensure the number moving is not negative:
            thismin = min(min(min(min(n_move_to_diagnosed))));
            if(thismin<0)
                if(WARN_NEGATIVE==1 && ALREADY_WARNED_n_move_to_diagnosed==0)
                    %% Taken from https://uk.mathworks.com/matlabcentral/answers/365917-how-can-i-find-index-of-element-in-array
                    [row, col, depth, channel] = ind2sub(size(n_move_to_diagnosed), find(n_move_to_diagnosed<0,1));
                    fprintf("Warning - need to adjust n_move_to_diagnosed to be non-negative at t=%6.4f. Lowest value=%6.4f. Indices are nat_hist=%i age=%i sex=%i treat=%i \n", time, thismin,row(1),col(1),depth(1),channel(1))
                    %%fprintf("Indices for n_move_to_diagnosed are nat_hist=%i age=%i sex=%i treat=%i \n",row(1),col(1),depth(1),channel(1))
                    ALREADY_WARNED_n_move_to_diagnosed = 1;
                end
                n_move_to_diagnosed(n_move_to_diagnosed<0) = 0;
            end
            thismin = min(min(min(min(n_move_to_treatment))));
            if(thismin<0)
                if(WARN_NEGATIVE==1)
                    fprintf("Warning - need to adjust n_move_to_treatment to be non-negative at t=%6.4f. Lowest value=%6.4f \n", time, thismin)
                end
                n_move_to_treatment(n_move_to_treatment<0) = 0;
            end
            
            %% Stupid checks:
            assert(min(min(min(min(n_move_to_diagnosed))))>=0)
            assert(min(min(min(min(n_move_to_treatment))))>=0)

            temp = next_X(:, :, :, i_undiagnosed) ...
                - n_move_to_diagnosed(:, :, :, i_undiagnosed) ...
                - n_move_to_treatment(:, :, :, i_undiagnosed) ...
                - n_enter_functional_cure_pathway(:, :, :, i_undiagnosed);
            assert(all(all(all(all(temp>=0)))))
            %% PRZESZLOSC: previously we multiplied each of the n_* by dt to convert to a timestep. Now we don't need to.
            assert(all(all(all(all(next_X>=0)))))
            
            next_X(:, :, :, i_undiagnosed)         = temp;
            assert(all(all(all(all(next_X>=0)))))
            next_X(:,:,:,i_appropriate_management) = next_X(:,:,:,i_appropriate_management) ...
                + prop_remain_in_care * prop_adhere_treatment * n_move_to_diagnosed(:,:,:,i_undiagnosed) ...
                + prop_adhere_treatment * n_move_to_treatment(:, :, :, i_undiagnosed);
            assert(all(all(all(all(next_X>=0)))))
            next_X(:,:,:,i_incare_nonadherent)     = next_X(:,:,:,i_incare_nonadherent) ...
                + prop_remain_in_care * (1-prop_adhere_treatment) * n_move_to_diagnosed(:,:,:,i_undiagnosed) ...
                + (1-prop_adhere_treatment) * n_move_to_treatment(:, :, :, i_undiagnosed);
            assert(all(all(all(all(next_X>=0)))))
            next_X(:,:,:,i_outofcare)              = next_X(:,:,:,i_outofcare) ...
                + (1-prop_remain_in_care) * n_move_to_diagnosed(:,:,:,i_undiagnosed);

            assert(all(all(all(all(next_X>=0)))))
            next_X(i_funct_cure_path,:,:,i_appropriate_management) = next_X(i_funct_cure_path,:,:,i_appropriate_management) ...
                + sum(n_enter_functional_cure_pathway(:,:,:,i_undiagnosed),1);
            assert(all(all(all(all(next_X>=0)))))

            %% Stored as a model output:
            num_starting_treatment_as_eligible_this_year = num_starting_treatment_as_eligible_this_year ...
                + sum(sum(sum(sum(n_move_to_treatment)))) ...
                + starting_treatment_as_eligible;

            number_starting_treatment_to_print = num_starting_treatment_as_eligible_this_year;
            %%number_starting_treatment_to_print = squeeze(sum(sum(sum(sum(n_move_to_diagnosed, 1), 2), 3), 4));
            assert(isscalar(number_starting_treatment_to_print))

            %% 
            

            if(strcmp(scenario_TxEligibility,"Current") || ...
                    (strcmp(scenario_TxEligibility,"PoC") && (time<treatment_rate_params.t_treatment_PoC_start)) || ...
                    (strcmp(scenario_TxEligibility,"Universal") && (time<treatment_rate_params.t_treatment_universal_start)))
                number_on_Tx_adherent_to_print = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_appropriate_management),1),2),3),4) ...
                    + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_appropriate_management),1),2),3),4)...
                    + sum(sum(sum(sum(next_X(i_funct_cure_path, :, :, i_appropriate_management),1),2),3),4);
                number_on_Tx_nonadherent_to_print = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_incare_nonadherent),1),2),3),4) ...
                    + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_incare_nonadherent),1),2),3),4);
                number_Tx_eligible_to_print = number_on_Tx_adherent_to_print + number_on_Tx_nonadherent_to_print...
                    + sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed),1),2),3),4) ...
                    + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed),1),2),3),4) ...
                    + sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_outofcare),1),2),3),4) ...
                    + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_outofcare),1),2),3),4);

            elseif(strcmp(scenario_TxEligibility,"PoC") && (time>=treatment_rate_params.t_treatment_PoC_start))
                number_on_Tx_adherent_to_print = treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_appropriate_management),1),2),3),4) ...
                    + treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_appropriate_management),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_under30, 1:(i30y-1), :, i_appropriate_management),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_30plus, i30y:num_age_steps, :, i_appropriate_management),1),2),3),4)...
                    + sum(sum(sum(sum(next_X(i_funct_cure_path, :, :, i_appropriate_management),1),2),3),4);
                number_on_Tx_nonadherent_to_print = treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_incare_nonadherent),1),2),3),4) ...
                    + treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_incare_nonadherent),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_under30, 1:(i30y-1), :, i_incare_nonadherent),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_30plus, i30y:num_age_steps, :, i_incare_nonadherent),1),2),3),4);
                number_Tx_eligible_to_print = number_on_Tx_adherent_to_print + number_on_Tx_nonadherent_to_print ...
                    + treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_undiagnosed),1),2),3),4) ...
                    + treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_undiagnosed),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_under30, 1:(i30y-1), :, i_undiagnosed),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_30plus, i30y:num_age_steps, :, i_undiagnosed),1),2),3),4)...
                    + treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_outofcare),1),2),3),4) ...
                    + treatment_rate_params.treat_elig_sensitivity * sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_outofcare),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_under30, 1:(i30y-1), :, i_outofcare),1),2),3),4)...
                    + (1-treatment_rate_params.treat_elig_specificity) * sum(sum(sum(sum(next_X(i_potential_miseligibilityTx_30plus, i30y:num_age_steps, :, i_outofcare),1),2),3),4);
            elseif(strcmp(scenario_TxEligibility,"Universal") && (time>=treatment_rate_params.t_treatment_universal_start))
               number_on_Tx_adherent_to_print = sum(sum(sum(sum(next_X(i_treatelig_universal, :, :, i_appropriate_management),1),2),3),4) ...
                    + sum(sum(sum(sum(next_X(i_funct_cure_path, :, :, i_appropriate_management),1),2),3),4);
                number_on_Tx_nonadherent_to_print = sum(sum(sum(sum(next_X(i_treatelig_universal, :, :, i_incare_nonadherent),1),2),3),4);
                number_Tx_eligible_to_print = number_on_Tx_adherent_to_print + number_on_Tx_nonadherent_to_print ...
                    + sum(sum(sum(sum(next_X(i_treatelig_universal, :, :, i_undiagnosed),1),2),3),4) ...
                    + sum(sum(sum(sum(next_X(i_treatelig_universal, :, :, i_outofcare),1),2),3),4);
            else
                disp("***ERROR: Unknown treatment eligibility combination. Exiting")
                return
            end

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            if(PRINT_VERBOSE==1)
                if(time-floor(time)==0)
                    n_chronic_CHECK = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, :),1),2),3),4);
                    n_diagnosed_CHECK = sum(sum(sum(sum(next_X(i_sAgpos_chronic, :, :, [i_appropriate_management, i_incare_nonadherent, i_outofcare])))));
                    n_treat_adhere_CHECK = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_appropriate_management))))) ...
                        + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_appropriate_management)))));
                    n_treat_nonadhere_CHECK = sum(sum(sum(sum(next_X(i_treatelig_under30, 1:(i30y-1), :, i_incare_nonadherent))))) ...
                        + sum(sum(sum(sum(next_X(i_treatelig_30plus, i30y:num_age_steps, :, i_incare_nonadherent)))));
                    n_treat_CHECK = n_treat_adhere_CHECK + n_treat_nonadhere_CHECK;
                    n_funccurepath_CHECK = sum(sum(sum(sum(next_X(i_funct_cure_path, :, :, i_appropriate_management)))));
                    n_funccure_CHECK = sum(sum(sum(sum(next_X(i_funct_cure, :, :, i_appropriate_management)))));
    
                    fprintf("At time %6.4f Dx=%6.4f Tx (of Dx)=%6.4f Tx (of sAg+)=%6.4f Propadhere = %6.4f functcurepath=%6.4f funccure = %6.4f \n", ...
                        time, n_diagnosed_CHECK/n_chronic_CHECK, n_treat_CHECK/n_diagnosed_CHECK, ...
                        n_treat_CHECK/n_chronic_CHECK, n_treat_adhere_CHECK/n_treat_CHECK, n_funccurepath_CHECK/n_chronic_CHECK, ...
                        n_funccure_CHECK/n_chronic_CHECK)
                end
            end

        end
    end % end treatment if statement

    %%%%%%%%%%%%%%CIASTO: FOI USED TO BE HERE.
    
    assert(all(all(all(all(next_X>=0)))))
    
    % Infant vaccination HepB3:
    % Do not multiply by dt, since one is vaccinating scenario_HepB3coverage(i_dt)% of people in next_X(1, i6mo, :, :), 
    % after which this cohort ages and moves to the next age bin
    % if divides all babies born in a year into num_year_divisions groups and vaccinatates scenario_HepB3coverage(i_dt)% of each group, 
    % then one will have vaccinated scenario_HepB3coverage(i_dt)% of all
    % babies born in that year.
    %% In the current model, babies are all in the i_undiagnosed treatment/care stratum, so we could simplify the expression below slightly.
    %% However, keep as-is in case we ever modify the treatment/care strata again.
    transfer_to_HepB3vacc = scenario_HepB3coverage(i_dt) * next_X(i_Susc, i6mo, :, :) * params.Efficacy_InfantVacc; % the 0.95 represent a take-type vaccine efficacy of 95%.
    if(RUN_CHECKS==1)
        assert(all(all(all(all(next_X(i_Susc, i6mo, :, :)>=transfer_to_HepB3vacc)))))
    end
    next_X(i_Susc, i6mo, :, :) = next_X(i_Susc, i6mo, :, :) - transfer_to_HepB3vacc;
    next_X(i_Immune, i6mo, :, :) = next_X(i_Immune, i6mo, :, :) + transfer_to_HepB3vacc;
    
    assert(all(all(all(all(next_X>=0)))))
    
    % Natural Mortality
    % Do not apply background mortality to the HBV deaths state, since we want people in all countries to be treated as if they would have lived until 84 if they had not died of HBV. This is done outside of the model in the main script. 
    mu(i_HBVdeath, :, :, :, :)=0.0;
    % in the "for time=TimeSteps", which runs num_year_divisions times per year, therefore multiply by dt
    temp_deaths = dt * next_X .* mu;
    if(RUN_CHECKS==1 & PARK_FOR_NOW==0)
        assert(all(all(all(all(next_X>=temp_deaths)))))
    end
    next_X = next_X - temp_deaths;

    assert(all(all(all(all(next_X>=0)))))


    net_migration(i_HBVdeath, :, :, :, :)=0.0;
    next_X = next_X + dt * next_X .* net_migration;
    % "+" because net_migration = (number of immigrants - number of emigrants) / population size
    
    assert(all(all(all(all(next_X>=0)))))

    % Update Stocks
    X = next_X;
    
    % Now age everyone by one timestep (second index is the age index with 1=newborn in this timestep).
    X(:, 2:num_age_steps, :, :) = X(:, 1:(num_age_steps - 1), :, :);
    X(:, 1, :, :) = 0; % set number of new babies (the age index "1") to 0 (babies will be born next)

    assert(all(all(all(all(X>=0)))))
    
    % fill-out with new births in this time-step:
    %% MP: Magic numbers 1 and 4 mean sum over the listed natural history states and treatment states
    births_toNonInfectiousWomen = sum(fert' .* sum(sum(X([i_Susc i_Immune i_funct_cure], :, i_female, :), 1), 4) ); % Susecptible, Immune, functional cure
    %%births_toHbEAgWomen = sum(fert' .* sum(sum(X(i_eAgpos, :, i_female, :), 1), 4)); % Immune Tolerant, Immune Reactive
    %%births_toHbSAgWomen = sum(fert' .* sum(sum(X(i_sAgpos_notEagpos_excludingtreat, :, i_female, :), 1), 4)); % All other stages (other infected women)
    
    %% In the PAP model these are incorporated in births_toNonInfectiousWomen. 
    %% As treatment will reduce VL we don't bother stratifying by high/low VL here:
    %% ALPHA-11 - change to strata of treatment (by eligibility!):
    
    % params.fert is a 1000 x (num_years_simul+1) matrix; ages in 0.1 year jumps versus 212 years
    %% fert = params.fert(1:10:end, OutputEventNum);

    %%births_toTrWomen = sum(fert' .* sum(sum(X([i_TDFtreat_LEGACY i_3TCtreat], :, i_female, :), 1), 4)); % Women on Treatment
    % Women on Treatment - split into under 30 and 30+:
    births_toTrWomen = sum(fert(1:(i30y-1))' .* sum(sum(X([i_treatelig_under30 i_funct_cure_path], 1:(i30y-1), i_female, [i_appropriate_management i_incare_nonadherent]), 1), 4)) ...
        + sum(fert(i30y:num_age_steps)' .* sum(sum(X([i_treatelig_30plus i_funct_cure_path], i30y:num_age_steps, i_female, [i_appropriate_management i_incare_nonadherent]), 1), 4));
    
    n_births_toHbEAgWomen_not_on_treatment = sum(fert' .* sum(sum(X(i_eAgpos, :, i_female, [i_undiagnosed i_outofcare]), 1), 4)) ...
        + sum(fert(1:(i30y-1))' .* sum(sum(X(i_eAgpos_treat_inelig_under30, 1:(i30y-1), i_female, [i_appropriate_management i_incare_nonadherent]), 1), 4)) ...
        + sum(fert(i30y:num_age_steps)' .* sum(sum(X(i_eAgpos_treat_inelig_30plus, i30y:num_age_steps, i_female, [i_appropriate_management i_incare_nonadherent]), 1), 4));
    
    n_births_toHbsAg_not_eAg_women_not_on_treatment = sum(fert' .* sum(sum(X(i_sAgpos_not_eAgpos_treatelig, :, i_female, [i_undiagnosed i_outofcare]), 1), 4)) ...
        + sum(fert' .* sum(sum(X(i_sAgpos_not_eAgpos_treat_inelig, :, i_female, :), 1), 4));
    
    births_toHbEAgWomenHighVL = PAP_VL_params.FracEPosHighVL    * n_births_toHbEAgWomen_not_on_treatment;
    births_toHbEAgWomenLowVL = (1-PAP_VL_params.FracEPosHighVL) * n_births_toHbEAgWomen_not_on_treatment; 
    births_toHbSAgWomenHighVL = PAP_VL_params.FracSPosHighVL    * n_births_toHbsAg_not_eAg_women_not_on_treatment;
    births_toHbSAgWomenLowVL = (1-PAP_VL_params.FracSPosHighVL) * n_births_toHbsAg_not_eAg_women_not_on_treatment;
    births_Total = births_toNonInfectiousWomen + births_toTrWomen + births_toHbEAgWomenHighVL + ...
        births_toHbEAgWomenLowVL + births_toHbSAgWomenHighVL + births_toHbSAgWomenLowVL;
    assert(isscalar(births_Total))
    
    %%births_Total = births_toNonInfectiousWomen + births_toHbEAgWomen + births_toHbSAgWomen + births_toTrWomen;
    
    num_babies = num_babies + dt * births_Total;

    % babies_ChronicCarriage = p_ChronicCarriage(1, 1, 1, 1) * ( ... % a 1 x 1 double
    %     ...
    %     births_toHbSAgWomen * (1 - scenario_BDcoverage(i_dt) - scenario_BDcoverage_fromMAP_CPAD(i_dt))...
    %     * p_VerticalTransmission_HbSAg_NoBD ...
    %     + births_toHbSAgWomen * scenario_BDcoverage(i_dt) * p_VerticalTransmission_HbSAg_BirthDoseVacc ...
    %     + births_toHbSAgWomen * scenario_BDcoverage_fromMAP_CPAD(i_dt) * p_VerticalTransmission_HbSAg_BirthDose_MAP_CPAD ...
    %     ...
    %     + births_toHbEAgWomen * (1 - scenario_BDcoverage(i_dt)) * p_VerticalTransmission_HbEAg_NoBD ...
    %     + births_toHbEAgWomen * scenario_BDcoverage(i_dt) * p_VerticalTransmission_HbEAg_BirthDoseVacc ...
    %     + births_toHbEAgWomen * scenario_BDcoverage_fromMAP_CPAD(i_dt) * p_VerticalTransmission_HbEAg_BirthDose_MAP_CPAD ...
    %     ...
    %     + births_toTrWomen * (1 - scenario_BDcoverage(i_dt)) * p_VerticalTransmission_Tr_NoBD ...
    %     + births_toTrWomen * scenario_BDcoverage(i_dt) * p_VerticalTransmission_Tr_BirthDoseVacc ...
    %     + births_toTrWomen * scenario_BDcoverage_fromMAP_CPAD(i_dt) * p_VerticalTransmission_Tr_BirthDose_MAP_CPAD ...
    %     );


    %% Interventions:
    %% BD (standard BD, MAP or CPAD)
    %% PAP or treatment (treatment is a separate compartment so dealt with separately).
    
    prop_no_BD_this_timestep = (1 - scenario_BDcoverage(i_dt) - scenario_BDcoverage_fromMAP(i_dt) - scenario_BDcoverage_fromCPAD(i_dt));
    
    %% Number of babies born with chronic Hep B from women EAg+ with high VL (and not on treatment):
    babiesChronic_from_HbEAgWomenHighVL = p_ChronicCarriage(1, 1, 1, 1) * births_toHbEAgWomenHighVL * ...
        ( ...
            prop_no_BD_this_timestep * (1-PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgHighVL(i_dt)) * p_VertTrans_HbEAgHighVL_NoIntv ...
            + prop_no_BD_this_timestep * PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgHighVL(i_dt) * p_VertTrans_HbEAgHighVL_PAP  ...
            + scenario_BDcoverage(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt)) * p_VertTrans_HbEAgHighVL_BD  ...
            + scenario_BDcoverage(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt) * p_VertTrans_HbEAgHighVL_BD_PAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt)) * p_VertTrans_HbEAgHighVL_MAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt) * p_VertTrans_HbEAgHighVL_MAP_PAP  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt)) * p_VertTrans_HbEAgHighVL_CPAD  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt) * p_VertTrans_HbEAgHighVL_CPAD_PAP  ...
        );
    % HVL HbEAg+ pregnant women who get PAP = (HVL HbEAg+ pregnant women who get PAP and whose babies do not receive BD) + (HVL HbEAg+ pregnant women who get PAP and whose babies receive BD),
    % where number of births is used to approximate number of mothers (a woman can have twins, which makes number of births not equal to number of mothers)
    num_mothers_PAP_HbEAg_HighVL = births_toHbEAgWomenHighVL * (prop_no_BD_this_timestep*PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgHighVL(i_dt) ...
        + (1-prop_no_BD_this_timestep) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt));


    %% Number of babies born with chronic Hep B from women EAg+ with low VL (and not on treatment):
    babiesChronic_from_HbEAgWomenLowVL = p_ChronicCarriage(1, 1, 1, 1) * births_toHbEAgWomenLowVL * ...
        ( ...
            prop_no_BD_this_timestep * (1-PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgLowVL(i_dt)) * p_VertTrans_HbEAgLowVL_NoIntv ...
            + prop_no_BD_this_timestep * PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgLowVL(i_dt) * p_VertTrans_HbEAgLowVL_PAP  ...
            + scenario_BDcoverage(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt)) * p_VertTrans_HbEAgLowVL_BD  ...
            + scenario_BDcoverage(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt) * p_VertTrans_HbEAgLowVL_BD_PAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt)) * p_VertTrans_HbEAgLowVL_MAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt) * p_VertTrans_HbEAgLowVL_MAP_PAP  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt)) * p_VertTrans_HbEAgLowVL_CPAD  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt) * p_VertTrans_HbEAgLowVL_CPAD_PAP  ...
        );
    % LVL HbEAg+ pregnant women who get PAP = (LVL HbEAg+ pregnant women who get PAP and whose babies do not receive BD) + (LVL HbEAg+ pregnant women who get PAP and whose babies receive BD),
    % where number of births is used to approximate number of mothers (a woman can have twins, which makes number of births not equal to number of mothers)
    num_mothers_PAP_HbEAg_LowVL = births_toHbEAgWomenLowVL * (prop_no_BD_this_timestep*PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgLowVL(i_dt) ...
        + (1-prop_no_BD_this_timestep) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt) );


    %% Number of babies born with chronic Hep B from women SAg+ (EAg-) with high VL (and not on treatment):
    babiesChronic_from_HbSAgWomenHighVL = p_ChronicCarriage(1, 1, 1, 1) * births_toHbSAgWomenHighVL * ...
        ( ...
            prop_no_BD_this_timestep * (1-PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgHighVL(i_dt)) * p_VertTrans_HbSAgHighVL_NoIntv ...
            + prop_no_BD_this_timestep * PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgHighVL(i_dt) * p_VertTrans_HbSAgHighVL_PAP  ...
            + scenario_BDcoverage(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt)) * p_VertTrans_HbSAgHighVL_BD  ...
            + scenario_BDcoverage(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt) * p_VertTrans_HbSAgHighVL_BD_PAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt)) * p_VertTrans_HbSAgHighVL_MAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt) * p_VertTrans_HbSAgHighVL_MAP_PAP  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt)) * p_VertTrans_HbSAgHighVL_CPAD  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt) * p_VertTrans_HbSAgHighVL_CPAD_PAP  ...
        );

    % HVL HbSAg+ pregnant women who get PAP = (HVL HbSAg+ pregnant women who get PAP and whose babies do not receive BD) + (HVL HbSAg+ pregnant women who get PAP and whose babies receive BD),
    % where number of births is used to approximate number of mothers (a woman can have twins, which makes number of births not equal to number of mothers)
    num_mothers_PAP_HbSAg_HighVL = births_toHbSAgWomenHighVL * (prop_no_BD_this_timestep*PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgHighVL(i_dt) ...
        + (1-prop_no_BD_this_timestep) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt) );

    %% Number of babies born with chronic Hep B from women SAg+ (EAg-) with low VL (and not on treatment):
    babiesChronic_from_HbSAgWomenLowVL = p_ChronicCarriage(1, 1, 1, 1) * births_toHbSAgWomenLowVL * ...
        ( ...
            prop_no_BD_this_timestep * (1-PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgLowVL(i_dt)) * p_VertTrans_HbSAgLowVL_NoIntv ...
            + prop_no_BD_this_timestep * PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgLowVL(i_dt) * p_VertTrans_HbSAgLowVL_PAP  ...
            + scenario_BDcoverage(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt)) * p_VertTrans_HbSAgLowVL_BD  ...
            + scenario_BDcoverage(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt) * p_VertTrans_HbSAgLowVL_BD_PAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt)) * p_VertTrans_HbSAgLowVL_MAP  ...
            + scenario_BDcoverage_fromMAP(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt) * p_VertTrans_HbSAgLowVL_MAP_PAP  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * (1-PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt)) * p_VertTrans_HbSAgLowVL_CPAD  ...
            + scenario_BDcoverage_fromCPAD(i_dt) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt) * p_VertTrans_HbSAgLowVL_CPAD_PAP  ...
        );

    % LVL HbSAg+ pregnant women who get PAP = (LVL HbSAg+ pregnant women who get PAP and whose babies do not receive BD) + (LVL HbSAg+ pregnant women who get PAP and whose babies receive BD),
    % where number of births is used to approximate number of mothers (a woman can have twins, which makes number of births not equal to number of mothers)
    num_mothers_PAP_HbSAg_LowVL = births_toHbSAgWomenLowVL * (prop_no_BD_this_timestep*PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgLowVL(i_dt) ...
        + (1-prop_no_BD_this_timestep) * PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt) );

    % Number of pregnant women who get PAP in this timestep:
    RateOfPAPInitiation = num_mothers_PAP_HbEAg_HighVL + num_mothers_PAP_HbEAg_LowVL + num_mothers_PAP_HbSAg_HighVL + num_mothers_PAP_HbSAg_LowVL;
    

    %%p_VertTrans_HbEAgHighVL_Treat      = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_Treat * p_VertTrans_HbEAgHighVL_NoIntv;
    %%p_VertTrans_HbEAgHighVL_BD_Treat   = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_BD_Treat * p_VertTrans_HbEAgHighVL_NoIntv;
    %%p_VertTrans_HbEAgHighVL_MAP_Treat  = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_MAP_Treat * p_VertTrans_HbEAgHighVL_NoIntv;
    %%p_VertTrans_HbEAgHighVL_CPAD_Treat = PAP_VL_params.pRatio_VertTrans_HbEAgHighVL_CPAD_Treat * p_VertTrans_HbEAgHighVL_NoIntv;


    %% Now women on treatment:
    babiesChronic_from_HbEAgTrWomen = p_ChronicCarriage(1, 1, 1, 1) * births_toTrWomen * ...
        (...
            prop_no_BD_this_timestep * p_VertTrans_HbEAg_Treat ...
            + scenario_BDcoverage(i_dt) * p_VertTrans_HbEAg_Treat_BD ...
             + scenario_BDcoverage_fromMAP(i_dt) * p_VertTrans_HbEAg_Treat_MAP ...
             + scenario_BDcoverage_fromCPAD(i_dt) * p_VertTrans_HbEAg_Treat_CPAD ...
             );

        % (1 - scenario_BDcoverage(i_dt) - scenario_BDcoverage_fromMAP_CPAD(i_dt)) * p_VerticalTransmission_HbSAg_NoBD ...
        % + births_toHbSAgWomen * scenario_BDcoverage(i_dt) * p_VerticalTransmission_HbSAg_BD ...
        % + births_toHbSAgWomen * scenario_BDcoverage_fromMAP_CPAD(i_dt) * p_VerticalTransmission_HbSAg_BirthDose_MAP_CPAD ...

    %% ratebirthdoses is the number of births from mothers receiving normal BD at this timestep (i.e. not using MAP/CPAD):
    ratebirthdoses = births_Total * scenario_BDcoverage(i_dt);
    ratebirthdoses_MAP = births_Total * scenario_BDcoverage_fromMAP(i_dt);
    ratebirthdoses_CPAD = births_Total * scenario_BDcoverage_fromCPAD(i_dt);
    
    babies_ChronicCarriage = babiesChronic_from_HbEAgWomenHighVL + babiesChronic_from_HbEAgWomenLowVL + ...
        babiesChronic_from_HbSAgWomenHighVL + babiesChronic_from_HbSAgWomenLowVL + babiesChronic_from_HbEAgTrWomen;

    babies_NotChronicCarriage = births_Total - babies_ChronicCarriage;

    assert(isscalar(babies_ChronicCarriage))
    assert(isscalar(babies_NotChronicCarriage))

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% PAP chunk 2 - should replace above.


    % number of chronic babies born to HVL HBeAg+ pregnant women =
    %     (probability of infection becoming chronic in babies) * (number of births to HVL HBeAg+ pregnant women) *
    %     (
    %       probability of a baby that does not receive BD born to a HVL HBeAg+ pregnant woman who does not receive PAP being infected
    %     + probability of a baby that does not receive BD born to a HVL HBeAg+ pregnant woman who receives PAP being infected
    %     + probability of a baby that receives BD born to a HVL HBeAg+ pregnant woman who does not receive PAP being infected
    %     + probability of a baby that receives BD born to a HVL HBeAg+ pregnant woman who receives PAP being infected
    %     )

                                                                     
    



    %% In the PAP model, but dead code.
    % tmp_MTCTRate_SPosPregWomen = (babiesChronic_from_HbSAgWomenHighVL + babiesChronic_from_HbSAgWomenLowVL) / (births_toHbSAgWomenLowVL + births_toHbSAgWomenHighVL);
    % 
    % tmp_MTCTRate_EPosPregWomen = (babiesChronic_from_HbEAgWomenHighVL + babiesChronic_from_HbEAgWomenLowVL) / (births_toHbEAgWomenLowVL + births_toHbEAgWomenHighVL);
    % 
    % tmp_MTCTRate_AllPosPregWomen = ...
    %                 (babiesChronic_from_HbEAgWomenHighVL + babiesChronic_from_HbEAgWomenLowVL + babiesChronic_from_HbSAgWomenHighVL + babiesChronic_from_HbSAgWomenLowVL) / ...
    %                 (births_toHbSAgWomenLowVL + births_toHbSAgWomenHighVL + births_toHbEAgWomenLowVL + births_toHbEAgWomenHighVL);

    pregnantWomenNeedToScreen = births_Total * max([PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt),...
                                                    PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt),...
                                                    PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt),...
                                                    PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt), ...
                                                    PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgHighVL(i_dt),...
                                                    PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgLowVL(i_dt),...
                                                    PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgHighVL(i_dt),...
                                                    PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgLowVL(i_dt)]);


    %% TO CHECK - this excludes women on treatment right now.
    HBVPositivePregnantWomenAtANC = (births_toHbSAgWomenHighVL + births_toHbSAgWomenLowVL + births_toHbEAgWomenHighVL + births_toHbEAgWomenLowVL) ...        %added 13/8/19
                                    * max([PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgHighVL(i_dt),...
                                           PAP_cov_params.scenario_PAPcoverage_BDandPAP_EAgLowVL(i_dt),...
                                           PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgHighVL(i_dt),...
                                           PAP_cov_params.scenario_PAPcoverage_BDandPAP_SAgLowVL(i_dt),...
                                           PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgHighVL(i_dt),...
                                           PAP_cov_params.scenario_PAPcoverage_PAPonly_EAgLowVL(i_dt),...
                                           PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgHighVL(i_dt),...
                                           PAP_cov_params.scenario_PAPcoverage_PAPonly_SAgLowVL(i_dt)]);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% End of PAP Chunk 2
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


    
    female_multiplier = 1 / (1 + sex_ratio);
    male_multiplier = sex_ratio / (1 + sex_ratio);
    % sex_ratio is number of male births per one female birth
    % 1 / (1 + sex_ratio) + sex_ratio / (1 + sex_ratio) = 1, hence total number of babies not changed
    % male births -> 0 => sex_ratio -> 0 => male_multiplier -> 0/1 = 0
    % male births -> infinity => sex_ratio -> infinity => male_multiplier -> 1
    % female births -> 0 => sex_ratio -> infinity => female_multiplier -> 0
    % female births -> infinity => sex_ratio -> 0 => female_multiplier -> 1

    % Susceptible babies
    X(i_Susc, 1, i_female, i_undiagnosed) = female_multiplier * dt * babies_NotChronicCarriage;
    X(i_Susc, 1, i_male, i_undiagnosed)   = male_multiplier * dt * babies_NotChronicCarriage;

    % Babies with chronic carriage
    X(i_ImmTol, 1, i_female, i_undiagnosed) = female_multiplier * dt * babies_ChronicCarriage;
    X(i_ImmTol, 1, i_male, i_undiagnosed)   = male_multiplier * dt * babies_ChronicCarriage;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% PAP Chunk 3:
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %% In the PAP model, but dead code.
    % Prevalence HBsAg among pregnant women
    % tmp_PrevalenceAmongPregnantWomen = ...
    %     (births_toHbSAgWomenLowVL + births_toHbSAgWomenHighVL + births_toHbEAgWomenLowVL + births_toHbEAgWomenHighVL) / births_Total ; 
    % 
    % tmp_EPrevalenceAmongPregnantWomen = ...
    %     (births_toHbEAgWomenLowVL + births_toHbEAgWomenHighVL) / (births_toHbSAgWomenLowVL + births_toHbSAgWomenHighVL + births_toHbEAgWomenLowVL + births_toHbEAgWomenHighVL) ;     
    % 
    % % Mean year of birth of pregnant women
    % tmp_MeanYearOfBirthOfPregnantWomen = time - ... 
    %     (sum(ages .* fert' .* squeeze(sum(sum(X([1:10 12 13:15],:,1,:),1),4))) / ...
    %         sum(fert' .* squeeze(sum(sum(X([1:10 12 13:15],:,1,:),1),4))));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% End of Chunk 3
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % increment the timestep index
    i_dt = i_dt + 1;
    % increases every dt (=0.1) years

    
end % end "time = TimeSteps" for loop

output.Time = Time; % 1 x (num_years_simul + 1)
output.Tot_Pop_1yr = Tot_Pop_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.num_births_1yr = num_births_1yr; % 1 x (num_years_simul + 1)
output.Incid_chronic_all_1yr_approx = Incid_chronic_all_1yr_approx; % 2 x num_1yr_age_gps x (num_years_simul + 1)
%%output.Prev_Immune_Reactive_1yr = Prev_Immune_Reactive_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
%%output.Prev_Chronic_Hep_B_1yr = Prev_Chronic_Hep_B_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
%%output.Prev_Comp_Cirr_1yr = Prev_Comp_Cirr_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
%%output.Prev_Decomp_Cirr_1yr = Prev_Decomp_Cirr_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.Prev_TDF_treat_1yr = Prev_TDF_treat_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.Prev_treatment_eligible_1yr = Prev_treatment_eligible_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.NumSAg_1yr = NumSAg_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.NumSAg_chronic_1yr = NumSAg_chronic_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.yld_1yr = yld_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.Incid_Deaths_1yr_approx = Incid_Deaths_1yr_approx; % 2 x num_1yr_age_gps x (num_years_simul + 1)
output.Prev_Deaths_1yr = Prev_Deaths_1yr; % 2 x num_1yr_age_gps x (num_years_simul + 1)



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% PAP Chunk 4:
t_PAPoutputs_start = start_year_simul;
t_PAPoutputs_end = end_year_simul;

i_PAPoutputs_start = find(Time >= t_PAPoutputs_start, 1);
i_PAPoutputs_end   = find(Time >= t_PAPoutputs_end, 1);


output.PrevEAg = PrevEAg_of_SAg_5yr(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x 20 x num_years_output
%% Note that this excludes Vertical transmission
output.NewChronicInfectionRate = Incid_chronic_all_5yr_approx_no_VertTrans(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x 20 x num_years_output
%%output.Tot_Pop_1yr = Tot_Pop_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x num_1yr_age_gps x num_years_output
output.NewChronicInfectionRate_NeonatesOnly = Incid_babies_chronic_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.NumDecompCirr = NumDecompCirr(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output

%% HACK - USING (i_PAPoutputs_end-1) INSTEAD OF i_PAPoutputs_end
i_PAPoutputs_validation_end = i_PAPoutputs_end-1;
assert(max(abs(...
    squeeze(sum(sum(Prev_Decomp_Cirr_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_validation_end),1),2)) - ...
    NumDecompCirr(i_PAPoutputs_start:i_PAPoutputs_validation_end)'...
    )) < 1e-9); % squeeze(sum(sum(Prev_Decomp_Cirr_1yr,1),2)) is a num_years_output x 1 matrix
output.NumLiverCancer = NumLiverCancer(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
assert(max(abs(...
    squeeze(sum(sum(Prev_Liver_Cancer_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_validation_end),1),2)) - ...
    NumLiverCancer(i_PAPoutputs_start:i_PAPoutputs_validation_end)'...
    )) < 1e-8); % squeeze(sum(sum(Prev_Liver_Cancer_1yr,1),2)) is a num_years_output x 1 matrix
%%output.NumSAg_1yr = NumSAg_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x num_1yr_age_gps x num_years_output
output.NumEAg_chronic_1yr = NumEAg_chronic_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x num_1yr_age_gps x num_years_output
output.NumEAg_chronic_acute_1yr = NumEAg_chronic_acute_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x num_1yr_age_gps x num_years_output
%%output.yld_1yr = yld_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x num_1yr_age_gps x num_years_output
%%output.Incid_Deaths_1yr_approx = Incid_Deaths_1yr_approx(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x num_1yr_age_gps x num_years_output
%%output.Prev_Deaths_1yr = Prev_Deaths_1yr(:,:,i_PAPoutputs_start:i_PAPoutputs_end); % 2 x num_1yr_age_gps x num_years_output
output.num_births_toHbEAgWomenHVL_1yr_approx = num_births_toHbEAgWomenHVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_toHbEAgWomenLVL_1yr_approx = num_births_toHbEAgWomenLVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_toHbSAgWomenHVL_1yr_approx = num_births_toHbSAgWomenHVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_toHbSAgWomenLVL_1yr_approx = num_births_toHbSAgWomenLVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_1yr_approx = num_births_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_chronic_HbEAgWomenHVL_1yr_approx = num_births_chronic_HbEAgWomenHVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_chronic_HbEAgWomenLVL_1yr_approx = num_births_chronic_HbEAgWomenLVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_chronic_HbSAgWomenHVL_1yr_approx = num_births_chronic_HbSAgWomenHVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.num_births_chronic_HbSAgWomenLVL_1yr_approx = num_births_chronic_HbSAgWomenLVL_1yr_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.RateBirthDoseVacc = RateBirthDoseVacc(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.RateInfantVacc = RateInfantVacc(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.PeripartumTreatment_HbEAg_HighVL_approx = PeripartumTreatment_HbEAg_HighVL_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.PeripartumTreatment_HbEAg_LowVL_approx = PeripartumTreatment_HbEAg_LowVL_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.PeripartumTreatment_HbSAg_HighVL_approx = PeripartumTreatment_HbSAg_HighVL_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.PeripartumTreatment_HbSAg_LowVL_approx = PeripartumTreatment_HbSAg_LowVL_approx(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.RatePeripartumTreatment = RatePeripartumTreatment(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output
output.PregnantWomenNeedToScreen = PregnantWomenNeedToScreen(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output; added 13.9.15
output.HBVPregnantWomenNeedToEvaluate = HBVPregnantWomenNeedToEvaluate(i_PAPoutputs_start:i_PAPoutputs_end); % 1 x num_years_output

output.beta_U5 = beta_U5;
output.p_HbSAg_av = p_HbSAg_av;

output.p_VerticalTransmission_HbSAg_NoIntv_Ratio_HighVL_to_LowVL = p_VertTrans_HbSAgHighVL_NoIntv / p_VertTrans_HbSAgLowVL_NoIntv;
output.p_VerticalTransmission_HbEAg_NoIntv_Ratio_HighVL_to_LowVL = p_VertTrans_HbEAgHighVL_NoIntv / p_VertTrans_HbEAgLowVL_NoIntv;

output.p_VerticalTransmission_HbSAgLowVL_NoIntv = p_VertTrans_HbSAgLowVL_NoIntv;
output.p_VerticalTransmission_HbSAgLowVL_BirthDoseVacc = p_VertTrans_HbSAgLowVL_BD;
output.p_VerticalTransmission_HbSAgLowVL_BirthDoseVacc_PAP = p_VertTrans_HbSAgLowVL_BD_PAP;
output.p_VerticalTransmission_HbSAgLowVL_PAP = p_VertTrans_HbSAgLowVL_PAP;
output.p_VerticalTransmission_HbSAgHighVL_NoIntv = p_VertTrans_HbSAgHighVL_NoIntv;
output.p_VerticalTransmission_HbSAgHighVL_BirthDoseVacc = p_VertTrans_HbSAgHighVL_BD;
output.p_VerticalTransmission_HbSAgHighVL_BirthDoseVacc_PAP = p_VertTrans_HbSAgHighVL_BD_PAP;
output.p_VerticalTransmission_HbSAgHighVL_PAP = p_VertTrans_HbSAgHighVL_PAP;

output.p_VerticalTransmission_HbEAgLowVL_NoIntv = p_VertTrans_HbEAgLowVL_NoIntv;
output.p_VerticalTransmission_HbEAgLowVL_BirthDoseVacc = p_VertTrans_HbEAgLowVL_BD;
output.p_VerticalTransmission_HbEAgLowVL_BirthDoseVacc_PAP = p_VertTrans_HbEAgLowVL_BD_PAP;
output.p_VerticalTransmission_HbEAgLowVL_PAP = p_VertTrans_HbEAgLowVL_PAP;
output.p_VerticalTransmission_HbEAgHighVL_NoIntv = p_VertTrans_HbEAgHighVL_NoIntv;
output.p_VerticalTransmission_HbEAgHighVL_BirthDoseVacc = p_VertTrans_HbEAgHighVL_BD;
output.p_VerticalTransmission_HbEAgHighVL_BirthDoseVacc_PAP = p_VertTrans_HbEAgHighVL_BD_PAP;
output.p_VerticalTransmission_HbEAgHighVL_PAP = p_VertTrans_HbEAgHighVL_PAP;


outputs_nums_cell_array = {...
    'beta_U5',...
    'p_HbSAg_av',...
    'p_VerticalTransmission_HbSAg_NoIntv_Ratio_HighVL_to_LowVL',...
    'p_VerticalTransmission_HbEAg_NoIntv_Ratio_HighVL_to_LowVL',...
    'p_VerticalTransmission_HbSAgLowVL_NoIntv',...
    'p_VerticalTransmission_HbSAgLowVL_BirthDoseVacc',...
    'p_VerticalTransmission_HbSAgLowVL_BirthDoseVacc_PAP',...
    'p_VerticalTransmission_HbSAgLowVL_PAP',...
    'p_VerticalTransmission_HbSAgHighVL_NoIntv',...
    'p_VerticalTransmission_HbSAgHighVL_BirthDoseVacc',...
    'p_VerticalTransmission_HbSAgHighVL_BirthDoseVacc_PAP',...
    'p_VerticalTransmission_HbSAgHighVL_PAP',...
    'p_VerticalTransmission_HbEAgLowVL_NoIntv',...
    'p_VerticalTransmission_HbEAgLowVL_BirthDoseVacc',...
    'p_VerticalTransmission_HbEAgLowVL_BirthDoseVacc_PAP',...
    'p_VerticalTransmission_HbEAgLowVL_PAP',...
    'p_VerticalTransmission_HbEAgHighVL_NoIntv',...
    'p_VerticalTransmission_HbEAgHighVL_BirthDoseVacc',...
    'p_VerticalTransmission_HbEAgHighVL_BirthDoseVacc_PAP',...
    'p_VerticalTransmission_HbEAgHighVL_PAP'...
    };
num_outputs_nums = length(outputs_nums_cell_array);
outputs_vectors_cell_array = {...
    'Time',...
    'NewChronicInfectionRate_NeonatesOnly',...
    'NumDecompCirr',...
    'NumLiverCancer',...
    'num_births_toHbEAgWomenHVL_1yr_approx',...
    'num_births_toHbEAgWomenLVL_1yr_approx',...
    'num_births_toHbSAgWomenHVL_1yr_approx',...
    'num_births_toHbSAgWomenLVL_1yr_approx',...
    'num_births_1yr_approx',...
    'num_births_1yr',...
    'num_births_chronic_HbEAgWomenHVL_1yr_approx',...
    'num_births_chronic_HbEAgWomenLVL_1yr_approx',...
    'num_births_chronic_HbSAgWomenHVL_1yr_approx',...
    'num_births_chronic_HbSAgWomenLVL_1yr_approx',...
    'RateBirthDoseVacc',...
    'RateInfantVacc',...
    'PeripartumTreatment_HbEAg_HighVL_approx',...
    'PeripartumTreatment_HbEAg_LowVL_approx',...
    'PeripartumTreatment_HbSAg_HighVL_approx',...
    'PeripartumTreatment_HbSAg_LowVL_approx',...
    'RatePeripartumTreatment',...
    'PregnantWomenNeedToScreen',...
    'HBVPregnantWomenNeedToEvaluate'...
    };
num_outputs_vectors = length(outputs_vectors_cell_array);
outputs_3D_cell_array = {...
    'PrevEAg',...
    'NewChronicInfectionRate',...
    'Tot_Pop_1yr',...
    'NumSAg_1yr',...
    'NumSAg_chronic_1yr',...
    'NumEAg_chronic_1yr',...
    'NumEAg_chronic_acute_1yr',...
    'yld_1yr',...
    'Incid_Deaths_1yr_approx',...
    'Incid_chronic_all_1yr_approx',...
    'Prev_Deaths_1yr',...
    'Prev_TDF_treat_1yr',...
    'Prev_treatment_eligible_1yr'...
    };
num_outputs_3D = length(outputs_3D_cell_array);

assert(all(ismember(fields(output),[outputs_nums_cell_array,outputs_vectors_cell_array,outputs_3D_cell_array])))
assert(all(ismember([outputs_nums_cell_array,outputs_vectors_cell_array,outputs_3D_cell_array],fields(output)))) % cell arrays contain the same elements
assert(isequal(sort(fields(output)),sort([outputs_nums_cell_array,outputs_vectors_cell_array,outputs_3D_cell_array]')))

for ii=1:num_outputs_nums
    fieldname = outputs_nums_cell_array{ii};
    field_output = output.(fieldname);
    assert(isscalar(field_output))
end


n_years_PAPoutputs = t_PAPoutputs_end - t_PAPoutputs_start + 1;

for ii=1:num_outputs_vectors
    fieldname = outputs_vectors_cell_array{ii};
    field_output = output.(fieldname);
    assert(length(field_output)==n_years_PAPoutputs)
end

for ii=1:num_outputs_3D
    fieldname = outputs_3D_cell_array{ii};
    field_output = output.(fieldname);
    assert(size(field_output,3)==n_years_PAPoutputs)
end




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% MP: comment this out for now as I don't know what it's doing.
% Diagnositic work-up required for this simulation:
% output.Dx_At_ANC_HBsAG = 0;
% output.Dx_At_ANC_HBeAG = 0;
% output.Dx_At_ANC_VL = 0; 
% 
% % Consider PAP for those who get BD:
% if  (0==cov_BirthDoseAndTDF_EAgHighVL) && (0==cov_BirthDoseAndTDF_SAgHighVL) && ...
%     (0==cov_BirthDoseAndTDF_EAgLowVL) && (0==cov_BirthDoseAndTDF_SAgLowVL) 
% 
%         % Zero coverage of all types of PAP 
%         output.Dx_At_ANC_HBsAG = 0;
%         output.Dx_At_ANC_HBeAG = 0;
%         output.Dx_At_ANC_VL = 0; 
% 
% elseif (   (cov_BirthDoseAndTDF_EAgHighVL==cov_BirthDoseAndTDF_SAgHighVL) && (cov_BirthDoseAndTDF_SAgHighVL==cov_BirthDoseAndTDF_EAgLowVL) ...
%                 && (cov_BirthDoseAndTDF_EAgLowVL==cov_BirthDoseAndTDF_SAgLowVL) && (cov_BirthDoseAndTDF_SAgLowVL==cov_BirthDoseAndTDF_SAgHighVL)  )
%         % PAP not differentiated by E or VL, so just use HBSAG
%         output.Dx_At_ANC_HBsAG = 1;
%         output.Dx_At_ANC_HBeAG = 0;
%         output.Dx_At_ANC_VL = 0; 
% 
% elseif (   (cov_BirthDoseAndTDF_EAgHighVL==cov_BirthDoseAndTDF_EAgLowVL) && (cov_BirthDoseAndTDF_SAgHighVL==cov_BirthDoseAndTDF_SAgLowVL) ...
%                 && (cov_BirthDoseAndTDF_SAgLowVL~=cov_BirthDoseAndTDF_EAgLowVL) && (cov_BirthDoseAndTDF_SAgHighVL~=cov_BirthDoseAndTDF_EAgHighVL)    )    
%         % PAP is differentiated only by E/S
%         output.Dx_At_ANC_HBsAG = 1;
%         output.Dx_At_ANC_HBeAG = 1;
%         output.Dx_At_ANC_VL = 0;  
% 
% 
% elseif (   (cov_BirthDoseAndTDF_SAgHighVL==cov_BirthDoseAndTDF_EAgHighVL) && (cov_BirthDoseAndTDF_SAgLowVL==cov_BirthDoseAndTDF_EAgLowVL) ...
%                 && (cov_BirthDoseAndTDF_SAgLowVL~=cov_BirthDoseAndTDF_SAgHighVL) && (cov_BirthDoseAndTDF_EAgLowVL~=cov_BirthDoseAndTDF_EAgHighVL) )
%          % PAP is differentiated only by VL   
%         output.Dx_At_ANC_HBsAG = 1;
%         output.Dx_At_ANC_HBeAG = 0;
%         output.Dx_At_ANC_VL = 1;         
% 
% elseif (   (cov_BirthDoseAndTDF_EAgHighVL~=cov_BirthDoseAndTDF_SAgHighVL) && (cov_BirthDoseAndTDF_SAgHighVL~=cov_BirthDoseAndTDF_EAgLowVL) ...
%                 && (cov_BirthDoseAndTDF_EAgLowVL~=cov_BirthDoseAndTDF_SAgLowVL) && (cov_BirthDoseAndTDF_SAgLowVL~=cov_BirthDoseAndTDF_SAgHighVL)  )
%         % PAP is differentiated by both E and VL
%         output.Dx_At_ANC_HBsAG = 1;
%         output.Dx_At_ANC_HBeAG = 1;
%         output.Dx_At_ANC_VL = 1;    
% 
% else
%         % Fail
%         assert(false)
% 
% end
% 
% 
% % Consider those who do not get BD
% if (0==cov_TDFOnly_EAgHighVL) && (0==cov_TDFOnly_SAgHighVL) && (0==cov_TDFOnly_EAgLowVL) && (0==cov_TDFOnly_SAgLowVL) 
%         % Zero coverage so do nothing
% 
% elseif (   (cov_TDFOnly_EAgHighVL==cov_TDFOnly_SAgHighVL) && (cov_TDFOnly_SAgHighVL==cov_TDFOnly_EAgLowVL) ...
%                 && (cov_TDFOnly_EAgLowVL==cov_TDFOnly_SAgLowVL) && (cov_TDFOnly_SAgLowVL==cov_TDFOnly_EAgHighVL) )
%         % PAP not differentiated by E or VL, so just use HBSAG
%         output.Dx_At_ANC_HBsAG = min(1,output.Dx_At_ANC_HBsAG+1);
% 
% elseif (   (cov_TDFOnly_EAgHighVL==cov_TDFOnly_EAgLowVL) && (cov_TDFOnly_SAgHighVL==cov_TDFOnly_SAgLowVL) ...
%                 && (cov_TDFOnly_SAgLowVL~=cov_TDFOnly_EAgLowVL) && (cov_TDFOnly_SAgHighVL~=cov_TDFOnly_EAgHighVL)     )
%         % PAP is differentiated only by E/S
%         output.Dx_At_ANC_HBsAG = min(1,output.Dx_At_ANC_HBsAG+1);
%         output.Dx_At_ANC_HBeAG = min(1,output.Dx_At_ANC_HBeAG+1);
% 
% elseif (   (cov_TDFOnly_SAgHighVL==cov_TDFOnly_SAgHighVL) && (cov_TDFOnly_SAgLowVL==cov_TDFOnly_SAgLowVL) ...
%                 && (cov_TDFOnly_SAgLowVL~=cov_TDFOnly_SAgHighVL) && (cov_TDFOnly_EAgLowVL~=cov_TDFOnly_EAgHighVL)  )
%         % PAP is differentiated only by VL   
%         output.Dx_At_ANC_HBsAG = min(1,output.Dx_At_ANC_HBsAG+1);
%         output.Dx_At_ANC_VL = min(1,output.Dx_At_ANC_VL+1);        
% 
% elseif (   (cov_TDFOnly_EAgHighVL==cov_TDFOnly_SAgHighVL) && (cov_TDFOnly_SAgHighVL==cov_TDFOnly_EAgLowVL) ...
%                 && (cov_TDFOnly_EAgLowVL==cov_TDFOnly_SAgLowVL) && (cov_TDFOnly_SAgLowVL==cov_TDFOnly_SAgHighVL) )
%         % PAP is differentiated by both E and VL
%         output.Dx_At_ANC_HBsAG = min(1,output.Dx_At_ANC_HBsAG+1);
%         output.Dx_At_ANC_HBeAG = min(1,output.Dx_At_ANC_HBeAG+1);
%         output.Dx_At_ANC_VL = min(1,output.Dx_At_ANC_VL+1);    
% 
% end
% 
% assert(isscalar(output.Dx_At_ANC_HBsAG))
% assert(isscalar(output.Dx_At_ANC_HBeAG))
% assert(isscalar(output.Dx_At_ANC_VL))



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% End of PAP Chunk 4
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% MP: I use this in resources_to_print (DALYs are *also* calculated in country_level_analyses.m in MJdV code that I don't use.
DALYs = make_daly_mat(output,num_years_simul,num_year_1980_2100,life_expectancy);
%% DALYs is 100 x 212

DALYs_summed = sum(DALYs,1);

if(store_results_as_text==1)
    if(stochas_run_str=="1")
        %disp("Making header.txt file")
        output_header = construct_header(agegroups_5yr, num_disease_states, num_sexes, num_treat_blocks);
        writelines(output_header, fullfile(basedir,'outputs',"header.txt"))
    end
    i_1950 = find(Time >= 1950, 1);
    input_keyBD = char(this_scenario.BD);  % Force char type
    if isKey(filetag_mappings.BD, input_keyBD)
    %if isKey(filetag_mappings.BD, this_scenario.BD)
        BD_filetag = filetag_mappings.BD(input_keyBD);
    else
        error('***ERROR: Unknown BD scenario "%s"', input_keyBD);
    end

    input_keyHepB3 = char(this_scenario.HepB3);  % Force char type
    if isKey(filetag_mappings.HepB3, input_keyHepB3)
        HepB3_filetag = filetag_mappings.HepB3(input_keyHepB3);
    else
        error('***ERROR: Unknown HepB3 scenario "%s"', input_keyHepB3);
    end

    input_keyPAP = char(this_scenario.PAP);  % Force char type
    if isKey(filetag_mappings.PAP, input_keyPAP)
        PAP_filetag = filetag_mappings.PAP(input_keyPAP);
    else
        error('***ERROR: Unknown PAP scenario "%s"', input_keyPAP);
    end

    input_keyANCscreen = char(this_scenario.ANCscreen);  % Force char type
    if isKey(filetag_mappings.ANCscreen, input_keyANCscreen)
        ANCscreen_filetag = filetag_mappings.ANCscreen(input_keyANCscreen);
    else
        error('***ERROR: Unknown ANCscreen scenario "%s"', input_keyANCscreen);
    end

    input_keyBirthCohortScreen = char(this_scenario.BirthCohortScreen);  % Force char type
    if isKey(filetag_mappings.BirthCohortScreen, input_keyBirthCohortScreen)
        BirthCohortScreen_filetag = filetag_mappings.BirthCohortScreen(input_keyBirthCohortScreen);
    else
        error('***ERROR: Unknown BirthCohortScreen scenario "%s"', input_keyBirthCohortScreen);
    end

    input_keyCommunityScreen = char(this_scenario.CommunityScreen);  % Force char type
    if isKey(filetag_mappings.CommunityScreen, input_keyCommunityScreen)
        CommunityScreen_filetag = filetag_mappings.CommunityScreen(input_keyCommunityScreen);
    else
        error('***ERROR: Unknown CommunityScreen scenario "%s"', input_keyCommunityScreen);
    end

    input_keyInFacilityOptOutScreen = char(this_scenario.InFacilityOptOutScreen);  % Force char type
    if isKey(filetag_mappings.InFacilityOptOutScreen, input_keyInFacilityOptOutScreen)
        InFacilityOptOutScreen_filetag = filetag_mappings.InFacilityOptOutScreen(input_keyInFacilityOptOutScreen);
    else
        error('***ERROR: Unknown InFacilityOptOutScreen scenario "%s"', input_keyInFacilityOptOutScreen);
    end

    input_keyDecentralisedServices = char(this_scenario.DecentralisedServices);  % Force char type
    if isKey(filetag_mappings.DecentralisedServices, input_keyDecentralisedServices)
        DecentralisedServices_filetag = filetag_mappings.DecentralisedServices(input_keyDecentralisedServices);
    else
        error('***ERROR: Unknown DecentralisedServices scenario "%s"', input_keyDecentralisedServices);
    end

    input_keyIntegratedServices = char(this_scenario.IntegratedServices);  % Force char type
    if isKey(filetag_mappings.IntegratedServices, input_keyIntegratedServices)
        IntegratedServices_filetag = filetag_mappings.IntegratedServices(input_keyIntegratedServices);
    else
        error('***ERROR: Unknown IntegratedServices scenario "%s"', input_keyIntegratedServices);
    end

    input_keyTxEligibility = char(this_scenario.TxEligibility);  % Force char type
    if isKey(filetag_mappings.TxEligibility, input_keyTxEligibility)
        TxEligibility_filetag = filetag_mappings.TxEligibility(input_keyTxEligibility);
    else
        error('***ERROR: Unknown TxEligibility scenario "%s"', input_keyTxEligibility);
    end

    input_keyTxType = char(this_scenario.TxType);  % Force char type
    if isKey(filetag_mappings.TxType, input_keyTxType)
        TxType_filetag = filetag_mappings.TxType(input_keyTxType);
    else
        error('***ERROR: Unknown TxType scenario "%s"', input_keyTxType);
    end

    input_keyFunctionalCure = char(this_scenario.FunctionalCure);  % Force char type
    if isKey(filetag_mappings.FunctionalCure, input_keyFunctionalCure)
        FunctionalCure_filetag = filetag_mappings.FunctionalCure(input_keyFunctionalCure);
    else
        error('***ERROR: Unknown FunctionalCure scenario "%s"', input_keyFunctionalCure);
    end

    % if(strcmp(this_scenario.BD,"ContImp"))
        %     scenario_BD_tag = "BDCI_";
        % elseif(strcmp(this_scenario.BD,"IFexpansion"))
        %     scenario_BD_tag = "BDIF_";
        % elseif(strcmp(this_scenario.BD,"OOFexpansion"))
        %     scenario_BD_tag = "BDOF_";
        % elseif(strcmp(this_scenario.BD,"IF_OOFexpansion"))
        %     scenario_BD_tag = "BDIO_";
        % elseif(strcmp(this_scenario.BD,"SQ"))
        %     scenario_BD_tag = "BDSQ_";
        % else
        %     fprintf("***ERROR - unknown BD scenario %s when generating output csv filename \n",this_scenario.BD)
        %     return
        % end
        % 
        % if(strcmp(this_scenario.HepB3,"ContImp"))
        %     scenario_HepB3_tag = "B3CI_";
        % elseif(strcmp(this_scenario.HepB3,"WHOtarget"))
        %     scenario_HepB3_tag = "B3WH_";
        % elseif(strcmp(this_scenario.HepB3,"SQ"))
        %     scenario_HepB3_tag = "B3SQ_";
        % else
        %     fprintf("***ERROR - unknown HepB3 scenario %s when generating output csv filename \n",this_scenario.HepB3)
        %     return
        % end


        % % Check if the input exists in the map
        % if isKey(PAP_file_tag, this_scenario.PAP)
        %     tags.PAP = mappings.PAP_to_tag(this_scenario.PAP);
        % 
        %     scenario_PAP_tag = PAP_file_tag(this_scenario.PAP);
        % else
        %     fprintf("***ERROR - unknown PAP scenario %s when generating output csv filename\n", this_scenario.PAP);
        %     return;
        % end

        % if(strcmp(this_scenario.PAP,"HVL_ContImp"))
        %     scenario_PAP_tag = "PAPCoI_";
        % elseif(strcmp(this_scenario.PAP,"HVL_targeted"))
        %     scenario_PAP_tag = "PAPHVL_";
        % elseif(strcmp(this_scenario.PAP,"PoC"))
        %     scenario_PAP_tag = "PAPPoC_";
        % elseif(strcmp(this_scenario.PAP,"SQ"))
        %     scenario_PAP_tag = "PAPStQ_";
        % else
        %     fprintf("***ERROR - unknown PAP scenario %s when generating output csv filename \n",this_scenario.PAP)
        %     return
        % end

        % if(strcmp(this_scenario.TxEligibility,"Current"))
        %     scenario_TxEligibility_tag = "TxECur_";
        % elseif(strcmp(this_scenario.TxEligibility,"PoC"))
        %     scenario_TxEligibility_tag = "TxEPoC_";
        % else
        %     fprintf("***ERROR - unknown TxEligibility scenario %s when generating output csv filename \n",this_scenario.TxEligibility)
        %     return
        % end
        % 
        % if(strcmp(this_scenario.TxType,"TDF"))
        %     scenario_TxType_tag = "TxTTD_";
        % elseif(strcmp(this_scenario.TxType,"LA"))
        %     scenario_TxType_tag = "TxTLA_";
        % elseif(strcmp(this_scenario.TxType,"SQ"))
        %     scenario_TxType_tag = "TxTSQ_";
        % else
        %     fprintf("***ERROR - unknown TxType scenario %s when generating output csv filename \n",this_scenario.TxType)
        %     return
        % end



    filename_scenario_tag = strcat(BD_filetag, HepB3_filetag, PAP_filetag, ANCscreen_filetag, BirthCohortScreen_filetag, CommunityScreen_filetag, InFacilityOptOutScreen_filetag, DecentralisedServices_filetag, IntegratedServices_filetag, TxEligibility_filetag, TxType_filetag, FunctionalCure_filetag);

    if(strcmp(sensitivity_analysis,"default"))
        fprintf("Default")        
        filename_results_csv = strcat('res_',ISO,'_',filename_scenario_tag,'run', stochas_run_str, '.csv');
    else
        filename_results_csv = strcat('results_',ISO,'_',filename_scenario_tag,'_',sensitivity_analysis,'_run', stochas_run_str, '.csv');
    end
    
    %%%size(results_to_print(:,i_1950:end))
    %%%size(Time(i_1950:end))
    %% The "4" below is used as follows - round( . , 4) rounds to 4 decimal places.
    writematrix(round([Time(i_1950:end);results_to_print(:,i_1950:end);DALYs_summed(i_1950:end)]',4),fullfile(basedir,'outputs',filename_results_csv));
end


end % end function HBVmodel_PPT

function output_labels=construct_header(agegroups, num_disease_states, num_sexes, num_treat_blocks)
    sex_labels = ["F","M"]; % F first in this model

    treat_labels = ["Undiagnosed","AppropriateManage","IncareNonadherent","OutOfCare"];
    assert(num_sexes==length(sex_labels))
    assert(num_treat_blocks==length(treat_labels))

    % Create labels for disease stage:
    D_labels = strings(1, num_disease_states); for i = 1:num_disease_states; D_labels(i) = "D" + string(i); end
    
    n_age_groups = max(agegroups);
    
    
    age_width = 5;  %% We are outputting in 5 year age groups.
    age_labels = strings(1, n_age_groups); 
    for i = 1:n_age_groups
        age_min = string((i-1)*age_width);
        age_max = string(i*age_width-1);
        age_labels(i) = "Age" + age_min + "_"+age_max;
    end

    %%output_labels = strings(num_disease_states,n_age_groups,num_sexes,num_treat_blocks);
    output_labels = "Year,";
    for t=1:num_treat_blocks
        for k=1:num_sexes
            for d=1:num_disease_states
                for a=1:n_age_groups
                    %%output_labels(d,a,k,t) = age_labels(a) + sex_labels(k) + "_" + D_labels(d) + treat_labels(t); 
                    temp_label = age_labels(a) + sex_labels(k) + "_" + D_labels(d) + treat_labels(t) +","; 
                    output_labels = output_labels+temp_label;
                end
            end
        end
    end
    %%output_labels = reshape(output_labels, [1,num_disease_states*n_age_groups*num_sexes*num_treat_blocks]);

    %% Incidence outputs:
    output_labels = output_labels + "Incidence_neonatal,";
    for a=1:n_age_groups
        temp_label = "Incid"+age_labels(a) +","; 
        output_labels = output_labels+temp_label;
    end

    %% Death outputs:
    for a=1:n_age_groups
        temp_label = "Death"+age_labels(a) +","; 
        output_labels = output_labels+temp_label;
    end

    %% Resources (for costing):
    output_labels = output_labels + "NBirthDose,NBD_MAP,NBD_CPAD,N_InfantVacc,N_PAP_EAgHVL,N_PAP_EAgLVL,N_PAP_SAgHVL,N_PAP_SAgLVL,N_screen_PAP,N_Tx_eligible,N_starting_treatment,N_onTx_adherent,N_onTx_nonadherent,n_becoming_functionally_cured_to_print,n_funct_cure_pathway_birthcohort,n_funct_cure_pathway_ANC,n_funct_cure_pathway_integratedtest,n_funct_cure_pathway_commscreen,DALYs,yld_1yr,Prev_Deaths_1yr";

               

end % End function output_labels
