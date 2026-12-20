%% To do:
%% - generate a file of out-of-facility births and read it in
%% - analyse time for BD scale-up (looks like 1-2 years mostly rather than 5 yrs)

%% Version of icl-hbv model modified for Cor-HepB projects by MP, December 2025.
%% Original code base (and current parameters from calibration) for the paper 
%% "The impact of the timely birth dose vaccine on the global elimination of hepatitis B"
%% de Villers et al, Nature Communications 2021.  
%% Incorporating vertical transmission (by VL) code from Nayagam et al, Lancet Gastroenterol Hepatol. 2023.

clear

MAKE_PARAMETER_FILE_MP = 0; % Set to 1 to write the input parameter files into a series of text files.
RUN_ON_CLUSTER = 0;     % When 1, look for a text file countries_to_run.txt to determine the range of countries to run.

%% Note these are specified elsewhere too - but I need them for p_ChronicCarriage.
num_sexes = 2;
num_treat_blocks = 4;


%% To remove to allow full run (labelled with TUTAJ):
%% num_stochas_runs = 2;
%% num_scenarios = 1;
%% sensitivity_analysis_list = {'default'};


% This script creates 4 x 200 = 800 results files, each of which is less than 20 MB in size.
% A single sensitivity analysis, which contains 110 countries, each containing 200 particles, will take about 600 hours (25 days) to run on a desktop computer.
% This script, which contains 4 sensitivity analyses, will therefore take about 100 days to run on a desktop computer.


currentFolder = pwd;
% MP: I have modified this to put all MatLab code in src/ as this is simpler.
%pat = fullfile('icl-hbv','src');
%if ~endsWith(currentFolder,pat)
%    warning(['Please run this script from within the folder ' pat])
%end
% fileparts() gives a file path one directory level up.
basedir = fileparts(currentFolder); % path for folder one level up from script.


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sets up number of scenarios, sensitivity analyses and stochastic runs: 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% MP: order of loops to be (from outermost to innermost loop):
% MP: Country; Run; Scenario
% Sensitivity analyses to run separately.

% MP: Number of stochastic runs per country x scenario x sensitivity analysis:
% MP: There are 200 runs from calibration so this is default. Use less for testing.
%TUTAJ:
%num_stochas_runs = 200;
num_stochas_runs = 10;


scenarios_to_run = readtable("../new_scenarios.csv");

%% Determine countries to run:
load(fullfile(basedir,'resources','ListOfISOs.mat')) % contains ListOfISOs
num_countries = length(ListOfISOs);

GHO_infacilitybirthproportion = readtable("../resources/GHO_in_facility_births_summary.csv");
GHO_infacilitybirthproportion.ISO = categorical(GHO_infacilitybirthproportion.ISO);
GHO_infacilitybirthproportion_map = containers.Map('KeyType','char','ValueType','double');
for country_num = 1:num_countries
    ISO = ListOfISOs{country_num};
    GHO_infacilitybirthproportion_map(ISO) = table2array(GHO_infacilitybirthproportion(GHO_infacilitybirthproportion.ISO==ISO,2));
end

ANC_coverage = readtable("../resources/ANC_coverage_data.csv");
ANC_coverage.ISO = categorical(ANC_coverage.ISO);
ANC_coverage_map = containers.Map('KeyType','char','ValueType','double');
for country_num = 1:num_countries
    ISO = ListOfISOs{country_num};
    ANC_coverage_map(ISO) = table2array(ANC_coverage(ANC_coverage.ISO==ISO,3))/100.0;
end

%% Used for scenario introducing ANC HBV testing (we use HIV testing as a proxy):
scenario_data_ANCHBVtestingbyage = readtable("../resources/p_ANCHIVtest_women_by_age.csv");
scenario_data_ANCHBVtestingbyage.ISO = categorical(scenario_data_ANCHBVtestingbyage.ISO);
% We pass the entire containers.Map to HBV model because we need the data
% by year and age group.
% scenario_data_ANCHBVtestingbyage_map = containers.Map('KeyType','char','ValueType','double');
% for country_num = 1:num_countries
%     ISO = ListOfISOs{country_num};
%     temp = table2array(scenario_data_ANCHBVtestingbyage(scenario_data_ANCHBVtestingbyage.ISO==ISO,3:end));
%     scenario_data_ANCHBVtestingbyage_map(ISO) = temp;
% end


%%
Polaris_diag_treat_coverage = readtable("../resources/treatment_cascade.csv");
Polaris_diag_treat_coverage.ISO = categorical(Polaris_diag_treat_coverage.ISO);
Polaris_diagnosis_coverage_map = containers.Map('KeyType','char','ValueType','double');
Polaris_treat_coverage_map = containers.Map('KeyType','char','ValueType','double');
Polaris_2016diagnosis_coverage_map = containers.Map('KeyType','char','ValueType','double');
for country_num = 1:num_countries
    ISO = ListOfISOs{country_num};
    p_diag = table2array(Polaris_diag_treat_coverage(Polaris_diag_treat_coverage.ISO==ISO,2));
    %% This is the fraction of ALL prevalent infections (I think chronic?) that are treated (regardless of diagnosis/eligibility).
    %% Evidence - for the UK https://www.gov.uk/government/publications/hepatitis-b-in-england/hepatitis-b-in-england-2025#reducing-hepatitis-b-related-mortality-by-increasing-diagnosis-and-treatment
    %% Figures 22+23 give number of entecavir/TDF as ~6131 +  9958 = 16089 people on treatment.
    %% 268,767 people living with hepatitis B. 16089/268767=6%, which is pretty close to the Polaris UK 2025 estimate of 7% (note that Polaris Dx estimate for the UK is 46%, slightly higher than in the UKHSA report of 43.6%)
    p_treat = table2array(Polaris_diag_treat_coverage(Polaris_diag_treat_coverage.ISO==ISO,3));
    p_diag2016 = table2array(Polaris_diag_treat_coverage(Polaris_diag_treat_coverage.ISO==ISO,4));
    %% Check that diagnosis rate currently is at least as good as in 2016:
    if(p_diag<p_diag2016)
        %% Current diagnosis data will be more reliable than 2016, so assume the 2016 value is the same as now.
        %% In data only LKA (Sri Lanka) didn't meet this condition (6% in 2016, 5% now)
        p_diag2016 = p_diag;
    end
    Polaris_diagnosis_coverage_map(ISO) = p_diag;
    Polaris_2016diagnosis_coverage_map(ISO) = p_diag2016;
    %% We want the conditional probability P(start treatment|diagnosed) - so we can strenghten diagnosis and (starting treatment|diagnosis) sepatrately
    %% Note that we *do* allow the conditional probabilities to be >1 (in reality testing can target those most likely to be eligible), so this is more like a RR.
    %% In the improve testing scenarios we will take this RR to be 1 or >1 (the latter with targetd testing)
    if(p_diag>0)
        Polaris_treat_coverage_map(ISO) = p_treat;
        assert(Polaris_treat_coverage_map(ISO)<=1)
    else
        Polaris_treat_coverage_map(ISO) = 0;
    end
end



%% We specify countries as a vector, using the index from ListOfISOs:
%% This allows us to specify certain countries.
%% This can either be hard-coded here or specified in a text file (the latter can be auto-generated by the job submission script if running on the South Ken HPC.
%% if running on the DIDE windows cluster, talk to Wes.
%% TUTAJ:
%i_start_country = 92;  % Thailand is 92
%i_end_country = 93;
if RUN_ON_CLUSTER==0
    %% 16: China; 30: Ethiopia; 36: Gambia; 92: Thailand.
    %%countries_to_run = [16,30,36,92];
    %%countries_to_run = 3:110;
    
    %% All broken countries:
    %%countries_to_run = [6, 8, 17, 34, 38, 47, 50, 52, 56, 70, 92];  %%
    %%countries_to_run = [1, 2];
    %% TUTAJ
    countries_to_run = 30;
    %%countries_to_run = [16,30];
else
    fileID = fopen('countries_to_run.txt','r');
    formatSpec = '%i';
    countries_to_run = fscanf(fileID,formatSpec); % Read in numbers of first and last country:
    %i_start_country = A(1);
    %i_end_country = A(2);
    fclose(fileID);
end




%% MP: currently there are no sensitivity analyses.
%% MP: scenarios are dealt with in country_level_analyses.m.
%TUTAJ:
sensitivity_analysis_list = {'default'};
%sensitivity_analysis_list = {'default','infant_100','treat_medium','treat_high'};
num_sensitivity_analyses = length(sensitivity_analysis_list);


% ListOfScenarios = {...
%     'Status quo infant & BD',...
%     'Status quo infant & BD expansion to 25%',...
%     'Status quo infant & BD expansion to 50%',...
%     'Status quo infant & BD expansion to 75%',...
%     'Status quo infant & BD expansion to 90%',...
%     'Status quo infant & BD drop 5 2020',...
%     'Status quo infant & BD drop 10 2020',...
%     'Status quo infant & BD drop 15 2020',...
%     'Status quo infant & BD drop 20 2020',...
%     'Status quo infant & BD delayed expansion 2023 to 2030',...
%     'Status quo infant & BD delayed expansion 2023 to 2033',...
%     'Status quo infant & BD delayed expansion 2025 to 2040'};
% num_scenarios = length(ListOfScenarios);
% assert(num_scenarios==12)


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Load parameters previously determined during calibration:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


load(fullfile(basedir,'resources','vaccination_coverages.mat')) % contains BD_table and HepB3_table
%% BD_table and HepB3_table are 194x40 tables. 
%% The 40 refers to years (I think). 194 is countries (including ones not modelled).
%% Note that the rows have the country names but this is suppressed by default when writing using writetable.

load(fullfile(basedir,'resources','reference_prevalences.mat')) % contains country_s_e_HCCdeaths_map
% country_s_e_HCCdeaths_map is a container map with 110 entries indexed by
% country name (e.g. ZWE).
% MP: as far as I can tell, it *does not* include HCC deaths. It just has
% HBsAg prevalence
% country_s_e_HCCdeaths_map("ZWE") is a struct with the following fields:
%   source_HBsAg: 'CDA'
%   HBsAg_prevs_year_1: 2016
%   country_HBsAg_prevalences_by_ages_mid_1_young_old: [0.0120 0.0850]
% I believe it's more complicated for a few countries (specifically China):
%   source_HBsAg: 'Cui'
%   HBsAg_prevs_year_1: 1992
%   country_HBsAg_prevalences_by_ages_mid_1_young_old: [0.0967 0.1005]
%   HBsAg_prevs_middle_year_1: [18×2 double]

load(fullfile(basedir,'resources','params_map.mat')) % contains params_map and dwvec
% dwvec: 1x15 vector, giving DALY weights (1 per model box) - note that one box is death.
% dwvec gets stuck in params in country_level_analyses.m
% in HBVmodel.m dwvec is *only* used in the following line:
% yld_1yr(k, ag, OutputEventNum-1) = sum( state_prev_vec .* demog.dwvec' );
% params_map:
% container map with 110 entries indexed by country name (e.g. ZWE). Each
% entry is a structure, e.g. params_map("ZWE") has the following fields:
%                       country_name: 'Zimbabwe'
%                Pop_byAgeGroups_1950: [100×2 double]    
%                    total_pop_female: [101×152 double]
%                      total_pop_male: [101×152 double]
%                                fert: [1000×212 double]
%                          sex_ratios: [1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 1.0300 … ] (1×212 double)
%                       net_migration: [-3.0200e-04 -3.0200e-04 -3.0200e-04 -3.0200e-04 -3.0200e-04 -3.0200e-04 -3.0200e-04 -3.0200e-04 … ] (1×212 double)
%                 MortalityRate_Women: [212×21 double]
%                   MortalityRate_Men: [212×21 double]
%                     CancerDeathRate: 0.5000
%          ClearanceRateWomenCoFactor: 1
%        Efficacy_BirthDoseVacc_HbSAg: 0.9500
%        Efficacy_BirthDoseVacc_HbEAg: 0.8300 ***WARNING*** This is overwritten in country_level_analyses.m by stochas_params_mat(stochas_run_num,end-1)
%                 Efficacy_InfantVacc: 0.9500 ***WARNING*** This is overwritten in country_level_analyses.m by stochas_params_mat(stochas_run_num,end)
% p_VerticalTransmission_HbSAg_NoIntv: 0.0762 ***WARNING*** This is overwritten in country_level_analyses.m by stochas_params_mat(stochas_run_num,country_start_col+2)
% p_VerticalTransmission_HbEAg_NoIntv: 0.9000
%                          beta_1to15: 1.0000e-03
%                          beta_5plus: 1.0000e-03
%                 ReducInTransmission: 0
%             YearReducInTransmission: 2100

load(fullfile(basedir,'resources','stochastic_parameters_mat.mat')) % contains stochas_params_mat
%% stochas_params_mat is a 200x883 matrix. The 200 refers to the number of stochastic runs. Columns are countries as follows:
%% First column of stochas_params_mat is a dummy parameter (it is the row number)
%% Columns 2-881 are then parameters for each country indexed as country_start_cols = 2:8:(1+num_countries*8);
%% So cols 2:9 are the stochastic parameters for Afghanistan etc:
%%    params.beta_U5, params.SpeedUpELoss_Beta, params.p_VerticalTransmission_HbSAg_NoIntv,
%%    params.cancer_rate_coeff,params.cirrh_rate_coeff, params.CancerRate_MenCoFactor, params.CirrhosisRate_MenCoFactor,
%%    params.PriorTDFTreatRate (if sensitivity_analysis in {'default','infant_100'})
%% The last 2 columns (882, 883) are params.Efficacy_BirthDoseVacc_HbEAg and params.Efficacy_InfantVacc (these are set in country_level_analyses.m)


load(fullfile(basedir,'resources','treatment_2016_map.mat')) % contains num_in_treatment_2016_map and pop_size_HBsAg_treatment_map
 
%% num_in_treatment_2016_map:
%  A container map with 110 entries indexed by country name (e.g. ZWE). Each
% entry is a double (one number!) - npte that this is just used as a check
% in country_level_analyses.m (in_treatment_2016_CDA==pop_size_HBsAg_treatment_2016_vec(5)

%% pop_size_HBsAg_treatment_map: 
% A container map with *only* 66 entries (so a subset of the 110 countries) indexed by country name (e.g. ZWE). 
% Each entry is 5 numbers. In country_level_analyses.m we have the
% following code:
%% pop_size_HBsAg_treatment_2016_vec = pop_size_HBsAg_treatment_map(ISO);
%% HBsAg_treat_cov_all_ages = pop_size_HBsAg_treatment_2016_vec(4);
%% assert(in_treatment_2016_CDA==pop_size_HBsAg_treatment_2016_vec(5)).
%% So (if it exists) it is used to set the (2016???) HBsAg_treat_cov_all_ages (which is the 4th number). The 5th number is a check. 
%% The remaining numbers are ignored.

load(fullfile(basedir,'resources','treatment_rates_map.mat')) % contains treatment_rates_map



%% WUENIC DATA DOWNLOADED 9 FEB 2026:
%% Source: https://immunizationdata.who.int/global/wiise-detail-page/hepatitis-b-vaccination-coverage?GROUP=Countries&ANTIGEN=HEPB_BD&YEAR=&CODE=
%% BD and Hep B3 coverage data:
if(RUN_ON_CLUSTER==0)
    %%WUENIC2025BDdata = readtable('C:\Users\mpickles\OneDrive - Imperial College London\Dropbox_copy\Hepatitis B\Data\Hepatitis B vaccination coverage 2026-17-02_BD.xlsx','Sheet','Sheet1');
    %%WUENIC2025HepB3data = readtable('C:\Users\mpickles\OneDrive - Imperial College London\Dropbox_copy\Hepatitis B\Data\Hepatitis B vaccination coverage 2026-17-02_HepB3.xlsx','Sheet','Sheet1');  
    WUENIC2025BDdata = readtable('C:\Users\mpickles\OneDrive - Imperial College London\Dropbox_copy\Hepatitis B\Data\WUENIC\WUENIC2025_HepB_BD_vaccination_coverage.xlsx','Sheet','Data');
    WUENIC2025HepB3data = readtable('C:\Users\mpickles\OneDrive - Imperial College London\Dropbox_copy\Hepatitis B\Data\WUENIC\WUENIC2025_HepB3_vaccination_coverage.xlsx','Sheet','Data');  
    Countrylevel_intervention_params = readtable('C:\Users\mpickles\OneDrive - Imperial College London\Dropbox_copy\Hepatitis B\Modelling\Intervention_parameters.xlsx','Sheet','CountryParameters');
    Global_intervention_params        = readtable('C:\Users\mpickles\OneDrive - Imperial College London\Dropbox_copy\Hepatitis B\Modelling\Intervention_parameters.xlsx','Sheet','GlobalParams');
    %% Start + end of different interventions:
    Global_intervention_time_params   = readtable('C:\Users\mpickles\OneDrive - Imperial College London\Dropbox_copy\Hepatitis B\Modelling\Intervention_parameters.xlsx','Sheet','GlobalParamsTimes');
    
else
    WUENIC2025BDdata = readtable(fullfile(basedir,'resources','WUENIC2025_HepB_BD_vaccination_coverage.xlsx'),'Sheet','Data');
    WUENIC2025HepB3data = readtable(fullfile(basedir,'resources','WUENIC2025_HepB3_vaccination_coverage.xlsx'),'Sheet','Data');
    %% Parameters related to different intervention scenarios (19 July 2026):
    Countrylevel_intervention_params = readtable(fullfile(basedir,'resources','Intervention_parameters.xlsx'),'Sheet','CountryParameters');
    Global_intervention_params       = readtable(fullfile(basedir,'resources','Intervention_parameters.xlsx'),'Sheet','GlobalParams');
    %% Start + end of different interventions:
    Global_intervention_time_params  = readtable(fullfile(basedir,'resources','Intervention_parameters.xlsx'),'Sheet','GlobalParamsTimes');
end
WUENIC2025BDdata = WUENIC2025BDdata(WUENIC2025BDdata.COVERAGE_CATEGORY=="WUENIC", :);
WUENIC2025BDdata = removevars(WUENIC2025BDdata,["GROUP","NAME","ANTIGEN","ANTIGEN_DESCRIPTION","COVERAGE_CATEGORY","COVERAGE_CATEGORY_DESCRIPTION","TARGET_NUMBER","DOSES"]);

WUENIC2025HepB3data = WUENIC2025HepB3data(WUENIC2025HepB3data.COVERAGE_CATEGORY=="WUENIC", :);
WUENIC2025HepB3data = removevars(WUENIC2025HepB3data,["GROUP","NAME","ANTIGEN","ANTIGEN_DESCRIPTION","COVERAGE_CATEGORY","COVERAGE_CATEGORY_DESCRIPTION","TARGET_NUMBER","DOSES"]);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Set up parameters - first set parameters that are set by hand in code:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Time- and age-related parameters:
start_year = 1890;
%%end_year = start_year + num_years_simul;
%end_year = 2101;
end_year = 2040;
num_years_simul = end_year-start_year; % must go up to e.g. year 2101 to get incidence readings up to year 2100

num_year_divisions = 10; %% Make sure this is a multiple of 10.
%%assert(rem(log10(num_year_divisions),1)==0) % ensure that num_year_divisions is a multiple of 10
assert(mod(num_year_divisions,10)==0) % ensure that num_year_divisions is a multiple of 10
% log10(1) = 0, log10(10) = 1, log10(100) = 2, etc.
% rem(x,1) gives 0 if x is an integer
dt = 1/num_year_divisions; % time step

ages = 0:dt:(100 - dt); % The age group at the beginning of each compartment; with dt=0.1 this is a 1 x 1000 double; [0 0.1 0.2 ... 99.8 99.9]
num_age_steps = length(ages); % Number of age-categories (assuming max age is 100 years (i.e. oldest person we see at the start of an iteration is aged 100-dt)

%% Used in cost-effectiveness outputs:
%% Note - life_expectancy has to be an integer (it is used as an index in make_daly_mat.m)
life_expectancy = 85; % the approximate life-expectancy at birth for persons in Japan and the highest life-expectnacy in the world, which is often taken as the benchmark


%% Now model states. Note that these aren't actually used in the model code - I think in the figure drawing matlab script.
Snames = {
    'Susceptible', ... % 1
    'HBV: Immune Tolerant', ... % 2
    'HBV: Immune Reactive', ... % 3
    'HBV: Asymptomatic Carrier', ... % 4
    'HBV: Chronic Hep B', ... % 5
    'HBV: Comp Cirrhosis', ... % 6
    'HBV: Decomp Cirrhosis', ... % 7
    'HBV: Liver Cancer', ... % 8
    'HBV: Immune (Rec. or vacc.)', ... % 9
    'HBV: TDF-Treatment', ... % 10
    'Prematurely dead due to HBV', ... % 11
    'Functional cure pathway', ... % 12
    'Functional cure', ...  % 13
    'Non-severe acute', ...  % 14
    'Severe acute' ...  % 15
    }; % 1 x 15 cell array

%% Indices for the natural history structure (note that in HBVmodel.m we copy these into individual vars e.g. i_Susc for speed).
i_natural_hist = struct('Susc', 1,...
    'ImmTol', 2,...     % 'HBV: Immune Tolerant' : HBeAg+ with very high HBV DNA (>1e6IU/ml), normal ALT
    'ImmReact', 3,...     % 'HBV: Immune Reactive' :  HBeAg+ with high HBV DNA (>20000IU/ml), elevated ALT
    'AsymptCarr', 4,...   % 'HBV: Asymptomatic Carrier': HBeAg- low/undetectable HBV DNA, normal ALT
    'Chronic', 5,...      % 'HBV: Chronic Hep B': HBeAg-, moderate to high HBV DNA levels, fluctuating/persistently elevated ALT 
    'CompCirr', 6,...     % 'HBV: Comp Cirrhosis',
    'DecompCirr', 7,...   % 'HBV: Decomp Cirrhosis',
    'HCC', 8,...          % 'HBV: Liver Cancer',
    'Immune', 9,...       % 'HBV: Immune (Rec. or vacc.)',
    'TDFtreat_LEGACY', 10,...    % 'HBV: TDF-Treatment', ... % 10    - NOT CURRENTLY USED (LEGACY CODE)
    'HBVdeath', 11,...    % 'Prematurely dead due to HBV', ... % 11
    'i_funct_cure_path', 12,...    % 'Functional cure pathway', ... % 12  - repurposed from '3TC-Treatment'
    'i_funct_cure', 13,...   % 'Functional cure', ...  % 13 - repurposed from 'Failed 3TC-Treatment'
    'NonSevAcute', 14,... % 'Non-severe acute', ...  % 14
    'SevereAcute', 15,... % 'Severe acute' ...  % 15
    'n_nathist_states', 15); %% Number of modelled natural history states

num_nathist_states = i_natural_hist.n_nathist_states;
assert(num_nathist_states==15) % 15 disease states
% i_Susc = 1;         % 'Susceptible', 
% i_ImmTol = 2;       % 'HBV: Immune Tolerant',
% i_ImmReact = 3;     % 'HBV: Immune Reactive',
% i_AsymptCarr = 4;   % 'HBV: Asymptomatic Carrier',
% i_Chronic = 5;      % 'HBV: Chronic Hep B',
% i_CompCirr = 6;     % 'HBV: Comp Cirrhosis',
% i_DecompCirr = 7;   % 'HBV: Decomp Cirrhosis',
% i_HCC = 8;          % 'HBV: Liver Cancer',
% i_Immune = 9;       % 'HBV: Immune (Rec. or vacc.)',
% i_TDFtreat = 10;    % 'HBV: TDF-Treatment',
% i_HBVdeath = 11;    % 'Prematurely dead due to HBV', ... % 11
% i_funct_cure_path = 12;    % 'Functional cure pathway', ... % 12
% i_funct_cure = 13;   % 'Functional cure', ...  % 13
% i_NonSevAcute = 14; % 'Non-severe acute', ...  % 14
% i_SevereAcute = 15; % 'Severe acute' ...  % 15

i_sexes = struct('F', 1, 'M', 2, 'n_sexes',2);

i_care = struct('undiagnosed', 1,...  % Undiagnosed (or never infected)
    'appropriate_management', 2,...   % following diagnosis, gets appropriate management (monitoring if ineligible, on treatment and adherent if eligible)
    'incare_nonadherent', 3,...       % following diagnosis, has sub-optimal management or goes on treatment but is non-adherent.
    'outofcare', 4,...                % following diagnosis, drops out of care. Would need new technology/guidelines to improve outcome to another compartment (e.g. treat-all
    'n_care_blocks', 4); 


theta = 0.01; % proportion of persons newly infected that develop severe symptoms (i.e. go to 15 rather than 14) during acute infection
CFR_Acute = 0.05; % proportion of people with severe acute infection (15) that die from severe acute infection
rate_6months = 2; % the rate necessary to move everyone out of acute states (14 and 15) into State 2 (Immune Tolerant) in 6 months

ECofactor = 15; % Multiple for rate of transmission for horizontal transmission with HbEAg vs HbSAg
% epsilon_2 and epsilon_3 in Table S2, p. 6 of the appendix to the publication



%% MP added these although they are added to params below:
SpeedUpELoss_F = 9.5;   %% Along with SpeedUpELoss_Beta (which is in params from calibration), this modifies the 
                        %% transition rate immune tolerant -> immune reactive -> asymptomatic (2,3) and (3,4) to be age-specific.

%% Note that CancerRate_WomenCoFactor and CirrhosisRate_WomenCoFactor have equivalents for men that are in stochas_params_mat()
CancerRate_WomenCoFactor = 1; %% Alters rate of transition to HCC from any state which can transition to HCC.
CirrhosisRate_WomenCoFactor = 1;    %% Alters rate of transiton to state 6 (Comp cirr) from states 3 (imm react) or 5 (chronic).


% Progression parameters - note that some of these are further modified in country_level_analyses.m as follows:
% Prog() gives basic (identical across age, gender and treatment) progression rates between disease states
% We then use Prog() to populate Transitions(), which is then further modified according to age, gender and treatment. 
% See notes below for which entries in Prog() get modified.
% Transitions() is what is actually used in the disease progression part of the model.
%% In HBVmodel.m we will use a copy of Prog that can be modified by scenario.
%% Finally - note that certain transitions are dealt with separately:
% Infection, starting treatment. 
Prog = zeros(num_nathist_states, num_nathist_states); % Non-Age Specific Prog parameters stored as (from, to)

% Fill-in transitions from Immune Tolerant:
Prog(2, 3) = 0.1;   % Immune tolerant to Immune reactive.  Note - this is adjusted by AgeSpecELossFunction in country_level_analyses.m 
% Set in Transitions() - Immune Tolerant to HCC (2, 8): {AgeSpecificProgToCancer}   (in country_level_analyses.m)

% Fill-in transitions from Immune Reactive:
Prog(3, 4) = 0.05;  % Immune Reactive to Asymptomatic Carrier. Note - this is adjusted by AgeSpecELossFunction in country_level_analyses.m 
Prog(3, 5) = 0.005; % Immune Reactive to Chronic Hep B. Note - this is adjusted by indicator_vec in country_level_analyses.m
Prog(3, 6) = 0.028; % Immune Reactive to Comp Cirrhosis. Note - this is age factor in country_level_analyses.m
% Set in Transitions() - Immune Reactive to HCC (3, 8):  {2 * AgeSpecificProgToCancer}   (in country_level_analyses.m)

% Fill-in constant transitions from Asymptomatic Carrier:
Prog(4, 5) = 0.01;  % Asymptomatic Carrier to Chronic Hep B.
Prog(4, 9) = 0.01;  % Asymptomatic Carrier to Immune (Rec. or vacc.). In country_level_analyses.m this is modified to include a sex-specific co-factor params.ClearanceRateWomenCoFactor
% Set in Transitions() - Asymptomatic Carrier: to HCC (4, 8):  {0.5 * AgeSpecificProgToCancer}   (in country_level_analyses.m)

% Fill-in transitions from Chronic Hep B:
Prog(5, 6) = 0.04;  % Chronic Hep B to Comp Cirrhosis. Note - this is adjusted by age factor in country_level_analyses.m
% Set in Transitions() - Chronic Hep B to HCC (5, 8):  {2 * AgeSpecificProgToCancer}   (in country_level_analyses.m)

% Fill-in transitions from Compensated Cirrhosis:
Prog(6, 7) = 0.04;  % Comp Cirrhosis to Decomp Cirrhosis.
Prog(6, 11) = 0.04; % Comp Cirrhosis to HBV death.
% Set in Transitions() - Compensated Cirrhosis to HCC (6, 8):  {13 * AgeSpecificProgToCancer}   (in country_level_analyses.m)

% Fill-in transitions from Decompensated Cirrhosis:
Prog(7, 8) = 0.04;  % Decomp Cirrhosis to HCC.
Prog(7, 11) = 0.30; % Decomp Cirrhosis to HBV death.

% Fill-in transitions from Liver Cancer:
%% WADA:
%% This is now done in country_leel_analyses.m.
%%Prog(8, 11) = params.CancerDeathRate;  % HCC to HBV death.

% Fill-in transition from TDF-Treatment:
Prog(10, 11) = 0.001; % TDF-Treatment to HBV death.

% Fill-in transition from "functional cure pathway":
Prog(12, 13) = 0.5;   % "functional cure pathway" to "functional cure" - i.e. 1/time to functional cure. Hou NEJM 2026 - 6 months stable NA, then 24 weeks Bepi+NA, with a further 24-48 weeks NA only. So take 2 yrs, i.e. rate 0.5/yr.

% Fill-in transition from functional cure to HCC or death
Prog(13, 8) = 0.001;   % Functional cure to HCC. PLACEHOLDER - assume for now same rate as HBV death from TDF (given how small number is, the time spent in HCC doesn't make much difference).
Prog(13, 11) = 0.0;   % Functional cure to HBV death. Assume for now functional cure has to progress to HCC.

% Fill-in transition from Severe acute to death
Prog(15, 11) = CFR_Acute * rate_6months;

%% Other acute transitions (set in Transitions() in country_level_analyses.m):
% Non-severe acute to Immune Tolerant:        {p_ChronicCarriage * rate_6months}
% Non-severe acute to Immune (Rec. or vacc.): {(1 - p_ChronicCarriage) * rate_6months}
% Severe acute to Immune Tolerant:            {p_ChronicCarriage * (1 - CFR_Acute) * rate_6months}
% Severe acute to Immune (Rec. or vacc.):     {(1 - p_ChronicCarriage) * (1 - CFR_Acute) * rate_6months}


%% Note that the MTCT intervention effectivenesses (or equivalently modified vert trans probabilites) are now in PAP_VL_params.
%% Efficacy of the mother being on treatment (interferon or TDF) preventing mother-to-child transmission (MTCT):
%% Note that this is for births without BD. BD+treatment is dealt with separately in p_VerticalTransmission_Tr_BirthDoseVacc.
%% Efficacy_Treatment_MTCT = 0.98;  %% Not used 11 Apr 2026 (effectiveness all moved into PAP_VL_params).

%% Probability of MTCT when the mother is on treatment and BD is given:
%% p_VerticalTransmission_Tr_BirthDoseVacc = 0.005;  %% Not used 11 Apr 2026 (effectiveness all moved into PAP_VL_params).
%% Probability of MTCT when the mother is on treatemnt and BD is given through MAP or CPAD:
%% p_VerticalTransmission_Tr_BirthDose_MAP_CPAD = 0.005;  %% Was a placeholder. Not used 11 Apr 2026 (effectiveness all moved into PAP_VL_params).


% Probability that an infant <0.5 becomes a chronic carrier
p_infant_becomes_chronic_carrier = 0.885;


% risk of chronic carriage due to horizontal and vertical transmission
% This is an "anonymous" function - similar to inline function in C (matlab
% has inline functions but recommends anonymous functions as more secure and faster).
risk_ages_edmunds_func = @(age) exp(-0.645*age^(0.455));


% does not differ over disease stages
% 4 dimensions necessary so that it can be multiplied by X
risk_p_ChronicCarriage = arrayfun(@(xx) risk_ages_edmunds_func(xx), ages(:,ages>0.5));
%% The first "1" below is because we use it for one stage progression at a time. 
%% The second "1" is because risk_p_ChronicCarriage already is by age group (for age>0.5) before it is repeated.
%% We then deal with infants <=0.5 below.
risk_p_ChronicCarriage = repmat(risk_p_ChronicCarriage, 1, 1, num_sexes, num_treat_blocks);

% Set up the probability that an individual becomes a chronic carrier given
% they get infected at a specific age, their sex, and *accessible* (whether
% can be reached by treatment progs, 1=no, 2=yes).
p_ChronicCarriage = p_infant_becomes_chronic_carrier * ones(1, num_age_steps, num_sexes, num_treat_blocks);
p_ChronicCarriage(:, ages>0.5, :, :) = risk_p_ChronicCarriage;



%% Stick some parameters in params_map:
for country_num = 1:num_countries
    ISO = ListOfISOs{country_num};
    temp = params_map(ISO); % MatLab can't deal with direct modification of params_map(ISO)
    temp.dwvec = dwvec;     %% DALY weights
    
    temp.SpeedUpELoss_F = SpeedUpELoss_F;
    temp.CancerRate_WomenCoFactor = CancerRate_WomenCoFactor;
    temp.CirrhosisRate_WomenCoFactor = CirrhosisRate_WomenCoFactor;    

    %% MAP and CPAD efficacies when SAg+ or EAg+
    temp.efficacy_MAP_HbSAg = 0.85;      %% Placeholder assumption
    temp.efficacy_MAP_HbEAg = 0.7;      %% Placeholder assumption
    temp.efficacy_CPAD_HbSAg = 0.9;    %% Placeholder assumption
    temp.efficacy_CPAD_HbEAg = 0.75;    %% Placeholder assumption

    %% Now get rid of these (previously this was done in country_level_analyses.m) - they are overwritten later on.
    temp = rmfield(temp,'Efficacy_BirthDoseVacc_HbEAg'); %% Now set in country_level_analyses.m as stochas_params_mat(stochas_run_num,end-1).
    temp = rmfield(temp,'Efficacy_InfantVacc'); %% Now set in country_level_analyses.m as stochas_params_mat(stochas_run_num,end).

    params_map(ISO) = temp;    
end
            



if MAKE_PARAMETER_FILE_MP == 1
    write_parameter_txt_files(ListOfISOs, BD_table, HepB3_table, country_s_e_HCCdeaths_map, dwvec, ...
    params_map, stochas_params_mat, num_in_treatment_2016_map, treatment_rates_map, num_countries);
end

%% MP: could move treatment_boundaries_vec here (but it's a function of sensitivity_analysis so needs to be done in that loop).
% treatment_boundaries_vec contains the following (NOTE - this is *not* a complete list, but only treatment_boundaries_vec([1 2 3 5]) are used in the code:
% (1) treatment year, 
% (2) rate to keep number of people in treatment constant,
% (3) rate to have 40% of eligible people in treatment by 2030, whether the constant rate is less than the 40% rate
% (5) rate to have 80% of eligible people in treatment by 2030, whether the 40% rate is less than the 80% rate




assert(num_countries==110)

%TUTAJ:
%num_countries = 3;

% variables for importing values for the 7 fitted parameters for a particular country-particle combination
country_start_cols = 2:8:(1+num_countries*8); % there are 1 + num_countries*8 + 2 columns in stochas_params_mat



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% NOW LOOP-SPECIFIC STUFF:
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%filename_diaries = 'diary_countries.out';
%%diary(fullfile(basedir,'outputs',filename_diaries))
% writes a copy of all subsequent keyboard input and the resulting output (except it does not include graphics) to the named file
% if the file already exists, output is appended to the end of the file


begin_time_run = datetime('now');
%outstring = sprintf('This analysis started at %s', string(begin_time_run));
%disp(outstring);
disp(append('This analysis started at ', string(begin_time_run)));

disp(append('Number of sensitivity analyses: ', num2str(num_sensitivity_analyses)));
%%disp(append('Number of scenarios: ',num2str(num_scenarios)));
%%disp(append('Number of countries: ', num2str(length(countries_to_run))));
fprintf('Countries to run: ')
for z=1:length(countries_to_run)
    fprintf("%i ",countries_to_run(z));
end
fprintf("\n")
disp(append('Number of runs per country: ', num2str(num_stochas_runs)));

sensitivity_analysis_hours_vec = repmat(duration(0,0,0),1,num_sensitivity_analyses);


for sensitivity_analysis_num=1:num_sensitivity_analyses


    sensitivity_analysis = sensitivity_analysis_list{sensitivity_analysis_num};
    %%disp(append('Sensitivity analysis: ',sensitivity_analysis));


    if(num_sensitivity_analyses>1)
        begin_time_sensitivity_analysis = datetime('now');
        disp(append('The "',sensitivity_analysis,'" sensitivity analysis started at ', string(begin_time_sensitivity_analysis)));
    end

    for stochas_run=1:num_stochas_runs

        country_level_analyses(scenarios_to_run, ...
            sensitivity_analysis,num2str(stochas_run),...
            ListOfISOs,countries_to_run,...
            BD_table,HepB3_table,...
            num_in_treatment_2016_map,pop_size_HBsAg_treatment_map,treatment_rates_map,...
            country_s_e_HCCdeaths_map,...
            params_map,stochas_params_mat,country_start_cols,...
            WUENIC2025BDdata, WUENIC2025HepB3data, ...
            Countrylevel_intervention_params, Global_intervention_params, Global_intervention_time_params, ...
            GHO_infacilitybirthproportion_map, ANC_coverage_map, ...
            Polaris_diagnosis_coverage_map, Polaris_2016diagnosis_coverage_map, ...
            basedir,i_natural_hist,i_sexes, i_care,...
            num_year_divisions,dt,ages,num_age_steps,start_year,num_years_simul,end_year,...
            theta,CFR_Acute,rate_6months,ECofactor,p_ChronicCarriage,life_expectancy,...
            Prog, scenario_data_ANCHBVtestingbyage)
            %% Arguments moved into PAP_VL_params (with modifications by VL) Efficacy_Treatment_MTCT, p_VerticalTransmission_Tr_BirthDoseVacc, p_VerticalTransmission_Tr_BirthDose_MAP_CPAD,

    end

    if(num_sensitivity_analyses>1)
        time_taken_for_sensitivity_analysis = datetime('now') - begin_time_sensitivity_analysis;
        disp(append('The duration of this sensitivity analysis (',sensitivity_analysis,') was ',char(time_taken_for_sensitivity_analysis),' hh:mm:ss.\n\n'));
        sensitivity_analysis_hours_vec(sensitivity_analysis_num) = time_taken_for_sensitivity_analysis;
        assert(all(sensitivity_analysis_hours_vec(1:sensitivity_analysis_num)>0))
        average_time_per_sensitivity_analysis = mean(sensitivity_analysis_hours_vec(1:sensitivity_analysis_num));
        num_sensitivity_analyses_left = num_sensitivity_analyses - sensitivity_analysis_num;
        mean_time_left = num_sensitivity_analyses_left * average_time_per_sensitivity_analysis;
        %%min_time_per_sensitivity_analysis = min(sensitivity_analysis_hours_vec(1:sensitivity_analysis_num));
        %%min_time_left = num_sensitivity_analyses_left * min_time_per_sensitivity_analysis;
        %%max_time_left = num_sensitivity_analyses_left * max_time_per_sensitivity_analysis;
        %%max_time_per_sensitivity_analysis = max(sensitivity_analysis_hours_vec(1:sensitivity_analysis_num));
        if num_sensitivity_analyses_left>0
            disp(append('There are ',num2str(num_sensitivity_analyses_left),' sensitivity analyses left, which will take about ',char(mean_time_left),' hh:m:ss.'));
        end
    end
    
end

end_time_run = datetime('now');
%disp(end_time_run)
time_taken_for_run = end_time_run - begin_time_run;
disp(append('Run ended at ',char(end_time_run),'. The duration of this analysis was ',char(time_taken_for_run),' hh:mm:ss.\n'));


%%diary off


