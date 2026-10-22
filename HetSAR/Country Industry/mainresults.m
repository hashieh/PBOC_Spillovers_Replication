%% 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Heterogeneous SAR Estimates for Shieh & Sanyal (2026)
% Last Modified: Oct 8th, 2026
% Authors: Anirban Sanyal and Harrison Shieh
% The main code taken from Giovanni & Hale (2021) and customized
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
% Instruction for running the code
% Data inputs:
% - Balanced panel data of returns (country X sector X Time)
% - Input - output table (across time points)
% 
% All parameters used for this analysis is collected through user prompt
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Primary functions used in this code
% Sample preparation: sample_prep
% Data preparation for SAR: spregs_prep_fn
% Heterogeneous SAR Estimation: spregs_run_fn
% Wild bootstrap: spregs_bs_fn 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% ==================================
% Important parameters:
%
% Upstream/downstream flag (Prompt)
% IO table (Prompt)
% Standard errors: observation-level Mammen wild bootstrap
% Decompositions: LeSage-Pace and AAK reported together
%
% Change number of iterations of wild bootstrap from line 74
%
% ==================================

clear all
close all

global ymin ymax yomit IOY I N K T y_mi_s y_m_s A_s alpha_s m_eps csR_cty ...
   year_s TAU_s dir_returns dir_wiod dir_mat dir_output rep savename flag BWild dat fn1 fn


%% Set parameters to run code

ProjectDir = fileparts(mfilename('fullpath'));
if isempty(ProjectDir)
    ProjectDir = pwd;
end
SubroutineDir = fullfile(ProjectDir,'subroutines');
addpath(SubroutineDir)

% Raw inputs and this entry script are stored in the Country Industry
% folder. Helper functions are in subroutines, and generated MATLAB and CSV
% outputs are stored in output, regardless of MATLAB's working directory.
dir_returns = ProjectDir;
dir_wiod = ProjectDir;
dir_mat = SubroutineDir;
dir_output = fullfile(ProjectDir,'output');
if ~exist(dir_output,'dir')
    mkdir(dir_output)
end

% Information for running bootstrap: output name and reps.

savename = 'MainResults';

prompt = {'Select number of iterations for wild bootstrap'};
dlgtitle = 'Number of iterations';
dims = [1 80];
definput = {'1000'};
opts.Interpreter = 'tex';
answer = inputdlg(prompt,dlgtitle,dims,definput,opts);

rep = str2double(answer);

%% Pick a time period: 

ymin = 2009;      % First year of regression sample
ymax = 2019;      % Last year of regression sample
yomit = NaN;      % No year omitted

list = {'2009','Average','2019'};
[indx, tf] = listdlg('PromptString', 'Select the year of IO table', ...
                     'SelectionMode', 'single', ...
                     'ListString', list);

IOY = list(indx);       % Year of IO matrix to use
IOY = str2double(IOY);

if IOY == 2009
    fn = fullfile(dir_returns,'A_IC_2009_UPSTREAM.mat');
elseif IOY == 2019
    fn = fullfile(dir_returns,'A_IC_2019_UPSTREAM.mat');
else
    fn = fullfile(dir_returns,'A_IC_AVG_UPSTREAM.mat');
end

fn1 = fn;

% Load and validate the IO matrix once. Existing replication files store
% MRIOAggregateNoBRHKVN as a MATLAB table with an index column, while the
% portable R builder stores it as a numeric 77 x 77 matrix. Support both
% formats and pass the same raw 77 x 77 values to sample_prep.
IOInput = load(fn1,'MRIOAggregateNoBRHKVN');
if ~isfield(IOInput,'MRIOAggregateNoBRHKVN')
    error('IO file %s must contain a variable named MRIOAggregateNoBRHKVN.',fn1)
end

A_IC_s = IOInput.MRIOAggregateNoBRHKVN;
if istable(A_IC_s)
    A_IC_s = table2array(A_IC_s);
elseif ~isnumeric(A_IC_s)
    error('MRIOAggregateNoBRHKVN in %s must be a MATLAB table or numeric matrix.',fn1)
end

% Legacy MATLAB-created files include a leading 1:77 index column. New
% R-created files contain only the raw 77 x 77 IO matrix.
if isequal(size(A_IC_s),[77 78])
    if ~isequal(A_IC_s(:,1),(1:77)')
        error('The leading column in %s is not the expected 1:77 row index.',fn1)
    end
    A_IC_s = A_IC_s(:,2:end);
elseif ~isequal(size(A_IC_s),[77 77])
    error('IO matrix in %s must be 77 x 77, or 77 x 78 with a leading row index.',fn1)
end

if any(~isfinite(A_IC_s(:)))
    error('IO matrix in %s contains missing or non-finite values.',fn1)
end
clear IOInput

%% Load all raw data and define sample data

fn = fullfile(dir_returns,'CountryIndustryReturns_Balanced.csv');
dat = readtable(fn);
Ind = unique(dat.industry_i);
Country = unique(dat.countryISO);

I = size(Ind,1);       % number of initial sectors with returns data
N = size(Country,1);       % number of countries with returns data

% flag = 1 for upstream and flag = 0 for downstream

clear list;
list = {'Upstream','Downstream'};
[indx, tf] = listdlg('PromptString', 'Select the type', ...
                     'SelectionMode', 'single', ...
                     'ListString', list);
flag = 0;

if list(indx) == "Upstream"
    flag = 1;
else 
    flag = 0;
end

sample_prep;

% Construct metadata labels only after sample_prep, because sample_prep is
% a script that clears most variables from this workspace.
if isnan(IOY)
    IOYearLabel = 'Average';
else
    IOYearLabel = sprintf('%d',IOY);
end

% Derive the direction label from the same flag used by sample_prep so the
% metadata always agrees with the matrix orientation actually selected.
if flag == 1
    NetworkDirection = 'Upstream';
else
    NetworkDirection = 'Downstream';
end

%% Prepare data for spatial regressions

% This replication specification always includes both monetary-policy
% shocks: Target first and Path second.
K = 2;
shock = [Target_s(1:T) Path_s(1:T)];
disp('SAR with Target and Path shocks')

[W,y_mat0,shock_mat0,y_vec0,shock_vec0,csR_sec,csR_cty] = spregs_prep_fn(shock);

%% Heterogeneous SAR
 
[results0,results_eye0,decomp0,decomp_vec0,decomp_int0,decomp_usa0,total0,total_vec0,eps0,a_x,beta0,rho0,consta0,rhs0,beta_int0,beta_usa0,rho_int0,rho_usa0,~,~,~,~] = spregs_run_fn(W,y_mat0,shock_mat0,true);

OptimizationDiagnostics = results0.multistart;
OptimizationDiagnostics.NetworkDirection = repmat(string(NetworkDirection),height(OptimizationDiagnostics),1);
OptimizationDiagnostics.IOMatrixYear = repmat(string(IOYearLabel),height(OptimizationDiagnostics),1);
OptimizationDiagnostics.RandomSeed = repmat(results0.multistart_seed,height(OptimizationDiagnostics),1);
OptimizationFilename = sprintf('OptimizationDiagnostics_%s_%s.csv', ...
    NetworkDirection,IOYearLabel);
writetable(OptimizationDiagnostics,fullfile(dir_output,OptimizationFilename))

% The decomposition function computes LeSage-Pace and AAK effects in the
% same estimation. Report and export both from every run.
DecomLabel = 'Both';

% ==================================================================
% Inference uses the original observation-level Mammen wild bootstrap.
% Each country-industry-month observation receives an independent draw.
% ==================================================================

BWild = 1;
BootstrapType = 'ObservationLevel';
BootstrapLabel = 'Observation-level (original)';
BootstrapCluster = 'None';
BootstrapDistribution = 'Continuous Mammen (1993)';

%% Original observation-level Mammen wild bootstrap

if BWild == 1
    Nrep = rep;

    RequiredMetadataLabels = {'NetworkDirection','IOYearLabel','DecomLabel', ...
        'BootstrapType','BootstrapLabel','BootstrapCluster', ...
        'BootstrapDistribution'};
    for MetadataLabelIndex = 1:numel(RequiredMetadataLabels)
        if exist(RequiredMetadataLabels{MetadataLabelIndex},'var') ~= 1
            error('Run metadata label "%s" was not initialized.', ...
                RequiredMetadataLabels{MetadataLabelIndex})
        end
    end

    fprintf('\n========================================\n')
    fprintf('SAR RUN METADATA\n')
    fprintf('Network direction:       %s\n',NetworkDirection)
    fprintf('IO matrix year:          %s\n',IOYearLabel)
    fprintf('Regression sample:       %d-%d (omitting %d)\n',ymin,ymax,yomit)
    fprintf('Decompositions:          LeSage-Pace and AAK\n')
    fprintf('Bootstrap method:        %s\n',BootstrapLabel)
    fprintf('Bootstrap clustering:    %s\n',BootstrapCluster)
    fprintf('Perturbation:            %s\n',BootstrapDistribution)
    fprintf('Bootstrap repetitions:   %d\n',Nrep)
    fprintf('Cross-sectional units:   %d\n',size(W,1))
    fprintf('Time observations:       %d\n',T)
    fprintf('Total observations:      %d\n',size(W,1)*T)
    fprintf('========================================\n\n')

    RunSerialTime = now;
    RunTimestamp = datestr(RunSerialTime,'yyyy-mm-dd HH:MM:SS');
    RunID = datestr(RunSerialTime,'yyyymmdd_HHMMSS');
    RunMetadata = table(string(RunID),string(RunTimestamp),string(NetworkDirection), ...
        string(IOYearLabel),ymin,ymax,yomit,string(DecomLabel), ...
        string(BootstrapType),string(BootstrapLabel),string(BootstrapCluster), ...
        string(BootstrapDistribution),Nrep,size(W,1),T,size(W,1)*T,K, ...
        'VariableNames',{'RunID','RunTimestamp','NetworkDirection','IOMatrixYear', ...
        'RegressionStartYear','RegressionEndYear','OmittedYear','Decomposition', ...
        'BootstrapType','BootstrapMethod','BootstrapCluster','PerturbationDistribution', ...
        'BootstrapRepetitions','CrossSectionalUnits','TimeObservations', ...
        'TotalObservations','NumberOfShocks'});
    [BETA,RHO,DEC,DECINT,DECUSA,mbeta,mrho,mbeta_int,mbeta_usa,mrho_int,mrho_usa,DIECT_RATIO] = spregs_bs_fn(rhs0,eps0,Nrep,shock_mat0,beta0,rho0,beta_int0,beta_usa0,rho_int0,rho_usa0,W,BootstrapType);
    fprintf('Run metadata will be retained in the combined results file.\n\n')

    sprintf('Average rho = %0.3g',mean(rho0))
    sprintf('Average beta = %0.3g',mean(beta0))
    sprintf('SE of rho = %0.3g',std(mrho))
    sprintf('SE of beta = %0.3g',std(mbeta))

    % Compact, self-describing coefficient summaries.
    TargetBetaSE = std(mbeta(:,1));
    PathBetaSE = std(mbeta(:,2));
    TargetBetaZ = abs(mean(beta0(:,1)))/TargetBetaSE;
    PathBetaZ = abs(mean(beta0(:,2)))/PathBetaSE;
    TargetBetaP = 2*(1-normcdf(TargetBetaZ));
    PathBetaP = 2*(1-normcdf(PathBetaZ));
    Statistic = ["Estimate";"BootstrapSE";"ZStatistic";"PValue"];
    DirectionColumn = repmat(string(NetworkDirection),4,1);
    IOYearColumn = repmat(string(IOYearLabel),4,1);
    CommonDecompositionColumn = repmat("Common to LeSage-Pace and AAK",4,1);
    AvgBeta = table(DirectionColumn,IOYearColumn,CommonDecompositionColumn,Statistic, ...
        [mean(beta0(:,1));TargetBetaSE;TargetBetaZ;TargetBetaP], ...
        [mean(beta0(:,2));PathBetaSE;PathBetaZ;PathBetaP], ...
        'VariableNames',{'NetworkDirection','IOMatrixYear','Decomposition', ...
        'Statistic','Target','Path'});

    AvgRhoSE = std(mrho);
    AvgRhoZ = abs(mean(rho0))/AvgRhoSE;
    AvgRhoP = 2*(1-normcdf(AvgRhoZ));
    AvgRho = table(DirectionColumn,IOYearColumn,CommonDecompositionColumn,Statistic, ...
        [mean(rho0);AvgRhoSE;AvgRhoZ;AvgRhoP], ...
        'VariableNames',{'NetworkDirection','IOMatrixYear','Decomposition', ...
        'Statistic','AverageRho'});

    display(AvgBeta)
    display(AvgRho)
    AvgBetaFilename = sprintf('AvgBeta_%s_%s.csv',NetworkDirection,IOYearLabel);
    AvgRhoFilename = sprintf('AvgRho_%s_%s.csv',NetworkDirection,IOYearLabel);
    writetable(AvgBeta,fullfile(dir_output,AvgBetaFilename))
    writetable(AvgRho,fullfile(dir_output,AvgRhoFilename))

    % Collect the common estimates and bootstrap draws once. Decomposition-
    % specific summaries are added below before a single MAT file is saved.
    Results = struct();
    Results.Metadata = RunMetadata;
    Results.Coefficients = struct( ...
        'AverageBeta',AvgBeta, ...
        'AverageRho',AvgRho, ...
        'UnitBeta',beta0, ...
        'UnitRho',rho0);
    Results.Bootstrap = struct( ...
        'BetaByUnit',BETA, ...
        'RhoByUnit',RHO, ...
        'Decomposition',DEC, ...
        'DecompositionInternational',DECINT, ...
        'DecompositionUSA',DECUSA, ...
        'MeanBeta',mbeta, ...
        'MeanRho',mrho, ...
        'MeanBetaInternational',mbeta_int, ...
        'MeanBetaUSA',mbeta_usa, ...
        'MeanRhoInternational',mrho_int, ...
        'MeanRhoUSA',mrho_usa, ...
        'DirectRatio',DIECT_RATIO);
    Results.Estimation = struct( ...
        'Model',results0, ...
        'IdentityModel',results_eye0, ...
        'Decomposition',decomp0, ...
        'DecompositionByUnit',decomp_vec0, ...
        'DecompositionInternational',decomp_int0, ...
        'DecompositionUSA',decomp_usa0, ...
        'Total',total0, ...
        'TotalByUnit',total_vec0, ...
        'Residuals',eps0);
    Results.Decompositions = struct();

    % decomposition_vec_fn and DEC use the same column order:
    % 1 = LeSage-Pace direct, 2 = AAK direct,
    % 3 = LeSage-Pace indirect, 4 = AAK indirect.
    DecompColumns = [1 2];
    DecompFileLabels = {'LeSage','AAK'};
    DecompDisplayLabels = {'LeSage-Pace','AAK'};
    DecompStructFields = {'LeSagePace','AAK'};
    AllNetworkEffects = table();

    for DecompIndex = 1:numel(DecompColumns)
        D1 = DecompColumns(DecompIndex);
        DecomLabel = DecompFileLabels{DecompIndex};
        DecomDisplayLabel = DecompDisplayLabels{DecompIndex};
        fprintf('\n----------------------------------------\n')
        fprintf('DECOMPOSITION: %s\n',DecomDisplayLabel)
        fprintf('----------------------------------------\n')

    if K == 2
        t1 = abs(mean(beta0(:,1))/std(mbeta(:,1)));
        t2 = abs(mean(beta0(:,2))/std(mbeta(:,2)));
        p1 = 2*(1 - normcdf(t1));
        p2 = 2*(1 - normcdf(t2));
        t0 = abs(mean(rho0))/std(mrho); 
        prho = 2*(1 - normcdf(t0));
            
        sprintf('Pvalue of Rho  = %0.3g', prho)
        sprintf('Pvalue of Target beta = %0.3g', p1)
        sprintf('Pvalue of Path beta = %0.3g', p2)
    
    
        sprintf('Average direct effect of Target = %0.3g',mean(decomp_vec0(:,D1,1)))
        sprintf('SE of Direct effect of Target = %0.3g',std(DEC(D1,:,1)))
        ade = mean(decomp_vec0(:,D1,1));
        adese = std(DEC(D1,:,1));
        t3 = abs(ade)/adese;
        p3 = 2*(1 - normcdf(t3));
        sprintf('Pvalue of Average direct effect of Target = %0.3g', p3)
    
    
        sprintf('Average indirect effect of Target = %0.3g',mean(decomp_vec0(:,D1+2,1)))
        sprintf('SE of Indirect effect of Target = %0.3g',std(DEC(D1+2,:,1)))
        aie = mean(decomp_vec0(:,D1+2,1));
        aiese = std(DEC(D1+2,:,1));
        t4 = abs(aie)/aiese;
        p4 = 2*(1 - normcdf(t4));
        sprintf('Pvalue of Average Indirect effect of Target = %0.3g', p4)
    
        sprintf('Average direct effect of Path = %0.3g',mean(decomp_vec0(:,D1,2)))
        sprintf('SE of Direct effect of Path = %0.3g',std(DEC(D1,:,2)))
        adep = mean(decomp_vec0(:,D1,2));
        adepse = std(DEC(D1,:,2));
        t5 = abs(adep)/adepse;
        p5 = 2*(1 - normcdf(t5));
        sprintf('Pvalue of Average direct effect of Path = %0.3g', p5)
    
        sprintf('Average indirect effect of Path = %0.3g',mean(decomp_vec0(:,D1+2,2)))
        sprintf('SE of Indirect effect of Path = %0.3g',std(DEC(D1+2,:,2)))
        aiep = mean(decomp_vec0(:,D1+2,2));
        aiepse = std(DEC(D1+2,:,2));
        t6 = abs(aiep)/aiepse;
        p6 = 2*(1 - normcdf(t6));
        sprintf('Pvalue of Average Indirect effect of Path = %0.3g', p6)
    
        dr_Target_se = std(DIECT_RATIO(:,D1,1));
        dr_Path_se = std(DIECT_RATIO(:,D1,2));
    
        dr_Target = abs(ade)/(abs(ade) + abs(aie));
        dr_Path = abs(adep)/(abs(adep) + abs(aiep));
    
        sprintf('Average Direct effect contribution of Target = %0.3g',mean(dr_Target))
        sprintf('SE of Direct effect contribution of Target = %0.3g',dr_Target_se)
    
        sprintf('Average Direct effect contribution of Path = %0.3g',mean(dr_Path))
        sprintf('SE of Direct effect contribution of Path = %0.3g',dr_Path_se)
        
        %Create Table of avg effects
        avgtargetdirect =  [ade; adese; t3;p3]; 
        avgtargetdirect = array2table(avgtargetdirect);
        avgtargetindirect  =[aie; aiese; t4;p4];
        avgtargetindirect = array2table(avgtargetindirect);
         avgpathdirect = [adep;adepse; t5; p5];
         avgpathdirect = array2table(avgpathdirect);
         avgpathindirect = [aiep;aiepse; t6; p6];
         avgpathindirect = array2table(avgpathindirect);
        
        % aak_tshare = [net_Target*100;adeaakse; t5; p5]
        % aak_tshare = array2table(aak_tshare)
        
        targetnetworkshare_fraction = abs(aie)/(abs(aie)+abs(ade));
        t7 = targetnetworkshare_fraction/dr_Target_se;
        p7 = 2*(1 - normcdf(t7));
        targetnetworkshare = [100*targetnetworkshare_fraction;100*dr_Target_se;t7;p7];
        targetnetworkshare = array2table(targetnetworkshare);
        display(targetnetworkshare)
        
         pathnetworkshare_fraction = abs(aiep)/(abs(aiep)+abs(adep));
         t8 = pathnetworkshare_fraction/dr_Path_se;
         p8 = 2*(1 - normcdf(t8));
         pathnetworkshare = [100*pathnetworkshare_fraction;100*dr_Path_se;t8;p8];
         pathnetworkshare = array2table(pathnetworkshare);
         display(pathnetworkshare)
        
        networkeffects = [avgtargetdirect avgtargetindirect targetnetworkshare avgpathdirect avgpathindirect pathnetworkshare];
        
        networkeffects.Properties.VariableNames{1} = 'Target Direct';
        networkeffects.Properties.VariableNames{2} = 'Target Indirect';
        networkeffects.Properties.VariableNames{3} = 'Network Share (Target)';
        networkeffects.Properties.VariableNames{4} = 'Path Direct';
        networkeffects.Properties.VariableNames{5} = 'Path Indirect';
        networkeffects.Properties.VariableNames{6} = 'Network Share (Path)';
        
        Decomposition = repmat(string(DecomDisplayLabel),4,1);
        Statistic = ["Estimate";"BootstrapSE";"ZStatistic";"PValue"];
        networkeffects.NetworkDirection = repmat(string(NetworkDirection),4,1);
        networkeffects.IOMatrixYear = repmat(string(IOYearLabel),4,1);
        networkeffects.Decomposition = Decomposition;
        networkeffects.Statistic = Statistic;
        networkeffects = movevars(networkeffects, ...
            {'NetworkDirection','IOMatrixYear','Decomposition','Statistic'}, ...
            'Before',1);
        if isempty(AllNetworkEffects)
            AllNetworkEffects = networkeffects;
        else
            AllNetworkEffects = [AllNetworkEffects; networkeffects];
        end
        display(networkeffects)
        Results.Decompositions.(DecompStructFields{DecompIndex}) = networkeffects;

    elseif K == 1
        t1 = abs(mean(beta0(:,1))/std(mbeta(:,1)));
        p1 = 2*(1 - normcdf(t1));
        t0 = abs(mean(rho0))/std(mrho); 
        prho = 2*(1 - normcdf(t0));
            
        sprintf('Pvalue of Rho  = %0.3g', prho)
        sprintf('Pvalue of Target beta = %0.3g', p1)
    
        sprintf('Average direct effect of Target = %0.3g',mean(decomp_vec0(:,D1,1)))
        sprintf('SE of Direct effect of Target = %0.3g',std(DEC(D1,:,1)))
        ade = mean(decomp_vec0(:,D1,1));
        adese = std(DEC(D1,:,1));
        t3 = abs(ade)/adese;
        p3 = 2*(1 - normcdf(t3));
        sprintf('Pvalue of Average direct effect of Target = %0.3g', p3)
    
    
        sprintf('Average indirect effect of Target = %0.3g',mean(decomp_vec0(:,D1+2,1)))
        sprintf('SE of Indirect effect of Target = %0.3g',std(DEC(D1+2,:,1)))
        aie = mean(decomp_vec0(:,D1+2,1));
        aiese = std(DEC(D1+2,:,1));
        t4 = abs(aie)/aiese;
        p4 = 2*(1 - normcdf(t4));
        sprintf('Pvalue of Average Indirect effect of Target = %0.3g', p4)
    
        dr_Target_se = std(DIECT_RATIO(:,D1,1));
    
        dr_Target = abs(ade)/(abs(ade) + abs(aie));
        sprintf('Average Direct effect contribution of Target = %0.3g',mean(dr_Target))
        sprintf('SE of Direct effect contribution of Target = %0.3g',dr_Target_se)

        %Create Table of avg effects
        avgtargetdirect =  [ade; adese; t3;p3]; 
        avgtargetdirect = array2table(avgtargetdirect);
        avgtargetindirect = [aie; aiese; t4;p4];
        avgtargetindirect = array2table(avgtargetindirect);
        
        % aak_tshare = [net_Target*100;adeaakse; t5; p5]
        % aak_tshare = array2table(aak_tshare)
        
        targetnetworkshare_fraction = abs(aie)/(abs(aie)+abs(ade));
        t7 = targetnetworkshare_fraction/dr_Target_se;
        p7 = 2*(1 - normcdf(t7));
        targetnetworkshare = [100*targetnetworkshare_fraction;100*dr_Target_se;t7;p7];
        targetnetworkshare = array2table(targetnetworkshare);
        display(targetnetworkshare)
        
        networkeffects = [avgtargetdirect avgtargetindirect targetnetworkshare];
        networkeffects.Properties.VariableNames{1} = 'Target Direct';
        networkeffects.Properties.VariableNames{2} = 'Target Indirect';
        networkeffects.Properties.VariableNames{3} = 'Network Share (Target)';
        
        Decomposition = repmat(string(DecomDisplayLabel),4,1);
        Statistic = ["Estimate";"BootstrapSE";"ZStatistic";"PValue"];
        networkeffects.NetworkDirection = repmat(string(NetworkDirection),4,1);
        networkeffects.IOMatrixYear = repmat(string(IOYearLabel),4,1);
        networkeffects.Decomposition = Decomposition;
        networkeffects.Statistic = Statistic;
        networkeffects = movevars(networkeffects, ...
            {'NetworkDirection','IOMatrixYear','Decomposition','Statistic'}, ...
            'Before',1);
        if isempty(AllNetworkEffects)
            AllNetworkEffects = networkeffects;
        else
            AllNetworkEffects = [AllNetworkEffects; networkeffects];
        end
        display(networkeffects)

%        
% 
%         net_Target = 1 - mean(dr_Target) 
%         sprintf('Average Network effect contribution of Target (AAK) = %0.3g',mean(net_Target))
%         sprintf('SE of Network effect contribution of Target = %0.3g',dr_Target_se)
%         adeaak = mean(dr_Target);
%         adeaakse = dr_Target_se; 
%         t5 = abs(net_Target)/adeaakse; 
%         p5 = 2*(1-normcdf(t5)); 
%         sprintf('Pvalue of Average Network effect of Target (AAK) = %0.3g', p5)
%         
%         aakdirect = [mean(decomp_vec0(:,D1,1)); std(DEC(1,:,1)); abs(mean(decomp_vec0(:,D1,1)))/std(DEC(1,:,1)); 2*(1-normcdf(abs(mean(decomp_vec0(:,D1,1)))/std(DEC(1,:,1))))] 
%         aakdirect = array2table(aakdirect);
%         aakindirect = [mean(decomp_vec0(:,D1+2,1)); std(DEC(3,:,1)); abs(mean(decomp_vec0(:,D1+2,1)))/std(DEC(3,:,1)); 2*(1-normcdf(abs(mean(decomp_vec0(:,D1+2,1)))/std(DEC(3,:,1))))] 
%         aakindirect = array2table(aakindirect)
    else
        disp('Sorry .... this code caters max 2 shocks')
    end

    end

    % Combined labeled summary: four statistic rows for LeSage-Pace followed
    % by four statistic rows for AAK.
    fprintf('\n========================================\n')
    fprintf('NETWORK EFFECTS: BOTH DECOMPOSITIONS\n')
    fprintf('========================================\n')
    display(AllNetworkEffects)
    AvgNetworkEffectsFilename = sprintf('AvgNetworkEffects_%s_%s.csv', ...
        NetworkDirection,IOYearLabel);
    writetable(AllNetworkEffects,fullfile(dir_output,AvgNetworkEffectsFilename))

    % Self-describing unit-level files for the portable replication package.
    % These retain the same headerless numeric layout used by the plots;
    % direction, IO year, and decomposition are encoded in each filename.
    RhoUnitFilename = sprintf('Rho_%s_%s.csv', ...
        NetworkDirection,IOYearLabel);
    BetaUnitFilename = sprintf('Beta_%s_%s.csv', ...
        NetworkDirection,IOYearLabel);
    AAKDirectFilename = sprintf('Direct_AAK_%s_%s.csv', ...
        NetworkDirection,IOYearLabel);
    AAKIndirectFilename = sprintf('Indirect_AAK_%s_%s.csv', ...
        NetworkDirection,IOYearLabel);
    LeSageDirectFilename = sprintf('Direct_LeSage_%s_%s.csv', ...
        NetworkDirection,IOYearLabel);
    LeSageIndirectFilename = sprintf('Indirect_LeSage_%s_%s.csv', ...
        NetworkDirection,IOYearLabel);
    writematrix(rho0,fullfile(dir_output,RhoUnitFilename))
    writematrix(beta0,fullfile(dir_output,BetaUnitFilename))
    writematrix(squeeze(decomp_vec0(:,2,:)), ...
        fullfile(dir_output,AAKDirectFilename))
    writematrix(squeeze(decomp_vec0(:,4,:)), ...
        fullfile(dir_output,AAKIndirectFilename))
    writematrix(squeeze(decomp_vec0(:,1,:)), ...
        fullfile(dir_output,LeSageDirectFilename))
    writematrix(squeeze(decomp_vec0(:,3,:)), ...
        fullfile(dir_output,LeSageIndirectFilename))

    %% Estimating higher-order effects 
    % for each k, calculate (diag(rho)*W)^k*beta.
    prompt = {'Select the highest order of effects'};
    dlgtitle = 'Select the highest order of effects';
    dims = [1 80];
    definput = {'6'};
    opts.Interpreter = 'tex';
    answer = inputdlg(prompt,dlgtitle,dims,definput,opts);

    NN = str2double(answer); % Number of orders of impact
    rho_A = rho0 .* A_s;
    MA_s = size(A_s,2);
    Impact_Est = zeros((NN+1),MA_s,K);

    for k = 0:NN
        TTT = (rho_A)^k;
        Impact_Est(k+1,:,:) = TTT*beta0;
    end

    ImpactTargetFilename = sprintf( ...
        'Impact_Estimate_Target_%s_%s.csv',NetworkDirection,IOYearLabel);
    ImpactPathFilename = sprintf( ...
        'Impact_Estimate_Path_%s_%s.csv',NetworkDirection,IOYearLabel);
    writematrix(Impact_Est(:,:,1), ...
        fullfile(dir_output,ImpactTargetFilename))
    writematrix(Impact_Est(:,:,2), ...
        fullfile(dir_output,ImpactPathFilename))

    % Save once, after both LeSage-Pace and AAK summaries have been added.
    Results.Decompositions.Combined = AllNetworkEffects;
    Results.HigherOrderEffects = struct( ...
        'MaximumOrder',NN, ...
        'Target',Impact_Est(:,:,1), ...
        'Path',Impact_Est(:,:,2));
    save(fullfile(dir_output,[savename '.mat']),'Results','-v7.3');
    fprintf('Combined results saved to %s\n', ...
        fullfile(dir_output,[savename '.mat']))

end

%end

%Print out results
