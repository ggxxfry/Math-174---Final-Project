% ========================================
% Math 174 - Final Project
% Author: Ian Godfrey Guy-joco
% Purpose: To replicate the parameter estimation performed by Ekum et al. in the study "Dynamic model
% of covid-19 disease with exploratory data analysis."
% Instruction: To see the full estimation and fitting of the model, just run this file. 
% ========================================

clear;
clc;
close all;

%% Adding source paths
projectRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(projectRoot, 'data'));
addpath(fullfile(projectRoot, 'src', 'functions'));
addpath(fullfile(projectRoot, 'src', 'processing'));


%% Data extraction
[dataT, dataApproxT] = dataProcessing('italy_covid19_data.xlsx');   % Accesses the data and outputs two tables.

%% Known parameters
mu_0 = 81.8;                    % Life expectancy of Italy before COVID-19
mu = 1/mu_0;                    % Natural death rate
alpha3 = 0.547;                 % Recovery rate of infected individuals
LambdaB = 0.0072;               % Birth rate   
omega0 = 0.025;                 % Information growth rate
d = 1 - omega0;                 % Rate at which information degenerate

%% Construct daily infected
t_vec = dataT{:, "t"};
n = length(t_vec);
dailyInfected = zeros(n, 1);
dailyInfected(1) = dataT{1, "I"};

for i = 2:n
    dailyInfected(i) = dataT{i, "I"} - dataT{i-1, "I"};
end

%% Parameter estimation
sigma = sum(dataT{n, "D"})/sum(dataT{n,"I"});   % Cumulative deaths over cumulative infected. Differs from stated formula.
[alpha1, alpha2] = rateOfProgression(dataT, dailyInfected, alpha3, sigma, mu);
delta = immunityLoss(dataT, alpha3, mu);
knownParams = [mu, alpha3, LambdaB, sigma, alpha1, alpha2, delta, omega0, d];
[LambdaT, gamma, p1, betamax, betamin, H0, omega1, omega2] = fitFullSQIRES(dataT, t_vec, knownParams);         % Fit full model

%% Showing results of parameter estimation
params = [mu; sigma; alpha1; alpha2; alpha3; omega0; omega1; omega2; d; delta; LambdaT; LambdaB; gamma; p1; betamax; betamin; H0];
studyParams = [0.012225; 0.1139; 0.5; 0.56; 0.547; 0.025; 0.9495; 0.0263; 0.975; 0.4335; 0.0628; 0.0072; 0.7; 0.8; 0.9943; 0.5027; 0.0246];
paramNames = ["Natural death rate of humans"; "Rate of COVID-19 induced deaths"; "Rate of progression of quarantined individuals to the infected class"; "Rate of progression of quarantined individuals to susceptible class"; "Recovery rate of infected individuals"; "Information growth rate"; "Half saturation point for F(I)"; "Saturation constant of information"; "Rate at which information degenerate"; "Rate at which immunity is lost (loss of immunity)"; "Recruitment rate by immigration"; "Birth Rate"; "Restriction parameter"; "Probability that an individual gets infected"; "Maximum transmission rate of COVID-19"; "Minimum transmission rate of COVID-19"; "Level of hygiene in the absence of information"];

%% Construct full model
% Create fullSQIRED objects corresponding to the parameters. 
mySystem = fullSQIRED(params);
studySystem = fullSQIRED(studyParams);

%% Initial values
I1 = 2;
Q1 = ((alpha3 + sigma + mu)*I1)/alpha1;         % From quasi-steady-state approximation
S1 = 60038119;                                  % Italy's population                      
R1 = 0;
E1 = 0;
D1 = 0;
Y0 = [S1; Q1; I1; R1; E1; D1];

%% Show graphs and Results
showFigs(dataT, t_vec, mySystem, studySystem, Y0);
fprintf('--------------------------------------------------------------------------------\n');
fprintf("\nR0 of replicated model: %f\n", mySystem.r0);
fprintf("R0 of study model: %f\n", studySystem.r0);

% Construct table of results
T = table(paramNames, params);
T.Properties.VariableNames = {'Parameter Name', 'Value'};

fprintf("------------------ PARAMETER ESTIMATION RESULTS ------------------\n");
disp(T);

