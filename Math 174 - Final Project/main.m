clear;
clc;
close all;

%% Adding source paths
addpath('data');
addpath('src\functions');
addpath('src\processing');

%% Data extraction
[dataT, dataApproxT] = dataProcessing('italy_covid19_data.xlsx');   % Accesses the data and outputs two tables.

%% Known parameters
mu_0 = 81.8;                    % Life expectancy of Italy before COVID-19
mu = 1/mu_0;                    % Natural death rate
alpha3 = 0.547; 
LambdaB = 0.0072;               % Birth rate   
omega0 = 0.025;   
d = 1 - omega0;       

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
[LambdaT, gamma, p1, betamax, betamin, H0, omega1, omega2] = fitFullSQIRES(dataT, t_vec, knownParams);

