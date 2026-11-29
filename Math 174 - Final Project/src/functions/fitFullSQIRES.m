function [estLambdaT, estgamma, estp1, estbetamax, estbetamin, estH0, estomega1, estomega2] = fitFullSQIRES(dataT, t_vec, knownParams)
    % This function estimates the eight remaining parameters in the model. It employs a Gaussian maximyum likelihood estimation
    % Input:
    %   dataT - vector of real world data.
    %   dailyInfected - vector that contains the no. of daily infected individuals.
    %   knownParams - a vector of all known estimated params.
    % Output:
    %   [estLambdaT, estgamma, estp1, estbetamax, estbetamin, estH0, estomega1, estomega2] - estimates for the parameters.

    %% Set-up variables
    R_obs = dataT{:, "R"};
    I_obs = dataT{:, "AC"};
    D_obs = dataT{:, "D"};

    %% fminsearch set-up
    % Order: theta0 = log([LambdaT; gamma; p1; betamax; betamin; H0; d; omega1; omega2])
    theta0 = log([0.0628; 0.70; 0.90; 2.50; 0.50; 0.0246; 0.9495; 0.0263]);

    objFunc = @(theta) fullSQIRESnll(theta, knownParams, t_vec, R_obs, I_obs, D_obs);

    options = optimset('Display', 'off', 'MaxFunEvals', 15000, 'Maxiter', 15000);
    best_theta = fminsearch(objFunc, theta0, options);
    best_theta = fminsearch(objFunc, best_theta, options);

    % Access estimates
    estLambdaT = exp(best_theta(1));
    estgamma = exp(best_theta(2));
    estp1 = exp(best_theta(3));
    estbetamax = exp(best_theta(4));
    estbetamin = exp(best_theta(5));
    estH0 = exp(best_theta(6));
    estomega1 = exp(best_theta(7));
    estomega2 = exp(best_theta(8));
end

function nll = fullSQIRESnll(theta, knownParams, t_vec, R_obs, I_obs, D_obs)
    % This function computes the negative log-likelihood of the observed data. This is used in MLE to the seven missing parameters. 
    % Input:
    %   theta - input to the objective function.
    %   knownParams - a vector of all known estimated params.
    %   t_vec - time vector
    %   R_obs - observed recovered persons.
    %   I_obs - observed infected persons.
    %   D_obs - observed dead persons.
    % Output:
    %   nll - the negative log-likelihood.

    n = length(t_vec);

    %% Set guesses
    LambdaT = exp(theta(1));
    gamma = exp(theta(2));
    p1 = exp(theta(3));
    betamax = exp(theta(4));
    betamin = exp(theta(5));
    H0 = exp(theta(6));
    omega1 = exp(theta(7));
    omega2 = exp(theta(8));

    %% Set known parameters
    mu = knownParams(1);
    alpha3 = knownParams(2);
    LambdaB = knownParams(3);
    sigma = knownParams(4);
    alpha1 = knownParams(5);
    alpha2 = knownParams(6);
    delta = knownParams(7);
    omega0 = knownParams(8);
    d = knownParams(9);

    % Realistic physiological & paper-consistent bounds
    if p1 < 0.1 || p1 > 1 || ...
    H0 < 0.005 || H0 > 0.5 || ...
    gamma < 0.05 || gamma > 1 || ...
    LambdaT < 0.001 || LambdaT > 5 || ...
    betamax <= betamin || betamax > 10 || betamin < 0.05 || ...
    omega1 < 0.01 || omega1 > 10 || ...
    omega2 < 0.001 || omega2 > 1
        nll = 1e12;
        return;
    end

    %% Construct model
    N = @(S, Q, I, R) S + Q + I + R;
    H = @(E) H0 + ((1 - H0)*omega0*E)/(1 + E);
    beta = @(H) betamax - H*(betamax - betamin);
    lamFunc = @(H, S, Q, I, R) (p1*beta(H)*I)/N(S,Q,I,R);
    BigLam = gamma*LambdaT + LambdaB;

    dS = @(t, S, Q, I, R, E, D) BigLam - lamFunc(H(E),S, Q, I, R)*S - mu*S + alpha2*Q + delta*R;
    dQ = @(t, S, Q, I, R, E, D) lamFunc(H(E),S, Q, I, R)*S - (alpha1 + alpha2 + mu)*Q;
    dI = @(t, S, Q, I, R, E, D) alpha1*Q - (alpha3 + sigma + mu)*I;
    dR = @(t, S, Q, I, R, E, D) alpha3*I - (delta + mu)*R;
    dE = @(t, S, Q, I, R, E, D) (omega0*I)/(omega1 + omega2*I) - d*E;
    dD = @(t, S, Q, I, R, E, D) sigma*I;
    F = @(t, Y) [dS(t, Y(1), Y(2), Y(3), Y(4), Y(5), Y(6)); dQ(t, Y(1), Y(2), Y(3), Y(4), Y(5), Y(6)); dI(t, Y(1), Y(2), Y(3), Y(4), Y(5), Y(6)); dR(t, Y(1), Y(2), Y(3), Y(4), Y(5), Y(6)); dE(t, Y(1), Y(2), Y(3), Y(4), Y(5), Y(6)); dD(t, Y(1), Y(2), Y(3), Y(4), Y(5), Y(6))];

    %% Initial values
    I1 = 2;
    Q1 = ((alpha3 + sigma + mu)*I1)/alpha1;
    S1 = 60038119;                              
    R1 = 0;
    E1 = 0;
    D1 = 0;
    Y0 = [S1; Q1; I1; R1; E1; D1];

    %% Solve system using RK4
    [T, Y] = rk4Systems(F, 1, 60, Y0, 0.25);

    %% Extract predicted values
    T = T(:);
    if size(Y, 1) ~= length(T)
        Y = Y';  % Transpose if rk4Systems outputs 6 x N instead of N x 6
    end

    indx = ismember(round(T, 5), 1:60);
    I_pred = Y(indx, 3);
    R_pred = Y(indx, 4);
    D_pred = Y(indx, 6);

    I_pred = I_pred(:);
    R_pred = R_pred(:);
    D_pred = D_pred(:);
    R_obs = R_obs(:);
    I_obs = I_obs(:);
    D_obs = D_obs(:);

    %% Compute nll
    ssrI = sum((I_obs - I_pred).^2);
    ssrR = sum((R_obs - R_pred).^2);
    ssrD = sum((D_obs - D_pred).^2);

    nll = (n/2)*(log(ssrI) + log(ssrR) + log(ssrD));

    if isnan(nll) || isinf(nll)
        % disp('Guard 2');
        nll = 1e12;
    end

end