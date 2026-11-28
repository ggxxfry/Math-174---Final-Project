function [alpha1_est, alpha2_est] = rateOfProgression(dataT, dailyInfected, alpha3, sigma, mu)
    % This function estimates the rate of progression $\alpha_1$ and $\alpha_2$ of the model. It employs the maximum likelihood estimation 
    % of the Q and I compartment using a normal distribution. 
    % Input:
    %   dataT - vector of real world data.
    %   dailyInfected - vector that contains the no. of daily infected individuals.
    %   alpha3 - estimate for alpha3.
    %   sigma - estimate for sigma.
    %   mu - estimate for mu.
    % Output:
    %   [alpha1_est, alpha2_est] - estimates for alpha1 and alpha2.

    %% Set variables
    n = length(dataT{:, "t"});
    t_vec = dataT{:, "t"};

    %% Fit data using cubic splines
    % Letting $U(t) = \lambda(H)S(t)$ (the inflow rate of Q(t)), we find U by fitting the data of known
    % daily infected since infected individuals came from the Q compartment. Observe that U can be 
    % approximated as $U(t) = kf(t+\tau)$ where f gives the daily infected at time t. We let 
    % $\tau = 5$ to account for the incubation period of the disease. Further, $k$ is the proportion
    % of individuals that go into compartment Q. 
    [A, rhs] = cubicSplineMatrix(dataT{:, "t"}, dailyInfected);
    splineCoeffs = A\rhs;
    % pp = spline(t_vec, dailyInfected);


    %% fminsearch setup
    Y_obs = dailyInfected(1:55);                    % Set observed data to a variable
    theta_0 = [log(0.5), log(0.5), log(500)];       % Set initial values for parameters

    objFun = @(theta) gaussNLL(theta, splineCoeffs, t_vec, Y_obs, alpha3, sigma, mu);       % Function to minimize

    options = optimset('Display', 'off', 'MaxFunEvals', 2000, 'Maxiter', 2000);
    best_theta = fminsearch(objFun, theta_0, options);                                      % Minimize function

    % Access estimates
    alpha1_est = exp(best_theta(1));
    alpha2_est = exp(best_theta(2));

    %% Show interpolation results
    splineFittingDailyInf(Y_obs, splineCoeffs, t_vec);
    showPredictedQ(alpha1_est, alpha2_est, Y_obs, t_vec, splineCoeffs, alpha3, sigma, mu);
end

function nll = gaussNLL(theta, splineCoeffs, t_vec, Y_obs, alpha3, sigma, mu)
    % This function computes the negative log-likelihood of the observed data. This is used in MLE to estimate parameters alpha1 and alpha2.
    % Input:
    %   theta - input to the objective function.
    %   splineCoeffs - a vector containing the coefficients of the spline interpolation.
    %   t_vec - time vector
    %   Y_obs - vector of observed daily infected. 
    %   alpha3 - estimate for alpha3.
    %   sigma - estimate for sigma.
    %   mu - estimate for mu.
    % Output:
    %   nll - the negative log-likelihood.

    % Set initial values
    alpha1 = exp(theta(1));
    alpha2 = exp(theta(2));
    sigma_err = exp(theta(3));

    % Keep rates within realistic bounds [0.01, 2.0]
    if alpha1 < 0.01 || alpha1 > 2.0 || alpha2 < 0.01 || alpha2 > 2.0
        nll = 1e12;
        return;
    end

    %% Construct model
    U = @(t) 2 * max(0, splineEval(splineCoeffs, t+5, t_vec));
    dQ = @(t, Q, I) U(t) - (alpha1 + alpha2 + mu)*Q;
    dI = @(t, Q, I) alpha1*Q - (alpha3 + sigma + mu)*I;
    F = @(t, Y) [dQ(t, Y(1), Y(2)); dI(t, Y(1), Y(2))];

    %% Initial values
    I1 = 2;
    Q1 = ((alpha3 + sigma + mu)*I1)/alpha1;
    Y0 = [Q1; I1];

    %% Solve system using RK4
    [T, Y] = rk4Systems(F, 1, 55, Y0, 0.1);

    %% Extract predicted Q
    indx = ismember(round(T, 5), 1:55);
    Q_pred = Y(indx, 1);

    % Predicted new cases
    Y_hat = alpha1*Q_pred;

    % Ensure vectors matcch
    Y_hat = Y_hat(:);
    Y_obs = Y_obs(:);

    %% Compute Gaussian NLL
    m = length(Y_obs);
    sumsqrerr = sum((Y_obs - Y_hat).^2);
    ll = -(m/2)*log(2*pi) - m*log(sigma_err) - sumsqrerr / (2 * sigma_err^2);
    nll = -ll;

    if isnan(nll) || isinf(nll)
        nll = 1e12;
    end
end

function splineFittingDailyInf(Y_obs, splineCoeffs, t_vec)
    % This function shows the graph of the observed daily infected persons compared with its interpolated splines.
    % Input:
    %   Y_obs - vector of observed daily infected. 
    %   splineCoeffs - a vector containing the coefficients of the spline interpolation.
    %   t_vec - time vector

    %% Plot observed cases
    figure;
    p = plot(1:55, Y_obs, "o", "LineWidth", 2, "DisplayName", "Observed Daily Infected Cases");
    p.MarkerFaceColor = p.Color;
    hold on;

    %% Plot splines
    t_fit = linspace(1, 55, 200);
    Y_fit = zeros(length(t_fit), 1);

    for i = 1:length(t_fit)
        y = splineEval(splineCoeffs, t_fit(i), t_vec);
        Y_fit(i) = y;
    end

    plot(t_fit, Y_fit, "LineWidth", 2, "DisplayName", "Spline Interpolation");
    xlabel("t");
    ylabel("Daily Infected Persons");
    legend("show");
    title("Cubic Spline Interpolation of Daily Infected Persons");
    grid("on");
end

function showPredictedQ(alpha1_est, alpha2_est, Y_obs, t_vec, splineCoeffs, alpha3, sigma, mu)
    % This function shows the graph of the predicted daily infected individuals.
    % Input:
    %   alpha1_est - estimated value for alpha1.
    %   alpha2_est - estimated value for alpha2.
    %   Y_obs - observed daily infected individuals 
    %   t_vec - time vector.
    %   splineCoeffs - row vector of spline interpolation coefficients
    %   alpha3 - estimate for alpha3.
    %   sigma - estimate for sigma.
    %   mu - estimate for mu.

    %% Plot observed daily new cases
    figure;
    p = plot(1:55, Y_obs, "o", "LineWidth", 2, "DisplayName", "Observed New Daily Infected Individuals");
    p.MarkerFaceColor = p.Color;
    hold on;

    %% Initial values
    I1 = 2;
    Q1 = ((alpha3 + sigma + mu)*I1)/alpha1_est;
    Y0 = [Q1; I1];

    %% Construct model
    U = @(t) 2 * max(0, splineEval(splineCoeffs, t+5, t_vec));
    dQ1 = @(t, Q, I) U(t) - (alpha1_est + alpha2_est + mu)*Q;
    dI1 = @(t, Q, I) alpha1_est*Q - (alpha3 + sigma + mu)*I;
    F1 = @(t, Y) [dQ1(t, Y(1), Y(2)); dI1(t, Y(1), Y(2))];

    %% Solve the replicated model
    [myT, myY] = rk4Systems(F1, 1, 55, Y0, 0.1);

    % Set values to study params
    alpha1 = 0.5;
    alpha2 = 0.56;

    %% Construct study's model
    Q1_study = ((alpha3 + sigma + mu)*I1)/alpha1;
    Y0_study = [Q1_study; I1];

    dQ2 = @(t, Q, I) U(t) - (alpha1 + alpha2 + mu)*Q;
    dI2 = @(t, Q, I) alpha1*Q - (alpha3 + sigma + mu)*I;
    F2 = @(t, Y) [dQ2(t, Y(1), Y(2)); dI2(t, Y(1), Y(2))];

    %% Solve study's modek
    [studyT, studyY] = rk4Systems(F2, 1, 55, Y0_study, 0.1);

    %% Plot both trajectories
    plot(myT, alpha1_est*myY(:, 1), "LineWidth", 2, "DisplayName", "Predicted Daily New Cases (Replicated Parameter)");
    hold on;
    plot(studyT, alpha1*studyY(:, 1), "LineWidth", 2, "DisplayName", "Predicted Daily New Cases (Study Parameter)");
    hold on;
    xlabel("t");
    ylabel("Daily New Cases");
    ylim([0, max(Y_obs)*1.2]);
    legend("show");
    title("Daily New Cases Predicted by dQ/dt");
    grid("on"); 

    %% Compute regression metrics
    idxMyQ    = ismember(round(myT, 5), 1:55);
    idxStudyQ = ismember(round(studyT, 5), 1:55);

    fitMetrics('Daily New Cases (Replicated)', Y_obs, alpha1_est * myY(idxMyQ, 1));
    fitMetrics('Daily New Cases (Study)', Y_obs, alpha1 * studyY(idxStudyQ, 1));
    fprintf('--------------------------------------------------------------------------------\n');
end
