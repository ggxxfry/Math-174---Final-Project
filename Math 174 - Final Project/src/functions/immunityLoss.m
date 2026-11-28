function delta_est = immunityLoss(dataT, alpha3, mu)
    % This function estimates the parameter $\delta$ by performing nonlinear least squares. 
    % Input:
    %   dataT - vector of real world data.
    %   alpha3 - estimate for alpha3.
    %   mu - estimate for mu.
    % Output:
    %   delta_est - estimate for the parameter $\delta$

    %% Set variables
    n = length(dataT{:, "t"});
    t_vec = dataT{:, "t"};

    %% Set-up R(t)
    % R compartment from data
    R_obs = dataT{:, "R"};

    %% Set-up I(t) us AC
    % I compartment from data
    I_obs = dataT{:, "AC"};
    [A, rhs] = cubicSplineMatrix(t_vec, I_obs);         % Fit I using cubic splines
    splineCoeffs = A\rhs;

    %% fminsearch set up
    theta0 = log(0.5);                                  % Initial value

    objFunc = @(theta) deltaSSR(theta, splineCoeffs, t_vec, R_obs, alpha3, mu);         % Objective function to minimize

    options = optimset('Display', 'off', 'MaxFunEvals', 2000, 'Maxiter', 2000);
    best_theta = fminsearch(objFunc, theta0, options);

    % Access best estimate
    delta_est = exp(best_theta);

    %% Show interpolation results
    splineFittingInf(I_obs, splineCoeffs, t_vec);
    showPredictedR(delta_est, R_obs, t_vec, splineCoeffs, alpha3, mu);
end

function ssr = deltaSSR(theta, splineCoeffs, t_vec, R_obs, alpha3, mu)
    % This function calculates the sum of squared residuals given the observed and predicted points from RK4. 
    % Input:
    %   theta - input to the objective function.
    %   splineCoeffs - a vector containing the coefficients of the spline interpolation.
    %   t_vec - time vector
    %   R_obs - vector of observed recovered individuals. 
    %   alpha3 - estimate for alpha3.
    %   mu - estimate for mu.
    % Output:
    %   ssr - sum of squared residuals

    % Access obj func input
    delta = exp(theta);

    % Ensure that estimates remain biologically relevant
    if delta < 0.0001 || delta > 10.0
        ssr = 1e18;
        return;
    end

    %% Define model
    I_func = @(t) max(0, splineEval(splineCoeffs, t, t_vec));
    dR = @(t, R) alpha3*I_func(t) - (delta + mu)*R;

    %% Initial values
    R1 = R_obs(1);

    %% Solve system using RK4
    [T, Y] = rk4Systems(dR, 1, 60, R1, 0.1);

    % Ensure that vectors are of the same size
    T = T(:);
    if size(Y, 1) ~= length(T)
        Y = Y';
    end

    %% Extract predicted R at integer days 1:60
    indx = ismember(round(T, 5), 1:60);
    R_pred = Y(indx, 1);

    % Ensure column vectors match
    R_pred = R_pred(:);
    R_obs = R_obs(:);

    %% Compute Sum of Squared Residuals (Nonlinear Least Squares objective)
    ssr = sum((R_obs - R_pred).^2);

    if isnan(ssr) || isinf(ssr)
        ssr = 1e18;
    end
end

function splineFittingInf(I_obs, splineCoeffs, t_vec)
    % This function shows the graph of the infected compartment compared with its interpolated splines.
    % Input:
    %   I_obs - vector of observed daily infected. 
    %   splineCoeffs - a vector containing the coefficients of the spline interpolation.
    %   t_vec - time vector

    %% Plot observed Infected
    figure;
    p = plot(t_vec, I_obs, "o", "LineWidth", 2, "DisplayName", "Active Cases");
    p.MarkerFaceColor = p.Color;
    hold on;

    %% Plot splines
    t_fit = linspace(1, 60, 200);
    Y_fit = zeros(length(t_fit), 1);

    for i = 1:length(t_fit)
        y = splineEval(splineCoeffs, t_fit(i), t_vec);
        Y_fit(i) = y;
    end

    plot(t_fit, Y_fit, "LineWidth", 2, "DisplayName", "Spline Interpolation");
    xlabel("t");
    ylabel("Number of Infected Humans");
    legend("show");
    title("Cubic Spline Interpolation of Infected Persons");
    grid("on");
end

function showPredictedR(delta_est, R_obs, t_vec, splineCoeffs, alpha3, mu)
    % This function shows the graph of the predicted trajectories for compartment R
    % Input:
    %   delta_est - estimated delta.
    %   R_obs - observed recovered persons.
    %   t_vec - time vector.
    %   splineCoeffs - row vector of spline interpolation coefficients
    %   alpha3 - estimate for alpha3.
    %   mu - estimate for mu.

    %% Plot observed recovered persons
    figure;
    p = plot(t_vec, R_obs, "o", "DisplayName", "Observed Recovered Persons");
    p.MarkerFaceColor = p.Color;
    hold on;

    %% Construct and solve model for the replication
    I_func = @(t) max(0, splineEval(splineCoeffs, t, t_vec));
    dR1 = @(t, R) alpha3*I_func(t) - (delta_est + mu)*R;

    [myT, myY] = rk4Systems(dR1, 1, 60, R_obs(1), 0.1);

    % Change delta value to the study's estimate
    delta = 0.4335;
    dR2 = @(t, R) alpha3*I_func(t) - (delta + mu)*R;

    %% Solve model for the study
    [studyT, studyY] = rk4Systems(dR2, 1, 60, R_obs(1), 0.1);

    %% Plot both trajectories
    plot(myT, myY, "LineWidth", 2, "DisplayName", "Predicted Recovered (Replicated Parameter)");
    hold on;
    plot(studyT, studyY, "LineWidth", 2, "DisplayName", "Predicted Recovered (Study Parameter)");
    hold on;
    xlabel("t");
    ylabel("Recovered Persons");
    legend("show");
    title("Recovered Persons Predicted by dR/dt");
    grid("on"); 

    %% Compute regression metrics
    idxMyR = ismember(round(myT, 5), 1:60);
    idxStudyR = ismember(round(studyT, 5), 1:60);

    fitMetrics('Recovered Persons (Replicated)', R_obs, myY(idxMyR));
    fitMetrics('Recovered Persons (Study)', R_obs, studyY(idxStudyR));
    fprintf('--------------------------------------------------------------------------------\n');
end