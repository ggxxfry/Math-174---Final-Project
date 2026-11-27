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
    theta0 = log(0.5);              % Initial value

    objFunc = @(theta) deltaSSR(theta, splineCoeffs, t_vec, R_obs, alpha3, mu);         % Objective function to minimize

    options = optimset('Display', 'off', 'MaxFunEvals', 2000, 'Maxiter', 2000);
    best_theta = fminsearch(objFunc, theta0, options);

    % Access best estimate
    delta_est = exp(best_theta);

    %% Show interpolation results
    splineFittingInf(I_obs, splineCoeffs, t_vec);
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