function delta_est = immunityLoss(dataT, alpha3, mu)

    %% Set variables
    n = length(dataT{:, "t"});
    t_vec = dataT{:, "t"};

    %% Set-up R(t)
    R_obs = dataT{:, "R"};

    %% Set-up I(t) us AC
    I_obs = dataT{:, "AC"};
    [A, rhs] = cubicSplineMatrix(t_vec, I_obs);
    splineCoeffs = A\rhs;

    %% fminsearch set up
    theta0 = log(0.5);

    objFunc = @(theta) deltaSSR(theta, splineCoeffs, t_vec, R_obs, alpha3, mu);

    options = optimset('Display', 'final', 'MaxFunEvals', 2000, 'Maxiter', 2000);
    best_theta = fminsearch(objFunc, theta0, options);

    delta_est = exp(best_theta);
end

function ssr = deltaSSR(theta, splineCoeffs, t_vec, R_obs, alpha3, mu)
    delta = exp(theta);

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