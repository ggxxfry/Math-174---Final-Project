function [alpha1_est, alpha2_est] = rateOfProgression(dataT, dailyInfected, alpha3, sigma, mu)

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
    Y_obs = dailyInfected(1:55);

    figure;
    plot(1:55, Y_obs);
    hold on;
    t_fit = linspace(1, 55, 100);
    y_fit = [];

    for i = 1:length(t_fit)
        y = splineEval(splineCoeffs, t_fit(i), t_vec);
        y_fit = [y_fit, y];
    end

    plot(t_fit, y_fit);

    theta_0 = [log(0.5), log(0.5), log(500)];

    objFun = @(theta) gaussNLL(theta, splineCoeffs, t_vec, Y_obs, alpha3, sigma, mu);
    % objFun = @(theta) gaussNLL(theta, t_vec, Y_obs, alpha3, sigma, mu, pp);

    options = optimset('Display', 'final', 'MaxFunEvals', 2000, 'Maxiter', 2000);
    best_theta = fminsearch(objFun, theta_0, options);

    alpha1_est = exp(best_theta(1));
    alpha2_est = exp(best_theta(2));
    % fprintf("error std: %f", sqrt(exp(best_theta(3))));
end

function nll = gaussNLL(theta, splineCoeffs, t_vec, Y_obs, alpha3, sigma, mu)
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
    % U = @(t) 2 * max(0, ppval(pp, t+5));
    dQ = @(t, I, Q) U(t) - (alpha1 + alpha2 + mu)*Q;
    dI = @(t, I, Q) alpha1*Q - (alpha3 + sigma + mu)*I;
    F = @(t, Y) [dQ(t, Y(1), Y(2)); dI(t, Y(1), Y(2))];

    %% Initial values
    I1 = 2;
    Q1 = ((alpha3 + sigma + mu)*I1)/alpha1;
    Y0 = [Q1; I1];

    %% Solve system using RK4
    [T, Y] = rk4Systems(F, 1, 55, Y0, 1);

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
