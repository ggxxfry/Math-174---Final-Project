function fitMetrics(label, y_obs, y_pred)
    % This function computes the regression metrics given the observed and predicted values. 
    % Input:
    %   label - label in string form to print.
    %   y_obs - observed y data.
    %   y_pred - predicted y data. 

    % Make sure that both vectors are of the same size
    y_obs = y_obs(:);
    y_pred = y_pred(:);

    %% Compute metrics
    rmse = sqrt(mean((y_obs - y_pred).^2));                                                 % Root-mean-squared 
    mae  = mean(abs(y_obs - y_pred));                                                       % Mean absolute error
    r2   = 1 - sum((y_obs - y_pred).^2) / sum((y_obs - mean(y_obs)).^2);                    % Coeff of determination
    
    fprintf("%-38s | RMSE: %10.2f | MAE: %10.2f | R^2: %7.4f\n", label, rmse, mae, r2);
end