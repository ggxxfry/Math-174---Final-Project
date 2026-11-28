function yq = splineEval(splineCoeffs, xq, x)
    % This function evaluates the cubic spline at a point xq.
    % Input:
    %   splineCoeffs - the vector containing the coefficients of the cubic spline
    %   xq - the point to evaluate
    %   x - the vector of all x values in the data
    % Output:
    %   yq - the function value

    i = find(x <= xq, 1, "last");

    if  i >= length(x)
        i = length(x) - 1;
    end

    %% Copmpute function
    idx = 4*i - 3;
    yq = splineCoeffs(idx)*xq^3 + splineCoeffs(idx+1)*xq^2 + splineCoeffs(idx+2)*xq + splineCoeffs(idx+3);
end