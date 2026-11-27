function yq = splineEval(splineCoeffs, xq, x)
    i = find(x <= xq, 1, "last");

    if  i >= length(x)
        i = length(x) - 1;
    end

    idx = 4*i - 3;
    yq = splineCoeffs(idx)*xq^3 + splineCoeffs(idx+1)*xq^2 + splineCoeffs(idx+2)*xq + splineCoeffs(idx+3);
end