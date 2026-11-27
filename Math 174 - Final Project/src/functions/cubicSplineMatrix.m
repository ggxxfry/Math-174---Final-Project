function [A, rhs] = cubicSplineMatrix(x, y)
    % This function creates the system for solving the 4*(n-1) unknowns in cubic spline interpolation. 
    % Input:
    %   x - x-values of the data
    %   y - y-values of the data
    % Output:
    %   [A, rhs] - the resulting 4*(n-1)x4*(n-1) system. A is the coefficient matrix while rhs is the 
    %               right-hand side of the equations.

    n = length(x); % No. of data points.
    intervals = n-1; % No. of intervals. 
    A = zeros(4*(n-1)); % Creating of the 4*(n-1)x4*(n-1) matrix.
    rhs = zeros(4*(n-1), 1); % Right-hand side vector
    rownum = 1; % row counter

    % This loop computes the function values of the general cubic function and assigns its coefficients to the first 
    % 4*(n-1)/2 rows of matrix A. This serves as the first few constraints for the system in solving the 4*(n-1) unknowns.
    for k = 1:intervals
        x1 = x(k);
        x2 = x(k+1);
        y1 = y(k);
        y2 = y(k+1);

        % Computing coefficients
        cubic1 = [x1^3, x1^2, x1, 1];
        cubic2 = [x2^3, x2^2, x2, 1];

        % Assigning cubic1 and cubic2 to their respective places. 
        A(rownum, 4*k - 3: 4*k) = cubic1;
        rhs(rownum) = y1;
        rownum = rownum + 1;

        A(rownum, 4*k - 3: 4*k) = cubic2;
        rhs(rownum) = y2;
        rownum = rownum + 1;
    end

    % Computes and solves the resulting coefficients of the unknowns for property IV of the cubic splines (ie. functions that meet 
    % at nodes have equal first derivatives).
    for k = 1:intervals-1
        x2 = x(k+1);

        % Computing coefficients
        deriv1 = [-3*x2^2, -2*x2, -1, 0];
        deriv2 = [3*x2^2, 2*x2, 1, 0];

        % Assigning deriv1 and deriv2 to their respective places.
        A(rownum, 1 + (k-1)*4: 8 + (k-1)*4) = [deriv1, deriv2];
        rownum = rownum + 1;
    end

    % Computes and solves the resulting coefficients of the unknowns for property V of the cubic splines (ie. functions that meet 
    % at nodes have equal second derivatives).
    for k = 1:intervals-1
        x2 = x(k+1);

        % Computing coefficients
        deriv1 = [-6*x2, -2, 0, 0];
        deriv2 = [6*x2, 2, 0, 0];

        % Assigning deriv1 and deriv2 to their respective places.
        A(rownum, 1 + (k-1)*4: 8 + (k-1)*4) = [deriv1, deriv2];
        rownum = rownum + 1;
    end

        % Natural spline
    x1 = x(1);
    A(rownum, 1:4) = [6*x1, 2, 0, 0];
    rownum = rownum + 1;
    x2 = x(n);
    A(rownum, 4*intervals - 3: 4*intervals) = [6*x2, 2, 0, 0];

end