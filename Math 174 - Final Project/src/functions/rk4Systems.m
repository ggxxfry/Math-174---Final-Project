function [T, Y] = rk4Systems(F, a, b, ya, h)
    % This function implements the RK4 method to solve a general n-dimensional system of ODEs.
    %
    % Input:
    %   F  - Function handle representing dY/dt = F(t, Y), returning an n x 1 column vector.
    %   a  - The left endpoint of the interval [a, b].
    %   b  - The right endpoint of the interval [a, b].
    %   ya - Initial condition vector Y(a) = ya of length n.
    %   h  - The step size.
    %
    % Output:
    %   T  - Column vector of time values (N x 1).
    %   Y  - Matrix of solution values (N x n), where each column corresponds to a state variable.

    %% Initialize Variables
    T = (a:h:b)';                  % Create a column vector of t-values
    ya = ya(:);                    % Ensure initial condition is an n x 1 column vector
    n = length(ya);                % Determine the number of equations (system dimension)
    N = length(T);                 % Number of time steps
    
    Y = zeros(N, n);               % Preallocate N x n solution matrix
    Y(1, :) = ya';                 % Store initial conditions in the first row

    %% Method Proper
    for i = 1:N-1
        t_curr = T(i);
        y_curr = Y(i, :)';         % Extract current state as an n x 1 column vector
        
        % Calculate RK4 slope vectors (k1 - k4)
        k1 = F(t_curr, y_curr);
        k2 = F(t_curr + h/2, y_curr + (h/2) * k1);
        k3 = F(t_curr + h/2, y_curr + (h/2) * k2);
        k4 = F(t_curr + h,   y_curr + h * k3);
        
        % Compute next state vector and store as a row in Y
        y_next = y_curr + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
        Y(i+1, :) = y_next';
    end
end
