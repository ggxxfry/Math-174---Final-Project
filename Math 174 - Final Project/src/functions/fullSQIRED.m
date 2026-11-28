classdef fullSQIRED
    % This class defines an object that can be created that corresponds to the model. This class was created to consider the two models with differing parameter values

    properties
        % Parameters of the model
        mu double = 0;
        sigma double = 0;
        alpha1 double = 0;
        alpha2 double = 0;
        alpha3 double = 0;
        omega0 double = 0;
        omega1 double = 0;
        omega2 double = 0;
        d double = 0;
        delta double = 0;
        LambdaT double = 0;
        LambdaB double = 0;
        gamma double = 0;
        p1 double = 0;
        betamax double = 0;
        betamin double = 0;
        H0 double = 0;
        r0 double = 0;              % Basic reproduction number
    end

    methods
        function obj = fullSQIRED(paramVec)
            % This is the constructor to the class. It assigns the values of the paramVec to the corresponding parameters of the model.
            % Input:
            %   paramVec - a vector containing the model parameters. 
            % Output:
            %   obj - the fullSQIRED object.

            if nargin > 0
                propNames = properties(obj);

                % Assign parameters
                for i = 1:numel(paramVec)
                    obj.(propNames{i}) = paramVec(i);
                end

                % Compute R0
                obj.r0 = ((obj.alpha1*obj.p1)*(obj.betamax - obj.H0*(obj.betamax - obj.betamin)))/((obj.alpha1 + obj.alpha2 + obj.mu)*(obj.alpha3 + obj.sigma + obj.mu));
            end
        end

        function F = model(obj, t, Y)
            % This function handles the model in ODE form. 
            % Input:
            %   obj - the fullSQIRED object to consider.
            %   t - input value for the model.
            %   Y - a vector of input values: [S, Q, I, R, E, D].
            % Output:
            %   F - a row vector of function values. 
            
            S = Y(1);
            Q = Y(2);
            I = Y(3);
            R = Y(4);
            E = Y(5);
            D = Y(6);

            N = S + Q + I + R;

            H = obj.H0 + ((1 - obj.H0)*obj.omega0*E)/(1 + E);
            beta = obj.betamax - H*(obj.betamax - obj.betamin);
            lamFunc = (obj.p1*beta*I)/N;
            BigLam = obj.gamma*obj.LambdaT + obj.LambdaB;

            dS = BigLam - lamFunc*S - obj.mu*S + obj.alpha2*Q + obj.delta*R;
            dQ = lamFunc*S - (obj.alpha1 + obj.alpha2 + obj.mu)*Q;
            dI = obj.alpha1*Q - (obj.alpha3 + obj.sigma + obj.mu)*I;
            dR = obj.alpha3*I - (obj.delta + obj.mu)*R;
            dE = (obj.omega0*I)/(obj.omega1 + obj.omega2*I) - obj.d*E;
            dD = obj.sigma*I;

            F = [dS; dQ; dI; dR; dE; dD];
        end
    end

end