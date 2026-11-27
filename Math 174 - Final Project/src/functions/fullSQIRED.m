classdef fullSQIRED
    properties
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
        r0 double = 0;
    end

    methods
        function obj = fullSQIRED(paramVec)
            if nargin > 0
                propNames = properties(obj);

                for i = 1:numel(paramVec)
                    obj.(propNames{i}) = paramVec(i);
                end

                obj.r0 = ((obj.alpha1*obj.p1)*(obj.betamax - obj.H0*(obj.betamax - obj.betamin)))/((obj.alpha1 + obj.alpha2 + obj.mu)*(obj.alpha3 + obj.sigma + obj.mu));
            end
        end

        function F = model(obj, t, Y)
            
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