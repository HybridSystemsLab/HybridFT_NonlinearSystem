classdef NonlinSys < HybridSystem
    
    properties(SetAccess=immutable)
        theta
        gamma
        lambda
        alpha
        noise
    end

    properties 
        
    end
    
    methods 
        function this = NonlinSys(parameters)
            state_dim = 81; % (x,thetahat,psi,eta)
            this = this@HybridSystem(state_dim);
            
            this.theta = parameters.theta;
            this.gamma = parameters.gamma;
            this.lambda = parameters.lambda;
            this.alpha = parameters.alpha;
            this.noise = parameters.noise;
        end

        function zdot = flowMap(this, z, t, j)     
            persistent u_prev x_prev;

            x = z(1:3);
            thetahat = z(4:8);
            psi = reshape(z(9:23),3,5);
            eta = z(24:26);
            Phi = reshape(z(27:51),5,5);
            Q = reshape(z(52:76),5,5);
            m = z(77:81);
            
            xm = x + [0.5; 0.5; 0.5]*sin(10*t)*this.noise;

            psi0 = 0;
            psi1 = [xm(1); 0; 0; 0; 0];
            psi2 = [0; xm(1); 0; 0; 0];
            psi3 = [0; 0; xm(1)^3; xm(2); xm(3)];
            beta0 = 2 + sin(xm(1));

            yr = 1;
            d1yr = 0;
            d2yr = 0;
            d3yr = 0;
            
            z1 = xm(1) - yr;
            w1 = psi1;
            tau1 = w1*z1;
            beta1 = thetahat'*w1;
            alpha1 = -z1 - beta1 + d1yr;
            
            z2 = xm(2) - alpha1;
            w2 = psi2;
            tau2 = tau1 + w2*z2;
            da1_dthetahat = -w1';
            beta2 = thetahat'*w2;
            alpha2 = -z2 - z1 - beta2 + d2yr ...
                        + da1_dthetahat*tau1 + z2*da1_dthetahat*w2;
            
            z3 = xm(3) - alpha2;
            w3 = psi3;
            tau3 = tau2 + w3*z3;
            da2_dthetahat = -w2';
            beta3 = thetahat'*w3;
            alpha3 = -z3 - z2 - beta3 + d3yr ...
                        + da2_dthetahat*tau2 + z3*da2_dthetahat*w3;
            
            u = (alpha3 - psi0)/beta0;

            % enforce Litschitz constant on u
            L_u = 10;

            if isempty(x_prev) || isempty(u_prev)
                x_prev = x;
                u_prev = u;
            else
                L_act = norm(u_prev - u) / norm(x_prev - x);

                if L_act > L_u
                    u = u .* (L_u / L_act);
                end
            end

            
            x1dot = x(2) + this.theta(1)*x(1);
            x2dot = x(3) + this.theta(2)*x(1);
            x3dot = this.theta(3)*x(1)^3 + this.theta(4)*x(2) + this.theta(5)*x(3) + (2+sin(x(1)))*u;
            xdot = [x1dot; x2dot; x3dot;];

            f = [xm(2); xm(3); (2 + sin(xm(1)))*u];
            phi = [xm(1) 0     0       0     0;
                   0     xm(1) 0       0     0;
                   0     0     xm(1)^3 xm(2) xm(3)];

            psidot = -this.lambda*psi + phi;
            etadot = -this.lambda*(xm + eta) - f;
            y = xm + eta;
            thetahatdot = this.gamma*psi.'*(y - psi*thetahat);
            
            Phidot = -this.gamma*(psi'*psi)*Phi;
            Qdot = psi'*psi;
            mdot = 0*m;

            zdot = [xdot; thetahatdot; psidot(:); etadot; Phidot(:); Qdot(:); mdot];
        end

        function zplus = jumpMap(this, z, t, j)
            x = z(1:3);
            thetahat = z(4:8);
            psi = reshape(z(9:23),3,5);
            eta = z(24:26);
            Phi = reshape(z(27:51),5,5);
            Q = reshape(z(52:76),5,5);
            m = z(77:81);
            
            if min(eigs(Q)) >= this.alpha
                I = eye(5);
                K1 = -inv(Phi-I);
                K2 = I-K1;
                R = K1*thetahat + K2*m;
                
                xplus = x;
                thetahatplus = R;
                psiplus = 0*psi;
                etaplus = -x;
                Phiplus = I;
                Qplus = zeros(5,5);
                mplus = R;
                
            else
                xplus = x;
                thetahatplus = thetahat;
                psiplus = psi;
                etaplus = eta;
                Phiplus = Phi;
                Qplus = Q;
                mplus = m;
            end

            zplus = [xplus; thetahatplus; psiplus(:); etaplus; Phiplus(:); Qplus(:); mplus];
        end
        
        function inC = flowSetIndicator(this, z, t, j)
            x = z(1:3);
            thetahat = z(4:8);
            psi = reshape(z(9:23),3,5);
            eta = z(24:26);
            Phi = reshape(z(27:51),5,5);
            Q = reshape(z(52:76),5,5);
            m = z(77:81);
            
            if min(eigs(Q)) <= this.alpha
                inC = 1;
            else
                inC = 0;
            end
        end

        function inD = jumpSetIndicator(this, z, t, j)
            x = z(1:3);
            thetahat = z(4:8);
            psi = reshape(z(9:23),3,5);
            eta = z(24:26);
            Phi = reshape(z(27:51),5,5);
            Q = reshape(z(52:76),5,5);
            m = z(77:81);
            
            if min(eigs(Q)) >= this.alpha
                inD = 1;
            else
                inD = 0;
            end
        end
    end
end
