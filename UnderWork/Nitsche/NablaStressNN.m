function [Sigma_n,Sigma_nn,nabla_Sigma,nabla_Sigma_nn] = NablaStressNN(Body,DOFs,N,Xi)
         
         h = 1e-10; % it is applied in local isoparametric coordinates 
                   % and variates alongside with element size (no need being large)  

         xi = Xi(1);
         eta = Xi(2);
         zeta = Xi(3);

         q= Body.q(DOFs);         
         q0= Body.q0(DOFs);
         q0f= Body.q0f(DOFs);
         u= Body.u(DOFs);
         F = Body.F(q,q0,u,xi,eta,zeta); 
         S= Body.S(F,q0,q0f,xi,eta,zeta);                        
         Sigma = Body.Sigma;
         Sigma_init = Sigma(F,S);
         Sigma_n = Sigma_init * N;
         Sigma_nn = N' * Sigma_n;   
                 
         vec=Xi;

         nabla_Sigma_xi = zeros(3,3,3);
         for i = 1:3

            delta = -h;
            vec_shift =  vec;

            % For simplicity, stability and consistency: 
            % making sure the variation of xi is within the same element            
            if vec(i) - h < -1
                delta = h;
            end

            vec_shift(i) =vec_shift(i) + delta;
            F_shift = Body.F(q,q0,u,vec_shift(1),vec_shift(2),vec_shift(3));    
            S_shift = Body.S(F_shift,q0,q0f,vec_shift(1),vec_shift(2),vec_shift(3));
            Sigma_shift =  Sigma(F_shift,S_shift);
            %% TODO: be sure it in the same patch
            % we have small displacments, highly likely we in the same patch
            nabla_Sigma_xi(:,:,i) = (Sigma_shift - Sigma_init) / delta;

         end
            
         nabla_Sigma = zeros(3,3,3);
         Jinv = Body.nabla_by_xi(q0,xi,eta,zeta)^(-1); 
         for i = 1:3
             for j = 1:3
                 nabla_Sigma(:,:,i) = nabla_Sigma(:,:,i) + nabla_Sigma_xi(:,:,j)*Jinv(j,i); 
             end
         end    
                     

         nabla_Sigma_nn = zeros(3,1);
         for i = 1:3
             nabla_Sigma_nn(i) = N' * nabla_Sigma(:,:,i) * N;
         end
