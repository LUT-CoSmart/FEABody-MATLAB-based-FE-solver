function [Fcont_loc, Ftarg_loc, DOFs_cont, DOFs_targ, Xi_cont, Xi_targ] = Nitsche(penalty, ContactBody,TargetBody, Data)

        Ftarg_loc = zeros(3,1);
        Fcont_loc = zeros(3,1);
        
        Xi_cont = Data.IsoCoordContactPoint;
        Xi_targ = Data.IsoCoorProjected;

        DOFs_cont =  ContactBody.xloc(Data.ElementContactPoint,:); % associated DOFs   
        DOFs_targ =  TargetBody.xloc(Data.ElementProjected,:);

        gap = Data.Gap; % it is negative value

        Normal_targ =  Data.NormalProjected';
        %Normal_cont =  -Normal_targ;      
        Normal_cont =  Data.ContactPointNormals'; 
        
        % Nitsche part  
        [Sigma_n_targ,Sigma_nn_targ,~,nabla_Sigma_nn_targ] = NablaStressNN(TargetBody,DOFs_targ,Normal_targ,Xi_targ);
        [Sigma_n_cont,Sigma_nn_cont,~,nabla_Sigma_nn_cont] = NablaStressNN(ContactBody,DOFs_cont,Normal_cont,Xi_cont);

        PointSurface = Data.ContactBodyPointSurface;
        Sigma_nn_avg = 0.5 * abs(Sigma_nn_cont + Sigma_nn_targ)* PointSurface;

        coef = 0*gap * 0.5 * sign(Sigma_nn_cont + Sigma_nn_targ) * PointSurface;
        
        nablaN_contT = Data.nablaNormals_contact';
        nablaN_targT = Data.nablaNormals_projected';
        
        % Nitsche contact-pressure trial value.
        trial = Sigma_nn_avg + penalty*gap;
        if trial < 0
            p_contact = trial;        
            Fcont_loc = -p_contact * Normal_cont + coef*(nabla_Sigma_nn_cont + 2*nablaN_contT*Sigma_n_cont);
            Ftarg_loc = -p_contact * Normal_targ + coef*(nabla_Sigma_nn_targ + 2*nablaN_targT*Sigma_n_targ);
        end
                

