function [Fcont_loc, Ftarg_loc, DOFs_cont, DOFs_targ, Xi_cont, Xi_targ] = Penalty(penalty, ContactBody,TargetBody, Data)
        
        Xi_targ = Data.IsoCoorProjected;
        Xi_cont = Data.IsoCoordContactPoint;
        
        DOFs_targ =  TargetBody.xloc(Data.ElementProjected,:);
        DOFs_cont =  ContactBody.xloc(Data.ElementContactPoint,:); % associated DOFs   
        
        gap = Data.Gap; 
        
        Normal_targ =  Data.NormalProjected';
        %Normal_cont = -Normal_targ; % using closest-point contact projection 
        
        
        %Normal_cont =  Data.ContactPointNormals';   
        Normal_cont = -Normal_targ; % for really big curve, there is no garantee that F_targ * Normal_targ == F_cont * Normal_cont
        
        Ftarg_loc =  -penalty * gap * Normal_targ; % normal outward, but gap is negative
        Fcont_loc =  -penalty * gap * Normal_cont; % normal outward, but gap is negative                                                                             
        
