function Outcome = NablaNormal(Body,Outcome)
    
    h = 1e-11;

    n = numel(Outcome);   

    Normals = vertcat(Outcome.NormalProjected); % it is row vectors
    ContactPoints = vertcat(Outcome.ContactPoint); % it is row vectors
    ProjectedPoints = vertcat(Outcome.PointProjected); % it is row vectors

    for j = 1:n % Initialize new structure fields
        Outcome(j).nablaNormals_contact = zeros(3,3);
        Outcome(j).nablaNormals_projected = zeros(3,3);
    end

    for i = 1:3 % such as we do projection at the end, and points are ended up on the surface,  
                % there is no point to go to local coords

        % variation of contact points
        ContactPoints_variation = ContactPoints; % Reset all coordinates 
        ContactPoints_variation(:,i) = ContactPoints(:,i) - h;
        [~,~,~,Normals_variation_cont,~,~]=ProjectPoints(Body,ContactPoints_variation);

        % variation of target points   
        ProjectedPoints_variation = ProjectedPoints; % Reset all coordinates 
        ProjectedPoints_variation(:,i) = ProjectedPoints(:,i) - h;
        [~,~,~,Normals_variation_projected,~,~]=ProjectPoints(Body,ProjectedPoints_variation);
       
        for j = 1:n
            Outcome(j).nablaNormals_contact(:,i)= (Normals(j,:)' - Normals_variation_cont(j,:)') / h;
            Outcome(j).nablaNormals_projected(:,i) = (Normals(j,:)' - Normals_variation_projected(j,:)') / h;
        end      

    end



      
