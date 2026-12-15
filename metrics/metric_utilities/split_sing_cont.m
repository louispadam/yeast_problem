function [return_x,return_cont,return_sing,return_mass] = ...
         split_sing_cont(mesh,mass)
%SPLIT_SING_CONT Split periodic Langrangian data into singluar and
%  continuous components.
%
%  REQUIRED INPUTS:
%    mesh   - Lagrangian mesh
%    mass   - Masses associated to left boundary points
%
%  OUTPUTS:
%    return_x    - Consolidated mesh (no repeats)
%    return_cont - Continuous component
%    return_sing - Singular component
%    return_mass - Mass on continuous segments
%
%  Last updated 10/08/26 by Adam Petrucci
%
arguments (Input)
    mesh
    mass
end
arguments (Output)
    return_x
    return_cont
    return_sing
    return_mass
end

    % Set up objects
    n = length(mesh);
    return_x    = zeros(1,n);
    return_cont = zeros(1,n);
    return_sing = zeros(1,n);
    return_mass = zeros(1,n);

    i = 1;  % (original) mesh counter
    k = 0;  % (new) mesh counter

    while i <= n

        % increment counter
        k = k+1;

        % find string of repeats
        j = i;
        while j < n && mesh(j+1) == mesh(i)
            j = j+1;
        end

        % update mesh
        return_x(k) = mesh(i);

        % update singular component
        return_sing(k) = sum(mass(i:j-1));

        % update cont component
        if j < n
            width = mesh(j+1)-mesh(j);
        else
            width = mesh(1)+1-mesh(j);
        end
        return_cont(k) = mass(j)/width;
        return_mass(k) = mass(j);

        % increment counter
        i = j+1;

    end

    % return output objects
    return_x    = return_x(1:k);
    return_cont = return_cont(1:k);
    return_sing = return_sing(1:k);
    return_mass = return_mass(1:k);

end