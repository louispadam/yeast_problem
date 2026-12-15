function return_data = euler_to_lagrange(eul_coord, density)
%EULER_TO_LAGRANGE Convert a Eulerian data to a format amenable for
%  Lagrangian methods. Mass on cells is approximated from density values
%  and assigned to the given mesh. It is functionally the inverse of
%  LAGRANGE_TO_EULER.
%
%  REQUIRED INPUTS:
%    eul_coord - Spatial discretization (Eulerian)
%    density   - Density values on the spatial mesh
%
%  OUTPUTS:
%    return_data - Lagrangian data
%
%    WARNING: Data is outputted in the format [mesh;mass].
%
%  Last updated 10/16/26 by Adam Petrucci
%
%  See also LAGRANGE_TO_EULER
%
arguments (Input)
    eul_coord
    density
end
arguments (Output)
    return_data
end

    lag_mass = ([density(2:end) + density(1:end-1), ...
                          density(1) + density(end)] .* ...
                [eul_coord(2:end) - eul_coord(1:end-1), ...
                   mod(eul_coord(1) - eul_coord(end),1)])/2;

    return_data = [eul_coord;lag_mass];

end