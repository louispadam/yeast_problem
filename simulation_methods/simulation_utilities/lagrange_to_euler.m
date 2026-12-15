function return_data = lagrange_to_euler(lag_coord, eul_coord, mass, options)
%LAGRANGE_TO_EULER Convert Lagrangian data into a data format amenable to
%  Eulerian methods. It is functionally the inverse of
%  LAGRANGE_TO_EULER.
%
%  REQUIRED INPUTS:
%    lag_coord - Spatial discretization (Lagrangian)
%    eul_coord - Desired spatial mesh (Eulerian)
%    mass      - Associated to Lagrangian data
%
%  OPTIONAL INPUTS:
%    Rho      - Continuous component of Lagrangian data
%    Atom     - Singular component of Lagrangian data
%
%    WARNING: The optional inputs are only included to potentially save
%    time in case they have already been calculated (as in CONT_CONS_LAG).
%    If omitted, they will be constructed.
%
%  OUTPUTS:
%    return_data - Eulerian data
%
%    WARNING: Data is outputted as a vector of density values associated to
%    the given Eulerian mesh.
%
%  Last updated 10/08/26 by Adam Petrucci
%
%  See also CONT_CONS_LAG
%
arguments (Input)
    lag_coord
    eul_coord
    mass
end
arguments (Input)
    options.Rho = []
    options.Atom = []
end
arguments (Output)
    return_data
end

    % Decompose Lagrangian data into continuous and singular components
    rho = options.Rho;
    atom = options.Atom;
    if isempty(rho)
        [lag_coord, rho, atom] = split_sing_cont(lag_coord,mass);
    elseif isempty(atom)
        atom = zeros(size(rho));
    end

    % Continuous cell masses
    width = [diff(lag_coord), lag_coord(1)+1-lag_coord(end)];
    cont_mass = rho .* width;

    % Periodic extensions
    d_ext    = [lag_coord(end)-1, lag_coord, lag_coord(1)+1];
    rho_ext  = [rho(end), rho, rho(1)];
    mass_ext = [cont_mass(end), cont_mass, cont_mass(1)];
    atom_ext = [atom(end), atom, atom(1)];
    ic_ext = [eul_coord,1];

    cum_mass = [0,cumsum(mass_ext + atom_ext)];

    % Linear interpolation of mass in Eulerian cells, leveraging
    % monotonicity of vectors
    interp_mass = zeros(size(ic_ext));
    k = 1;
    for i = 1:length(ic_ext)
        while k < length(d_ext) && ic_ext(i) >= d_ext(k+1)
              k = k + 1;
        end
        interp_mass(i) = cum_mass(k) + ...
                         atom_ext(k) * (ic_ext(i) > d_ext(k)) + ...
                         rho_ext(k) * (ic_ext(i) - d_ext(k));
    end

    % Density on Eulerian mesh
    return_data = diff(interp_mass) ./ diff(ic_ext);

end