function return_data = track_clusters(time_vec,data,options)
%TRACK_CLUSTERS Estimate cluster development in a simulation of the yeast
%  problem. This supports, discrete, eulerian, and lagrangian data formats.
%  It's primary function is to handle time series data; cluster detection
%  is implemented in QUANTIFY_CLUSTERING. Results may be analyzed with
%  ANALYZE_CLUSTERS.
%
%  REQUIRED INPUTS:
%    time_vec       - Time vector
%    data           - Data matrix (interpreted [time x data])
%
%    WARNING: Interpretation of data depends on format: discrete data
%    represents particle positions, eulerian data represents density on the
%    assumedly equipartitioned mesh, and lagrangian data represents the
%    mesh. In this latter case, the associated mass vector must be included
%    as an optional input.
%
%  OPTIONAL INPUTS:
%    Modes          - Number of modes to monitor (default 7)
%    IC_Mass        - Mass vector for lagrangian data (default [])
%    Type           - "Discrete", "Eulerian", or "Lagrangian"
%                       (default "Discrete")
%
%  OUTPUTS:
%    return_data    - Matrix to be interpreted [time x data]. Data is a
%                       vector representing prominence of a k-cluster
%
%  Last updated 11/13/26 by Adam Petrucci
%
%  See also QUANTIFY_CLUSTERING, ANALYZE_CLUSTERS
%
arguments (Input)
    time_vec
    data
end
arguments (Input)
    options.Modes int8 = 7
    options.IC_Mass = []
    options.Type string = "Discrete"
end
arguments (Output)
    return_data
end

    to_track = options.Modes;

    % QUANTIFY_CLUSTERING accepts data in [mesh;mass] format, so the input
    % must be reshaped accordingly

    % If lagrangian, use mass vector to prepare [mesh;mass]
    if strcmp(options.Type,"Lagrangian") 
        if isempty(options.IC_Mass)
            error("Specified Lagrangian format but did not provide " + ...
                  "mass vector.")
        end
        ic_mass = options.IC_Mass;
        to_send = @(z) process_lagrangian(z,ic_mass);

    % If eulerian, assume equipartitioned mesh to construct mesh.
    % Considering unit mass, density and mass are equivalent
    elseif strcmp(options.Type,"Eulerian")
        mesh_size = size(data,2);
        mesh = linspace(0,1-1/mesh_size,mesh_size);
        to_send = @(z) [mesh;z];

    % If discrete, assign each particle a mass of 1/N
    elseif strcmp(options.Type,"Discrete")
        num_par = size(data,2);
        mass = ones([1,num_par])/num_par;
        to_send = @(z) [z;mass];

    % This code is not intended for any other format
    else
        error("Did not recieve acceptable data format.")
    end

    % Primary storage object
    track_estuff = zeros([length(time_vec),to_track]);
 
    % Proceed through time-series
    for i = 1:length(time_vec)
        dd = squeeze(data(i,:));
        estuff = quantify_clustering(to_send(dd),...
                                     "Modes",options.Modes);
        track_estuff(i,:) = abs(estuff);
    end

    return_data = track_estuff;

end

% Helper function for preparing lagrangian data
function return_data = process_lagrangian(dd,ic_mass)
    mesh = dd(2:end);
    mass = circshift(ic_mass,-dd(1));
    return_data = [mesh;mass];
end