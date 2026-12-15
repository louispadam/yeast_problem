function return_data = quantify_clustering(state,options)
%QUANTIFY_CLUSTERING Estimate prominence of clustering by computing Fourier
%  modes of an empirical measure. Intuitively, embed data in the unit
%  circle of the complex plane and take the weighted average so antipodal
%  points cancel. Exponentiation reduces symmetry, thereby mitigating
%  cancellation. Data may be analyzed with ANALYZE_CLUSTERS.
%
%  REQUIRED INPUTS:
%    state       - State vector in [mesh;mass] format
%
%  OPTIONAL INPUTS:
%    Modes       - Number of modes to monitor (default 7)
%
%  OUTPUTS:
%    return_data - Matrix to be interpreted [time x data]. Data is a vector
%                    representing prominence of a k-cluster
%
%  Last updated 11/13/26 by Adam Petrucci
%
%  See also ANALYZE_CLUSTERS
%
arguments (Input) 
    state
end
arguments (Input)
    options.Modes int8 = 5
end

    % Collect inputs
    Modes = options.Modes;

    % Extract data
    mesh = state(1,:);
    mass = state(2,:);

    % Embed into complex plane
    angles = 2*pi*mesh;
    F_angles = exp(1i*angles);
    F_kangles = F_angles;

    % Primary storage object
    modes_vec = ones([1,Modes]);

    % Exponentiate mesh by k to mitigate cancellation of k-symmetries or
    % approximate kth Fourier mode, depending on your preferred perspective
    for k = 1:Modes
        modes_vec(k) = mean(mass .* F_kangles);
        F_kangles = F_kangles .* F_angles;
    end

    return_data = modes_vec;

end