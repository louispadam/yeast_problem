function [return_time, return_final] = ...
    analyze_clusters(time_vec,cluster_data)
%ANALYZE_CLUSTERS Analyze cluster data by determining the dominating mode
%  (the final number of clusters), also denoted NOC, and the time at which
%  this mode becomes dominant. The function is designed to be paired with
%  QUANTIFY_CLUSTERING, which computes modes from raw time-series data.
%
%  REQUIRED INPUTS:
%    time_vec     - Time data associated to slices of cluster data
%    cluster_data - Magnitude of cluster modes at each time slice
%
%  OUTPUTS:
%    return_time  - Time at which state transitions to final NOC
%    return_final - Final NOC
%
%  Last updated 08/25/26 by Adam Petrucci
%
%  See also QUANTIFY_CLUSTERING
%
arguments (Input)
    time_vec
    cluster_data
end
arguments (Output)
    return_time
    return_final
end

    % Determine final NOC
    [~,max_cluster] = max(cluster_data,[],2);
    final_cluster = max_cluster(end);

    % Determine first appears of final NOC
    transition_index = length(max_cluster) + 1 - ...
            find(flip(max_cluster)~=final_cluster,1,'first');

    % In case final NOC is same as initial NOC (so index is empty)
    if isempty(transition_index)
        transition_index = 1;
    end

    return_time = time_vec(transition_index);
    return_final = final_cluster;

end