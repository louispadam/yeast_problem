function return_data = metric_equilibrium(x,t_data,p_data,c_data)
%METRIC_EQUILIBRIUM Compute minimum of p_data from each slice in c_data.
%  This was intended to isolate the issue of translational variance when
%  simulating data on periodic domains. This method compares a (presumably
%  last) state to every state (presumably in the last revolution,
%  approximated here as occurring ~1 unit of time with the end) preceding
%  it. It uses LP_INTEGRATE as metric.
%
%  REQUIRED INPUTS:
%    x        - Spatial discretization
%    t_data   - Time vector
%    p_data   - State to compare against
%    c_data   - States to optimize against
%
%  OUTPUTS:
%    return_data  - Minimum value and index in time vector at which the
%      minimum values is acheived.
%
%  Last updated 12/10/26 by Adam Petrucci
%
%  WARNING: This function was not dated previous to overhauling
%  documentation. The above date is therefore not representative of the
%  last actual modification.
%
%  See also LP_INTEGRATE
%
arguments (Input)
    x
    t_data
    p_data
    c_data
end
arguments (Output)
    return_data
end

    % Process the state of interest
    d_p_d = histcounts(p_data(end,:), x);
    d_p_d = cat(2,d_p_d,[0]);
    lp = lp_integrate(x,d_p_d,1);
    d_p_d = d_p_d/lp;

    % Determine number of slices to study (all within unit time)
    steps_in_rev = sum(t_data>t_data(end)-1);

    trans_dists = zeros([1,steps_in_rev]);

    % Compute distance from each candidate
    for i = 1:steps_in_rev
         trans_dists(i) = lp_integrate(x,abs(c_data(end-i+1,:)-d_p_d),1);
    end

    % Extract minimum
    [min_val, min_ind] = min(trans_dists);

    return_data = [min_val,min_ind];

end