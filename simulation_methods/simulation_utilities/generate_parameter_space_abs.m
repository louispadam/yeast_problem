function return_data = generate_parameter_space_abs(L1,L2,L3,L4,options)
%GENERATE_PARAMETER_SPACE_ABS Generate an admissible parameter space from
%  given values. An admissible parameter set must be increasing and
%  preserve some minimum spacing between values. This method serves the
%  same purpose as GENERATE_PARAMETER_SPACE_REL but accepts slightly
%  different inputs, focusing on parameter values rather than parameter
%  distances.
%
%  REQUIRED INPUTS:
%    L1     - First parameter (s1 in yeast metabolism)
%    L2     - Second parameter (s2 in yeast metabolism)
%    L3     - Third parameter (r1 in yeast metabolism)
%    L4     - Fourth parameter (r1 in yeast metabolism)
%
%  OPTIONAL INPUTS:
%    delta - Minimum gap between L4 value and L1 value (default 0.1)
%    tol   - Tolerance value for mathine arithmetic (default 1e-8)
%    min_S - Minimum distance between L1 and L2 values (default 0.09)
%    min_R - Minimum distance between L3 and L4 values (default 0.09)
%
%  OUTPUTS:
%    return_data - Matrix of admissible parameter sets in format (:,4)
%
%  Last updated 11/16/26 by Adam Petrucci
%
%  See also GENERATE_PARAMETER_SPACE_REL
%
arguments (Input)
    L1
    L2
    L3
    L4
end
arguments (Input)
    options.delta = 0.1
    options.tol   = 1e-8
    options.min_S = 0.09
    options.min_R = 0.09
end
arguments (Output)
    return_data
end

    % Extract delta
    delta = options.delta;
    tol = options.tol;
    min_S = options.min_S;
    min_R = options.min_R;

    % Set up storage object
    param_space = [];

    for ind1 = 1:length(L1)

        L2_ad = L2(L2 - L1(ind1) > max(tol,min_S));

        for ind2 = 1:length(L2_ad)

            L3_ad = L3(L3 - L2_ad(ind2) > tol);

            for ind3 = 1:length(L3_ad)

                L4_ad = L4((L4 - L3_ad(ind3) > max(tol,min_R)) & ...
                           (1 - L4 > delta - tol));

                for ind4 = 1:length(L4_ad)

                    param_space(size(param_space,1)+1,:) = ...
                        [L1(ind1), L2_ad(ind2),L3_ad(ind3),L4_ad(ind4)];

                end % of L4 loop

            end % of L3 loop

        end % of L2 loop

    end % of L1 loop

    return_data = param_space;

end