function return_data = generate_parameter_space_rel(L1, L2, L3, options)
%GENERATE_PARAMETER_SPACE_REL Generate an admissible parameter space from
%  given values. An admissible parameter set must be increasing and
%  preserve some minimum spacing between values. This method serves the
%  same purpose as GENERATE_PARAMETER_SPACE_ABS but accepts slightly
%  different inputs, focusing on parameter differences rather than their
%  actual values.
%
%  REQUIRED INPUTS:
%    L1     - First parameter (distance between s1 and s2)
%    L2     - Second parameter (distance between s2 and r1)
%    L3     - Third parameter (distance between r1 and r2)
%
%  OPTIONAL INPUTS:
%    delta - Minimum gap between L3 value and 1 (default 0.1)
%
%  OUTPUTS:
%    return_data - Matrix of admissible parameter sets in format (:,4)
%
%  Last updated 09/04/26 by Adam Petrucci
%
%  See also GENERATE_PARAMETER_SPACE_ABS
%
arguments (Input)
    L1
    L2
    L3
end
arguments (Input)
    options.delta = 0.1
end
arguments (Output)
    return_data
end

    % Extract delta
    delta = options.delta;

    % Compute tolerance value for delta to avoid floating point errors
    L_min = min([diff(L1),diff(L2),diff(L3)]/2);

    % Set up storage object
    param_space = [];

    for ind1 = 1:length(L1)

        % Compute admissible l2 given l1
        L12 = L2(L2 + min(L3) + L1(ind1) < 1 - (delta - L_min));

        for ind2 = 1:length(L12)

            % Compute admissible l3 given l1 and l2
            L123 = L3(L3 + L12(ind2) + L1(ind1) < 1 - (delta - L_min));

            for ind3 = 1:length(L123)

                % Convert gap information into parameter information
                param_space(size(param_space,1)+1,:) = ...
                    [0, L1(ind1), L1(ind1)+L2(ind2),...
                        L1(ind1)+L2(ind2)+L3(ind3)];

            end % of L3 loop

        end % of L2 loop

    end % of L1 loop

    return_data = param_space;

end