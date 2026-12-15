function return_data = instantiate_parameters()
%INSTANTIANTE_PARAMETERS Create a parameter structure to be used with
%  numerical simulations of yeast metabolism, such as CONT_CONS_LAG and
%  PARTICLE_PROOF. This is only intended to create the object, values
%  should be specified in the main files. The current configuration
%  includes only parameters specific to the numerical design of the system.
%  This constrasts with older versions, which included parameters for
%  graphic representation.
%
%  WARNING: In consideration of the above note, older functions may require
%  more datat than is currently stored in the parameter structure. Only the
%  most recent schemes were kept up to date.
%
%  OUTPUTS:
%    return_data - Parameter structure
%
%  Last updated 12/09/26 by Adam Petrucci
%
%  See also CONT_CONS_LAG, PARTICLE_PROOF
%
arguments (Output)
    return_data
end

    % Generate parameter structure
    parameters = struct(...
        's1',0, ...        % beginning of signalling region
        's2',0.3, ...      % end of signalling region
        'r1',0.4, ...      % beginning of responsive region
        'r2',0.5, ...      % end of responsive region
        'eps',0.025, ...   % diffusive coefficient
        'alph',0.9, ...    % linear inhibition term
        'ct',@(x) 1);      % cutoff function

    return_data = parameters;

end