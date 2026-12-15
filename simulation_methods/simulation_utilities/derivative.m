function return_data = derivative(parameters,curr_state,dt)
%DERIVATIVE For the model of yeast metabolism, calculate the speed of a
%  particle assuming linear interaction. This method was designed for
%  modular use with older numerical schemes. In the interest of modularity,
%  it delegates some of the work to INFLUENCE. Current methods incorporate
%  the interaction kernel directly.
%
%  WARNING: This function is *DEPRECIATED*. It will not function with the
%  current design of the parameter structure.
%
%  REQUIRED INPUTS:
%    parameters  - Parameters for the simulation (must include alpha)
%    curr        - Current state of the system
%    dt          - Simulation timestep
%
%  OUTPUTS:
%    return_data - Particle speed
%
%  Last updated 10/07/25 by Adam Petrucci
%
%  See also, INFLUENCE
%
arguments (Input)
    parameters struct
    curr_state (1,:)
    dt
end
arguments (Output)
    return_data
end

    % Collect Inputs
    params = parameters;
    state = curr_state;

    % Define Spatial Parameters
    s1 = params.s1;
    s2 = params.s2;
    r1 = params.r1;
    r2 = params.r2;
    eps = params.eps;
    alph = params.alph;
    ct = params.ct;

    % Construct Cutoffs
    ChiR = ct(r1,r2);
    ChiS = ct(s1,s2);

    % Calculate Derivative
    mass_active = sum(ChiS(state))/length(state);
    noise = sqrt(2*dt)*eps*(2*rand([1,length(state)])-1);

    return_data = 1+influence(mass_active,alph).*ChiR(state)+noise;

end