function return_data = influence(mass,alpha)
%INFLUENCE For the model of yeast metabolism, calculates the impact of
%  particles in the signalling region on particles in the responsive
%  region. Intended for use with DERIVATIVE, with plans to improve
%  modularity. Research progressed away from varying the influence
%  function; current methods compute the interaction kernel directly.
%
%  REQUIRED INPUTS:
%    mass  - Fraction of cells in the signaling region
%    alpha - Strength of the linear interaction
%
%  OUTPUTS:
%    return_data - Influence
%
%  Last updated 08/30/25 by Adam Petrucci
%
%  See also DERIVATIVE
%
arguments
    mass
    alpha
end

    return_data = -alpha*mass;

end