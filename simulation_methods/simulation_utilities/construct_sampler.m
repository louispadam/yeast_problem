function sampler = construct_sampler(density,options)
%CONSTRUCT_SAMPLER Construct a Monte Carlo sampler for a distribution
%  characterized by the given density function.It is designed to produce a
%  particle-sampler that may be reused.
%
%  REQUIRED INPUTS:
%    density  - function handle for density
%
%  OPTIONAL INPUTS:
%    Num_grid - Grid points for inverse CDF (default 2^15)
%
%  OUTPUTS:
%    sampler  - Function for sampling from distribution
%
%    WARNING: The output function accepts an integer and returns a vector
%    of sampled particles.
%
%  Last updated 07/31/26 by Adam Petrucci
%
arguments (Input)
    density
end
arguments (Input)
    options.Num_grid = 2^15
end
arguments (Output)
    sampler
end

    x = linspace(0,1,options.Num_grid);

    pdf = density(x);

    F = cumtrapz(x,pdf);

    % Remove repeated CDF values arising from zero-density regions
    keep = [true diff(F) > 1e-12];

    x = x(keep);
    F = F(keep);

    % Exact endpoints
    x(1) = 0;
    x(end) = 1;
    F(1) = 0;
    F(end) = 1;

    % Monotone inverse-CDF interpolant, borrowing from built-in Matlab
    % functionality
    Finv = griddedInterpolant(F,x,'pchip');

    sampler = @(n) mod(Finv(rand(1,n)),1);

end