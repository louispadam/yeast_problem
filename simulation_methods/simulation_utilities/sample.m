function return_data = sample(x_data,dist,num_points)
%SAMPLE Sample a given probability distribution, in vector form, to
%  construct an approximating empirical measure. It differs from
%  CONSTRUCT_EM in its use of built-in Matlab functionality. Also like
%  CONSTRUCT_EM, it has effectively been replaced by CONSTRUCT_SAMPLER.
%
%  REQUIRED INPUTS:
%    x_data      - Spatial discretization
%    y_data      - Density values on spatial grid
%    num_points  - Number of points to sample
%
%  OUTPUTS:
%    return_data - Vector of sampled points
%
%    WARNING: The output function accepts an integer and returns a vector
%    of sampled particles.
%
%  Last updated 09/24/25 by Adam Petrucci
%
%  See also CONSTRUCT_EM, CONSTRUCT_SAMPLER
%
arguments (Input)
    x_data (1,:) double
    dist
    num_points
end

    % Collect required inputs (for notational convenience)
    n = num_points;

    % Construct CDF of dist
    %cumtrapz is cumulative integration via trapezoid method
    
    %pdf_vals = dist; % fix this later
    pdf_vals = dist(x_data);
    cdf_vals = cumtrapz(x_data, pdf_vals);

    % Invert CDF and sample
    %interp1 is linear interpolation; note switching (x,y) in the above
    %simulates the inverse
    p_unif = rand([1,n]);
    p_dist = interp1(cdf_vals, x_data, p_unif);

    % Return data
    return_data = p_dist;
end