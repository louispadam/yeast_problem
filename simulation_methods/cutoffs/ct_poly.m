function return_data = ct_poly(d,options)
%CT_POLY A framework for constructing a cutoff function based on
%  Vandermonde interpolation. Theoretically, it is N-times continuously
%  differentiable with bounded support, and has a polynomial form. These
%  are constructed by Vandermonde interpolation using the VANDER_INTERP
%  utility.
%
%  REQUIRED INPUTS:
%    d     - Regularity of the cutoff
%
%  OPTIONAL INPUTS:
%    N     - Desired regularity at boundary of support (default 1)
%
%  OUTPUTS:
%    return_data - The function handle for constructing a bump function.
%
%    WARNING: It takes two arguments, the start and end locations of the
%    bump, and returns a new function handle which accepts a vector on
%    which to evaluate the bump.
%
%  Last updated 10/08/25 by Adam Petrucci
%
%  See also VANDER_INTERP
%
arguments (Input)
    d
end
arguments (Input)
    options.N = 1
end
arguments (Output)
    return_data
end

    n = options.N;

    b = zeros([1,2*(n+1)]);
    b(1) = 1;
    f = vander_interp([d/2,-d/2],b);

    return_data = @(start,stop) @(x) ...
        0*(x < start-d/2) + ...
        (start-d/2 < x).*(x < start+d/2).*f(x-start) + ...
        1*(start+d/2 < x).*(x < stop-d/2) + ...
        (stop-d/2 < x).*(x < stop+d/2).*f(stop-x) + ...
        0*(stop+d/2 < x);

end