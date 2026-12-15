function return_data = ct_tanh_a(d)
%CT_TANH_A A framework for constructing a cutoff function based on
%  hyperbolic tangent. Theoretically, it has bounded support and is smooth.
%  It differs from CT_TANH_K by some extra scaling to ensure smoothness at
%  the boundary of the support.
%
%  REQUIRED INPUTS:
%    d     - Regularity of the cutoff
%
%  OUTPUTS:
%    return_data - The function handle for constructing a bump function.
%
%    WARNING: It takes two arguments, the start and end locations of the
%    bump, and returns a new function handle which accepts a vector on
%    which to evaluate the cutoff.
%
%  Last updated 10/08/25 by Adam Petrucci
%
%  See also CT_TANH_K
%
arguments (Input)
    d
end
arguments (Output)
    return_data
end

    % rescale 'bump' is on approximately length d
    dd = d/2;

    return_data = @(start,stop) @(x) ...
        0*(x < start-dd) + ...
        (start-dd < x).*(x < start+dd).*(0.5*(1+tanh((x-start)./...
                        (dd^2-(x-start).^2)))) + ...
        1*(start+dd < x).*(x< stop-dd) + ...
        (stop-dd < x).*(x < stop+dd).*(0.5*(1+tanh((stop-x)./...
                       (dd^2-(stop-x).^2)))) + ...
        0*(stop+dd < x);
end