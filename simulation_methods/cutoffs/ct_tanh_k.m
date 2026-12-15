function return_data = ct_tanh_k(d)
%CT_TANH_K A framework for constructing a cutoff function based on
%  hyperbolic tangent. Theoretically, it has unbounded support and is
%  smooth. It differs from CT_TANH_A by taking very small values (machine
%  precision notwithstanding) outside the intended support rather than
%  strictly zero.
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
%  See also CT_TANH_A
%
arguments (Input)
    d
end
arguments (Output)
    return_data
end

    % rescale 'bump' is on approximately length d
    dd = d/4;

    return_data = @(start,stop) @(x) 0.25*(tanh((x-start)/dd)+1).*...
                                          (tanh((stop-x)/dd)+1);
end