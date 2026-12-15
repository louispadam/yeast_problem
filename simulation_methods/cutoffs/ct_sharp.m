function return_data = ct_sharp(d)
%CT_POLY A framework for constructing a piecewise-constant cutoff function.
%  Being a classical step function, it is discontinuous.
%
%  REQUIRED INPUTS:
%    d     - Dummy variable meant to represent regularity of the cutoff
%    function. It is only included for consistency with the form of the
%    other cutoffs.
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
arguments (Input)
    d
end
arguments (Output)
    return_data
end
    return_data = @(start,stop) @(x) (start<x).*(x<stop);
end