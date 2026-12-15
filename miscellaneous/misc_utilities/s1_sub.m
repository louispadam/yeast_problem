function return_data = s1_sub(x,y)
%S1_SUB Compute the difference between two elements of the circle, each
%  represented on [-1/2,1/2).
%
%  REQUIRED INPUTS:
%    ic_data     - Initial data
%    params      - System parameters
%
%  OUTPUTS:
%    return_data  - Difference on the circle, represented [-1/2,1/2)
%
%  Last updated 12/11/26 by Adam Petrucci
%
%  WARNING: This function was not dated previous to overhauling
%  documentation. The above date is therefore not representative of the
%  last actual modification.
%
arguments (Input)
    x
    y
end
arguments (Output)
    return_data
end

    d_r = x-y.';
    return_data = ((d_r < -1/2) - (d_r > 1/2)) + d_r;

end