function return_data = dist_per(x,y,L)
%DIST_PER Compute the periodic distance between to points on a
%  one-dimensional interval of length L. This was taken from work on the
%  GAR project.
%
%  REQUIRED INPUTS:
%    x   - One particle
%    y   - Another particle
%    L   - Length of the domain
%
%  OUTPUTS:
%    return_data  - Periodic distance
%
%  Last updated 12/10/26 by Adam Petrucci
%
%  WARNING: This function was not dated previous to overhauling
%  documentation. The above date is therefore not representative of the
%  last actual modification.
%
arguments (Input)
    x
    y
    L
end
arguments (Output)
    return_data
end
    return_data = L/2 - abs(L/2 - abs(x-y));
end