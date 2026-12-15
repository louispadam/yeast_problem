function [merged, aux] = merge_sorted(v1,v2,options)
%MERGE_SORTED Merge a pair of sorted vectors, and also constructs an
%  auxilliary vector if there is some accompanying calculation associated
%  to entries of the merged vector. This is designed to leverage the sorted
%  state vectors of schemes like CONT_CONS_LAG, and is theoretically faster
%  than a standard sort.
%
%  WARNING: The function does not check that inputted vectors are sorted,
%  as this would ruin the gain in efficiency.
%
%  REQUIRED INPUTS:
%    v1     - One sorted vector to merge
%    v2     - Another sorted vector to merge
%
%  OPTIONAL INPUTS:
%    AuxFun - The auxilliary function
%    AuxD   - Dimension of AuxFun output
%
%    WARNING: The auxilliary function must accept four arguments, in the
%    correct order, [current index of v1, current index of v2,
%                    bool for merging v1, bool for merging v2]
%
%  OUTPUTS:
%    merged  - Merged vector
%    aux     - Associated vector auxilliary calculations
%
%  Last updated 10/08/26 by Adam Petrucci
%
%  See also CONT_CONS_LAG
%
arguments (Input)
    v1
    v2
end
arguments (Input)
    options.AuxFun = @(z1,z2,h1,h2) 0
    options.AuxD = 1
end
arguments (Output)
    merged
    aux
end

    auxfun = options.AuxFun;

    n1 = length(v1);
    n2 = length(v2);
    max_length = n1 + n2;

    merged = zeros(1,max_length);
    aux = zeros([options.AuxD,max_length]);

    i1 = 1;  % counter for v1
    i2 = 1;  % counter for v2
    k  = 0;  % length of merged vector

    while i1 <= n1 || i2 <= n2

        k = k+1;  % update vector length

        if i1 > n1   % only v2 left

            merged(k) = v2(i2);
            aux(:,k) = auxfun(i1-1,i2,false,true);
            i2 = i2 + 1;

        elseif i2 > n2  % only v1 left

            merged(k) = v1(i1);
            aux(:,k) = auxfun(i1,i2-1,true,false);
            i1 = i1 + 1;

        elseif v1(i1) < v2(i2)   % append next v1 element

            merged(k) = v1(i1);
            aux(:,k) = auxfun(i1,i2-1,true,false);
            i1 = i1 + 1;

        elseif v2(i2) < v1(i1)   % append next v2 element

            merged(k) = v2(i2);
            aux(:,k) = auxfun(i1-1,i2,false,true);
            i2 = i2 + 1;

        else  % v1 == v2, append once but increment both

            merged(k) = v1(i1);
            aux(:,k) = auxfun(i1,i2,true,true);
            i1 = i1 + 1;
            i2 = i2 + 1;

        end

    end

    % adjust size (in case there were doubles)
    merged = merged(1:k);
    aux = aux(:,1:k);

end