function return_data = metric_wasserstein1(x,y)
%METRIC_WASSERSTEIN1 Compute Wasserstein distance between a pair of
%  discrete distributions.
%
%  REQUIRED INPUTS:
%    x    - One distribution
%    y    - Another distribution
%
%  OUTPUTS:
%    return_data  - Wasserstein distance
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
    x = sort(mod(x(:),1));
    y = sort(mod(y(:),1));

    n = length(x);
    m = length(y);

    events = [x; y];
    jumps  = [ones(n,1)/n; -ones(m,1)/m];

    [events,~,ic] = unique(events);
    jumps = accumarray(ic,jumps);

    [events,idx] = sort(events);
    jumps = jumps(idx);

    events2 = [events; events(1)+1];

    lengths = diff(events2);

    gvals = cumsum(jumps);

    [gSort,idx] = sort(gvals);
    wSort = lengths(idx);
    cw = cumsum(wSort);
    med = gSort(find(cw>=0.5,1));
    return_data = sum(lengths .* abs(gvals - med));

end