function return_data = ct_exp(d)
%CT_EXP A framework for constructing cutoff function based on the 
%  principals of bump. Theoretically, it is smooth with bounded support,
%  and is exponential in form.
%
%  REQUIRED INPUTS:
%    d     - Regularity of the cutoff
%
%    WARNING: The function fails for some values of d. This is likely due
%    to issues with machine tolerance.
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
arguments (Input)
    d
end
arguments (Output)
    return_data
end
    return_data = @(start,stop) ...
                  @(x) arrayfun(@(y) helper(start,stop,d,y),x);
end

function return_data = helper(start,stop,d,x)

    dd = d/2;

    f = @(t) exp(-1./((dd)^2-t.^2));
    n_f = integral(f,-(dd),(dd));

    g = @(t) integral(@(z) f(z),-dd,t)/n_f;

    n = (x>start-dd) + (x>=start+dd) + (x>stop-dd) + (x>=stop+dd);

    % The cases need to be split up to avoid blow-up
    switch n
        case 1
            return_data = g(x-start);
        case 2
            return_data = 1;
        case 3
            return_data = 1-g(x-stop);
        otherwise
            return_data = 0;
    end

end

% This older version of the code has some issues. I suspect they're due to
% machine accuracy, not theory or design.
% function return_data = ct_exp(d)
%     f = @(t) exp(-1./((d/2)^2-t.^2));
%     n_f = integral(f,-(d/2),(d/2));
%     return_data = @(start,stop) @(x) ...
%         0*(x <= start-d/2) + ...
%         (start-d/2 < x).*(x < start+d/2).*...
%            arrayfun(@(y) integral(@(z) f(z-start), start-d/2, y) /...
%                                          n_f, x) + ...
%         1*(start+d/2 <= x).*(x<= stop-d/2) + ...
%         (stop-d/2 < x).*(x < stop+d/2).*...
%             arrayfun(@(y) 1-integral(@(z) f(stop-z), stop-d/2, y) /...
%                                             n_f, x) + ...
%         0*(stop+d/2 <= x);
% end