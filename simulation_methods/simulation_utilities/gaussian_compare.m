function return_data = gaussian_compare(x,y,animate)
%GAUSSIAN_COMPARE A helper function that compares a given distribution 
%  to a Gaussian function, assuming it is already unimodal and compactly-
%  supported. This was used to analyze numerical heating in
%  CONT_SUDOSPEC_BEULER.
%
%  REQUIRED INPUTS:
%    x       - Spatial discretization
%    y       - Values on spatial mesh
%    animate - Boolean indicating whether to automatically plot result
%
%  OUTPUTS:
%    return_data - [Effective diffusion constant, R^2 of fit]
%
%  Last updated 11/10/25 by Adam Petrucci
%
%  See also CONT_SUDOSPEC_BEULER
%
arguments (Input)
    x
    y
    animate
end
arguments (Output)
    return_data
end

    % if desired, set up environment for animation
    if animate
        figure(4)
        clf
        hold on
    end

    % Find location of maximum value 
    [M, m] = max(y);

    % Compute center of domain
    d = round(length(y)/2);

    % Shift data to be centered on domain (otherwise periodic boundaries
    % make regression more difficult)
    if d > m
        y = [y(end-(abs(m-d)-1):end) y(1:end-abs(m-d))];
    end
    if m > d
        y = [y(abs(m-d)+1:end) y(1:abs(m-d))];
    end

    % Find region of positivity
    be = find(y>exp(-10),1,"first");
    en = find(y>exp(-10),1,"last");

    % Restrict to positive region and take logarithmic. In the case of a
    % gaussian, this should yield a quadratic
    f = y(be:en);
    lf = log(f);

    % Built-in Matlab polynomial fit
    [pcf, rrr] = polyfit(x(be:en),lf,2);

    % if desired, plot comparison of data to fit
    if animate
        plot(x(be:en),lf,LineWidth=4,DisplayName="Data")
        plot(x(be:en),polyval(pcf,x(be:en)),LineWidth=2,DisplayName="Fit")
        legend();
    end

    % return standard-deviation fitted gaussian, as well as r-squared value
    return_data = [1/sqrt(-pcf(1)), rrr.rsquared];

end
