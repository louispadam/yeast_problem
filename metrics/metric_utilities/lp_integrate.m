function return_data = lp_integrate(x_data,y_data,q)
%LP_INTEGRATE Integrate by the trapezoidal method.
%
%  REQUIRED INPUTS:
%    x_data   - Spatial discretization
%    y_data   - Function values on mesh
%    q        - L^q to calculate
%
%  OUTPUTS:
%    return_data  - L^p distance
%
%  Last updated 08/30/25 by Adam Petrucci
%
arguments (Input)
    x_data (1,:)
    y_data (1,:)
    q
end
arguments (Output)
    return_data
end

    % Collect Inputs
    x = x_data;
    y = y_data;

    % Integrate!
    yp = y.*q;
    integrate = (x(2)-x(1))*(sum(yp)-0.5*yp(1)-0.5*yp(end));
    return_data = integrate^(1/q);

end