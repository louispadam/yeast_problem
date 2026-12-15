function return_data = vis_sub_on_s1()
%VIS_SUB_ON_S1 A visualization of subraction on the circle. The theoretical
%  form is x-y=p_s(argmin_\bar{x}|\bar{x}-\bar{y}|-\bar{y}) where p_s is a
%  covering map R\toS^1 and \bar notation selects representatives in
%  R. This form simplifies in the computer by abusing the equivalence of
%  true/false and 0/1. Note that this is purely for visualization of a
%  technical tool related, but not directly applied, to simulations of
%  yeast metabolism.
%
%  OUTPUTS:
%    return_data  - Boolean for sucess
%
%  Last updated 12/11/26 by Adam Petrucci
%
%  WARNING: This function was not dated previous to overhauling
%  documentation. The above date is therefore not representative of the
%  last actual modification.
%
%  See also S1_SUB
%
arguments (Output)
    return_data
end

    % Discretize space
    x = linspace(-1/2,1/2,1000);
    y = linspace(-1/2,1/2,1000);

    % Perform calculation;
    d_s = s1_sub(x,y);

    % Instantiate figure
    circ_diff_frame = figure(1);
    clf(circ_diff_frame);
    ax = axes(circ_diff_frame);

    % Plot results
    surf(ax, x,y,d_s);
    xlabel(ax,'x');
    ylabel(ax,'y');
    title(ax,'Graph of v(x,y) using S^1 ~ [-0.5,0.5)')
    shading interp;
    colorbar
    view(2)

    return_data = 1;

end