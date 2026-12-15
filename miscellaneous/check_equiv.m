function return_data = check_equiv(g_half, phi_tilde_half)
%CHECK_EQUIV A visualization of the equivalence between integration in
%  physical space and rotational space when concerned with rotationally
%  invariant functions.
%
%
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

    g = @(z) g_half(abs(z));
    f = @(x,y) g(s1_sub(x,y));

    phi_tilde = @(z) phi_tilde_half(abs(z));
    phi = @(x,y) phi_tilde(s1_sub(x,y));

    pts = 1000;
    x = linspace(-1/2,1/2-1/pts,pts);
    dx = 1/pts;

    in_f = phi(x,x) .* f(x,x);
    in_g = phi_tilde(x) .* g(x);

    f_val = sum(sum(in_f,1))*dx*dx;
    g_val = sum(in_g)*dx;
    diff = abs(f_val-g_val);

    fig = figure(1);
    fig.Position = [100 100 1200 350];

    tl = tiledlayout(fig,1,3, ...
                     'TileSpacing','compact', ...
                     'Padding','compact');

    g_ax = nexttile(tl);
    plot(g_ax,x,g(x));
    title(g_ax,'g_1');

    f_ax = nexttile(tl);
    surf(f_ax,x,x,f(x,x));
    title(f_ax,'f_2');
    shading interp;
    colorbar
    view(2)

    test_ax = nexttile(tl);
    surf(test_ax,x,x,phi(x,x));
    title(test_ax,'\phi');
    shading interp;
    colorbar
    view(2)

    xlabel(tl,sprintf('Difference in integrals: %.2e',diff), ...
                      'FontSize',12, ...
                      'FontWeight','normal');

    return_data = 1;

end
