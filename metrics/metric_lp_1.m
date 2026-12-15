function return_data = metric_lp_1(discrete_y,continuous_x,continuous_y,q)
%METRIC_LP_1 Quantify the difference between one empirical and one
%  continuous distribution via the L^p nom by thickening the empirical
%  distribution using FATTEN_POINTS_POLYNOMIAL. This method takes the
%  infimum over a range of thicknesses (a parameter in the regularization)
%  and translations. The latter is specifically to address rotational
%  variance in simulations of the model for yeast metabolism. This uses
%  LP_INTEGRATE as metric.
%
%  REQUIRED INPUTS:
%    discrete_y   - Locations of point masses for discrete distribution
%    continuous_x - Spatial discretization of continuous distribution
%    continuous_y - Density values on continuous spatial mesh
%    q            - L^q to calculate
%
%    WARNING: Note that inputs for the discrete and continuous
%    distributions are structurally different.
%
%  OUTPUTS:
%    return_data  - A vector containing the following information, in
%      order, [minimum distance across thickness and translation,
%              thickness associated to optimal distance,
%              translation associated to optimal distance]
%
%  Last updated 08/30/25 by Adam Petrucci
%
%  See also FATTEN_POINTS_POLYNOMIAL, LP_INTEGRATE
%
arguments (Input)
    discrete_y (1,:)
    continuous_x (1,:)
    continuous_y (1,:)
    q
end
arguments (Output)
    return_data
end

    % Collect Inputs
    dis_y = discrete_y;
    cont_x = continuous_x;
    cont_y = continuous_y;

    % Range of thicknesses to check
    poly_thic = linspace(0,0.3,201);
    poly_thic = poly_thic(2:end);

    % Range of translations to check
    trans = linspace(0,1,201);
    trans = trans(1:end-1);

    % Object to store results
    solns = zeros([length(poly_thic),length(trans)]);

    % Calculate norms
    for k1 = 1:length(poly_thic) % choose thickness
        pt = poly_thic(k1);
        dis_thic = fatten_points_polynomial(cont_x,dis_y,pt);
        for k2 = 1:length(trans) % choose translation
            t = trans(k2);
            act_trans = round(t*length(cont_x));
            cont_trans = cat(2,cont_y(act_trans+1:end),...
                               cont_y(1:act_trans));
            diff = abs(dis_thic-cont_trans);
            norm = lp_integrate(cont_x,diff,q);
            solns(k1,k2) = norm;
        end
    end

    % Determine infimum
    inf_norm = min(solns,[],'all');
    [t1,t2] = find(solns == inf_norm);
    best_thic = poly_thic(t1);  % optimal thickness
    best_trans = trans(t2);     % optimal translation

    return_data = [inf_norm,best_thic,best_trans];

end