function return_data = frame(x_data,params,axis,options)
%FRAME Present simulation data on a provided axis handle. Accepts a cell
%  array, each cell of which contains data to plot. This array is listed
%  as optional but the function is impotent without it. Both discrete and
%  continuous (eulerian and lagrangian) data may be treated. Discrete data
%  is processed using FATTEN_POINTS_POLYNOMIAL and lagrangian data is
%  processed using LAGRANGE_TO_EULER. These transform given data to the
%  eulerian format. For visualization, this calls the graphics utilities
%  SHADE_REGIONS.
%
%  REQUIRED INPUTS:
%    x_data      - Spatial mesh to plot with
%    params      - System parameters
%    axis        - Axis to plot in
%
%    WARNING: Though listed as optional, the method doesn't actually plot
%    anything unless Data, Meta, and Time are included as inputs.
%
%  OPTIONAL INPUTS:
%    Regions         - Show regions? (default false)
%    Region_labels   - Label regions? (default false)
%    Data            - Data to plot (effectively required)
%    Meta            - Metadata associated to Data (effectively required)
%    Title           - Title of axis (default "")
%    Legend          - include legend? (default false)
%
%    WARNING: Meta must be a cell array of structs, each with the fields
%    name (string), type (either 'discrete', 'eulerian', or 'lagrangian'),
%    color (rgb) and thickness (double). Thickness will only be used for
%    processing discrete data.
%
%  OUTPUTS:
%    return_data  - Axis with plot
%
%  Last updated 10/18/25 by Adam Petrucci
%
%  See also FATTEN_POINTS_POLYNOMIAL, LAGRANGE_TO_EULER, SHADE_REGIONS
%
arguments (Input)
    x_data (1,:) double
    params struct
    axis
end
arguments (Input)
    options.Regions logical = false
    options.Region_labels logical = false
    options.Data = {}
    options.Meta = {}
    options.Title = ""
    options.Legend logical = false
end
arguments (Output)
    return_data
end

    %****************************
    % Collect Inputs
    %****************************

    % Required Inputs
    x = x_data;
    ax = axis;

    % Optional Inputs
    data = options.Data;
    meta = options.Meta;

    %****************************
    % Compile Data
    %****************************
    data_l = length(data);
    to_plot = zeros([data_l,length(x)]);

    % Collect data to plot
    for k = 1:data_l
        arr = data{k};

        % If discrete data, thicken
        if strcmp(meta{k}.type,"discrete")
            arr = fatten_points_polynomial(x,arr,meta{k}.thickness);
        end

        % If lagrangian data, infer eulerian format
        if strcmp(meta{k}.type,"lagrangian")
            arr = lagrange_to_euler(squeeze(arr(1,:)),x,squeeze(arr(2,:)));
        end

        to_plot(k,:) = arr;
    end

    %****************************
    % Construct Figures
    %****************************

    hold(ax,"on");
    si = size(to_plot);

    for k = 1:si(1)
        u = to_plot(k,:);

        % Set name
        name = meta{k}.name;
        if name == ""
            name = sprintf('data %d',k);
        end

        % Set Color; default is gradient of greys
        color = meta{k}.color;
        if color == [-1,-1,-1]
            color = ([220,220,220] + ...
                     ([105,105,105]-[220,220,220])*k/si(1))/255;
        end

        % Plot
        plot(ax,x,u,'linewidth',2,'DisplayName',name,'Color',color);

    end
    
    % Determine upper bound of figure
    m = max(to_plot,[],"all");

    % Parameters for plot
    ax.XLim = [0 1];
    ax.YLim = [0 m*1.1];

    % If desired, show regions
    if options.Regions
        shade_regions(ax,params,"Region_Labels",options.Region_labels);
    end

    % Label graph components
    ylabel(ax,'Density');
    xlabel(ax,'Position');
    title(ax,options.Title,'Fontsize',18,'FontWeight', 'bold')
    if options.Legend
        legend show
    end

    return_data = ax;

end