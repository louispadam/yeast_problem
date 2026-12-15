function return_data = frame_cumsum(params,axis,options)
%FRAME_CUMSUM Present simulation data on a provided axis handle as a
%  cumulative distribution. This is intended as an improvement of the FRAME
%  visualization when all data is lagrangian, so the two functions share a
%  general structure. Accepts a cell array, each cell of which contains
%  data to plot. This array is listed as optional but the function is
%  impotent without it. Both discrete and continuous (eulerian and
%  lagrangian) data may be treated. For visualization, this calls the
%  graphics utilities SHADE_REGIONS.
%
%  REQUIRED INPUTS:
%    params      - System parameters
%    axis        - Axis to plot in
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
%    name (string) and color (rgb).
%
%    WARNING: Data must be provided as a cell array in which each cell is a
%    matrix of form [left boundary x mass].
%
%  OUTPUTS:
%    return_data  - Axis with plot
%
%  Last updated 10/05/26 by Adam Petrucci
%
%  See also FRAME, SHADE_REGIONS
%
arguments (Input)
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
    ax = axis;

    % Optional Inputs
    data = options.Data;
    meta = options.Meta;

    %****************************
    % Construct Figures
    %****************************

    data_l = length(data);

    hold(ax,"on");

    % Collect data to plot
    for k = 1:data_l

        % Extract data. The circle is represented [0,1), so the data never
        % includes the right endpoint. It is added manually to clean up the
        % graph
        arr = data{k};
        arr_x = [arr(1,:),1];
        arr_y = [cumsum(arr(2,:)),1];

        % If the data does not include the left endpoint, it is added
        % manually to clean up the graph
        if arr_x(1) ~= 0
            arr_x = [0,arr_x];
            arr_y = [0,arr_y];
        end

        % Set name
        name = meta{k}.name;
        if name == ""
            name = sprintf('data %d',k);
        end

        % Set Color; default is gradient of greys
        color = meta{k}.color;
        if color == [-1,-1,-1]
            color = ([220,220,220] + ...
                     ([105,105,105]-[220,220,220])*k/data_l(1))/255;
        end

        % Plot
        plot(ax,arr_x,arr_y,'linewidth',2,...
             'DisplayName',name,'Color',color);

    end

    % Parameters for plot
    ax.XLim = [0 1];
    ax.YLim = [0,1];

    % If desired, show cutoff regions
    if options.Regions
        shade_regions(ax,params,"Region_Labels",options.Region_labels);
    end

    % Label graph components
    ylabel(ax,'Cumulative Mass');
    xlabel(ax,'Position');
    title(ax,options.Title,'Fontsize',18,'FontWeight', 'bold')
    if options.Legend
        legend show
    end

    return_data = ax;

end