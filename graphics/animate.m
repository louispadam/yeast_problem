function return_data = animate(x_data,parameters,axis,options)
%ANIMATE Animate a collection of simulations using FRAME for each
%  time-slice.
%
%  WARNING: This method is *OBSOLETE* and *DEPRECIATED*. It was not kept up
%  to date with project restructuring, including the parameter redesign. It
%  is effectively replaced by MAKE_VIDEO.
%
%  REQUIRED INPUTS:
%    x_data      - Discretization of domain for plotting
%    parameters  - System parameters
%    axis        - The axis to plot in
%
%    WARNING: Though listed as optional, the method doesn't actually plot
%    anything unless Data, Meta, and Time are included as inputs.
%
%  OPTIONAL INPUTS:
%    Regions       - Whether to shade R and S regions (default false)
%    Region_labels - Boolean for inclusion in legend (default false
%    Data          - Cell array of data (default empty)
%    Meta          - Metadata for each data series, a cell array of structs
%                    with properties (default empty)
%                      name      - Label for the series (string)
%                      discrete  - Whether data is discrete or cont (bool)
%                      color     - To be used for data series (rgb)
%                      thickness - For regularizing discrete data (double)
%    Time           - Vector of time data (default empty)
%    Title          - Title of axis (default empty)
%    Legend         - Boolean for inclusion of legend (default false)
%
%  OUTPUTS:
%    return_data    - Boolean for success
%
%  Last updated 10/07/25 by Adam Petrucci
%
%  See also FRAME, MAKE_VIDEO
%
arguments (Input)
    x_data (1,:) double
    parameters struct
    axis
end
arguments (Input)
    options.Regions logical = false
    options.Region_labels logical = false   % add regions to legend?
    options.Data = {}                       % data to plot
    options.Meta = {}                       % meta data: struct with
                                                % name (string)
                                                % discrete (boolean)
                                                % color (rgb)
                                                % thickness (double)
    options.Time = []
    options.Title = ""                      % title of axis
    options.Legend logical = false          % include legend?
end

    %****************************
    % Collect Inputs
    %****************************

    % Required Inputs
    x = x_data;
    params = parameters;
    ax = axis;

    % Optional Inputs
    reg = options.Regions;
    regl = options.Region_labels;
    data = options.Data;
    meta = options.Meta;
    tit = options.Title;
    leg = options.Legend;
    time = options.Time;

    %****************************
    % Define Temporal Parameters
    %****************************
    dt=params.dt;       % simulation time step
    tt=0;               % current time
    ptfac=params.fr;    % frame rate
    pr = params.pr;     % pause rate

    %****************************
    % Run Animation
    %****************************

    % Set up annotation for time-keeping
    p = ax.Position;
    a = annotation('textbox', ...
        [p(1)+0.85*p(3),p(2)+0.9*p(4), 0.1, 0.1], ...
        'String', sprintf('Time: %d',time(1)), ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontWeight', 'bold', ...
        'FontSize', 11);

    for ind = 1:length(time)

        if mod(ind, ptfac) == 0 % I should be able to speed this up by
                                % putting it in the for loop

            cla(ax,'reset');

            % Collect slices of data for current frame
            to_send = cell([1,length(data)]);
            for k = 1:length(data)
                arr = data{k};
                to_send{k} = arr(ind,:);
            end

            % Display frame for given time
            frame(x,params,ax, ...
                  Data = to_send, ...
                  Meta = meta, ...
                  Title = tit, ...
                  Legend = leg, ...
                  Regions = reg, ...
                  Region_labels = regl);

            % Update annotation tracking time
            a.String = sprintf('Time: %.2f',time(ind));
            
            pause(pr);

        end
        tt=tt+dt; % Update time
    end

    return_data = 1;

end