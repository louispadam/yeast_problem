function return_data = make_video(x_data,params,fig,options)
%MAKE_VIDEO Present time-series simulation data in as movie. Given a figure
%  object, begin with FRAME (using SHADE_REGIONS) and then update axis
%  elements using the same structure as FRAME, including potential use of 
%  FATTEN_POINTS_POLYNOMIAL and LAGRANGE_TO_EULER. The result is saved as
%  output.mp4 to be renamed manually. The animation will play live as it
%  processes, but it generally renders much slower than the final product
%  will play back.
%
%  REQUIRED INPUTS:
%    x_data      - Spatial mesh to plot with
%    params      - System parameters
%    fig         - Figure to plot in
%
%  OPTIONAL INPUTS:
%    Frame_rate      - Frequency for subsampling data (default 1)
%    Pause_rate      - Time between frames (default 1/30)
%    Regions         - Show regions? (default false)
%    Region_labels   - Label regions? (default false)
%    Data            - Data to plot (effectively required)
%    Meta            - Metadata associated to Data (effectively required)
%    Time            - Time data (effectively required)
%    Title           - Title of axis (default "")
%    Legend          - include legend? (default false)
%
%    WARNING: Both Data and Meta have an extra tier to their
%    cell-structure, the top level corresponding to time-slice.
%
%    WARNING: Meta must be a cell array of structs, each with the fields
%    name (string), type (either 'discrete', 'eulerian', or 'lagrangian'),
%    color (rgb) and thickness (double). Thickness will only be use for
%    processing discrete data.
%
%  OUTPUTS:
%    return_data  - Boolean for success (1)
%
%  Last updated 11/29/26 by Adam Petrucci
%
%  See also FRAME, FATTEN_POINTS_POLYNOMIAL, LAGRANGE_TO_EULER,
%    SHADE_REGIONS
%
arguments (Input)
    x_data
    params struct
    fig
end
arguments (Input)
    options.Frame_rate = 1
    options.Pause_rate = 1/30
    options.Regions logical = false
    options.Region_labels logical = false
    options.Data = {}
    options.Meta = {}
    options.Time = []
    options.Title = ""
    options.Legend logical = false
end
arguments (Output)
    return_data
end

    %****************************
    % Collect Inputs
    %****************************

    clf(fig);

    % Required Inputs
    ax = axes(fig);

    % Optional Inputs
    data = options.Data;
    meta = options.Meta;
    time = options.Time;
    ptfac = options.Frame_rate;

    %****************************
    % Run Animation
    %****************************

    v = VideoWriter('output.mp4','MPEG-4');
    v.FrameRate = 1/options.Pause_rate;
    open(v);

    to_send = cell([1,length(data)]);
    for k = 1:length(data)
        arr = data{k};
        if strcmp(meta{k}.type,"lagrangian")
            to_send{k} = [arr(2,2:end);arr(1,2:end)];
        else % "discrete" or "eulerian"
            to_send{k} = arr(1,:);
        end
    end
    frame(x_data,params,ax, ...
          Data = to_send, ...
          Meta = meta, ...
          Title = options.Title, ...
          Legend = false, ...
          Regions = false, ...
          Region_labels = false);
    if options.Regions
        patches = shade_regions(ax,params,...
                                "Region_Labels",options.Region_labels);
        patch_r = patches(1);
        patch_s = patches(2);
    end

    if options.Legend
        legend show
    end

    % Set up annotation for time-keeping
    if ~isempty(time)
        p = ax.Position;
        a = annotation('textbox', ...
            [p(1)+0.1*p(3),p(2)+0.9*p(4), 0.1, 0.1], ...
            'String', sprintf('Time: %d',time(1)), ...
            'EdgeColor', 'none', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontWeight', 'bold', ...
            'FontSize', 11, ...
            'Color','k');
    end

    writeVideo(v, getframe(fig));

    handles = findobj(ax,'Type','line');

    m=0;

    for ind = 1:length(time)

        if mod(ind, ptfac) == 0

            % Collect slices of data for current frame
            b = length(data);
            for k = 1:length(data)
                arr = data{k};
                if strcmp(meta{k}.type,"discrete")
                    handles(b).YData = fatten_points_polynomial(...
                                x_data,arr(ind,:),meta{k}.thickness);
                elseif strcmp(meta{k}.type,"eulerian")
                    handles(b).YData = arr(ind,:);
                else % strcmp(meta{k}.type,"lagrangian")
                    lag_coord = squeeze(arr(ind+1,2:end));
                    lag_mass = squeeze(circshift(arr(1,2:end),...
                                                 -arr(ind+1,1)));
                    handles(b).YData = lagrange_to_euler(lag_coord,...
                                                         x_data,lag_mass);
                end
                m_temp = max(handles(b).YData,[],"all");
                if m_temp > m
                    m = m_temp;
                end
                b = b - 1;
            end

            % Update annotation tracking time
            if ~isempty(time)
                a.String = sprintf('Time: %.2f',time(ind));
            end

            ax.YLim = [0 m*1.1];
            yl = ylim(ax);
            patch_r.YData = [yl(1) yl(1) yl(2) yl(2)];
            patch_s.YData = [yl(1) yl(1) yl(2) yl(2)];

            writeVideo(v, getframe(fig));

        end

    end

    return_data = 1;

end