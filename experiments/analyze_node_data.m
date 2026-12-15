function return_data = analyze_node_data(mefi_data,exp)
%ANALYZE_NODE_DATA Produce figures presenting statistical
%  analysis of data from COLLECT_NODE_DATA. One figure presents transition
%  time, another end time, and the last presents agreement in NOC with
%  mean-field simulations.
%
%  REQUIRED INPUTS:
%    mefi_data  - Results of mean-field simulation
%    exp        - Node data, as formatted by COLLECT_NODE_DATA
%
%    WARNING: mefi_data should be a vector containing
%             [transition time to final NOC, simulation endtime, final NOC]
%
%  OUTPUTS:
%    return_data - Boolean for success
%
%  Last updated 11/29/26 by Adam Petrucci
%
%  See also COLLECT_NODE_DATA
%
arguments (Input)
    mefi_data
    exp
end
arguments (Output)
    return_data
end

    mefi_transtime = mefi_data(1);
    mefi_endtime = mefi_data(2);
    mefi_noc = mefi_data(3);

    ps = exp.parameter_set;
    ps_str = sprintf("[%.2f, %.2f, %.2f, %.2f]",...
                      ps(1),ps(2),ps(3),ps(4));
    data = exp.node_data;

    trials = length(data{1}.node_converged);
    tot_N = length(data);
    N = zeros([1,tot_N]);
    for n = 1:tot_N
        N(n) = data{n}.num_par;
    end

    % Process NODE data

    % Initalize storage objects
    compile_transtime = zeros(tot_N,trials);
    compile_endtime = zeros(tot_N,trials);
    compile_noc = zeros(tot_N,trials);

    % Retrieve data from experiment
    for n = 1:tot_N
        for t = 1:trials
            compile_transtime(n,:) = data{n}.node_transtime;
            compile_endtime(n,:) = data{n}.node_endtime;
            compile_noc(n,:) = data{n}.node_clusters;
        end
    end

    % Perform statistical analysis
    avg_transtime = mean(compile_transtime,2);
    avg_endtime = mean(compile_endtime,2);

    med_transtime = median(compile_transtime,2);
    trans_le = med_transtime - prctile(compile_transtime,15,2);
    trans_ue = prctile(compile_transtime,85,2) - med_transtime;
    med_endtime = median(compile_endtime,2);
    end_le = med_endtime - prctile(compile_endtime,15,2);
    end_ue = prctile(compile_endtime,85,2) - med_endtime;

    agreement = sum(compile_noc == mefi_noc,2) / trials;

    % Create figure for transition time

    transtime_figure = figure(1);
    clf(transtime_figure);
    transtime_ax = axes(transtime_figure);

    hold on
    node_tt = errorbar(transtime_ax,N,med_transtime,trans_le,trans_ue,...
                   "Color",[0.4,0.4,0.4],"Marker","o", ...
                   "MarkerFaceColor","black","LineStyle","none", ...
                   "LineWidth",0.8,"CapSize",6);
    node_ta = scatter(transtime_ax,N,compile_transtime.',"blue",...
                      Marker="o");
    mefi_tp = plot(transtime_ax,[0,N(end)*1.1],...
                   mefi_transtime*ones([1,2]),"--r");
    hold off

    xlim(transtime_ax,[0,N(end)*1.1])
    transtime_ax.XAxis.Exponent = 0;
    transtime_ax.YAxis.Exponent = 0;
    node_max = max(avg_transtime);
    node_min = min(avg_transtime);
    ylim(transtime_ax,add_arrow(transtime_ax,transtime_figure,...
                                node_min,node_max,mefi_transtime,...
                                sprintf("MEFI (%.0f)",mefi_transtime)));

    title(transtime_ax,sprintf("Transition Times\nParameters " + ps_str));
    xlabel(transtime_ax,"Number of Particles");
    ylabel(transtime_ax,"(Simulation) Time");
    legend(transtime_ax,[node_tt, node_ta(1), mefi_tp],...
           {"NODE Medians (15,50,85)","NODE Trials","MEFI"});

    % Create figure for end time

    endtime_figure = figure(2);
    clf(endtime_figure);
    endtime_ax = axes(endtime_figure);

    hold on
    node_et = errorbar(endtime_ax,N,med_endtime,end_le,end_ue,...
                   "Color",[0.4,0.4,0.4],"Marker","o", ...
                   "MarkerFaceColor","black","LineStyle","none", ...
                   "LineWidth",0.8,"CapSize",6);
    node_ea = scatter(endtime_ax,N,compile_endtime.',"blue",Marker="o");
    mefi_ep = plot(endtime_ax,[0,N(end)*1.1],mefi_endtime*ones([1,2]),'--r');
    hold off

    xlim(endtime_ax,[0,N(end)*1.1])
    endtime_ax.XAxis.Exponent = 0;
    endtime_ax.YAxis.Exponent = 0;
    node_max = max(avg_endtime);
    node_min = min(avg_endtime);
    ylim(endtime_ax,add_arrow(endtime_ax,endtime_figure,...
                              node_min,node_max,mefi_endtime,...
                              sprintf("MEFI (%.0f)",mefi_endtime)));

    title(endtime_ax,sprintf("End Times\nParameters: " + ps_str));
    xlabel(endtime_ax,"Number of Particles");
    ylabel(endtime_ax,"(Simulation) Time");
    legend(endtime_ax,[node_et, node_ea(1), mefi_ep],...
           {"NODE Medians (15,50,85)","NODE Trials","MEFI"});

    % Create figure for NOC

    noc_figure = figure(3);
    clf(noc_figure);
    noc_ax = axes(noc_figure);

    hold on
    plot(noc_ax,N,agreement,'-ob');
    hold off

    xlim(noc_ax,[0,N(end)*1.1])
    transtime_ax.XAxis.Exponent = 0;
    ylim(noc_ax,[0,1])

    title(noc_ax,sprintf("Agreement between NOC of NODE and MEFI\nParameters: " + ps_str));
    xlabel(noc_ax,"Number of Particles");
    ylabel(noc_ax,"Proportion in Agreement");

    return_data = 1;

end

function return_data = add_arrow(ax,fig,lb,ub,val,label)
    v_big = val > 2 * ub;
    v_sml = val < lb / 2;
    if v_big || v_sml
        return_data = [lb*0.75,ub*1.25];
        pos = ax.Position;
        x0 = pos(1) + 0.05*pos(3);
        if v_big
            y1 = pos(2) + 0.95*pos(4);
            y0 = y1 - 0.08*pos(4);
            yl = 0.93;
        else
            y1 = pos(2) + 0.05*pos(4);
            y0 = y1 + 0.08*pos(4);
            yl = 0.1;
        end
        annotation(fig,"arrow",[x0, x0],[y0, y1],"Color","r", ...
            "LineWidth",1,"HeadLength",6,"HeadWidth",8);
        text(ax,0.07,yl,label,...
            "Units","normalized","Color","r", ...
            "FontSize",10,"VerticalAlignment","middle");
    else
        return_data = [min([val;lb])*0.75,max([val;ub])*1.25];
    end
end