function return_data = collect_mefi_data(...
    parameters,ic_c,parameter_range,options)
%COLLECT_MEFI_DATA Simulate the mean-field model of the yeast problem
%  across a given range of parameters and return clustering diagnostics.
%  All simulations apply the conservative finite-volume scheme implemented
%  in CONT_CONS_LAG. Clustering diagnostics are collected using
%  TRACK_CLUSTERS and analyzed using ANALYZE_CLUSTERS.
%
%  REQUIRED INPUTS:
%    parameters          - Parameter struct (mostly to be overwritten)
%    ic_c                - Initial conditions
%    parameter_range     - Parameter range to explore
%
%    WARNING: Initial conditions must be provided in the Lagrangian format
%    [mesh;mass] to be interpreted as mass assigned to the left-endpoint.
%
%  OPTIONAL INPUTS:
%    Modes               - Number of modes to monitor (default 7)
%    Max_Simulation_Time - Maximum simulation time (default 1000)
%    Save_Data           - Title to use if saving data (default "N" for no)
%    Track_Times         - Record simulation durations (default true)
%
%  OUTPUTS:
%    return_data         - Results of the experiment
%                            Stored in cell array of structs, as follows:
%                              * mefi_ic          - inital state
%                              * mefi_data
%                                * parameter_set  - [s1,s2,r1,r2]
%                                * mefi_converged - system converged (bool)
%                                * mefi_endtime   - time to convergence
%                                * mefi_fc        - final state
%                                * mefi_transtime - time to final NOC
%                                * mefi_clusters  - final NOC
%
%    WARNING: State vectors are condensed. The initial state is a copy of
%    the input. The final state is returned in the condensed form 
%    [[0;mass],[ind;mesh]] where ind is the rotation to apply to the mass
%    vector.
%
%  FILES:
%    *_time_record.txt   - Runtimes of individual simulations
%    *.mat               - Results of experiment
%
%  Last updated 11/18/26 by Adam Petrucci
%
%  See also CONT_CONS_LAG, TRACK_CLUSTERS, ANALYZE_CLUSTERS
%
arguments (Input)
    parameters
    ic_c (2,:)
    parameter_range (:,4)
end
arguments (Input)
    options.Modes int8 = 7
    options.Max_Simulation_Time double = 1000
    options.Save_Data string = "N"
    options.Track_Times logical = true
end
arguments (Output)
    return_data
end

    %****************************
    % Collect Inputs
    %****************************

    pr = parameter_range; % pr for 'parameter range'
    save_data = options.Save_Data;
    modes = options.Modes;
    max_simulation_time = options.Max_Simulation_Time;

    %****************************
    % Prepare objects for Data Collection
    %****************************

    % Primary storage object
    exp_colec = struct('mefi_ic',ic_c,...
                       'mefi_data',cell([size(pr,1),1]));
    exp_colec.mefi_data = cell([size(pr,1),1]);

    % File to track runtimes of individual simulations in experiment
    time_record = fopen(save_data+"_time_record.txt",'w');
    fprintf(time_record,'s1 s2 r1 r2 type N trial runtime_seconds\n');

    %****************************
    % Run Simulations
    %****************************

    % Start timer
    exp_timer = tic;

    % Extract initial mass vector
    ic_mass = squeeze(ic_c(2,:));

    for ps = 1:size(pr,1) % ps for 'parameter set'

        % Current parameter set
        parameters.s1 = pr(ps,1);
        parameters.s2 = pr(ps,2);
        parameters.r1 = pr(ps,3);
        parameters.r2 = pr(ps,4);

        % Run mean-field simulation
        [time_mefi, mesh_mefi, mass_mefi, clock_mefi, ~, end_mefi] = ...
            cont_cons_lag(ic_c,parameters,...
                          "Update",true,...
                          "Collect",true,...
                          "Track",false,...
                          "EndTime",max_simulation_time);
        data_mefi = [[0;mass_mefi],[ic_mass;mesh_mefi]];

        % Record simulation runtime
        fprintf(time_record,'%.2f %.2f %.2f %.2f %s %d %d %.6f\n',...
                parameters.s1,parameters.s2,...
                parameters.r1,parameters.r2,...
                'mefi',0,1,clock_mefi);

        % Detect clusters of mean-field simulation
        clusters_mefi = track_clusters(time_mefi,data_mefi,...
                                       "Modes",modes,...
                                       "Type","Lagrangian",...
                                       "IC_Mass",ic_mass);

        % Extract NOC and earliest time to NOC
        [trans_mefi,stable_mefi] = ...
            analyze_clusters(time_mefi,clusters_mefi);

        % Store results
        exp_colec.mefi_data{ps} = ...
            struct("parameter_set",[parameters.s1,...
                                    parameters.s2,...
                                    parameters.r1,...
                                    parameters.r2],...
                   "mefi_converged",end_mefi,...
                   "mefi_endtime",time_mefi(end),...
                   "mefi_fc",squeeze(data_mefi(end,:)),...
                   "mefi_transtime",trans_mefi,...
                   "mefi_clusters",stable_mefi);

         % Deliver progress update
         so_far_time = toc(exp_timer);
         fprintf("Finished running parameter set:\n" + ...
                 "[s1, s2, r1, r2] = " + ...
                 "[0.0, %.2f, %.2f, %.2f]\n" + ...
                 "with time %02d:%02d:%02d\n", ...
                 parameters.s2,parameters.r1,parameters.r2,...
                 floor(so_far_time/3600),...
                 floor(mod(so_far_time,3600)/60),...
                 floor(mod(so_far_time,60)));

          % Save, if requested
          if ~strcmp(save_data,"N")
                save(save_data+".mat","exp_colec");
          end

    end % of experiment for all parameter sets

    fclose(time_record);

    return_data = exp_colec;

end % of function