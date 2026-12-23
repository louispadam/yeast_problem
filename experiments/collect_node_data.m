function return_data = collect_node_data(...
    parameters,generate_sample,parameter_range,options)
%COLLECT_NODE_DATA Simulate the particle model of the yeast problem across
%  a given range of parameters and return clustering diagnostics. All
%  simulations apply the proof-based scheme implemented in PARTICLE_PROOF.
%  Clustering diagnostics are collected using TRACK_CLUSTERS and analyzed
%  using ANALYZE_CLUSTERS.
%
%  REQUIRED INPUTS:
%    parameters          - Parameter struct (mostly to be overwritten)
%    generate_sample     - Particle sampler (for initial data)
%    parameter_range     - Parameter range to explore
%
%    WARNING: The particle sampler is a function accepting a positive
%    integer and returning a vector of the corresponding length.
%
%  OPTIONAL INPUTS:
%    Modes               - Number of modes to monitor (default 7)
%    Max_Simulation_Time - Maximum simulation time (default 1000)
%    N                   - Range of particle-number (default [1000,2000])
%    Trials              - Number of trials of for each set (default 10)
%    Save_Data           - Title to use if saving data (default "N" for no)
%    Track_Times         - Record simulation durations (default true)
%
%  OUTPUTS:
%    return_data         - Results of the experiment
%                            Stored in cell array of structs, as follows:
%                              * parameter_set    - [s1,s2,r1,r2]
%                              * node_data
%                                * num_par        - number of particles
%                                * node_converged - system converged (bool)
%                                * node_endtime   - time to convergence
%                                * node_ic        - initial state
%                                * node_fc        - final state
%                                * node_transtime - time to final NOC
%                                * node_clusters  - final NOC
%
%    WARNING: Trials are condensed; all fields except parameter_set and
%    num_par have an extra dimension to include different trials.
%
%  FILES:
%    *_time_record.txt   - Runtimes of individual simulations
%    *.mat               - Results of experiment
%
%  Last updated 11/15/26 by Adam Petrucci
%
%  See also PARTICLE_PROOF, TRACK_CLUSTERS, ANALYZE_CLUSTERS
%
arguments (Input)
    parameters
    generate_sample
    parameter_range (:,4)
end
arguments (Input)
    options.Modes int8 = 7
    options.Max_Simulation_Time int64 = 1000
    options.N (1,:) = [1000, 2000]
    options.Trials int16 = 10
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
    trials = options.Trials;
    N = options.N;
    save_data = options.Save_Data;
    modes = options.Modes;
    max_simulation_time = options.Max_Simulation_Time;

    %****************************
    % Prepare objects for Data Collection
    %****************************

    % Primary storage object
    exp_colec = cell([size(pr,1),1]);

    % File to track runtimes of individual simulations in experiment
    time_record = fopen(save_data+"_time_record.txt",'w');
    fprintf(time_record,'s1 s2 r1 r2 type N trial runtime_seconds\n');

    %****************************
    % Run Simulations
    %****************************

    % start timer
    exp_timer = tic;

    for ps = 1:size(pr,1) % ps for 'parameter set'

        % Current parameter set
        parameters.s1 = pr(ps,1);
        parameters.s2 = pr(ps,2);
        parameters.r1 = pr(ps,3);
        parameters.r2 = pr(ps,4);

        % Set up broad data storage
        exp_colec{ps} = struct('parameter_set',[parameters.s1,...
                                                parameters.s2,...
                                                parameters.r1,...
                                                parameters.r2],...
                               'node_data',{cell([length(N),1])});

        % Run through samples with desired number of particles
        for n = 1:length(N)

            num_par = N(n);

            % Instantiate monitor
            monitor = ConvergenceMonitor( ...
            qc_p(num_par,modes),...
            conv_clus_crit(2,100));

            % Set up specific data storage
            exp_colec{ps}.node_data{n} = ...
                          struct('num_par',num_par,...
                                 'node_converged',zeros([trials,1]),...
                                 'node_endtime',zeros([trials,1]),...
                                 'node_ic',zeros([trials,N(n)]),...
                                 'node_fc',zeros([trials,N(n)]),...
                                 'node_transtime',zeros([trials,1]),...
                                 'node_clusters',zeros([trials,1]));

            % Run desired number of trials
            for t = 1:trials

                monitor.reset();

                % Sample initial particle data
                ic_p = sort(generate_sample(num_par));

                sim_timer = tic;

                % Run NODE simulation
                [time_node, data_node, ~, ~, end_node] = ...
                         particle_proof(ic_p,parameters,monitor,...
                                        "Update",true,...
                                        "Collect",false,...
                                        "EndTime",max_simulation_time);

                % Record real-time
                fprintf(time_record,...
                        '%.2f %.2f %.2f %.2f %s %d %d %.6f\n',...
                        parameters.s1,parameters.s2,...
                        parameters.r1,parameters.r2,...
                        'node',N(n),t,toc(sim_timer));

                % Detect clusters of NODE simulation
                %clusters_node = track_clusters(time_node,data_node,...
                %                               "Modes",modes,...
                %                               "Type","Discrete");

                [cl_time, cl_data] = monitor.history();
                cl_data = vertcat(cl_data{:});

                % Extract NOC and earliest time to NOC
                [trans_node,stable_node] = ...
                    analyze_clusters(cl_time,cl_data);

                % Store results
                exp_colec{ps}.node_data{n}.node_converged(t) = ...
                    end_node;
                exp_colec{ps}.node_data{n}.node_endtime(t) = ...
                    time_node(end);
                exp_colec{ps}.node_data{n}.node_ic(t,:) = ...
                    ic_p;
                exp_colec{ps}.node_data{n}.node_fc(t,:) = ...
                    squeeze(data_node(end,:));
                exp_colec{ps}.node_data{n}.node_transtime(t) = ...
                    trans_node;
                exp_colec{ps}.node_data{n}.node_clusters(t) = ...
                    stable_node;

            end % end of NODE trials

        end % for N

         % Deliver progress update once done with a parameter set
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