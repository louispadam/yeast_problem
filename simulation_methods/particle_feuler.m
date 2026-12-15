function [return_time, return_data, return_clock] = ...
         particle_feuler(initial,params,options)
%PARTICLE_FEULER A scheme for simulation of the yeast NODE with noise based
%  on a finite-difference scheme with forward euler time-stepping 
%  (Euler-Maruyama). This approach is slower and less accurate than the
%  proof-based approach of PARTICLE_PROOF when the spacing between R and S
%  are small.
%
%  WARNING: This function is *OBSOLETE* in the noiseless case and
%  *DEPRECIATED*. Firstly, it was not updated after a redesign of the
%  parameters structure, so will immediately crash with the current
%  configuration. Secondly, as discussed in the introduction, it exhibits
%  more numerical error than its effective replacements, PARTICLE_PROOF and
%  PARTICLE_PROOF_4VID.
%
%  REQUIRED INPUTS:
%    initial     - Initial data
%    params      - System parameters
%
%  OPTIONAL INPUTS:
%    Timestep     - Timestep for the simulation (default 0.01)
%    EndTime      - Maximum simulation time (default 50)
%    Update       - Provide regular progress updates (default true)
%    M_SZ         - Bound on size of storage objects (default 2e15)
%
%  OUTPUTS:
%    return_time  - Time vector
%    return_data  - Simulation results [time x data]
%    return_clock - Total simulation runtime
%
%  Last updated 07/30/26 by Adam Petrucci
%
%  See also PARTICLE_PROOF, PARTICLE_PROOF_4VID
%
arguments (Input)
    initial (1,:)
    params struct
end
arguments (Input)
    options.Timestep = 0.01
    options.EndTime = 50
    options.Update = true
    options.M_SZ = 2^15
end
arguments (Output)
    return_time (1,:)
    return_data (:,:)
    return_clock
end

    % Begin timer
    tic
    
    %****************************
    % Collect Inputs
    %****************************

    ic = initial;

    dt = options.Timestep;
    t_final = options.EndTime;
    ud = options.Update;

    %****************************
    % Set up iteration
    %****************************

    % Define stepping for iteration
    steps = round(t_final/dt + 1);
    sz = steps;
    keep = 1;   % frequency with which to store iteration

    % If default time-vector is longer than permitted, replace with max
    msz = options.M_SZ;
    if sz > msz
        sz = msz;
        keep = steps/msz;
    end

    % Define time and space vectors to store
    time = zeros([1,sz]);
    data = zeros([sz,length(ic)]);
    data(1,:) = ic;

    d = ic;   % iteration vector for data
    tt = 0;   % iteration value for time

    k = 2;      % counter for storing iteration
    here = round(keep*k);

    % Prepare frequency of updates (if desired)
    pb = round(linspace(2,steps,20));
    n_pb = 1;

    %****************************
    % Iterate!
    %****************************

    % updates if desired
    if ud
        fprintf("Began Simulation\n");
    end

    for step = 2:steps

        % Iterate
        d = mod(d + dt*derivative(params,d,dt),1);
        tt = tt + dt;

        % Store result at previously calculated frequency
        if step == here
            time(k) = tt;
            data(k,:) = d;
            k = k+1;
            here = round(keep*k);
        end

        % display update if desired
        if ud && step == pb(n_pb)
            fprintf('Simulation Progress: %3.0f%%\n',100*step/steps)
            n_pb = n_pb + 1;
        end

    end

    end_time = toc;

    % Return data
    return_time = time;
    return_data = data;
    return_clock = end_time;

    % update if desired
    if ud
        fprintf('Completed Simulation in %f seconds\n',end_time)
    end

end