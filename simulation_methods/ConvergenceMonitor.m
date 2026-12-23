classdef ConvergenceMonitor < handle

    properties

        Analysis
        Criterion
        CriterionState

        NumChecks
        Time
        Diagnostics

    end

    methods

        % Constructor
        function obj = ConvergenceMonitor(analysis, criterion)

            obj.Analysis = analysis;
            obj.Criterion = criterion;
            obj.CriterionState = 0;

            obj.NumChecks = 0;
            obj.Time = zeros(1000, 1);
            obj.Diagnostics = cell(1000, 1);

        end

        % Analyze, record, and evaluate convergence
        function converged = check(obj,state,time)

            % Perform analysis
            diagnostic = obj.Analysis(state);

            if obj.NumChecks == length(obj.Time)
                obj.Time(end + 1000) = 0;
                obj.Diagnostics(end + 1000) = {0};
            end

            % Record analysis
            obj.NumChecks = obj.NumChecks + 1;
            obj.Time(obj.NumChecks) = time;
            obj.Diagnostics{obj.NumChecks} = diagnostic;

            % Evaluate convergence
            [converged, criterion_state] = ...
                obj.Criterion(obj.Diagnostics,...
                              obj.Time,...
                              obj.CriterionState,...
                              obj.NumChecks);

            obj.CriterionState = criterion_state;

        end

        % Retrieve recorded data
        function [time, diagnostics] = history(obj)

            idx = 1:obj.NumChecks;
            time = obj.Time(idx);
            diagnostics = obj.Diagnostics(idx);

        end

        % Reset monitor
        function reset(obj)

            obj.CriterionState = 0;
            obj.NumChecks = 0;

        end

    end
    
end