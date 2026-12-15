%SIMULATION_UTILITIES Helper functions for simulation of yeast metabolism.
%
%  Functions
%    ANALYZE_CLUSTERS - A method for detecting the final number of clusters
%      and the transition time to that state.
%    CHECK_CELL_WIDTHS - A helper function for merging cells of a
%      Lagrangian mesh when widths fall below a tolerance.
%    CONSTRUCT_EM - An out-dated particle sampler.
%    CONSTRUCT_SAMPLER - A particle sampler.
%    DERIVATIVE - Particle speed for model of yeast metabolism.
%      Incorporates noise.
%    EULER_TO_LAGRANGE - Converts Eulerian format to Lagrangian format.
%    LAGRANGE_TO_EULER - Converts Lagrangian format to Eulerian format.
%    GAUSSIAN_COMPARE - A method for comparing data to a Gaussian; used in
%      the investigation of numerical heating.
%    GENERATE_PARAMETER_SPACE_ABS - A method of parameter space
%      construction where values are chosen from given sets.
%    GENERATE_PARAMETER_SPACE_REL - A method of parameter space
%      construction where values are chosen from sets of parameter
%      differences.
%    INFLUENCE - Compute the influence of signaling particles on responsive
%      particles in the model for yeast metabolism.
%    INSTANTIATE_PARAMETERS - A helper function for creating the parameter
%      structure.
%    MERGE_SORTED - A custom function for merging pre-sorted vectors.
%    QUANTIFY_CLUSTERING - Compute clustering modes.
%    SAMPLE - An out-dated particle sampler.
%    VANDER_INTERP - A helper function for constructing polynomials with
%      given values and derivatives at given points.
%
%  Last updated (the contents file) 12/10/26 by Adam Petrucci
%
