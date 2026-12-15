%SIMULATION_METHODS All material for simulating both particle and
%  continuum models of yeast metabolism.
%
%  Subfolders
%    CUTOFFS - A collection of cutoff functions.
%    SIMULATION_UTILITIES - Helper, utility, and auxilliary functions for
%      simulating yeast metabolism.
%
%  Functions
%    CONT_CONS_LAG - A conservative finite-volume Lagrangian scheme for the
%      continuous model. This is currently the best algorithm for
%      simulation in the continuous setting.
%    CONT_PROOF - A semi-Lagrangian scheme for the continuous model.
%    CONT_PROOF_4VID - An alternate version of CONT_PROOF designed to
%      collect data for video.
%    CONT_SUDOSPEC_BEULER - A pseudospectral approach to simulating the
%      continuous model with with backwards-Euler timestepping.
%    CONT_SUDOSPEC_ETD_FEULER - A pseudospectral approach to simulating
%      the continuous model with exponential time differencing and
%      forward-Euler timestepping.
%    PARTICLE_FEULER - A finite-difference scheme for simulating the
%      particle model with forward-Euler timestepping.
%    PARTICLE_PROOF - An exact (up to machine precision) scheme, based on
%      the method of characteristics, for simulating the particle system.
%      This is currently the best algorithm for simulation of the discrete
%      setting.
%    PARTICLE_PROOF_4VID - An alternate version of PARTICLE_PROOF designed
%      to collect data for video.
%    STATIONARY_SOLN_VM - Numerical construction of the stationary solution
%      in the continuum setting.
%
%  Last updated (the contents file) 12/07/26 by Adam Petrucci
%
