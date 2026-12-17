# Transitioning from Particle Dynamics to Continuum Dynamics in Yeast Metabolism

## Introduction
Yeast metabolism offers an opportunity to investigate mean field theory in the context of many-particle systems with non-local interactions. For an introduction to the underlying mathematics, one may consider [a description of the model](https://www.sciencedirect.com/science/article/pii/S0022519311005091). The same authors have also published [analysis of particular solutions and their stability](https://link.springer.com/article/10.1007/s00285-018-1312-0). Much of this research focuses on the particle system.

The model identifies the metabolic cycle with degrees on a circle and supposes the existence of two distinct arcs: a signaling ($S$) region and a responsive ($R$) region. Particles move at unit speed outside of $R$ but are influenced by signaling particles (those in $S$) when in the responsive region $R$. In the particle setting, this may be represented

$$\dot{z_i}=1+\chi_R(z_i)\Gamma\left(\frac{1}{N}\sum_{j=1}^N\chi_S(z_j)\right)$$

where $\chi$ represents an indicator function. Formally taking the number of particles to infinity yields a traditional mean-field limit in the continuous setting. This may be represented

$$\partial_t\mu=-\partial_x\mu-\partial_x(\mu\chi_R)\Gamma(\langle\chi_S,\mu\rangle)$$

We wish to understand how solutions to the $N$-particle system of ordinary differential equations (NODE) relate to solutions of the proposed mean-field-limit partial differential equation (MFPDE or MEFI). This repository provides means of simulating both systems numerically.

## Contents
The principal directories are
* `simulation_methods` - A collection of numerical schemes for simulating NODE and MEFI.
* `graphics` - A collection of methods for visualizing simulation data.
* `metrics` - Numerical implementation of metrics for probability distributions, mostly Wasserstein distance.
* `experiments` - A collection of scripts for running full experiments.

The most successful scheme for simulating MEFI, in terms of accuracy and speed, is `cont_cons_lag.m`, but methods include
  * `cont_cons_lag.m` - A conservative finite-volume Lagrangian scheme.
  * `cont_proof.m` - A semi-Lagrangian scheme implementing exact solution by the method of characteristics.
  * `cont_sudospec_etd_feuler.m` - A pseudospectral approach with finite-difference temporal projection using exponential time-differencing .
  * `cont_sudospec_beuler.m` - A pseudospectral approach with backwards-Euler time stepping.

The most successful scheme for simulating NODE is `particle_proof.m`, but methods include
  * `particle_proof.m` - An exact (up to machine precision) solution of NODE assuming certain geometric constraints.
  * `particle_feuler.m` - A standard forward-Euler approach. May also incorporate noise in an Euler-Maruyama scheme.

## Usage
For examples of how to use the functions, consider the files `main_pri.m` and `main_sec.m`. These are the workspaces for code development. In principle, they are the only two scripts in the project; all other methods are intended to be called from them as needed. In fact, much of the contents of `experiments` was initially in `main_pri.m` or `main_sec.m` and modularized after completion of the experiment.

An effort was made to standardize documentation across the project. Note that dates represent the most recent edits to functionality, not updates to documentation or cosmetic changes to the code.

Software was developed in MATLAB R2024a with no external packages or toolboxes.

Please contact Adam Petrucci at petruc21@msu.edu with any questions.

## Credits
This material was used to support the doctoral thesis research of [Adam Petrucci](https://users.math.msu.edu/users/petruc21/) under the supervision of [Keith Promislow](https://users.math.msu.edu/users/promislo/). The original "yeast problem" takes inspiration from research led by [Todd Young](http://www.ohiouniversityfaculty.com/youngt/).
