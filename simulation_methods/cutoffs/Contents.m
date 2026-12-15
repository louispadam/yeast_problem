%CUTOFFS A collection of two-sided cutoff functions. All are designed to
%  a single input specifying the desired regularity and return a function
%  handle. This function accepts two inputs, denoting the start and end of
%  the bump, and returns another function handle, which evalues the bump on
%  a given veector.
%
%  Functions
%    CT_EXP - An exponential cutoff based on partition-of-unity bumps.
%      Theoretically of bounded support and smooth.
%    CT_POLY - A polynomial cutoff based on Vandermonde interpolation.
%    Theoretically of bounded support and N-times differentiable.
%    CT_SHARP - A sharp cutoff. Of bounded support and discontinuous
%    CT_TANH_A - A cutoff based on hyperbolic tangent. Theoretically of
%      bounded support and smooth.
%    CT_TANH_K - A cutoff based on hyperbolic tangent. Theoretically smooth
%      and of unbounded support.
%
%  Last updated (the contents file) 12/07/26 by Adam Petrucci
%
