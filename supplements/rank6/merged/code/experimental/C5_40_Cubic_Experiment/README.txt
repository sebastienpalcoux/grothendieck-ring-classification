C5+40 numerical cubic experiment
===============================

Scope
-----
This is a portable exploratory calculation, not a categorification or a
proof of nonexistence. The data concern unitary Izumi equations after
balanced trivalent root choices and additional affine cap-saturation
constraints. They do not parametrize arbitrary complex fusion categories.

The script tests all ordinary Gram equations and a necessary subset of
the genuine cubic equation (8.24) in Masaki Izumi's paper:
  https://arxiv.org/abs/1512.04288
The six external indices all lie in one common quaternionic pair. All
internal indices still range over all eight multiplicity coordinates.
There are 4*25*64=6400 tested complex cubic equations.

Requirements
------------
Python 3, numpy, scipy. No other files or workspace paths are required.
For reproducible performance, set OPENBLAS_NUM_THREADS=1 and
OMP_NUM_THREADS=1 before running Python.

Run
---
Verify the two stored actual-tensor checkpoints:
  python3 reproduce_cubic.py

Also check the analytic gradient against a centered finite difference:
  python3 reproduce_cubic.py --check-gradient

Repeat the 400-step local search:
  python3 reproduce_cubic.py --iterations 400 --start initial

Continue from the best stored checkpoint:
  python3 reproduce_cubic.py --iterations 100 --start best

The optimizer writes new_candidate.npz next to the script. Depending on
BLAS, platform, and optimizer version, local numerical results may vary.
Positive local minima cannot establish nonexistence.

Stored results
--------------
Initial actual tensor:
  Gram squared residual   0.7990252894580556
  Cubic squared residual  1.3310875847446204

After 400 L-BFGS iterations:
  Gram squared residual   0.9713303021743025
  Cubic squared residual  0.3606418182963816
  Total squared residual  1.3319721204706845
  Maximum cubic entry     0.0340983217432601

Neither checkpoint is close to satisfying the tested equations.

Data
----
homogeneous_basis.npz is a scipy sparse 20480 x 1808 matrix. Its columns
parametrize the real homogeneous linear Izumi equations in coefficient
order (g,r,s,t,u), with each multiplicity index from 0 to 7.

numerical_input.npz contains only the quantities needed to reproduce
the experiment:
  weights: conversion to orthonormal real coefficient coordinates;
  z0: a particular affine solution;
  P: 426 orthonormal affine constraint rows (1808 columns);
  initial_z and best_z: the two actual-tensor checkpoints;
  moment_z: a separate four-tensor moment ensemble used in research_notes.

Projection is z -> z-P.T@(P@(z-z0)), leaving 1382 affine directions.
The basis and projector are floating-point numerical data, not an exact
algebraic certificate. The full 73 MB intermediate affine-matrix file and
other research intermediates are deliberately unnecessary for this run.

Leading-cubic cancellation probe
--------------------------------
Optional final analytic screening experiment:
  python3 probe_cancellations.py

This evaluates the leading cubic part on 800 random homogeneous affine-
null tensors, then validates candidate cancellations on 100 fresh samples.
It uses the 500 complex orthonormal Schur-Weyl coordinates (1000 real).
The observed rank is 28, with seven dimensions for each quaternionic type.
The smallest nonzero singular value is about 0.632; the next is 6.7e-15.
Candidate cancellations have residual 7.9e-15 on independent samples.

These cancellations impose lower-degree conditions, but the stored
contracted-cubic moment ensemble already satisfies all of them to norm
2.43e-5, versus total cubic norm 0.52346. No additional contradiction was
found. Random evaluations locate candidate polynomial identities; they
do not prove them. Exact symbolic validation would still be required.
The probe performs no optimization and writes no output files.
