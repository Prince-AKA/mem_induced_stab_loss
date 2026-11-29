[![DOI](https://zenodo.org)](https://doi.org)

Overview

This repository contains the unified MATLAB pipeline (run_memory_induced_stability_all.m) and precomputed result files (.mat, .csv, .png) used to generate the numerical benchmarks, verification tables, and figures in the paper.
The benchmark evaluates a four-state optomechanical-inspired linear Gaussian stochastic plant (n=2 mechanical states, r=2 hidden environmental memory states) and compares:

1. Dilated (Full) LQG Controller: Uses the complete augmented four-state Markovian embedding.

2. Static-Reduced Observer-Controller: Uses a two-state zero-frequency Schur-complement approximation of the environmental dynamics.

3. Pointwise Full-Plant-Informed Tuned Baseline: A two-state observer-controller reoptimized at each memory ratio η using full-plant information.

---------------------------------------------------------------------------------------------------------------------------------------------------------

Repository Contents

File	Description
run_memory_induced_stability_all.m	      	Unified MATLAB script reproducing all spectral analyses, asymptotic covariance checks, parameter sweeps, Monte Carlo trials, and tuned baseline runs.
optomech_unified_results.mat	              Core workspace outputs for the nominal benchmark, critical crossing refinement (\(\eta_c \approx 1.022159\)), and local eigenvalue sensitivity decomposition.
optomech_unified_sweep.csv	              	Tabular results across the 1,000-configuration six-parameter verification study $\(g, \Delta, \gamma_m, Q_{11}, Q_{22}, R\)$ and near-critical asymptotic error scaling (δ = 10⁻² to 10⁻⁶).
optomech_unified_sweep_results.mat	      	Full MATLAB data structures corresponding to the 1,000-configuration parameter family sweep.
optomech_unified_sweep.png	              	Summary visualization of the parameter sweep and asymptotic covariance error convergence.
optomech_unified_mc_results.mat	          	Results for the 8,000,000-trial fixed-controller robustness benchmark (80 seeds × 100,000 realizations, seeds 20261127–20261206) at nominal η = 2.
optomech_unified_trajectory_results.mat	  	Time domain / trajectory simulation data comparing closed-loop behavior across designs.
optomech_unified_trajectory.png	          	Trajectory comparison plot generated from the unified pipeline.
Replot.m                                  	Optional; regenerates figures from workspace variables (instead of rerunning the simulation and getting different results entirely)

---------------------------------------------------------------------------------------------------------------------------------------------------------

Requirements

• MATLAB (Tested on R2022b or newer)
• Control System Toolbox (Required for continuous-time algebraic Riccati equations care / lqr / kalman and Lyapunov solvers lyap)
• Optimization Toolbox (If re-running the pointwise tuned two-state baseline)
• Parallel Computing Toolbox (Optional; recommended if re-running the 8,000,000 Monte Carlo realizations)

---------------------------------------------------------------------------------------------------------------------------------------------------------

Quick Start

1. Clone or download this repository and open MATLAB in the repository root directory:
cd path/to/mem_induced_stab_loss

2. Run the unified pipeline:
run_memory_induced_stability_all

3. To inspect precomputed results without re-running the full 8-million-trial benchmark, load any .mat file directly:
load('optomech_unified_results.mat')
load('optomech_unified_sweep_results.mat')
load('optomech_unified_mc_results.mat')
