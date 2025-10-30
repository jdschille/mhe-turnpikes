# Simulation code for the paper "Performance guarantees for optimization-based state estimation using turnpike properties"

This repository contains the following simulations:
1. Motivating example (Section III-A)
2. Batch estimation for large LTI systems (Section VII-A)
3. Online state estimation for a continuously stirred tank reactor (Section VII-B-1)
4. Online state estimation for a quadrotor (Section VII-B-2)

Simulations are performed under the following setup:
- MATLAB, Version 25.2.0.2998904 (R2025b)
- CasADi, Version 3.7.2
- Hardware: Ubuntu 24.04.3 LTS, Intel® Core™ Ultra 7 265H × 16, 32.0 GiB memory

## Motivating example
Batch estimation for a scalar system. Shows turnpike behaviour of truncated optimal estimation
problems with respect to the omniscient infinite-horizon solution.
- path: /examples_optimal_estimation
- main file: example_introduction.m
- requirements: CasADi


## Batch estimation for large LTI systems
Batch estimation for large LTI systems. Compares the proposed AE to the optimal solution of the
batch estimation problem as well as to the Kalman filter and fixed-interval RTS smoother.
- path: /examples_optimal_estimation
- main file: example_large_LTI.m
- requirements:
    - Control Systems Toolbox (for generating random LTI systems)
    - Parallel Computing Toolbox (for parallel computing)
    - Image Processing Toolbox (for impulsive noise generation)
    - Optimization Toolbox (for solving quadratic programs)


## Online state estimation for a continuously stirred tank reactor (CSTR)
Comparison of MHE, \delta-MHE, extended Kalman filter, RTS smoother
- path: /examples_MHE
- main file: example_CSTR.m
- requirements: CasADi
- Create boxplot results using the script "CSTR_res_boxplot" in folder "/data"


## Online state estimation for a quadrotor
Comparison of MHE, \delta-MHE
- path: /examples_MHE
- main file: example_quadrotor.m
- requirements:
    - CasADi
    - control input sequence "QUAD_contr_input_seq.mat" from folder "/data"
- Create boxplot results using the script "QUAD_res_boxplot" in folder "/data"
