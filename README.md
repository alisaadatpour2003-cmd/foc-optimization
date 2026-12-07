# PMSM FOC Optimization

Research code for tuning the d–q current PI controller of a permanent-magnet synchronous motor across operating speeds. The simulation balances current tracking against the available DC-bus voltage and current limits, including field weakening and maximum torque per voltage.

~~~mermaid
flowchart LR
    Motor["Motor and inverter parameters"] --> Limit["Operating-speed boundary"]
    Limit --> Ref["Feasible d–q current reference"]
    Ref --> Sim["Noisy discrete current-loop simulation"]
    Sim --> Grid["PI gain sweep and cost surface"]
    Grid --> Gains["Gain schedule by speed"]
~~~

## MATLAB reference

[The MATLAB entry script](matlab/PMSM_FOC_RUN_3.m) evaluates 20 speeds below the modeled speed boundary. At each speed the optimizer evaluates a logarithmic 100 × 100 grid of PI gain pairs, applies Gaussian smoothing to the log cost, then refines the minimum with cubic interpolation. The entry script plots the gain curves and their simulated tracking cost. Run it from `matlab/` with MATLAB, Control System Toolbox, Image Processing Toolbox, and Parallel Computing Toolbox.

For a quick single operating-point calculation from the repository root:

~~~matlab
addpath('matlab')
rng(1404)
parameters = [0.1, 200e-6, 0.0044, 3000, 24/sqrt(3), 7, 5, 0.02, 0, 20e-3];
gains = [1.2, 5000];
maximumSpeed = PMSM_FOC_WMAX_3(parameters, 0);
cost = PMSM_FOC_FUN_3(parameters, gains, 0);
disp([maximumSpeed, cost])
~~~

## C++ and CUDA work

- [`cpp/`](cpp/) contains the Eigen and OpenMP port and the MATLAB Engine bridge. The x64 Visual Studio project accepts `EIGEN_INCLUDE_DIR` and `MATLAB_ROOT` for locally installed dependencies. The committed executable path measures repeated fixed-point simulations. The draft sweep sits after an early return, and the optimizer differs from MATLAB in interpolation and cost transformation. Its parallel cost function shares a random-number generator. Treat this port as an intermediate experiment.
- [`cuda-prototypes/`](cuda-prototypes/) contains experimental kernels for the maximum-speed calculation, gain-grid simulation, and cost-surface smoothing. The gain-grid path refers to device functions that are absent from this snapshot.

## Research history

The `archive/field-weakening-2025-02` branch preserves the original progression of operating-region checks, an alternate current-reference calculation, and a Monte Carlo validation script. Its February 2025 dates come from the source folder labels. Git commit timestamps reflect this portfolio import.
