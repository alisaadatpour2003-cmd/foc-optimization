# PMSM field-weakening research snapshots

The February 2025 MATLAB snapshots explore how to choose d-axis and q-axis current references where the available bus voltage and current limit the operating point. The simulation includes current and rotor-angle noise, voltage saturation, and anti-windup. The February 26 Monte Carlo script varies motor parameters and checks candidate operating sectors.

The folder labels preserve the original snapshot dates and sequence. `revised-id-conditions` had no date in its original folder name. Some exploratory scripts need workspace setup. In the February 26 sweep, `W` is read before assignment, and the reported cost is evaluated at the baseline gain vector. The reference v3 MATLAB entry point is on `main`.
