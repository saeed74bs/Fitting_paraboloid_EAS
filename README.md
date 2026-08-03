# Paraboloid Fitting of Extensive Air Showers

## Overview

This project analyzes extensive air showers (EAS) simulated using CORSIKA. It compares shower front reconstruction based on a paraboloid approximation with the conventional planar shower front model. The fitting procedure is performed using the Nonlinear Least Squares (NLLS) method, and the implementation is written in Fortran.
For further details about the methodology, simulation setup, and comparison of the reconstruction results between the two models, please refer to the related publication [1].


## Repository Structure

```text
Fitting_paraboloid_EAS/
│
├── src/
│   ├── paraboloid_fit/
│   │   ├── Fortran source files
│   │   ├── list.txt
│   │   ├── output.ods
│   │   └── output_description.txt
│   │
│   └── plane_fit/
│       ├── Fortran source files
│       ├── list.txt
│       ├── output.ods
│       └── output_description.txt
│
├── sample_data/
│   └── CORSIKA shower event files
│
├── result/
│   ├── figures/
│   └── tables/
│
└── README.md
```

## Workflow

1. Read the raw CORSIKA simulated air shower events.
2. Extract particle arrival times and positions from the raw CORSIKA output.
3. Reconstruct the shower front using the plane model.
4. Reconstruct the shower front using the paraboloid model.
5. Compare the reconstruction performance.
6. Generate figures and tables.

## Methodology

The shower front is reconstructed by fitting the particle arrival information obtained from CORSIKA simulations.

Two shower front models are considered:

- **Planar model:** represents the shower front as a flat surface.
- **Paraboloid model:** describes the shower front curvature using a paraboloid approximation.

<div align="center">
  <img src="result/figures/Plane_front3.png" width="45%">
  <img src="result/figures/paraboloid.png" width="45%">
</div>

The model parameters are determined using the Nonlinear Least Squares (NLLS) fitting method. An iterative algorithm with two nested loops is implemented to optimize the model parameters. In particular, the shower direction parameters, zenith angle ($\theta$) and azimuth angle ($\phi$), are obtained after the convergence of the fitting procedure.

The overall fitting procedure is illustrated in the following flowchart:

<img src="result/figures/paraboloid_fitting_flowchart.png" width="70%">

The fitting programs generate `output.ods` containing the estimated model parameters, reconstructed shower direction, and additional quantities used for further analysis. A detailed description of the output columns is available in `output_description.txt`.
The comparison between the two reconstruction methods is performed using a large number of air shower events generated at different energies and zenith angles. Due to the large size of the complete simulation dataset, only five sample shower events are included in this repository for testing purposes.

## Results

The comparison between the two reconstruction methods shows that the paraboloid model provides, on average, a more accurate estimation of the shower direction compared with the planar model.

The table below presents the reconstruction errors for both methods. The quantities $\Delta\theta$ and $\Delta\phi$ represent the differences between the reconstructed and true values of the zenith and azimuth angles, respectively.

<img src="result/tables/table.png" width="70%">

## Requirements

- Linux (Ubuntu is recommended). The code can also be compiled and executed on other operating systems with a compatible Fortran compiler.
- A Fortran compiler (e.g., `gfortran`) is required to compile the source code.

The programs require the CORSIKA output binary files as input. The file paths of these binary files are specified in a `list.txt` file located in each program directory.

The provided `list.txt` files are configured for the five sample CORSIKA `.DAT` files included in this repository. For larger datasets, the file paths should be updated accordingly (e.g., for hundreds of simulated shower events).

## References

1. S. Khaleghi, M. Bahmanabadi, "Discrimination between gamma and proton-induced showers using the parabolic shape of the air shower front", Nuclear Instruments and Methods in Physics Research Section A, (2022).  
   DOI: https://doi.org/10.1016/j.nima.2022.167468.

2. D. Heck et al., "CORSIKA: A Monte Carlo Code to Simulate Extensive Air Showers", Forschungszentrum Karlsruhe Report No. FZKA 6019 (1998).