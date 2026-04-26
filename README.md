# 2D Incompressible Navier-Stokes Solver (MATLAB)

A robust, custom-built Computational Fluid Dynamics (CFD) solver written entirely in MATLAB. This project numerically solves the 2D incompressible Navier-Stokes equations using the Fractional Step (Projection) Method on a Staggered Cartesian Grid (MAC Method).

It was developed to deeply understand the fundamental mathematics of fluid mechanics, numerical stability, and algorithm architecture, completely independent of commercial black-box software.

## Features & Technical Architecture

The solver utilizes a Staggered Grid (Marker-and-Cell) topology to mathematically eliminate the checkerboard pressure instability. The core algorithm is Chorin's Fractional Step Projection Method, utilizing 2nd-Order Central Differencing for both convective and diffusive momentum fluxes.

Temporal integration is handled via explicit forward Euler, dynamically bounded by both CFL (Convection) and Von Neumann (Diffusion) stability limits. The pressure-velocity coupling is driven by an iterative Jacobi solver for the Pressure Poisson Equation, enforcing strict divergence-free conditions down to machine precision. Exact no-slip and free-slip wall handling are mapped to staggered face-velocities, alongside fully periodic boundary capabilities.

---

## Benchmark Cases

### 1. Lid-Driven Cavity Flow
The classic validation case for bounded internal flows. A top lid moves at a constant velocity, driving a primary central vortex and secondary corner eddies through viscous shear. The solver perfectly captures the central vortex, and the extracted centerline U-velocity profile conforms exactly to standard literature benchmarks.

<p align="center">
  <img src="results/LidDrivenCavity_SteadyState.png" alt="Lid-Driven Cavity Steady State" width="500">
</p>

### 2. Decaying Taylor-Green Vortex
A standard benchmark for testing the accuracy of viscous diffusion and spatial discretization. The domain is fully periodic, initializing with an exact analytical flow field that decays exponentially over time due to viscosity. The solver's numerical calculation of Total Kinetic Energy perfectly tracks the exact theoretical analytical decay curve, proving zero artificial numerical dissipation.

---

## Mathematical Formulation

The solver integrates the incompressible Navier-Stokes equations.

Conservation of Mass (Continuity):
$$\nabla \cdot \vec{u} = 0$$

Conservation of Momentum:
$$\frac{\partial \vec{u}}{\partial t} + (\vec{u} \cdot \nabla)\vec{u} = -\frac{1}{\rho}\nabla p + \nu \nabla^2 \vec{u}$$

The Projection Steps begin with a Predictor phase that calculates an intermediate velocity field based on convection and diffusion, temporarily ignoring pressure. Next, the Poisson Equation is solved to find the pressure field required to conserve mass. Finally, the Corrector phase updates the velocity field using the calculated pressure gradients.

---

## Repository Structure

The src directory contains the core mathematical engine, grid setup, boundary conditions, and Poisson solver. The cases directory contains the main execution scripts for the benchmark simulations. The results directory is the destination folder for generated high-resolution plots and animations.

---

## How to Run

To test the solver locally, clone this repository using the command `git clone https://github.com/yashkaushik2422/MATLAB-Flow-Solver-2D.git` in your terminal.

Open MATLAB and navigate to the cases directory. Run either execution script, such as main_LidDrivenCavity.m or main_TaylorGreen.m. The solver will output real-time divergence metrics to the console, render a live animation of the flow field, and automatically save high-resolution validation graphs and videos to the results folder upon completion.

---
*Developed by Yash Kaushik - 2026*
