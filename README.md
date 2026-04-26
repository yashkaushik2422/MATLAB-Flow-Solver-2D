# 2D Incompressible Navier-Stokes Solver (MATLAB)

A robust, custom-built Computational Fluid Dynamics (CFD) solver written entirely in MATLAB. This project numerically solves the 2D incompressible Navier-Stokes equations using the **Fractional Step (Projection) Method** on a **Staggered Cartesian Grid (MAC Method)**.

It was developed to deeply understand the fundamental mathematics of fluid mechanics, numerical stability, and algorithm architecture, completely independent of commercial black-box software (like ANSYS or OpenFOAM).

## Features & Technical Architecture

* **Grid Topology:** Staggered Grid (Marker-and-Cell) to mathematically eliminate the checkerboard pressure instability.
* **Algorithm:** Chorin's Fractional Step / Projection Method.
* **Spatial Discretization:** 2nd-Order Central Differencing for both convective and diffusive momentum fluxes.
* **Temporal Integration:** Explicit forward Euler, dynamically bounded by both **CFL (Convection)** and **Von Neumann (Diffusion)** stability limits.
* **Pressure-Velocity Coupling:** Iterative Jacobi solver for the Pressure Poisson Equation, enforcing strict divergence-free (incompressible) conditions down to machine precision.
* **Boundary Conditions:** Exact no-slip and free-slip wall handling mapped to staggered face-velocities, plus periodic boundaries.

---

## Benchmark Cases

### 1. Lid-Driven Cavity Flow
The classic validation case for bounded internal flows. A top lid moves at a constant velocity, driving a primary central vortex and secondary corner eddies through viscous shear.

**Validation:** The solver perfectly captures the central vortex. The extracted centerline U-velocity profile conforms exactly to standard literature benchmarks.

![Lid-Driven Cavity Steady State](results/LidDrivenCavity_SteadyState.png)
![Centerline Velocity Profile](results/LidDrivenCavity_U_Profile.png)

### 2. Decaying Taylor-Green Vortex
A standard benchmark for testing the accuracy of viscous diffusion and spatial discretization. The domain is fully periodic, initializing with an exact analytical flow field that decays exponentially over time due to viscosity.

**Validation:** The solver's numerical calculation of Total Kinetic Energy perfectly tracks the exact theoretical analytical decay curve, proving zero artificial numerical dissipation.

![Taylor-Green Steady State](results/TaylorGreen_FinalField.png)
![Kinetic Energy Decay](results/TaylorGreen_KE_Decay.png)

---

##  Mathematical Formulation	

The solver integrates the incompressible Navier-Stokes equations:

**Conservation of Mass (Continuity):**
$$\nabla \cdot \vec{u} = 0$$

**Conservation of Momentum:**
$$\frac{\partial \vec{u}}{\partial t} + (\vec{u} \cdot \nabla)\vec{u} = -\frac{1}{\rho}\nabla p + \nu \nabla^2 \vec{u}$$

**The Projection Steps:**
1. **Predictor:** Calculates an intermediate velocity field ($\vec{u}^*$) based on convection and diffusion, temporarily ignoring pressure.
2. **Poisson Equation:** Solves $\nabla^2 p = \frac{\rho}{\Delta t} \nabla \cdot \vec{u}^*$ to find the pressure field required to conserve mass.
3. **Corrector:** Updates the velocity field using the calculated pressure gradients: $\vec{u}^{n+1} = \vec{u}^* - \frac{\Delta t}{\rho} \nabla p$.

---

## Repository Structure

* `src/` : Contains the core mathematical engine, grid setup, boundary conditions, and Poisson solver.
* `cases/` : Contains the main execution scripts for the benchmark simulations.
* `results/` : Destination folder for generated high-resolution plots and `.mp4` animations.

## How to Run

1. Clone this repository:
   ```bash
   git clone [https://github.com/yashkaushik2422/MATLAB-Flow-Solver-2D.git](https://github.com/yashkaushik2422/MATLAB-Flow-Solver-2D.git)
