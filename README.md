# DGFEM

A collection of numerical solvers written in Fortran 90, implementing the Discontinuous Galerkin Finite Element Method (DGFEM) and the Local Discontinuous Galerkin (LDG) method for various partial differential equations.

## Overview

This repository provides finite element solvers designed for analyzing fluid dynamics and transport phenomena. It features implementations for:
* **Burgers' Equation**: Solved using the LDG method to handle nonlinearities and viscous terms.
* **Convection-Diffusion Equation**: Analyzed using the LDG scheme.
* **Linear DG Problems**: Solvers for linear advection equations.

The codebase includes subroutines for Gram-Schmidt orthogonalization of basis functions, Gaussian quadrature for numerical integration, and reads unstructured mesh data. 

## Directory Structure

* `burg_ldg/` : DGFEM solver for Burgers' equation using the Local Discontinuous Galerkin method. Contains source codes, input data (`inp.dat`), and sample meshes.
* `convecdiff_ldg/` : DGFEM solver for convection-diffusion equations using the LDG method.
* `linear_dg/` : Basic Discontinuous Galerkin solver for linear equations.
* `test_1d/` : 1D test cases for inviscid and viscous Burgers' equations. Includes source codes, input files, and Gnuplot scripts for visualizing solutions and L2-error histories.
* `meshgen/` : Scripts and files for generating unstructured meshes (`.geo` and `.msh` files) using Gmsh.

## Prerequisites

To compile and run the codes in this repository, you will need the following tools:
* **Fortran Compiler**: e.g., `gfortran` or Intel Fortran (`ifort`) to compile the `.f90` source files.
* **Gmsh**: To generate and read the `.msh` format mesh files.
* **Gnuplot**: To run the provided `.gp` and `.plt` scripts for data visualization and animation.

## Usage

1. **Mesh Generation**: Use Gmsh with the provided `.geo` files in `mesh/` or `meshgen/` directories to generate `.msh` files.
2. **Compilation**: Navigate to the `main/` or `pgm/` directory of the target problem. Compile the main solver (e.g., `dg_solver.f90`) alongside required subroutines like `dunvant_degree.f90`, `get_gauss_legendre.f90`, and `Gram–Schmidt_process.f90`.
3. **Execution**: Adjust the simulation parameters in the relevant input files (e.g., `data/inp.dat` or `pgm/input.dat`). Run the compiled executable.
4. **Visualization**: Use the provided Gnuplot scripts to plot the exported output files.
