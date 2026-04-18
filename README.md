# MATLAB Reaction-Diffusion Slurm Project

This project runs a MATLAB-based reaction-diffusion simulation on the USC CARC Discovery cluster with Slurm batch execution.

## Run

From the project directory, submit the batch job with:

```bash
sbatch run_matlab.slurm
```

## Structure

- `Code/`: MATLAB scripts and functions for the simulation.
- `Mesh/`: mesh input data used by the solver.
- `run_main.m`: batch-safe MATLAB entry point that sets paths and launches the simulation.

## Output

Simulation outputs are written to `Turing/`. These generated files are intended as run artifacts and are not version-controlled.
