# Networked Distributed MPC

A MATLAB research implementation for coordinating dynamical systems when network messages are delayed, dropped, quantized or sent at different times. It combines distributed MPC, bounded-uncertainty identification and offline tube calculations.

## Getting started

MATLAB with Optimization Toolbox and Control System Toolbox. Parallel Computing Toolbox is optional when parallel experiments are enabled.

Run from the repository root:

```sh
cd matlab
matlab -batch "run_all"
```

## Project structure

`config/` holds experiment settings. `matlab/` contains controllers, network simulation, identification, set calculations and tests. `THEORY.md` and `NOTATION.md` explain the assumptions and notation.

## Configuration

Choose network conditions and experiment sizes in `config/`. See `THEORY.md` for the model assumptions and `NOTATION.md` for the symbols used in the implementation.
