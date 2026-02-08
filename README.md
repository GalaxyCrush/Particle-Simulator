# Particle Simulator

A particle collision simulator implemented in C++ with three different parallelization approaches.

## Authors

- João Pereira - ist1112175
- Martim Pereira - ist1112272
- Xiting Wang - ist1112191

**Grade:** 17/20 
## Overview

This project simulates the movement and collisions of particles in a bounded 2D space using a grid-based approach. The simulation space is divided into cells to optimize collision detection. Three implementations are provided to demonstrate different parallelization strategies.

## Structure

The project contains three versions of the simulator:

- **serial/** - Sequential implementation
- **omp/** - Parallel implementation using OpenMP
- **mpi/** - Distributed parallel implementation using MPI

Each version contains the following files:
- `parsim*.cpp` - Main simulation code
- `parsim*.h` - Header file with data structures and function declarations
- `init_particles.cpp/h` - Particle initialization functions
- `makefile` - Build configuration

## Requirements

- C++ compiler with C++11 support (g++ recommended)
- OpenMP support (for the OMP version)
- MPI library (for the MPI version)

## Compilation

Each version has its own makefile. Navigate to the desired directory and compile:

**Serial version:**
```bash
cd serial/
make
```

**OpenMP version:**
```bash
cd omp/
make
```

**MPI version:**
```bash
cd mpi/
make
```

## Usage

All versions accept the same command-line arguments:

```bash
./parsim <seed> <side> <ncside> <n_part> <n_timesteps>
```

### Parameters

- `seed` - Random seed for particle initialization
- `side` - Length of the simulation area side
- `ncside` - Number of grid cells per side
- `n_part` - Total number of particles
- `n_timesteps` - Number of simulation timesteps

### Examples

**Serial and OpenMP versions:**
```bash
./parsim 1 10.0 20 1000 100
```

**MPI version:**
```bash
mpirun -np 4 ./parsim-mpi 1 10.0 20 1000 100
```

The program outputs the execution time to stderr and the final state of particle 0 along with the total collision count to stdout.

## Clean

To remove executables and object files:

```bash
make clean
```
