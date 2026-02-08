#ifndef _PARSIM_OMP_H
#define _PARSIM_OMP_H

#include <iostream>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <omp.h>
#include "init_particles.h"
#include <mpi.h>

#define G 6.67408e-11
#define EPSILON2 (0.005 * 0.005)
#define DELTAT 0.1

struct pair_t
{
    double x, y;
};

struct center_mass_t
{
    double mass = 0;
    pair_t coordinates{0, 0};
};

struct grid_cell_t
{
    long long id;
    center_mass_t center_mass;
    std::vector<particle_t> particles;
};


using grid_array_t = std::vector<grid_cell_t>;

#define TAG_SEND_PREVIOUS 0
#define TAG_SEND_NEXT 1

#define PARTICLE_START_INDEX(id, elements_per_proc, extra_elements) ((id) * (elements_per_proc) + std::min(id, extra_elements))
#define PARTICLE_END_INDEX(start_index, elements_per_proc, id, extra_elements) ((start_index) + (elements_per_proc) + (id < extra_elements ? 1 : 0) - 1)

#define CELL_START_INDEX(id, rows_per_proc, extra_rows, ncside) ((id) * (rows_per_proc) * (ncside) + std::min(id, extra_rows) * (ncside))
#define CELL_END_INDEX(start_index, rows_per_proc, id, extra_rows, ncside) ((start_index) + ((rows_per_proc) + (id < extra_rows ? 1 : 0)) * (ncside) - 1)

// Function Prototypes
void simulation(double side, long ncside, long long n_part, long long n_timesteps, std::vector<particle_t> &par, long long &collisions);
void print_result(const particle_t &par, long long collisions);

// Force Calculation
pair_t particles_pair_force(const particle_t &sourcePart, const particle_t &targetPart);
pair_t particle_center_mass_force(const center_mass_t &centerMass, const particle_t &targetPart, double side, bool is_wrapped_x, bool is_wrapped_y);

// Physics Calculations
pair_t acceleration_from_force(const pair_t &force, double mass);

void create_mpi_datatypes();

void print_grid_info(const grid_array_t &grid, long ncside, int id, int step);
void save_particles(const std::vector<particle_t> &par, const std::string &filename);

#endif // _PARSIM_OMP_H
