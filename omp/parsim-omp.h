#ifndef _PARSIM_H
#define _PARSIM_H

#include <iostream>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <omp.h>
#include "init_particles.h"

#define G 6.67408e-11
#define EPSILON2 (0.005 * 0.005)
#define DELTAT 0.1

struct pair_t
{
    double x, y;
};

struct center_mass_t
{
    pair_t coordinates{0, 0};
    double mass = 0;
};

struct grid_cell_t
{
    center_mass_t center_mass;
    std::vector<particle_t> particles; // Dynamically store only existing particles
};

// Grid stored as a hash map: only non-empty cells exist
using grid_array_t = std::vector<grid_cell_t>;

// Function Prototypes
void simulation(double side, long ncside, long long n_part, long long n_timesteps, std::vector<particle_t> &par, long long &collisions, grid_array_t &grid);
void compute_center_mass(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid);
std::vector<pair_t> compute_forces(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid);
void update_particles(std::vector<pair_t> &forces, std::vector<particle_t> &par, double side, long ncside, grid_array_t &grid);
long long check_collisions(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid);
void print_result(const particle_t &par, long long collisions);

// Force Calculation
pair_t particles_pair_force(const particle_t &sourcePart, const particle_t &targetPart);
pair_t particle_center_mass_force(const center_mass_t &centerMass, const particle_t &targetPart, double side, bool is_wrapped_x, bool is_wrapped_y);

// Physics Calculations
pair_t acceleration_from_force(const pair_t &force, double mass);

void distribute_particles(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid);

void print_grid_info(const grid_array_t &grid, long ncside, int id, int step);

#endif // _PARSIM_H
