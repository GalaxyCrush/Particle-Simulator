#include "parsim-omp.h"
#include <iostream>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <omp.h>
#include <string>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <string>


int main(int argc, char *argv[])
{
    double exec_time;
    long seed = std::stol(argv[1]);
    double side = std::stod(argv[2]);
    long ncside = std::stol(argv[3]);
    long long n_part = std::stoll(argv[4]);
    long long n_timesteps = std::stoll(argv[5]);

    std::vector<particle_t> par(n_part);

    init_particles(seed, side, ncside, n_part, par.data());
    exec_time = -omp_get_wtime();
    long long collisions = 0;
    grid_array_t grid(ncside * ncside);
    simulation(side, ncside, n_part, n_timesteps, par, collisions, grid);
    exec_time += omp_get_wtime();
    std::cerr << std::fixed << std::setprecision(1) << exec_time << "s" << std::endl;
    std::cout << std::fixed << std::setprecision(6);

    particle_t p0;
    bool found = false;
    for(grid_cell_t &cell : grid) {
        for(particle_t &p : cell.particles) {
            if(p.id == 0) {
                p0 = p;
                found = true;
                break;
            }
        }
        if(found) {
            break;
        }
    }

    print_result(p0, collisions);
}


void simulation(double side, long ncside, long long n_part, long long n_timesteps, std::vector<particle_t> &par, long long &collisions, grid_array_t &grid)
{
    double s = side / ncside;
    double dt2 = 0.5 * DELTAT * DELTAT;
            
    std::unordered_map<int, std::vector<particle_t>> cell_particles;
    std::vector<pair_t> forces(n_part, {0, 0});
    
    long long step;    
    #pragma omp parallel private(step)
    {
        // std::vector<pair_t> forces;
        std::vector<size_t> to_remove;
        for (step = 0; step < n_timesteps; step++)
        {
            if(step == 0) {

                #pragma omp for schedule(static)
                for(size_t i = 0; i < par.size(); i++) {
                    particle_t &p = par[i];
                    if(p.m == 0) {
                        continue;
                    }
            
                    int cell_x = static_cast<int>(p.x / s);
                    int cell_y = static_cast<int>(p.y / s);
                    long cell_key = cell_x + cell_y * ncside;
            
                    grid_cell_t &cell = grid[cell_key];

                    #pragma omp critical
                    {
                        cell.center_mass.mass += p.m;
                        cell.center_mass.coordinates.x += p.x * p.m;
                        cell.center_mass.coordinates.y += p.y * p.m;
                        cell.particles.push_back(p);
                    }
                }

                #pragma omp for schedule(static)            
                for(grid_cell_t &cell : grid) {
                    if(cell.center_mass.mass > 0) {
                        double inv_mass = 1.0 / cell.center_mass.mass;
                        cell.center_mass.coordinates.x *= inv_mass;
                        cell.center_mass.coordinates.y *= inv_mass;
                    }
                }
            } else {
                #pragma omp for schedule(static)
                for(size_t cell_key = 0; cell_key < grid.size(); cell_key++) {
        
                    
                    grid_cell_t &cell = grid[cell_key];
                    cell.center_mass.mass = 0;
                    cell.center_mass.coordinates = {0, 0};
            
                    for(size_t i = 0; i < cell.particles.size(); i++) {
                        particle_t &p = cell.particles[i];
                        if(p.m == 0) {
                            to_remove.push_back(i);
                            continue;
                        }
            
                        cell.center_mass.mass += p.m;
                        cell.center_mass.coordinates.x += p.x * p.m;
                        cell.center_mass.coordinates.y += p.y * p.m;
            
                    }
            
                    if (cell.center_mass.mass > 0)
                    {
                        double inv_mass = 1.0 / cell.center_mass.mass;
                        cell.center_mass.coordinates.x *= inv_mass;
                        cell.center_mass.coordinates.y *= inv_mass;
                    }
                    std::sort(to_remove.begin(), to_remove.end(), std::greater<size_t>());
                    for(size_t i = 0; i < to_remove.size(); i++) {
                        cell.particles.erase(cell.particles.begin() + to_remove[i]);
                    }
                    to_remove.clear();
                }
            }

            // Compute forces between particles within the same cell
            #pragma omp for schedule(static)
            for (size_t i = 0; i < grid.size(); i++)
            {
                grid_cell_t &cell = grid[i];
                for (size_t j = 0; j < cell.particles.size(); j++)
                {
                    particle_t &p1 = cell.particles[j];
                    if (p1.m == 0)
                        continue;

                    // forces between particles and the center of mass of the neighbor cells
                    long double x = p1.x;
                    double y = p1.y;

                    int cell_x = static_cast<int>(x / s);
                    int cell_y = static_cast<int>(y / s);

                    for (int cx = -1; cx <= 1; cx++)
                    {
                        for (int cy = -1; cy <= 1; cy++)
                        {
                            if (cx == 0 && cy == 0)
                                continue;

                            int cell_x_2 = cell_x + cx;
                            int wrapped_x = (cell_x_2 + ncside) % ncside;

                            int cell_y_2 = cell_y + cy;
                            int wrapped_y = (cell_y_2 + ncside) % ncside;

                            long cell_key = wrapped_x + wrapped_y * ncside;

                            grid_cell_t &cell = grid[cell_key];

                            bool is_wrapped_x = (cell_x_2 < 0 || cell_x_2 >= ncside);
                            bool is_wrapped_y = (cell_y_2 < 0 || cell_y_2 >= ncside);
                            pair_t force = particle_center_mass_force(cell.center_mass, p1, side, is_wrapped_x, is_wrapped_y);
                            
                            forces[p1.id].x += force.x;
                            forces[p1.id].y += force.y;
                            
                        }
                    }

                    // forces between same cell particles
                    for (size_t k = j + 1; k < cell.particles.size(); k++)
                    {
                        particle_t &p2 = cell.particles[k];
                        if (p2.m == 0)
                            continue;

                        pair_t force = particles_pair_force(p2, p1);
                        
                        forces[p1.id].x += force.x;
                        forces[p1.id].y += force.y;
                        forces[p2.id].x -= force.x;
                        forces[p2.id].y -= force.y;
                        
                    }

                    pair_t acceleration = acceleration_from_force(forces[p1.id], p1.m);
                    p1.x += p1.vx * DELTAT + dt2 * acceleration.x;
                    p1.y += p1.vy * DELTAT + dt2 * acceleration.y;
                    p1.vx += acceleration.x * DELTAT;
                    p1.vy += acceleration.y * DELTAT;

                    if (p1.x < 0)
                        p1.x += side;
                    else if (p1.x >= side)
                        p1.x -= side;

                    if (p1.y < 0)
                        p1.y += side;
                    else if (p1.y >= side)
                        p1.y -= side;

                    int new_cell_key = static_cast<int>(p1.x / s) + static_cast<int>(p1.y / s) * ncside;
                    
                    if((int)i != new_cell_key) {
                        to_remove.push_back(j);
                        #pragma omp critical
                        {
                            cell_particles[new_cell_key].push_back(p1);
                        }
                    }
                }
                
                std::sort(to_remove.begin(), to_remove.end(), std::greater<size_t>());            
                for(size_t i = 0; i < to_remove.size(); i++) {
                    cell.particles.erase(cell.particles.begin() + to_remove[i]);
                }
                to_remove.clear();
                

            }

            #pragma omp single
            {

                for(auto &pair : cell_particles) {
                    for(particle_t &p : pair.second) {
                        grid[pair.first].particles.push_back(p);
                    }                    
                }
                cell_particles.clear();
                forces = std::vector<pair_t>(n_part, {0, 0});
            }

            #pragma omp for reduction(+:collisions) schedule(static)
            for (size_t i = 0; i < grid.size(); i++)
            {
                grid_cell_t &cell = grid[i];
        
                for (size_t i = 0; i < cell.particles.size(); i++)
                {
                    particle_t &p1 = cell.particles[i];

                    for (size_t j = i + 1; j < cell.particles.size(); j++)
                    {
                        particle_t &p2 = cell.particles[j];

                        double dx = p1.x - p2.x;
                        double dy = p1.y - p2.y;
                        double distance2 = dx * dx + dy * dy;

                        if (distance2 < EPSILON2)
                        {
                            if (p1.m > 0 && p2.m > 0)
                            {
                                collisions++;
                            }
                            p1.m = p2.m = 0;
                        }
                    }
                }
            }

        }

    }
    
    

}

void distribute_particles(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid)
{

    double s = side / ncside;

    for(particle_t &p : par) {
        if(p.m == 0) {
            continue;
        }

        int cell_x = static_cast<int>(p.x / s);
        int cell_y = static_cast<int>(p.y / s);
        long cell_key = cell_x + cell_y * ncside;

        grid_cell_t &cell = grid[cell_key];
        cell.center_mass.mass += p.m;
        cell.center_mass.coordinates.x += p.x * p.m;
        cell.center_mass.coordinates.y += p.y * p.m;

        cell.particles.push_back(p);
    }

    for(grid_cell_t &cell : grid) {
        if(cell.center_mass.mass > 0) {
            double inv_mass = 1.0 / cell.center_mass.mass;
            cell.center_mass.coordinates.x *= inv_mass;
            cell.center_mass.coordinates.y *= inv_mass;
        }
    }
    
}

void compute_center_mass(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid) {

    for(size_t cell_key = 0; cell_key < grid.size(); cell_key++) {
        
        std::vector<size_t> to_remove;
        
        grid_cell_t &cell = grid[cell_key];
        cell.center_mass.mass = 0;
        cell.center_mass.coordinates = {0, 0};

        for(size_t i = 0; i < cell.particles.size(); i++) {
            particle_t &p = cell.particles[i];
            if(p.m == 0) {
                to_remove.push_back(i);
                continue;
            }

            cell.center_mass.mass += p.m;
            cell.center_mass.coordinates.x += p.x * p.m;
            cell.center_mass.coordinates.y += p.y * p.m;

        }

        if (cell.center_mass.mass > 0)
        {
            double inv_mass = 1.0 / cell.center_mass.mass;
            cell.center_mass.coordinates.x *= inv_mass;
            cell.center_mass.coordinates.y *= inv_mass;
        }
        std::sort(to_remove.begin(), to_remove.end(), std::greater<size_t>());
        for(size_t i = 0; i < to_remove.size(); i++) {
            cell.particles.erase(cell.particles.begin() + to_remove[i]);
        }
        to_remove.clear();
        
    }
}

std::vector<pair_t> compute_forces(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid)
{
    std::vector<pair_t> forces(n_part, {0, 0});
    double s = side / ncside;

    // Compute forces between particles within the same cell
    for (size_t i = 0; i < grid.size(); i++)
    {
        grid_cell_t &cell = grid[i];
        for (size_t j = 0; j < cell.particles.size(); j++)
        {
            particle_t &p1 = cell.particles[j];
            if (p1.m == 0)
                continue;

            // forces between particles and the center of mass of the neighbor cells
            long double x = p1.x;
            double y = p1.y;

            int cell_x = static_cast<int>(x / s);
            int cell_y = static_cast<int>(y / s);

            for (int cx = -1; cx <= 1; cx++)
            {
                for (int cy = -1; cy <= 1; cy++)
                {
                    if (cx == 0 && cy == 0)
                        continue;

                    int cell_x_2 = cell_x + cx;
                    int wrapped_x = (cell_x_2 + ncside) % ncside;

                    int cell_y_2 = cell_y + cy;
                    int wrapped_y = (cell_y_2 + ncside) % ncside;

                    long cell_key = wrapped_x + wrapped_y * ncside;

                    grid_cell_t &cell = grid[cell_key];

                    bool is_wrapped_x = (cell_x_2 < 0 || cell_x_2 >= ncside);
                    bool is_wrapped_y = (cell_y_2 < 0 || cell_y_2 >= ncside);
                    pair_t force = particle_center_mass_force(cell.center_mass, p1, side, is_wrapped_x, is_wrapped_y);
                    forces[p1.id].x += force.x;
                    forces[p1.id].y += force.y;
                }
            }

            // forces between same cell particles
            for (size_t k = j + 1; k < cell.particles.size(); k++)
            {
                particle_t &p2 = cell.particles[k];
                if (p2.m == 0)
                    continue;


                pair_t force = particles_pair_force(p2, p1);
                forces[p1.id].x += force.x;
                forces[p1.id].y += force.y;
                forces[p2.id].x -= force.x;
                forces[p2.id].y -= force.y;
            }
        }
    }

    return forces;
}

void update_particles(std::vector<pair_t> &forces, std::vector<particle_t> &par, double side, long ncside, grid_array_t &grid)
{
    double dt2 = 0.5 * DELTAT * DELTAT;
    double s = side / ncside;

    // map for <cell_key, particles_to_add>
    std::unordered_map<size_t , std::vector<particle_t>> cell_particles;

    for(size_t cell_key = 0; cell_key < grid.size(); cell_key++) {
        grid_cell_t &cell = grid[cell_key];

        std::vector<size_t> to_remove;

        for(size_t i = 0; i < cell.particles.size(); i++) {
            particle_t &p = cell.particles[i];

            long long index = p.id;

            pair_t acceleration = acceleration_from_force(forces[index], p.m);

            // std::cout << "[BEFORE] Particle " << p.id << " x=" << p.x << " y=" << p.y << " vx=" << p.vx << " vy=" << p.vy << std::endl;

            p.x += p.vx * DELTAT + dt2 * acceleration.x;
            p.y += p.vy * DELTAT + dt2 * acceleration.y;
            p.vx += acceleration.x * DELTAT;
            p.vy += acceleration.y * DELTAT;

            if (p.x < 0)
                p.x += side;
            else if (p.x >= side)
                p.x -= side;

            if (p.y < 0)
                p.y += side;
            else if (p.y >= side)
                p.y -= side;

            int new_cell_key = static_cast<int>(p.x / s) + static_cast<int>(p.y / s) * ncside;

            if((int)cell_key != new_cell_key) {
                to_remove.push_back(i);
                cell_particles[new_cell_key].push_back(p);
            }

        }

        std::sort(to_remove.begin(), to_remove.end(), std::greater<size_t>());            
        for(size_t i = 0; i < to_remove.size(); i++) {
            cell.particles.erase(cell.particles.begin() + to_remove[i]);
        }
        to_remove.clear(); 
        
    }

    for(auto &pair : cell_particles) {
        grid[pair.first].particles.insert(grid[pair.first].particles.end(), pair.second.begin(), pair.second.end());

    }

}

long long check_collisions(double side, long ncside, long long n_part, std::vector<particle_t> &par, grid_array_t &grid)
{
    long long count = 0;


    for (grid_cell_t &cell : grid)
    {
        // std::cout << "Cell " << cell_index << " has " << cell.particles.size() << " particles" << std::endl;
 
        for (size_t i = 0; i < cell.particles.size(); i++)
        {
            // std::cout << "Particle " << cell.particles[i].id << std::endl;
            particle_t &p1 = cell.particles[i];

            for (size_t j = i + 1; j < cell.particles.size(); j++)
            {
                particle_t &p2 = cell.particles[j];

                double dx = p1.x - p2.x;
                double dy = p1.y - p2.y;
                double distance2 = dx * dx + dy * dy;

                if (distance2 < EPSILON2)
                {
                    if (p1.m > 0 && p2.m > 0)
                    {
                        count++;
                    }
                    p1.m = p2.m = 0;
                }
            }
        }
    }

    return count;
}

// Force Calculation Functions
pair_t particles_pair_force(const particle_t &sourcePart, const particle_t &targetPart)
{
    double dx = sourcePart.x - targetPart.x;
    double dy = sourcePart.y - targetPart.y;
    double dist2 = dx * dx + dy * dy;
    double inv_dist = 1.0 / std::sqrt(dist2);
    double force = (G * sourcePart.m * targetPart.m) * inv_dist * inv_dist;

    double fx = force * (dx / std::sqrt(dist2));
    double fy = force * (dy / std::sqrt(dist2));

    return {fx, fy};
}

pair_t particle_center_mass_force(const center_mass_t &centerMass, const particle_t &targetPart, double side, bool is_wrapped_x, bool is_wrapped_y)
{
    double dx = centerMass.coordinates.x - targetPart.x;
    double dy = centerMass.coordinates.y - targetPart.y;

    if (is_wrapped_x)
        dx -= std::copysign(side, dx);
    if (is_wrapped_y)
        dy -= std::copysign(side, dy);

    double dist2 = dx * dx + dy * dy;
    double force = (G * targetPart.m * centerMass.mass) / dist2;

    double fx = force * (dx / std::sqrt(dist2));
    double fy = force * (dy / std::sqrt(dist2));

    return {fx, fy};
}

// Physics Calculation Functions
pair_t acceleration_from_force(const pair_t &force, double mass)
{
    return {force.x / mass, force.y / mass};
}

void print_result(const particle_t &par, long long collisions)
{
    printf("%.3f %.3f\n%lld\n", par.x, par.y, collisions);
}