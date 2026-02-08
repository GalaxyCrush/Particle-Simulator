#include "parsim-mpi.h"
#include <iostream>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cmath>
#include <string>
#include <iomanip>
#include <fstream>
#include <omp.h>
#include <utility>
#include <set>
#include "globals.h"
#include <mpi.h>
#include "utils.h"
#include <cassert>

// id for the process and the total amount of processes
int id, P;

 //start row and end row for each process
long long cell_start_index, cell_end_index;

long long grid_rows, grid_cols;

int prev_proc, next_proc;

MPI_Datatype mpi_pair_t, mpi_center_mass_t, mpi_particle_t;

MPI_Request send_request1, send_request2, recv_request1, recv_request2;

bool haveZero = false;
particle_t p0;

int main(int argc, char *argv[])
{

    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &provided);
    if (provided < MPI_THREAD_MULTIPLE) {
        std::cerr << "Error: MPI_THREAD_MULTIPLED not supported." << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
        
    MPI_Comm_rank(MPI_COMM_WORLD, &id); // Get the rank of the process aka the id
    MPI_Comm_size(MPI_COMM_WORLD, &P);  // Get the number of processes

    double exec_time;
    long seed = std::stol(argv[1]);
    double side = std::stod(argv[2]);
    long ncside = std::stol(argv[3]);
    long long n_part = std::stoll(argv[4]);
    long long n_timesteps = std::stoll(argv[5]);
    
    int rows_per_proc = ncside / P;
    int extra_rows = ncside % P;
    cell_start_index = CELL_START_INDEX(id, rows_per_proc, extra_rows, ncside);
    cell_end_index = CELL_END_INDEX(cell_start_index, rows_per_proc, id, extra_rows, ncside);
    
    std::vector<particle_t> par;
    init_particles(seed, side, ncside, n_part, par);
    exec_time = - omp_get_wtime();
    
    create_mpi_datatypes();
    prev_proc = (id - 1 + P) % P;
    next_proc = (id + 1) % P;

    for(size_t i = 0; i < par.size(); i++) {
        if(par[i].id == 0) {
            p0 = par[i];
            haveZero = true;
        }
    }

    long long collisions = 0;
    simulation(side, ncside, n_part, n_timesteps, par, collisions);
    exec_time += omp_get_wtime();

    if(id == 0)
    {
        std::cerr << std::fixed << std::setprecision(1) << exec_time << "s" << std::endl;
        print_result(p0, collisions);
    }

    MPI_Type_free(&mpi_pair_t);
    MPI_Type_free(&mpi_center_mass_t);
    MPI_Type_free(&mpi_particle_t);
    MPI_Finalize();

}


void simulation(double side, long ncside, long long n_part, long long n_timesteps, std::vector<particle_t> &par, long long &collisions)
{
    double s = side / ncside;
    double dt2 = 0.5 * DELTAT * DELTAT;
    
    long grid_size = (cell_end_index - cell_start_index + 1) + (ncside * 2);
    grid_rows = grid_size / ncside;
    grid_cols = ncside;
    grid_array_t grid(grid_size, grid_cell_t());    
    std::unordered_map<size_t , std::vector<particle_t>> cell_particles;

    std::vector<particle_t> particles_to_send_prev;
    std::vector<particle_t> particles_to_send_next;
    std::vector<MPI_Request> send_requests_amount(2, MPI_REQUEST_NULL);
    std::vector<MPI_Request> recv_requests_amount(2, MPI_REQUEST_NULL);
    std::vector<MPI_Request> send_requests(2, MPI_REQUEST_NULL);
    std::vector<MPI_Request> recv_requests(2, MPI_REQUEST_NULL);
    std::vector<long long> recv_particle_amounts(2, 0);
    std::vector<std::vector<particle_t>> recv_particles(2);

    std::vector<center_mass_t> send_buffer_prev(ncside);
    std::vector<center_mass_t> send_buffer_next(ncside);
    long long particle_amount_prev;
    long long particle_amount_next;

    long long step;
    #pragma omp parallel private(step)
    {
        std::vector<pair_t> forces;
        for (step = 0; step < n_timesteps; step++)
        {

            #pragma omp single
            {
                // std::cout << "Step " << step << std::endl;
                // MPI_Barrier(MPI_COMM_WORLD);
                recv_particle_amounts = {0, 0};
                recv_particles[0].clear();
                recv_particles[1].clear();
            }

            // COMPUTE CENTER MASS AND DISTRIBUTION OF PARTICLES
            {
                if(step == 0) {

                    #pragma omp for schedule(static)
                    for(particle_t &p : par) {
        
                        long cell_x = static_cast<long>(p.x / s);
                        long cell_y = static_cast<long>(p.y / s);
                        long cell_key = cell_x + cell_y * ncside;
                        long local_cell_key = cell_key - cell_start_index + ncside;

                        #pragma omp critical
                        {
                            grid_cell_t &cell = grid[local_cell_key];
                            cell.center_mass.mass += p.m;
                            cell.center_mass.coordinates.x += p.x * p.m;
                            cell.center_mass.coordinates.y += p.y * p.m;
                            cell.particles.push_back(p);
                        }
                            
                    }

                    par.clear();

                    #pragma omp for schedule(static)
                    for(size_t i = 0; i < grid.size(); i++) {
                        grid_cell_t &cell = grid[i];
                        if(cell.center_mass.mass > 0) {
                            double inv_mass = 1.0 / cell.center_mass.mass;
                            cell.center_mass.coordinates.x *= inv_mass;
                            cell.center_mass.coordinates.y *= inv_mass;
                        }
                    }
                } else {

                    #pragma omp for schedule(dynamic)
                    for(size_t cell_key = ncside; cell_key < grid.size() - ncside; cell_key++) {
                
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

                #pragma omp single
                {

                    if(step != 0) {
                        MPI_Wait(&send_request1, MPI_STATUS_IGNORE);
                        MPI_Wait(&send_request2, MPI_STATUS_IGNORE);
                    }

                    for(long i = 0; i < ncside; i++) {
                        send_buffer_prev[i] = grid[i + ncside].center_mass;
                    }
                    MPI_Isend(send_buffer_prev.data(), ncside, mpi_center_mass_t, prev_proc, 0, MPI_COMM_WORLD, &send_request1);

                    for(long i = 0; i < ncside; i++) {
                        send_buffer_next[i] = grid[i + (grid.size() - 2 * ncside)].center_mass;
                    }
                    MPI_Isend(send_buffer_next.data(), ncside, mpi_center_mass_t, next_proc, 1, MPI_COMM_WORLD, &send_request2);

                    receive_grid_cells(grid, grid.size() - ncside, ncside, next_proc, TAG_SEND_PREVIOUS, MPI_COMM_WORLD, recv_request1, mpi_center_mass_t);
                    
                    receive_grid_cells(grid, 0, ncside, prev_proc, TAG_SEND_NEXT, MPI_COMM_WORLD, recv_request2, mpi_center_mass_t);
                    
                    cell_particles.clear();
                }               

            }
            
            // COMPUTE FORCES
            {
                
                #pragma omp for schedule(dynamic)
                for (size_t i = ncside; i < grid.size() - ncside; i++)
                {
                    std::vector<size_t> to_remove;
                    grid_cell_t &cell = grid[i];
                    forces.resize(cell.particles.size(), {0, 0});
                    for (size_t j = 0; j < cell.particles.size(); j++)
                    {                        
                        particle_t &p1 = cell.particles[j];

                        long cell_x = i % grid_cols;
                        long cell_y = i / grid_cols;

                        long global_cell_x = static_cast<long>(p1.x / s);
                        long global_cell_y = static_cast<long>(p1.y / s);
                        long old_cell_key = global_cell_x + global_cell_y * ncside;

                        for (int cx = -1; cx <= 1; cx++)
                        {
                            for (int cy = -1; cy <= 1; cy++)
                            {
                                if (cx == 0 && cy == 0) continue;

                                long cell_x_2 = cell_x + cx;
                                long wrapped_x = (cell_x_2 + grid_cols) % grid_cols;
                                long cell_y_2 = cell_y + cy;
                                long wrapped_y = (cell_y_2 + grid_rows) % grid_rows;
                                long cell_key = wrapped_x + wrapped_y * grid_cols;
                                grid_cell_t &cell = grid[cell_key];

                                if(cell.center_mass.mass == 0) continue;
                                bool is_wrapped_x = (cell_x_2 < 0 || cell_x_2 >= grid_cols);
                                bool is_wrapped_y = false;
                                if(cell_y_2 == 0) {
                                    is_wrapped_y = (id <= prev_proc);
                                } else if(cell_y_2 == grid_rows - 1) {
                                    is_wrapped_y = (id >= next_proc);
                                }

                                pair_t force = particle_center_mass_force(cell.center_mass, p1, side, is_wrapped_x, is_wrapped_y);
                                forces[j].x += force.x;
                                forces[j].y += force.y;
                            }
                        }

                        // forces between same cell particles
                        for (size_t k = j + 1; k < cell.particles.size(); k++)
                        {
                            particle_t &p2 = cell.particles[k];
                            pair_t force = particles_pair_force(p2, p1);
                            forces[j].x += force.x;
                            forces[j].y += force.y;
                            forces[k].x -= force.x;
                            forces[k].y -= force.y;
                        }

                        // we have everything we need to update particle
                        pair_t acceleration = acceleration_from_force(forces[j], p1.m);
                        p1.x += p1.vx * DELTAT + dt2 * acceleration.x;
                        p1.y += p1.vy * DELTAT + dt2 * acceleration.y;
                        p1.vx += acceleration.x * DELTAT;
                        p1.vy += acceleration.y * DELTAT;

                        if (p1.x < 0)
                            p1.x += side;
                        else if (p1.x >= side)
                            p1.x -= side;

                        bool is_wrapped_y = false;
                        if (p1.y < 0) {
                            p1.y += side;
                            is_wrapped_y = true;
                        } else if (p1.y >= side) {
                            p1.y -= side;
                            is_wrapped_y = true;
                        }

                        if(p1.id == 0) {
                            p0 = p1;
                            haveZero = true;
                        }

                        // global new cell
                        long new_cell_key = static_cast<long>(p1.x / s) + static_cast<long>(p1.y / s) * ncside;
                    
                        // doesnt stay in same cell
                        if(old_cell_key != new_cell_key) {
                            // we want to remove from this cell
                            to_remove.push_back(j);

                            // check to see if we send to previous
                            if(new_cell_key < cell_start_index) {
                                if(is_wrapped_y) {
                                    #pragma omp critical
                                    {
                                        particles_to_send_next.push_back(p1);
                                    }
                                } else {
                                    #pragma omp critical
                                    {
                                        particles_to_send_prev.push_back(p1);
                                    }
                                }
                                if(p1.id == 0) {
                                    haveZero = false;
                                }
                            // check to see if goes to next
                            } else if (new_cell_key > cell_end_index) {
                                if(is_wrapped_y) {
                                    #pragma omp critical
                                    {
                                        particles_to_send_prev.push_back(p1);
                                    }
                                } else {
                                    #pragma omp critical
                                    {
                                        particles_to_send_next.push_back(p1);
                                    }
                                }
                                if(p1.id == 0) {
                                    haveZero = false;
                                }
                            } else {
                                // local new cell key for particle that moved
                                long local_new_cell_key = new_cell_key - cell_start_index + ncside;
                                #pragma omp critical
                                {
                                    cell_particles[local_new_cell_key].push_back(p1);
                                }
                                if(p1.id == 0) {
                                    p0 = p1;
                                    haveZero = true;
                                }
                            }
                        }                      
                    }

                    forces.clear();

                    // remove particles that moved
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

                    if(step != 0) {
                        MPI_Wait(&send_requests_amount[0], MPI_STATUS_IGNORE);
                        MPI_Wait(&send_requests_amount[1], MPI_STATUS_IGNORE);

                        if (particle_amount_prev > 0) {
                            MPI_Wait(&send_requests[0], MPI_STATUS_IGNORE);
                        }
                        if (particle_amount_next > 0) {
                            MPI_Wait(&send_requests[1], MPI_STATUS_IGNORE);
                        }
                    }

                    particle_amount_prev = particles_to_send_prev.size();
                    particle_amount_next = particles_to_send_next.size();
                    
                    MPI_Isend(&particle_amount_prev, 1, MPI_LONG_LONG, prev_proc, 2, MPI_COMM_WORLD, &send_requests_amount[0]);
                    MPI_Isend(&particle_amount_next, 1, MPI_LONG_LONG, next_proc, 3, MPI_COMM_WORLD, &send_requests_amount[1]);
                    if (particle_amount_prev > 0) {
                        MPI_Isend(particles_to_send_prev.data(), particle_amount_prev, mpi_particle_t, prev_proc, 4, MPI_COMM_WORLD, &send_requests[0]);
                    }
                    if (particle_amount_next > 0) {
                        MPI_Isend(particles_to_send_next.data(), particle_amount_next, mpi_particle_t, next_proc, 5, MPI_COMM_WORLD, &send_requests[1]);
                    }

                    MPI_Irecv(&recv_particle_amounts[0], 1, MPI_LONG_LONG, prev_proc, 3, MPI_COMM_WORLD, &recv_requests_amount[0]);
                    MPI_Irecv(&recv_particle_amounts[1], 1, MPI_LONG_LONG, next_proc, 2, MPI_COMM_WORLD, &recv_requests_amount[1]);

                    MPI_Wait(&recv_requests_amount[0], MPI_STATUS_IGNORE);
                    MPI_Wait(&recv_requests_amount[1], MPI_STATUS_IGNORE);

                    if(recv_particle_amounts[0] > 0) {
                        recv_particles[0].resize(recv_particle_amounts[0]);
                        MPI_Irecv(recv_particles[0].data(), recv_particle_amounts[0], mpi_particle_t, prev_proc, 5, MPI_COMM_WORLD, &recv_requests[0]);
                    }
                    if (recv_particle_amounts[1] > 0) {
                        recv_particles[1].resize(recv_particle_amounts[1]);
                        MPI_Irecv(recv_particles[1].data(), recv_particle_amounts[1], mpi_particle_t, next_proc, 4, MPI_COMM_WORLD, &recv_requests[1]);
                    }

                    if (recv_particle_amounts[0] > 0) {
                        MPI_Wait(&recv_requests[0], MPI_STATUS_IGNORE);
                    }
                    if (recv_particle_amounts[1] > 0) {
                        MPI_Wait(&recv_requests[1], MPI_STATUS_IGNORE);
                    }

                    for(size_t i = 0; i < recv_particles.size(); i++) {
                        for(size_t j = 0; j < recv_particles[i].size(); j++) {

                            particle_t &p = recv_particles[i][j];

                            long cell_x = static_cast<long>(p.x / s);
                            long cell_y = static_cast<long>(p.y / s);
                            long true_cell_key = cell_x + cell_y * ncside;

                            // local cell key
                            long cell_key = true_cell_key - cell_start_index + ncside;
                            grid[cell_key].particles.push_back(p);                        
                        }
                    }

                    particles_to_send_prev.clear();
                    particles_to_send_next.clear();

                }

            }

            // std::cout << "7" << std::endl;

            // CHECK COLLISIONS
            {
                #pragma omp for reduction(+:collisions) schedule(dynamic)
                for (size_t cell_index = ncside; cell_index < grid.size() - ncside; cell_index++)
                {
                    grid_cell_t &cell = grid[cell_index];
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

    long long total_collisions = 0;
    std::vector<long long> collisions_per_process(P, 0);
    MPI_Gather(&collisions, 1, MPI_LONG_LONG, collisions_per_process.data(), 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
    if (id == 0)
    {
        for (int i = 0; i < P; i++)
        {
            total_collisions += collisions_per_process[i];
        }
    }
    collisions = total_collisions;

    // process id tem p0
    if(haveZero) {
        // se o processo id=0 tem p0 n precisamos mandar
        if(id != 0) {
            // mandar ao p0
            MPI_Send(&p0, 1, mpi_particle_t, 0, 6, MPI_COMM_WORLD);
        }
    } else {
        if(id == 0) {
            // process 0 nao tem p0
            MPI_Recv(&p0, 1, mpi_particle_t, MPI_ANY_SOURCE, 6, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }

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

    // std::cout << "  mag " << force << " fx " << fx << " fy " << fy << std::endl;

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

    // mag: 6.050607 fx: 1.719887 fy: 5.801020
    // std::cout << "  mag " << force << " fx " << fx << " fy " << fy << std::endl;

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

void create_mpi_datatypes()
{
    // Create MPI datatype for pair_t
    MPI_Type_contiguous(2, MPI_DOUBLE, &mpi_pair_t);
    MPI_Type_commit(&mpi_pair_t);

    // Create MPI datatype for center_mass_t
    int center_mass_block_lengths[2] = {1, 1};
    MPI_Aint center_mass_displacements[2];
    MPI_Datatype center_mass_types[2] = {MPI_DOUBLE, mpi_pair_t};

    MPI_Get_address(&((center_mass_t*)0)->mass, &center_mass_displacements[0]);
    MPI_Get_address(&((center_mass_t*)0)->coordinates, &center_mass_displacements[1]);

    center_mass_displacements[1] -= center_mass_displacements[0];
    center_mass_displacements[0] = 0;

    MPI_Type_create_struct(2, center_mass_block_lengths, center_mass_displacements, center_mass_types, &mpi_center_mass_t);
    MPI_Type_commit(&mpi_center_mass_t);

    // Create MPI datatype for particle_t
    int particle_block_lengths[6] = {1, 1, 1, 1, 1, 1};
    MPI_Aint particle_displacements[6];
    MPI_Datatype particle_types[6] = {MPI_LONG_LONG, MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE};

    MPI_Get_address(&((particle_t*)0)->id, &particle_displacements[0]);
    MPI_Get_address(&((particle_t*)0)->x, &particle_displacements[1]);
    MPI_Get_address(&((particle_t*)0)->y, &particle_displacements[2]);
    MPI_Get_address(&((particle_t*)0)->vx, &particle_displacements[3]);
    MPI_Get_address(&((particle_t*)0)->vy, &particle_displacements[4]);
    MPI_Get_address(&((particle_t*)0)->m, &particle_displacements[5]);

    particle_displacements[1] -= particle_displacements[0];
    particle_displacements[2] -= particle_displacements[0];
    particle_displacements[3] -= particle_displacements[0];
    particle_displacements[4] -= particle_displacements[0];
    particle_displacements[5] -= particle_displacements[0];
    particle_displacements[0] = 0;

    MPI_Type_create_struct(6, particle_block_lengths, particle_displacements, particle_types, &mpi_particle_t);
    MPI_Type_commit(&mpi_particle_t);
}

void print_grid_info(const grid_array_t &grid, long ncside, int id, int step)
{
    std::ofstream file;
    file.open("grid_info_" + std::to_string(id) + "_s=" + std::to_string(step) + ".txt");
    for (size_t i = 0; i < grid.size(); i++)
    {
        if (i % ncside == 0)
        {
            file << std::endl;
        }
        file << "Cell " << i << " x= " << grid[i].center_mass.coordinates.x << " y= " << grid[i].center_mass.coordinates.y << " mass= " << grid[i].center_mass.mass << std::endl;
        file << "   Particles: [";
        for (size_t j = 0; j < grid[i].particles.size(); j++)
        {
            if (j != 0)
            {
                file << ", ";
            }
            file << grid[i].particles[j].id;
        }
        file << "]" << std::endl;
    }
    file.close();
}