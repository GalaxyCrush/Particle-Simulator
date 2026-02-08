#ifndef _UTILS_H
#define _UTILS_H

#include <mpi.h>
#include <iostream>
#include <vector>
#include <cstring>
#include "parsim-mpi.h"

void send_grid_cells(const grid_array_t& grid, int start_index, int num_elements, int destination, int tag, MPI_Comm comm, MPI_Request &request, MPI_Datatype mpi_center_mass_t);
void receive_grid_cells(grid_array_t& grid, int start_index, int num_elements, int source, int tag, MPI_Comm comm, MPI_Request &request, MPI_Datatype mpi_center_mass_t);

#endif