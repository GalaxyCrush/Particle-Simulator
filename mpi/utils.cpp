#include "utils.h"

void send_grid_cells(const grid_array_t& grid, int start_index, int num_elements, int destination, int tag, MPI_Comm comm, MPI_Request &request, MPI_Datatype mpi_center_mass_t) {
    std::vector<center_mass_t> send_buffer(num_elements);
    for(long i = 0; i < num_elements; i++) {
        send_buffer[i] = grid[i + start_index].center_mass;
    }
    MPI_Isend(send_buffer.data(), num_elements, mpi_center_mass_t, destination, tag, comm, &request);
}

void receive_grid_cells(grid_array_t& grid, int start_index, int num_elements, int source, int tag, MPI_Comm comm, MPI_Request &request, MPI_Datatype mpi_center_mass_t) {
    std::vector<center_mass_t> recv_buffer(num_elements);
    MPI_Irecv(recv_buffer.data(), num_elements, mpi_center_mass_t, source, tag, comm, &request);
    MPI_Wait(&request, MPI_STATUS_IGNORE);
    for(long i = 0; i < num_elements; i++) {
        grid[i + start_index].id = i + start_index;
        grid[i + start_index].center_mass = recv_buffer[i];
    }
}