#define _USE_MATH_DEFINES
#include "init_particles.h"
#include "utils.h"
#include "globals.h"

unsigned int seed;
void init_r4uni(int input_seed)
{
    seed = input_seed + 987654321;
}
double rnd_uniform01()
{
    int seed_in = seed;
    seed ^= (seed << 13);
    seed ^= (seed >> 17);
    seed ^= (seed << 5);
    return 0.5 + 0.2328306e-09 * (seed_in + (int)seed);
}
double rnd_normal01()
{
    double u1, u2, z, result;
    do
    {
        u1 = rnd_uniform01();
        u2 = rnd_uniform01();
        z = sqrt(-2 * log(u1)) * cos(2 * M_PI * u2);
        result = 0.5 + 0.15 * z; // Shift mean to 0.5 and scale
    } while (result < 0 || result >= 1);
    return result;
}

void init_particles(long seed, double side, long ncside, long long n_part, std::vector<particle_t> &par)
{
    double (*rnd01)() = rnd_uniform01;
    long long i;

    if (seed < 0)
    {
        rnd01 = rnd_normal01;
        seed = -seed;
    }

    init_r4uni(seed);

    double s = side / ncside;
    for (i = 0; i < n_part; i++)
    {
        particle_t p;
        p.id = i;
        p.x = rnd01() * side;
        p.y = rnd01() * side;
        p.vx = (rnd01() - 0.5) * side / ncside / 5.0;
        p.vy = (rnd01() - 0.5) * side / ncside / 5.0;
        p.m = rnd01() * 0.01 * (ncside * ncside) / n_part / G * EPSILON2;

        long cell_x = static_cast<long>(p.x / s);
        long cell_y = static_cast<long>(p.y / s);
        long cell_key = cell_x + cell_y * ncside;
        if(cell_key < cell_start_index || cell_key > cell_end_index) {
            continue;
        }

        par.push_back(p);
        
    }

}
