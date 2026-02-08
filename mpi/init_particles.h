#ifndef _INIT_PARTICLES_H
#define _INIT_PARTICLES_H
#define G 6.67408e-11
#define EPSILON2 (0.005 * 0.005)
#define DELTAT 0.1
#include <stdbool.h>
#include <math.h>
#include <vector>

struct particle_t
{
    long long id;
    double x, y, vx, vy, m;
};

void init_r4uni(int input_seed);
double rnd_uniform01();
double rnd_normal01();
void init_particles(long seed, double side, long ncside, long long n_part, std::vector<particle_t> &par);

#endif // !_INIT_PARTICLES_H