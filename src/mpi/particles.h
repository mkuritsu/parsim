#ifndef __PARTICLES_H__
#define __PARTICLES_H__

#include <mpi.h>
#include <omp.h>

typedef struct
{
    double x;
    double y;
    double vx;
    double vy;
    double fx;
    double fy;
    double m;
    long long cell_index;
    long long id;
} particle_t;

typedef struct
{
    long long size;
    long long capacity;
    particle_t* data;
    omp_lock_t lock;
} particle_list_t;

typedef struct
{
    double x;
    double y;
    double m;
    particle_list_t* particles;
} cell_t;

void particle_list_init_default(particle_list_t* list);

void particle_list_add(particle_list_t* list, particle_t* particle);

particle_t particle_list_get(particle_list_t* list, long long index);

void particle_list_remove(particle_list_t* list, particle_t* particle);

void particle_list_clear(particle_list_t* list);

void particle_list_free(particle_list_t* list);

cell_t** init_cells(long long ncside, long long block_size);

void free_cells(long long ncside, long long block_size, cell_t** cells);

void cell_mpi_type_create(MPI_Datatype* out_type);

void init_particles(long seed, double side, long ncside, long long n_part, cell_t** cells, int rank, int nprocs);

void particle_mpi_type_create(MPI_Datatype* out_type);

#endif
