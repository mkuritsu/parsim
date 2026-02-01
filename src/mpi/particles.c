#include "particles.h"

#include "defines.h"

#include <assert.h>
#include <math.h>
#include <stdlib.h>

static const long long DEFAULT_INITIAL_CAPACITY = 10;

static unsigned int seed;

void particle_list_init_default(particle_list_t* list)
{
    assert(list != NULL);
    list->size = 0;
    list->capacity = DEFAULT_INITIAL_CAPACITY;
    list->data = (particle_t*)calloc(list->capacity, sizeof(particle_t));
    omp_init_lock(&list->lock);
    assert(list->data != NULL);
}

void particle_list_add(particle_list_t* list, particle_t* particle)
{
    assert(list != NULL);
    assert(particle != NULL);
    omp_set_lock(&list->lock);
    if (list->size == list->capacity)
    {
        list->capacity *= 2;
        list->data = (particle_t*)realloc(list->data, list->capacity * sizeof(particle_t));
        assert(list->data != NULL);
    }
    particle->cell_index = list->size;
    list->data[list->size++] = *particle;
    omp_unset_lock(&list->lock);
}

particle_t particle_list_get(particle_list_t* list, long long index)
{
    omp_set_lock(&list->lock);
    particle_t p = list->data[index];
    omp_unset_lock(&list->lock);
    return p;
}

void particle_list_remove(particle_list_t* list, particle_t* particle)
{
    assert(list != NULL);
    assert(particle != NULL);
    omp_set_lock(&list->lock);
    long long index = particle->cell_index;
    assert(index < list->size);
    list->data[index] = list->data[list->size - 1];
    list->data[index].cell_index = index;
    list->size--;
    if (list->size < list->capacity / 2)
    {
        list->capacity = list->capacity / 2;
        list->data = realloc(list->data, list->capacity * sizeof(particle_t));
    }
    omp_unset_lock(&list->lock);
}

void particle_list_clear(particle_list_t* list)
{
    list->size = 0;
    list->capacity = DEFAULT_INITIAL_CAPACITY;
    list->data = realloc(list->data, DEFAULT_INITIAL_CAPACITY * sizeof(particle_t));
    assert(list->data != NULL);
}

void particle_list_free(particle_list_t* list)
{
    assert(list != NULL);
    omp_destroy_lock(&list->lock);
    free(list->data);
}

cell_t** init_cells(long long ncside, long long block_size)
{
    cell_t** cells = calloc(block_size + 2, sizeof(cell_t*));
    for (long long i = 0; i < block_size + 2; i++)
    {
        cells[i] = calloc(ncside, sizeof(cell_t));
        if (i > 0 && i < block_size + 1)
        {
            for (long long j = 0; j < ncside; j++)
            {
                cells[i][j].particles = (particle_list_t*)malloc(sizeof(particle_list_t));
                particle_list_init_default(cells[i][j].particles);
            }
        }
    }
    return cells;
}

void free_cells(long long ncside, long long block_size, cell_t** cells)
{
    for (long long y = 0; y < block_size + 2; y++)
    {
        for (long long x = 0; x < ncside; x++)
        {
            if (y > 0 && y < block_size + 1)
            {
                particle_list_free(cells[y][x].particles);
                free(cells[y][x].particles);
            }
        }
        free(cells[y]);
    }
    free(cells);
}

void cell_mpi_type_create(MPI_Datatype* out_type)
{
    int lengths[] = {1, 1, 1, 1};
    MPI_Aint offsets[] = {offsetof(cell_t, x), offsetof(cell_t, y), offsetof(cell_t, m), offsetof(cell_t, particles)};
    MPI_Datatype types[] = {MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE, MPI_LONG_LONG};
    MPI_Type_create_struct(4, lengths, offsets, types, out_type);
    MPI_Type_commit(out_type);
}

static void init_r4uni(int input_seed)
{
    seed = input_seed + 987654321;
}

static double rnd_uniform01()
{
    int seed_in = seed;
    seed ^= (seed << 13);
    seed ^= (seed >> 17);
    seed ^= (seed << 5);
    return 0.5 + 0.2328306e-09 * (seed_in + (int)seed);
}

static double rnd_normal01()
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

void init_particles(long seed, double side, long ncside, long long n_part, cell_t** cells, int rank, int nprocs)
{
    double (*rnd01)() = rnd_uniform01;

    if (seed < 0)
    {
        rnd01 = rnd_normal01;
        seed = -seed;
    }
    init_r4uni(seed);

    double cell_size = side / ncside;
    for (long long i = 0; i < n_part; i++)
    {
        particle_t p = {0};
        p.x = rnd01() * side;
        p.y = rnd01() * side;
        p.vx = (rnd01() - 0.5) * side / ncside / 5.0;
        p.vy = (rnd01() - 0.5) * side / ncside / 5.0;
        p.m = rnd01() * 0.01 * (ncside * ncside) / n_part / G * EPSILON2;
        p.id = i;
        long long cy = p.y / cell_size;
        long long cx = p.x / cell_size;
        if (BLOCK_OWNER(cy, nprocs, ncside) == rank)
        {
            long long local_cy = cy - BLOCK_LOW(rank, nprocs, ncside) + 1;
            particle_list_t* list = cells[local_cy][cx].particles;
            particle_list_add(list, &p);
        }
    }
}

void particle_mpi_type_create(MPI_Datatype* out_type)
{
    int lengths[] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    MPI_Aint offsets[] = {offsetof(particle_t, x),  offsetof(particle_t, y),          offsetof(particle_t, vx),
                          offsetof(particle_t, vy), offsetof(particle_t, fx),         offsetof(particle_t, fy),
                          offsetof(particle_t, m),  offsetof(particle_t, cell_index), offsetof(particle_t, id)};
    MPI_Datatype types[] = {MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE,    MPI_DOUBLE,   MPI_DOUBLE,
                            MPI_DOUBLE, MPI_DOUBLE, MPI_LONG_LONG, MPI_LONG_LONG};
    MPI_Type_create_struct(9, lengths, offsets, types, out_type);
    MPI_Type_commit(out_type);
}
