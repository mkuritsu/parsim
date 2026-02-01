#define _USE_MATH_DEFINES
#include <assert.h>
#include <math.h>
#include <omp.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define G 6.67408e-11
#define EPSILON2 (0.005 * 0.005)
#define DELTAT 0.1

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
    particle_list_t particles;
} cell_t;

void particle_list_init(particle_list_t* list, long long initial_capacity)
{
    assert(list != NULL);
    assert(initial_capacity > 0);
    list->size = 0;
    list->capacity = initial_capacity;
    list->data = (particle_t*) calloc(list->capacity, sizeof(particle_t));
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
    omp_unset_lock(&list->lock);
}

particle_t particle_list_get(particle_list_t* list, long long index)
{
    omp_set_lock(&list->lock);
    particle_t p = list->data[index];
    omp_unset_lock(&list->lock);
    return p;
}

void particle_list_free(particle_list_t* list)
{
    assert(list != NULL);
    omp_destroy_lock(&list->lock);
    free(list->data);
}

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

void init_particles(long seed, double side, long ncside, long long n_part, particle_t* par)
{
    double (*rnd01)() = rnd_uniform01;
    long long i;

    if (seed < 0)
    {
        rnd01 = rnd_normal01;
        seed = -seed;
    }

    init_r4uni(seed);

    for (i = 0; i < n_part; i++)
    {
        par[i].x = rnd01() * side;
        par[i].y = rnd01() * side;
        par[i].vx = (rnd01() - 0.5) * side / ncside / 5.0;
        par[i].vy = (rnd01() - 0.5) * side / ncside / 5.0;
        par[i].m = rnd01() * 0.01 * (ncside * ncside) / n_part / G * EPSILON2;
        par[i].id = i;
    }
}

cell_t** init_cells(long long ncside)
{
    cell_t** cells = calloc(ncside, sizeof(cell_t*));
    for (long long i = 0; i < ncside; i++)
    {
        cells[i] = calloc(ncside, sizeof(cell_t));
        for (long long j = 0; j < ncside; j++)
        {
            particle_list_init(&cells[i][j].particles, 10);
        }
    }
    return cells;
}

void free_cells(long long ncside, cell_t** cells)
{
    for (long long y = 0; y < ncside; y++)
    {
        for (long long x = 0; x < ncside; x++)
        {
            particle_list_free(&cells[y][x].particles);
        }
        free(cells[y]);
    }
    free(cells);
}


void force_between_particle(particle_t* pi, particle_t* pj)
{
    double ma = pi->m;
    double mb = pj->m;
    double ux = pj->x - pi->x;
    double uy = pj->y - pi->y;
    double dist2 = pow(ux, 2) + pow(uy, 2);
    double f = G * ((ma * mb) / dist2);
    double dist = sqrt(dist2);
    double fx = f * (ux / dist);
    double fy = f * (uy / dist);
    pi->fx += fx;
    pi->fy += fy;
    pj->fx -= fx;
    pj->fy -= fy;
}

void force_from_neighbor(particle_t* pi, cell_t* cm, double cell_size, long long cx, long long cy, int k, int l,
                         long ncside)
{
    double offset_x = cm->x - cell_size * ((int64_t)(cm->x / cell_size));
    double offset_y = cm->y - cell_size * ((int64_t)(cm->y / cell_size));
    double x = (cx + k) * cell_size + offset_x;
    double y = (cy + l) * cell_size + offset_y;

    double ma = pi->m;
    double ux = x - pi->x;
    double uy = y - pi->y;
    double dist2 = pow(ux, 2) + pow(uy, 2);
    // F = G * (ma * mb) /dist^2
    double f = G * ((ma * cm->m) / dist2);
    double dist = sqrt(dist2);
    double fx = f * (ux / dist);
    double fy = f * (uy / dist);
    pi->fx += fx;
    pi->fy += fy;
}

void move_particle(double side, particle_t* p)
{
    double ax = p->fx / p->m;
    double ay = p->fy / p->m;
    // x = x0 + v0 * Dt + 0.5 * a * Dt^2
    p->x += p->vx * DELTAT + 0.5 * ax * pow(DELTAT, 2);
    p->y += p->vy * DELTAT + 0.5 * ay * pow(DELTAT, 2);
    if (p->x < 0)
    {
        p->x += side;
    }
    if (p->y < 0)
    {
        p->y += side;
    }
    p->x -= ((long long)(p->x / side)) * side;
    p->y -= ((long long)(p->y / side)) * side;
    // v = v0 + a * Dt
    p->vx += ax * DELTAT;
    p->vy += ay * DELTAT;
    p->fx = 0;
    p->fy = 0;
}


void step1(long long ncside, cell_t** cells)
{
    #pragma omp for collapse(2) schedule(dynamic)
    for (long long cy = 0; cy < ncside; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            cell->x = 0;
            cell->y = 0;
            cell->m = 0;
            for (long long i = cell->particles.size - 1; i >= 0; i--)
            {
                particle_t* p = &cell->particles.data[i];
                if (p->m == 0)
                {
                    particle_list_remove(&cell->particles, p);
                    continue;
                }
                cell->x += p->x * p->m;
                cell->y += p->y * p->m;
                cell->m += p->m;
            }
            if (cell->m != 0)
            {
                cell->x /= cell->m;
                cell->y /= cell->m;
            }
        }
    }  
}

void step2(double side, long long ncside, cell_t** cells, double cell_size)
{
    #pragma omp for collapse(2) schedule(dynamic)
    for (long long cy = 0; cy < ncside; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            for (long long i = 0; i < cell->particles.size; i++)
            {
                particle_t* pi = &cell->particles.data[i];
                for (long long j = i + 1; j < cell->particles.size; j++)
                {
                    particle_t* pj = &cell->particles.data[j];
                    force_between_particle(pi, pj);
                }
                for (int k = -1; k <= 1; k++)
                {
                    for (int l = -1; l <= 1; l++)
                    {
                        if (k == 0 && l == 0)
                        {
                            continue;
                        }
                        long long n_cx = (ncside + cx + k) % ncside;
                        long long n_cy = (ncside + cy + l) % ncside;
                        cell_t* new_cell = &cells[n_cy][n_cx];
                        force_from_neighbor(pi, new_cell, cell_size, cx, cy, k, l, ncside);
                    }
                }
                move_particle(side, pi);
            }
        }
    }
}

void step3(long long ncside, cell_t** cells, double cell_size)
{
    #pragma omp for collapse(2) schedule(dynamic)
    for (long long cy = 0; cy < ncside; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            for (long long i = cell->particles.size - 1; i >= 0; i--)
            {
                particle_t p = particle_list_get(&cell->particles, i);
                long long new_cy = p.y / cell_size;
                long long new_cx = p.x / cell_size;
                if (new_cy != cy || new_cx != cx)
                {
                    cell_t* new_cell = &cells[new_cy][new_cx];
                    particle_list_remove(&cell->particles, &p);
                    particle_list_add(&new_cell->particles, &p);
                }
            }
        }
    }
}

static long long s_collisions = 0;
static particle_t s_p0;

void step4(long long ncside, cell_t** cells)
{
    #pragma omp for collapse(2) schedule(dynamic) reduction(+:s_collisions)
    for (long long cy = 0; cy < ncside; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            for (long long i = 0; i < cell->particles.size; i++)
            {
                particle_t* pi = &cell->particles.data[i];
                if (pi->id == 0)
                {
                    s_p0 = *pi;
                }
                for (long long j = i + 1; j < cell->particles.size; j++)
                {
                    particle_t* pj = &cell->particles.data[j];
                    double ux = pi->x - pj->x;
                    double uy = pi->y - pj->y;
                    double dist2 = pow(ux, 2) + pow(uy, 2);
                    if (dist2 < EPSILON2)
                    {
                        if (pi->m != 0 && pj->m != 0)
                        {
                            s_collisions++;
                        }
                        pi->m = 0;
                        pj->m = 0;
                    }
                }
            }
        }
    }
}

void simulation(double side, long long ncside, long long n_part, particle_t* par, long long nr_timesteps, cell_t** cells)
{
    double cell_size = side / ncside;
    #pragma omp parallel
    {
        #pragma omp for
        for (long long i = 0; i < n_part; i++)
        {
            particle_t* p = &par[i];
            long long cx = p->x / cell_size;
            long long cy = p->y / cell_size;
            cell_t* cell = &cells[cy][cx];
            particle_list_add(&cell->particles, p);
        }

        for (long long t = 0; t < nr_timesteps; t++)
        {
            step1(ncside, cells);
            step2(side, ncside, cells, cell_size);
            step3(ncside, cells, cell_size);
            step4(ncside, cells);
        }
    }
}

int main(int argc, char* argv[])
{
    if (argc < 6)
    {
        fprintf(stderr, "Usage %s <seed> <side> <ncside> <nr_particles> <nr_timesteps>\n", argv[0]);
        return EXIT_FAILURE;
    }
    long seed = atol(argv[1]);
    double side = atof(argv[2]);
    long long ncside = atoll(argv[3]);
    long long n_part = atoll(argv[4]);
    long long nr_timesteps = atoll(argv[5]);

    particle_t* particles = (particle_t*)calloc(n_part, sizeof(particle_t));
    if (particles == NULL)
    {
        fprintf(stderr, "Failed to allocate particles array!");
        return EXIT_FAILURE;
    }
    init_particles(seed, side, ncside, n_part, particles);

    double exec_time = -omp_get_wtime();
    cell_t** cells = init_cells(ncside);
    simulation(side, ncside, n_part, particles, nr_timesteps, cells);
    exec_time += omp_get_wtime();

    fprintf(stderr, "%.1fs\n", exec_time);
    printf("%.3f %.3f\n", s_p0.x, s_p0.y);
    printf("%lld\n", s_collisions);

    free_cells(ncside, cells);
    free(particles);
    return EXIT_SUCCESS;
}
