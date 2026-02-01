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
    long long cx;
    long long cy;
    bool collided;
    bool should_collide;
    size_t cell_index;
} particle_t;

typedef struct
{
    size_t size;
    size_t capacity;
    particle_t** data;
} particle_list_t;

typedef struct
{
    double x;
    double y;
    double m;
    particle_list_t* particles;
} cell_t;

particle_list_t* particle_list_create(size_t initial_capacity)
{
    assert(initial_capacity > 0);
    particle_list_t* list = (particle_list_t*)malloc(sizeof(particle_list_t));
    assert(list != NULL);
    list->size = 0;
    list->capacity = initial_capacity;
    list->data = (particle_t**)calloc(list->capacity, sizeof(particle_t*));
    assert(list->data != NULL);
    return list;
}

size_t particle_list_find(particle_list_t* list, particle_t* particle)
{
    for (size_t i = 0; i < list->size; i++)
    {
        if (list->data[i] == particle)
        {
            return i;
        }
    }
    return -1;
}

size_t particle_list_add(particle_list_t* list, particle_t* particle)
{
    assert(list != NULL);
    assert(particle != NULL);
    if (list->size == list->capacity)
    {
        list->capacity *= 2;
        list->data = (particle_t**)realloc(list->data, list->capacity * sizeof(particle_t*));
        assert(list->data != NULL);
    }
    list->data[list->size++] = particle;
    return list->size - 1;
}

void particle_list_remove(particle_list_t* list, size_t index)
{
    assert(list != NULL);
    assert(index >= 0);
    assert(index < list->size);
    list->data[index] = list->data[list->size - 1];
    list->data[index]->cell_index = index;
    list->size--;
}

void particle_list_free(particle_list_t* list)
{
    assert(list != NULL);
    free(list->data);
    free(list);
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
            cells[i][j].particles = particle_list_create(10);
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
            particle_list_free(cells[y][x].particles);
        }
        free(cells[y]);
    }
    free(cells);
}

long long simulation(double side, long long ncside, long long n_part, particle_t* par, long long nr_timesteps,
                     cell_t** cells)
{
    double cell_size = side / ncside;
    long long collisions = 0;
    #ifdef DEBUG
        double exec_time;
    #endif
    for (long long i = 0; i < n_part; i++)
    {
        particle_t* p = &par[i];
        long long cx = p->x / cell_size;
        long long cy = p->y / cell_size;
        p->cx = cx;
        p->cy = cy;
        cell_t* cell = &cells[cy][cx];
        p->cell_index = particle_list_add(cell->particles, p);
    }
    for (long long t = 0; t < nr_timesteps; t++)
    {
        // step 1
        #ifdef DEBUG
                exec_time = -omp_get_wtime();
        #endif
        for (long long cy = 0; cy < ncside; cy++)
        {
            for (long long cx = 0; cx < ncside; cx++)
            {
                cell_t* cell = &cells[cy][cx];
                cell->x = 0;
                cell->y = 0;
                cell->m = 0;
                for (size_t i = 0; i < cell->particles->size; i++)
                {
                    particle_t* p = cell->particles->data[i];
                    if (!p->should_collide)
                    {
                        cell->x += p->x * p->m;
                        cell->y += p->y * p->m;
                        cell->m += p->m;
                    }
                }
                if (cell->m != 0)
                {
                    cell->x /= cell->m;
                    cell->y /= cell->m;
                }
            }
        }
        #ifdef DEBUG
                exec_time += omp_get_wtime();
                printf("Step1 exec time: %f\n", exec_time);

                // step 2
                exec_time = -omp_get_wtime();
        #endif
        for (long long cy = 0; cy < ncside; cy++)
        {
            for (long long cx = 0; cx < ncside; cx++)
            {
                cell_t* cell = &cells[cy][cx];
                for (size_t i = 0; i < cell->particles->size; i++)
                {
                    particle_t* pi = cell->particles->data[i];
                    if (pi->should_collide)
                    {
                        continue;
                    }
                    for (size_t j = i + 1; j < cell->particles->size; j++)
                    {
                        particle_t* pj = cell->particles->data[j];
                        if (pj->should_collide)
                        {
                            continue;
                        }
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
                    for (int k = -1; k <= 1; k++)
                    {
                        for (int l = -1; l <= 1; l++)
                        {
                            if (k == 0 && l == 0)
                            {
                                continue;
                            }
                            long long cx = (ncside + pi->cx + k) % ncside;
                            long long cy = (ncside + pi->cy + l) % ncside;
                            cell_t* cm = &cells[cy][cx];
                            double offset_x = cm->x - cell_size * ((int64_t)(cm->x / cell_size));
                            double offset_y = cm->y - cell_size * ((int64_t)(cm->y / cell_size));
                            double x = (pi->cx + k) * cell_size + offset_x;
                            double y = (pi->cy + l) * cell_size + offset_y;

                            double ma = pi->m;
                            double ux = x - pi->x;
                            double uy = y - pi->y;
                            double dist2 = pow(ux, 2) + pow(uy, 2);

                            // F = G * (ma * mb) / dist^2
                            double f = G * ((ma * cm->m) / dist2);
                            double dist = sqrt(dist2);
                            pi->fx += f * (ux / dist);
                            pi->fy += f * (uy / dist);
                        }
                    }
                }
            }
        }
        #ifdef DEBUG
                exec_time += omp_get_wtime();
                printf("Step2 exec time: %f\n", exec_time);

                // step 3
                exec_time = -omp_get_wtime();
        #endif
        for (int64_t i = 0; i < n_part; i++)
        {
            particle_t* p = &par[i];
            p->collided = p->should_collide;
            if (p->collided)
            {
                continue;
            }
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
            long long new_cx = p->x / cell_size;
            long long new_cy = p->y / cell_size;

            if (new_cx != p->cx || new_cy != p->cy)
            {
                cell_t* old_cell = &cells[p->cy][p->cx];
                particle_list_remove(old_cell->particles, p->cell_index);
                cell_t* new_cell = &cells[new_cy][new_cx];
                p->cell_index = particle_list_add(new_cell->particles, p);
                p->cy = new_cy;
                p->cx = new_cx;
            }
        }
        #ifdef DEBUG
                exec_time += omp_get_wtime();
                printf("Step3 exec time: %f\n", exec_time);

                // step 4
                exec_time = -omp_get_wtime();
        #endif
        for (long long cy = 0; cy < ncside; cy++)
        {
            for (long long cx = 0; cx < ncside; cx++)
            {
                cell_t* cell = &cells[cy][cx];
                for (size_t i = 0; i < cell->particles->size; i++)
                {
                    particle_t* pi = cell->particles->data[i];
                    if (pi->collided)
                    {
                        continue;
                    }
                    for (size_t j = i + 1; j < cell->particles->size; j++)
                    {
                        particle_t* pj = cell->particles->data[j];
                        if (pj->collided)
                        {
                            continue;
                        }
                        double ux = pi->x - pj->x;
                        double uy = pi->y - pj->y;
                        double dist2 = pow(ux, 2) + pow(uy, 2);
                        if (dist2 < EPSILON2)
                        {
                            if (!pi->should_collide && !pj->should_collide)
                            {
                                collisions += 1;
                            }
                            pi->should_collide = true;
                            pj->should_collide = true;
                        }
                    }
                }
            }
        }
    #ifdef DEBUG
            exec_time += omp_get_wtime();
            printf("Step4 exec time: %f\n", exec_time);
    #endif
    }
    return collisions;
}

void print_result(particle_t* particles, long long collisions)
{
    printf("%.3f %.3f\n", particles[0].x, particles[0].y);
    printf("%lld\n", collisions);
}

int main(int argc, char* argv[])
{
    if (argc < 6)
    {
        fprintf(stderr, "Usage %s <seed> <side> <ncside> <nr particles> <nr timesteps>\n", argv[0]);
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
    long long collisions = simulation(side, ncside, n_part, particles, nr_timesteps, cells);
    exec_time += omp_get_wtime();
    fprintf(stderr, "%.1fs\n", exec_time);
    print_result(particles, collisions);

    free_cells(ncside, cells);
    free(particles);
    return EXIT_SUCCESS;
}