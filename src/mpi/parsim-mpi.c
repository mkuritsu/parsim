#include "defines.h"
#include "particles.h"

#include <assert.h>
#include <math.h>
#include <mpi.h>
#include <omp.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int s_rank;
static int s_nprocs;
static long long s_block_size;
static long long s_block_low;
static long long s_next_process;
static long long s_prev_process;
static MPI_Datatype s_mpi_cell;
static MPI_Datatype s_mpi_particle;
static particle_list_t s_to_next;
static particle_list_t s_to_prev;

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
    long long global_cy = cy + s_block_low - 1;
    double offset_x = cm->x - cell_size * ((int64_t)(cm->x / cell_size));
    double offset_y = cm->y - cell_size * ((int64_t)(cm->y / cell_size));
    double x = (cx + k) * cell_size + offset_x;
    double y = (global_cy + l) * cell_size + offset_y;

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

// step1: calculate center of mass
void step1(long long ncside, cell_t** cells)
{
#pragma omp for collapse(2) schedule(dynamic)
    for (long long cy = 1; cy < s_block_size + 1; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            cell->x = 0;
            cell->y = 0;
            cell->m = 0;
            for (long long i = cell->particles->size - 1; i >= 0; i--)
            {
                particle_t* p = &cell->particles->data[i];
                if (p->m == 0)
                {
                    particle_list_remove(cell->particles, p);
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
#pragma omp single
    {
        MPI_Request req;
        MPI_Isend(cells[1], ncside, s_mpi_cell, s_prev_process, SEND_CELL_UP_TAG, MPI_COMM_WORLD, &req);
        MPI_Isend(cells[s_block_size], ncside, s_mpi_cell, s_next_process, SEND_CELL_DOWN_TAG, MPI_COMM_WORLD, &req);
    }
}

// step2: calculate forces
void step2(double side, long long ncside, cell_t** cells, double cell_size)
{
#pragma omp single
    {
        MPI_Status status;
        MPI_Recv(cells[s_block_size + 1], ncside, s_mpi_cell, s_next_process, SEND_CELL_UP_TAG, MPI_COMM_WORLD,
                 &status);
        MPI_Recv(cells[0], ncside, s_mpi_cell, s_prev_process, SEND_CELL_DOWN_TAG, MPI_COMM_WORLD, &status);
    }

#pragma omp for collapse(2) schedule(dynamic)
    for (long long cy = 1; cy < s_block_size + 1; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            for (size_t i = 0; i < cell->particles->size; i++)
            {
                particle_t* pi = &cell->particles->data[i];
                for (size_t j = i + 1; j < cell->particles->size; j++)
                {
                    particle_t* pj = &cell->particles->data[j];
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
                        long long full_size = s_block_size + 2;
                        long long n_cx = (ncside + cx + k) % ncside;
                        long long n_cy = (full_size + cy + l) % full_size;
                        cell_t* new_cell = &cells[n_cy][n_cx];
                        force_from_neighbor(pi, new_cell, cell_size, cx, cy, k, l, ncside);
                    }
                }
                move_particle(side, pi);
            }
        }
    }
}

// step3: move particles between cells
void step3(double side, long long ncside, cell_t** cells, double cell_size)
{
#pragma omp for collapse(2) schedule(dynamic)
    for (long long cy = 1; cy < s_block_size + 1; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            for (long long i = cell->particles->size - 1; i >= 0; i--)
            {
                particle_t p = particle_list_get(cell->particles, i);
                long long new_cx = p.x / cell_size;
                long long new_cy = p.y / cell_size;
                long long local_new_cy = new_cy - s_block_low + 1;
                if (local_new_cy != cy || new_cx != cx)
                {
                    particle_list_remove(cell->particles, &p);
                    if (BLOCK_OWNER(new_cy, s_nprocs, ncside) == s_rank)
                    {
                        cell_t* new_cell = &cells[local_new_cy][new_cx];
                        particle_list_add(new_cell->particles, &p);
                    }
                    else if (BLOCK_OWNER(new_cy, s_nprocs, ncside) == s_next_process)
                    {
                        particle_list_add(&s_to_next, &p);
                    }
                    else if (BLOCK_OWNER(new_cy, s_nprocs, ncside) == s_prev_process)
                    {
                        particle_list_add(&s_to_prev, &p);
                    }
                }
            }
        }
    }

#pragma omp single
    {
        MPI_Status status;
        MPI_Request req;
        int count;

        MPI_Isend(s_to_prev.data, s_to_prev.size, s_mpi_particle, s_prev_process, SEND_PARTICLE_DOWN_TAG,
                  MPI_COMM_WORLD, &req);
        MPI_Isend(s_to_next.data, s_to_next.size, s_mpi_particle, s_next_process, SEND_PARTICLE_UP_TAG, MPI_COMM_WORLD,
                  &req);

        MPI_Probe(s_next_process, SEND_PARTICLE_DOWN_TAG, MPI_COMM_WORLD, &status);
        MPI_Get_count(&status, s_mpi_particle, &count);
        particle_t from_next[count];
        MPI_Recv(from_next, count, s_mpi_particle, s_next_process, SEND_PARTICLE_DOWN_TAG, MPI_COMM_WORLD, &status);

        for (int i = 0; i < count; i++)
        {
            particle_t* p = &from_next[i];
            long long cx = p->x / cell_size;
            particle_list_add(cells[s_block_size][cx].particles, p);
        }

        MPI_Probe(s_prev_process, SEND_PARTICLE_UP_TAG, MPI_COMM_WORLD, &status);
        MPI_Get_count(&status, s_mpi_particle, &count);
        particle_t from_prev[count];
        MPI_Recv(from_prev, count, s_mpi_particle, s_prev_process, SEND_PARTICLE_UP_TAG, MPI_COMM_WORLD, &status);
        for (int i = 0; i < count; i++)
        {
            particle_t* p = &from_prev[i];
            long long cx = p->x / cell_size;
            particle_list_add(cells[1][cx].particles, p);
        }

        particle_list_clear(&s_to_next);
        particle_list_clear(&s_to_prev);
    }
}

static long long s_local_collisions = 0;
static particle_t s_p0;

// step4: detect collisions
void step4(long long ncside, cell_t** cells)
{
#pragma omp for collapse(2) schedule(dynamic) reduction(+ : s_local_collisions)
    for (long long cy = 1; cy < s_block_size + 1; cy++)
    {
        for (long long cx = 0; cx < ncside; cx++)
        {
            cell_t* cell = &cells[cy][cx];
            for (long long i = 0; i < cell->particles->size; i++)
            {
                particle_t* pi = &cell->particles->data[i];
                if (pi->id == 0)
                {
                    s_p0 = *pi;
                }
                for (long long j = i + 1; j < cell->particles->size; j++)
                {
                    particle_t* pj = &cell->particles->data[j];
                    double ux = pi->x - pj->x;
                    double uy = pi->y - pj->y;
                    double dist2 = pow(ux, 2) + pow(uy, 2);
                    if (dist2 < EPSILON2)
                    {
                        if (pi->m != 0 && pj->m != 0)
                        {
                            s_local_collisions++;
                        }
                        pi->m = 0;
                        pj->m = 0;
                    }
                }
            }
        }
    }
}

long long simulation(double side, long long ncside, long long nr_timesteps, cell_t** cells)
{
    double cell_size = side / ncside;
#pragma omp parallel
    {
        for (long long t = 0; t < nr_timesteps; t++)
        {
            s_p0.id = -1;
            step1(ncside, cells);
            step2(side, ncside, cells, cell_size);
            step3(side, ncside, cells, cell_size);
            step4(ncside, cells);
        }
    }
    long long total_collisions = 0;
    MPI_Reduce(&s_local_collisions, &total_collisions, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    if (s_p0.id != -1 && s_rank != 0)
    {
        MPI_Request req;
        MPI_Isend(&s_p0, 1, s_mpi_particle, 0, SEND_PARTICLE_0_TAG, MPI_COMM_WORLD, &req);
    }
    if (s_rank == 0 && s_p0.id == -1)
    {
        MPI_Status status;
        MPI_Recv(&s_p0, 1, s_mpi_particle, MPI_ANY_SOURCE, SEND_PARTICLE_0_TAG, MPI_COMM_WORLD, &status);
    }
    return total_collisions;
}

void print_result(particle_t* p0, long long collisions, double exec_time)
{
    printf("%.3f %.3f\n", p0->x, p0->y);
    printf("%lld\n", collisions);
}

int main(int argc, char** argv)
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

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &s_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &s_nprocs);

    s_block_size = BLOCK_SIZE(s_rank, s_nprocs, ncside);
    s_block_low = BLOCK_LOW(s_rank, s_nprocs, ncside);
    s_next_process = (s_rank + 1) % s_nprocs;
    s_prev_process = (s_nprocs + s_rank - 1) % s_nprocs;
    cell_mpi_type_create(&s_mpi_cell);
    particle_mpi_type_create(&s_mpi_particle);
    particle_list_init_default(&s_to_next);
    particle_list_init_default(&s_to_prev);

    cell_t** cells = init_cells(ncside, s_block_size);
    init_particles(seed, side, ncside, n_part, cells, s_rank, s_nprocs);

    MPI_Barrier(MPI_COMM_WORLD);
    double exec_time = -omp_get_wtime();
    long long collisions = simulation(side, ncside, nr_timesteps, cells);
    exec_time += omp_get_wtime();

    if (s_rank == 0)
    {
        fprintf(stderr, "%.1fs\n", exec_time);
        print_result(&s_p0, collisions, exec_time);
    }

    free_cells(ncside, s_block_size, cells);
    MPI_Type_free(&s_mpi_cell);
    MPI_Type_free(&s_mpi_particle);
    particle_list_free(&s_to_next);
    particle_list_free(&s_to_prev);
    MPI_Finalize();
    return EXIT_SUCCESS;
}
