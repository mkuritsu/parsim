#ifndef __DEFINE_H__
#define __DEFINE_H__

#define G 6.67408e-11
#define EPSILON2 (0.005 * 0.005)
#define DELTAT 0.1

#define BLOCK_LOW(id, p, n) ((id) * (n) / (p))
#define BLOCK_HIGH(id, p, n) (BLOCK_LOW((id) + 1, p, n) - 1)
#define BLOCK_SIZE(id, p, n) (BLOCK_HIGH(id, p, n) - BLOCK_LOW(id, p, n) + 1)
#define BLOCK_OWNER(index, p, n) (((p) * ((index) + 1) - 1) / (n))

#define SEND_PARTICLE_UP_TAG 419
#define SEND_PARTICLE_DOWN_TAG 420

#define SEND_CELL_UP_TAG 11111
#define SEND_CELL_DOWN_TAG 11112

#define SEND_PARTICLE_0_TAG 69420

#endif
