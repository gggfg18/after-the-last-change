#ifndef CLOCK3_H
#define CLOCK3_H
#include <stdint.h>

/* Serialized calls only. Reset before first use. Treat cell as private. */
typedef struct { uint8_t cell; } clock3_t;
enum { CLOCK3_A = 0, CLOCK3_B = 1, CLOCK3_C = 2 };

/* 1 = success, 0 = rejected, no change. No time/label input. */
int clock3_reset(clock3_t *device);
int clock3_tick(clock3_t *device, uint32_t uniform_word);
int clock3_latch(clock3_t *device);
int clock3_read(clock3_t *device, uint8_t *out_state);
#endif

