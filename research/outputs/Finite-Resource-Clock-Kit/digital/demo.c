/* Portable C99 host test. This file is NOT part of the device. */
#include "clock3.h"
#include "thresholds.h"
#include <stdio.h>
#include <stdlib.h>

enum { TRIALS = 16384 };

#define REQUIRE(condition) do { if (!(condition)) { \
    fprintf(stderr, "Test failed, line %d: %s\n", __LINE__, #condition); \
    exit(1); \
} } while (0)

static void test_control_and_boundaries(void)
{
    clock3_t d;
    uint8_t out = 77;
    unsigned i, j;
    REQUIRE(!clock3_reset(NULL) && !clock3_tick(NULL, 0));
    REQUIRE(!clock3_latch(NULL) && !clock3_read(NULL, &out));
    REQUIRE(clock3_reset(&d));
    REQUIRE(!clock3_read(&d, &out) && out == 77);
    REQUIRE(clock3_latch(&d));
    REQUIRE(!clock3_read(&d, NULL) && !clock3_read(&d, &d.cell));
    REQUIRE(!clock3_latch(&d) && !clock3_tick(&d, 0xffffffffu));
    REQUIRE(clock3_read(&d, &out) && out == CLOCK3_A);
    REQUIRE(!clock3_read(&d, &out) && !clock3_tick(&d, 0) && !clock3_latch(&d));

    for (i = 0; i != 3; ++i) {
        uint32_t a = clock3_cut[i][0], b = clock3_cut[i][1];
        uint32_t words[6] = {0, a - 1, a, b - 1, b, 0xffffffffu};
        uint32_t from_a[3] = {0, clock3_cut[0][0], clock3_cut[0][1]};
        for (j = 0; j != 6; ++j) {
            REQUIRE(clock3_reset(&d));
            REQUIRE(clock3_tick(&d, from_a[i]));
            REQUIRE(clock3_tick(&d, words[j]));
            REQUIRE(clock3_latch(&d));
            REQUIRE(clock3_read(&d, &out) && out == j / 2);
        }
    }
    REQUIRE(clock3_reset(&d) && clock3_tick(&d, 0xffffffffu));
    REQUIRE(clock3_reset(&d) && clock3_latch(&d));
    REQUIRE(clock3_reset(&d) && clock3_latch(&d));
    REQUIRE(clock3_read(&d, &out) && out == CLOCK3_A);
}

/* SplitMix64 for reproducible tests only. Neither entropy nor hardware. */
static uint32_t sample(uint64_t *stream)
{
    uint64_t z;
    *stream += 0x9e3779b97f4a7c15ULL;
    z = *stream;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return (uint32_t)((z ^ (z >> 31)) >> 32);
}

/* Exactly one final observation; the classifier sees no timing input. */
static unsigned classify(uint8_t state)
{
    return state == CLOCK3_C;
}

int main(void)
{
    clock3_t device;
    uint64_t labels = 0x421a7ab93817fcd4ULL;
    uint64_t words = 0xb6e963d2d0345118ULL;
    unsigned trial, correct = 0, n_long = 0;
    test_control_and_boundaries();
    printf("device_bytes=%u table_bytes=%u\n",
           (unsigned)sizeof(device), (unsigned)sizeof(clock3_cut));
    for (trial = 0; trial < TRIALS; ++trial) {
        unsigned truth = sample(&labels) >> 31;
        unsigned count = truth ? 200 : 10;
        unsigned i;
        uint8_t state;
        REQUIRE(clock3_reset(&device));
        for (i = 0; i < count; ++i)
            REQUIRE(clock3_tick(&device, sample(&words)));
        REQUIRE(clock3_latch(&device) && clock3_read(&device, &state));
        correct += classify(state) == truth;
        n_long += truth;
        putchar("ABC"[state]);
    }
    printf("\ntrials=%u long=%u correct=%u\n", (unsigned)TRIALS, n_long, correct);
    return 0;
}

