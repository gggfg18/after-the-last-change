#include "clock3.h"
#include "thresholds.h"

enum { FROZEN = 3, CONSUMED = 6 };

int clock3_reset(clock3_t *device)
{
    if (!device) return 0;
    device->cell = CLOCK3_A;
    return 1;
}

int clock3_tick(clock3_t *device, uint32_t uniform_word)
{
    const uint32_t *row;
    if (!device || device->cell >= FROZEN) return 0;
    row = clock3_cut[device->cell];
    device->cell = uniform_word < row[0] ? CLOCK3_A :
                   uniform_word < row[1] ? CLOCK3_B : CLOCK3_C;
    return 1;
}

int clock3_latch(clock3_t *device)
{
    if (!device || device->cell >= FROZEN) return 0;
    device->cell += FROZEN;
    return 1;
}

int clock3_read(clock3_t *device, uint8_t *out_state)
{
    if (!device || !out_state || out_state == &device->cell ||
        device->cell < FROZEN || device->cell >= CONSUMED) return 0;
    *out_state = (uint8_t)(device->cell - FROZEN);
    device->cell = CONSUMED;
    return 1;
}

