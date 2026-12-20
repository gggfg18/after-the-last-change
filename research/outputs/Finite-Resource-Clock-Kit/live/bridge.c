/* Include the very same device source. Callers supply one byte, not a time. */
#include "../digital/clock3.c"
#ifdef _WIN32
#define PUB __declspec(dllexport)
#else
#define PUB
#endif
typedef char check_size[sizeof(clock3_t)==1 ? 1:-1];
PUB int reset_one(clock3_t *d){return clock3_reset(d);}
PUB int tick_one(clock3_t *d,uint32_t u){return clock3_tick(d,u);}
PUB int freeze_one(clock3_t *d){return clock3_latch(d);}
PUB int read_one(clock3_t *d,uint8_t *out){return clock3_read(d,out);}
