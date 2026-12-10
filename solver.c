/*
 * solver.c - Cache Lab Bonus: reverse-engineer an unknown cache.
 *
 * The cache API only reports hit/miss, so every parameter is measured
 * with address patterns whose outcome is known for every allowed cache.
 *
 *   b   cache_load(0) brings in block 0.  Every probe below 2^b is the
 *       same block (hit); the first power of two that misses starts the
 *       next block, so that exponent is b.
 *
 *   wa  flush, store 0 (always a miss), then load 0.  With write
 *       allocate the store fetched the block, so the load hits.
 *
 *   E   Load n blocks that all land in set 0 (stride 2^20, which is a
 *       multiple of 2^(b+s) for every allowed cache) and then read all
 *       n again.  If n <= E no line is ever evicted, so the second pass
 *       hits n times.  If n > E only E of the n blocks can be resident
 *       and each block is read once, so at most E of the n reads hit.
 *       This is deterministic for every replacement policy.
 *
 *   s   The same two-pass test with n = E + 1 blocks at stride
 *       2^(b+k).  If k < s the blocks are spread over 2^(s-k) >= 2 sets,
 *       at most E per set, so nothing is evicted and all n reads hit.
 *       If k >= s all n blocks share one set, so at least one misses.
 *       The first k that loses a hit is s.
 *
 *   policy  Fill E blocks, touch block 0 (a hit: LRU makes it MRU, FIFO
 *       leaves the arrival order alone), then load one new block, which
 *       forces one eviction.  Reading block 0 again hits under LRU,
 *       misses under FIFO, and does both over repeated trials only under
 *       RANDOM (block 0 is the victim with probability 1/E).
 *
 * Each cache is solved in a fresh process, so static state is safe.
 */
#include "solver.h"

#define POLICY_TRIALS 400  /* repeated trials used to expose RANDOM */
#define SET_STRIDE 20      /* 2^20 is a multiple of 2^(b+s) for all caches */
#define MAX_E 16

/*
 * pass_hits - Flush, load n distinct blocks at the given stride, then
 *     read them all again and return how many of the second reads hit.
 */
static int pass_hits(int n, int shift)
{
    int i, hits = 0;

    cache_flush();
    for (i = 0; i < n; i++)
        cache_load((uint32_t)i << shift);
    for (i = 0; i < n; i++)
        if (cache_load((uint32_t)i << shift))
            hits++;
    return hits;
}

static int detect_b(void)
{
    int b;

    cache_flush();
    cache_load(0);
    for (b = 0; b < 31; b++)
        if (!cache_load((uint32_t)1 << b))
            return b;
    return 31;
}

static int detect_write_allocate(void)
{
    cache_flush();
    cache_store(0);          /* a miss either way */
    return cache_load(0);    /* hits only if the store allocated */
}

/* Largest n <= MAX_E for which n same-set blocks are all resident. */
static int detect_e(void)
{
    int n;

    for (n = 1; n <= MAX_E; n++)
        if (pass_hits(n, SET_STRIDE) != n)
            return n - 1;
    return MAX_E;
}

/* Smallest k in 0..9 for which E+1 blocks at stride 2^(b+k) collide. */
static int detect_s(int b, int E)
{
    int k;

    for (k = 0; k <= 9; k++)
        if (pass_hits(E + 1, b + k) != E + 1)
            return k;
    return 0;
}

static int detect_policy(int E)
{
    int t, hits = 0, misses = 0;

    if (E == 1)
        return POLICY_LRU;   /* not graded when E == 1 */

    for (t = 0; t < POLICY_TRIALS; t++) {
        int i;

        cache_flush();
        for (i = 0; i < E; i++)
            cache_load((uint32_t)i << SET_STRIDE);
        cache_load(0);                          /* hit, freshens block 0 */
        cache_load((uint32_t)E << SET_STRIDE);  /* miss, one eviction */
        if (cache_load(0))
            hits++;
        else
            misses++;
    }
    if (hits > 0 && misses > 0)
        return POLICY_RANDOM;
    return (misses == 0) ? POLICY_LRU : POLICY_FIFO;
}

void solve(void)
{
    int b = detect_b();
    int wa = detect_write_allocate();
    int E = detect_e();
    int s = detect_s(b, E);
    int policy = detect_policy(E);

    report(b, s, E, policy, wa);
}
