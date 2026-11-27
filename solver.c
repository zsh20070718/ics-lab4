/*
 * solver.c - Cache Lab Bonus: infer the mystery cache by probing it.
 *
 * Every probe is a cache_load/cache_store; cache_flush is free.  The
 * allowed clock is one million probes per cache, and each cache is a
 * fresh process, so the answer is built from scratch.
 *
 * Geometry:
 *   - b: after warming block 0, load 1, 2, 4, ...; the first power of two
 *     that misses starts a different block, so it has 2^b bytes.
 *   - A block stride of 2^i touches f(i) sets/groups.  Loading n blocks
 *     at that stride and reloading them all hits iff no line was evicted,
 *     which gives f(i) by binary search.  f(0) = 2^s * E, and once the
 *     stride reaches a whole set (i = s) the value drops to E and stays
 *     there, so the first repeat pins down s and E.
 *   - policy: fill one set, hit row 0, insert one more block.  LRU evicts
 *     the oldest untouched line so row 0 survives; FIFO evicts row 0.
 *     RANDOM mixes both outcomes over repeated trials.
 *   - write_allocate: a store miss followed by a load of the same address
 *     hits exactly when the store brought the block in.
 */
#include <stdint.h>
#include "solver.h"

static int b, s, E;

/* max_resident - largest n such that n blocks spaced 2^shift blocks
 * apart can be loaded without evicting any of them. */
static int max_resident(int shift, int hi)
{
    int lo = 1, best = 1, mid, j, ok;

    while (lo <= hi) {
        mid = (lo + hi) / 2;
        cache_flush();
        for (j = 0; j < mid; j++)
            cache_load((uint32_t)j << (b + shift));
        ok = 1;
        for (j = 0; j < mid; j++) {
            if (!cache_load((uint32_t)j << (b + shift))) {
                ok = 0;
                break;
            }
        }
        if (ok) {
            best = mid;
            lo = mid + 1;
        } else {
            hi = mid - 1;
        }
    }
    return best;
}

/* find_geometry - fill b, s and E from the probe pattern. */
static void find_geometry(void)
{
    int i, prev, cur, capacity;

    cache_flush();
    cache_load(0);
    b = 0;
    while (b < 31 && cache_load((uint32_t)1 << b))
        b++;

    capacity = max_resident(0, 8192);   /* 2^s * E */
    prev = capacity;
    for (i = 1; i <= 12; i++) {
        cur = max_resident(i, prev);
        if (i >= 2 && cur == prev) {
            s = i - 1;
            E = cur;
            return;
        }
        prev = cur;
    }
    s = 1;
    E = 1;
}

/* find_policy - LRU, FIFO or RANDOM for E > 1. */
static int find_policy(void)
{
    int trials, t, r, hits0 = 0, shift;

    if (E == 1)
        return POLICY_LRU;      /* not graded with one line per set */
    trials = (E >= 12) ? 400 : 200;
    shift = b + s;
    for (t = 0; t < trials; t++) {
        cache_flush();
        for (r = 0; r < E; r++)
            cache_load((uint32_t)r << shift);
        cache_load(0);                              /* row 0 is recent */
        cache_load((uint32_t)E << shift);           /* forces an eviction */
        hits0 += cache_load(0);
    }
    if (hits0 == trials)
        return POLICY_LRU;
    if (hits0 == 0)
        return POLICY_FIFO;
    return POLICY_RANDOM;
}

/* find_write_allocate - a store miss brings the block in or not. */
static int find_write_allocate(void)
{
    cache_flush();
    cache_store(0);
    return cache_load(0) ? 1 : 0;
}

void solve(void)
{
    int policy, write_allocate;

    find_geometry();
    policy = find_policy();
    write_allocate = find_write_allocate();
    report(b, s, E, policy, write_allocate);
}
