#ifndef ORDERED_POOL_H
#define ORDERED_POOL_H

#include <stddef.h>

/*
 * ordered_pool — a small persistent, order-preserving pipeline.
 *
 *   producer (caller's thread)  ->  N worker threads  ->  1 writer thread
 *
 * The caller supplies three callbacks:
 *   next_job(ctx)            : produce the next job, or NULL when finished.
 *                              Called only from the producer (single-threaded),
 *                              so it may safely do sequential file reads.
 *   process(job, pctx)       : transform a job into a result (run in parallel
 *                              by the worker threads — must be thread-safe and
 *                              touch only its own job + read-only shared params).
 *   write_result(res, wctx)  : consume results IN PRODUCTION ORDER.  Called only
 *                              from the single writer thread, so it may safely do
 *                              sequential file writes and update shared counters.
 *
 * free_job / free_result release a job/result once it is no longer needed.
 *
 * The number of jobs in flight (queued + processing + awaiting write) is bounded
 * so memory stays flat regardless of input size.  Output order is identical to a
 * purely sequential run, so results are byte-for-byte deterministic.
 *
 * Threads are created once and reused for the whole run (no per-chunk spawn).
 */
void ordered_pool_run(int n_workers,
                      void *(*next_job)(void *ctx),
                      void *(*process)(void *job, void *pctx),
                      void  (*write_result)(void *res, void *wctx),
                      void  (*free_job)(void *job),
                      void  (*free_result)(void *res),
                      void *ctx, void *pctx, void *wctx);

/* Number of logical CPUs available (>=1), for choosing a sensible default. */
int ordered_pool_default_threads(void);

#endif /* ORDERED_POOL_H */
