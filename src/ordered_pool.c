#include "ordered_pool.h"
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <pthread.h>
#include <unistd.h>
#endif

int ordered_pool_default_threads(void)
{
#ifdef _WIN32
    SYSTEM_INFO si;
    GetSystemInfo(&si);
    int n = (int)si.dwNumberOfProcessors;
#else
    long n = sysconf(_SC_NPROCESSORS_ONLN);
#endif
    if (n < 1) n = 1;
    return (int)n;
}

#ifndef _WIN32
/* ------------------------------------------------------------------ */
typedef struct { long id; void *job; } QItem;

typedef struct {
    long id;
    int  ready;
    void *result;
} Slot;

typedef struct {
    /* callbacks + contexts */
    void *(*next_job)(void *);
    void *(*process)(void *, void *);
    void  (*write_result)(void *, void *);
    void  (*free_job)(void *);
    void  (*free_result)(void *);
    void *ctx, *pctx, *wctx;

    int cap;                 /* ring capacity (bounds in-flight work) */
    QItem *jobq;             /* FIFO of pending jobs, size cap */
    int qhead, qtail, qcount;

    Slot *slots;             /* result slots indexed by id % cap */

    long produced;           /* next id to assign */
    long written;            /* next id to write */
    int  producer_done;

    pthread_mutex_t m;
    pthread_cond_t  cv_job;    /* workers wait for a job */
    pthread_cond_t  cv_res;    /* writer waits for next result */
    pthread_cond_t  cv_space;  /* producer waits for an in-flight slot */
} Pool;

static void *worker_main(void *arg)
{
    Pool *p = (Pool *)arg;
    for (;;) {
        pthread_mutex_lock(&p->m);
        while (p->qcount == 0 && !p->producer_done)
            pthread_cond_wait(&p->cv_job, &p->m);
        if (p->qcount == 0 && p->producer_done) {
            pthread_mutex_unlock(&p->m);
            break;
        }
        QItem it = p->jobq[p->qhead];
        p->qhead = (p->qhead + 1) % p->cap;
        p->qcount--;
        pthread_mutex_unlock(&p->m);

        void *res = p->process(it.job, p->pctx);
        if (p->free_job) p->free_job(it.job);

        int slot = (int)(it.id % p->cap);
        pthread_mutex_lock(&p->m);
        p->slots[slot].id     = it.id;
        p->slots[slot].result = res;
        p->slots[slot].ready  = 1;
        pthread_cond_signal(&p->cv_res);
        pthread_mutex_unlock(&p->m);
    }
    return NULL;
}

static void *writer_main(void *arg)
{
    Pool *p = (Pool *)arg;
    for (;;) {
        pthread_mutex_lock(&p->m);
        int slot;
        for (;;) {
            slot = (int)(p->written % p->cap);
            if (p->slots[slot].ready && p->slots[slot].id == p->written) break;
            if (p->producer_done && p->written == p->produced) {
                pthread_mutex_unlock(&p->m);
                return NULL;   /* everything written */
            }
            pthread_cond_wait(&p->cv_res, &p->m);
        }
        void *res = p->slots[slot].result;
        p->slots[slot].ready  = 0;
        p->slots[slot].result = NULL;
        p->written++;
        pthread_cond_signal(&p->cv_space);
        pthread_mutex_unlock(&p->m);

        p->write_result(res, p->wctx);
        if (p->free_result) p->free_result(res);
    }
}
#endif /* !_WIN32 */

void ordered_pool_run(int n_workers,
                      void *(*next_job)(void *ctx),
                      void *(*process)(void *job, void *pctx),
                      void  (*write_result)(void *res, void *wctx),
                      void  (*free_job)(void *job),
                      void  (*free_result)(void *res),
                      void *ctx, void *pctx, void *wctx)
{
#ifdef _WIN32
    /* Portable sequential fallback (no pthreads assumed on this build). */
    (void)n_workers;
    void *job;
    while ((job = next_job(ctx)) != NULL) {
        void *res = process(job, pctx);
        if (free_job) free_job(job);
        write_result(res, wctx);
        if (free_result) free_result(res);
    }
#else
    if (n_workers < 1) n_workers = 1;

    Pool p;
    memset(&p, 0, sizeof(p));
    p.next_job = next_job; p.process = process; p.write_result = write_result;
    p.free_job = free_job; p.free_result = free_result;
    p.ctx = ctx; p.pctx = pctx; p.wctx = wctx;
    /* Keep at least 8 chunks in flight so I/O and compute can overlap even
     * with a small thread count.  On a single-core machine 2*1+2=4 was too
     * small; a floor of 8 ensures the writer never starves waiting for the
     * first result while the producer is still filling the queue. */
    p.cap = 2 * n_workers + 2;
    if (p.cap < 8) p.cap = 8;
    p.jobq  = (QItem *)malloc((size_t)p.cap * sizeof(QItem));
    p.slots = (Slot  *)calloc((size_t)p.cap, sizeof(Slot));
    pthread_mutex_init(&p.m, NULL);
    pthread_cond_init(&p.cv_job, NULL);
    pthread_cond_init(&p.cv_res, NULL);
    pthread_cond_init(&p.cv_space, NULL);

    pthread_t *workers = (pthread_t *)malloc((size_t)n_workers * sizeof(pthread_t));
    pthread_t writer;
    for (int i = 0; i < n_workers; i++)
        pthread_create(&workers[i], NULL, worker_main, &p);
    pthread_create(&writer, NULL, writer_main, &p);

    /* Producer loop (this thread). */
    void *job;
    while ((job = next_job(ctx)) != NULL) {
        pthread_mutex_lock(&p.m);
        while (p.produced - p.written >= p.cap)
            pthread_cond_wait(&p.cv_space, &p.m);
        p.jobq[p.qtail].id  = p.produced;
        p.jobq[p.qtail].job = job;
        p.qtail = (p.qtail + 1) % p.cap;
        p.qcount++;
        p.produced++;
        pthread_cond_signal(&p.cv_job);
        pthread_mutex_unlock(&p.m);
    }
    pthread_mutex_lock(&p.m);
    p.producer_done = 1;
    pthread_cond_broadcast(&p.cv_job);
    pthread_cond_signal(&p.cv_res);
    pthread_mutex_unlock(&p.m);

    for (int i = 0; i < n_workers; i++)
        pthread_join(workers[i], NULL);
    pthread_join(writer, NULL);

    free(workers);
    free(p.jobq);
    free(p.slots);
    pthread_mutex_destroy(&p.m);
    pthread_cond_destroy(&p.cv_job);
    pthread_cond_destroy(&p.cv_res);
    pthread_cond_destroy(&p.cv_space);
#endif
}
