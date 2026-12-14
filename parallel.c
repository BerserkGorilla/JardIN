/*
 * Minimal parallel loop: parallel_for runs task(context, index, worker)
 * for index = 0..count-1 on up to `threads` threads.  Each thread takes
 * the next free index, so uneven tasks balance out; `worker` (0..threads-1)
 * identifies the thread for per-thread scratch memory.
 *
 * Win32 threads on Windows (no extra DLL to ship), POSIX threads elsewhere.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L /* clock_gettime */
#endif
#include "jardin.h"

#include <stdlib.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
typedef CRITICAL_SECTION ParallelLock;
#define LOCK_INIT(l) InitializeCriticalSection(l)
#define LOCK_FREE(l) DeleteCriticalSection(l)
#define LOCK(l) EnterCriticalSection(l)
#define UNLOCK(l) LeaveCriticalSection(l)
#else
#include <pthread.h>
#include <time.h>
#include <unistd.h>
typedef pthread_mutex_t ParallelLock;
#define LOCK_INIT(l) pthread_mutex_init(l, NULL)
#define LOCK_FREE(l) pthread_mutex_destroy(l)
#define LOCK(l) pthread_mutex_lock(l)
#define UNLOCK(l) pthread_mutex_unlock(l)
#endif

typedef struct {
    ParallelTask task;
    void *context;
    size_t count;
    size_t next;
    ParallelLock lock;
} ParallelShared;

typedef struct {
    ParallelShared *shared;
    size_t worker;
} ParallelWorker;

static void parallel_work(ParallelWorker *self)
{
    ParallelShared *s = self->shared;

    for (;;) {
        size_t index;

        LOCK(&s->lock);
        index = s->next++;
        UNLOCK(&s->lock);
        if (index >= s->count)
            break;
        s->task(s->context, index, self->worker);
    }
}

#ifdef _WIN32
static DWORD WINAPI parallel_thread(LPVOID arg)
{
    parallel_work((ParallelWorker *)arg);
    return 0;
}
#else
static void *parallel_thread(void *arg)
{
    parallel_work((ParallelWorker *)arg);
    return NULL;
}
#endif

/* Wall-clock seconds from an arbitrary start (clock() counts the CPU time
   of all threads on POSIX systems). */
double parallel_wall_time(void)
{
#ifdef _WIN32
    LARGE_INTEGER now, frequency;

    QueryPerformanceCounter(&now);
    QueryPerformanceFrequency(&frequency);
    return (double)now.QuadPart / (double)frequency.QuadPart;
#else
    struct timespec now;

    clock_gettime(CLOCK_MONOTONIC, &now);
    return (double)now.tv_sec + 1e-9 * (double)now.tv_nsec;
#endif
}

size_t parallel_cpu_count(void)
{
#ifdef _WIN32
    SYSTEM_INFO info;

    GetSystemInfo(&info);
    return info.dwNumberOfProcessors > 0 ? (size_t)info.dwNumberOfProcessors
                                         : 1;
#else
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (size_t)n : 1;
#endif
}

int parallel_for(size_t count, size_t threads, ParallelTask task,
                 void *context)
{
    ParallelShared shared;
    ParallelWorker *workers;
    size_t started = 0;
    size_t i;
#ifdef _WIN32
    HANDLE *handles;
#else
    pthread_t *handles;
#endif

    if (count == 0)
        return 1;
    if (threads < 1)
        threads = 1;
    if (threads > count)
        threads = count;
    shared.task = task;
    shared.context = context;
    shared.count = count;
    shared.next = 0;
    if (threads == 1) {
        for (i = 0; i < count; ++i)
            task(context, i, 0);
        return 1;
    }
    workers = (ParallelWorker *)malloc(threads * sizeof(*workers));
    handles = malloc(threads * sizeof(*handles));
    if (workers == NULL || handles == NULL) {
        free(workers);
        free(handles);
        return 0;
    }
    LOCK_INIT(&shared.lock);
    /* workers 1.. on new threads, worker 0 on this one */
    for (i = 1; i < threads; ++i) {
        workers[i].shared = &shared;
        workers[i].worker = i;
#ifdef _WIN32
        handles[i] = CreateThread(NULL, 0, parallel_thread, &workers[i], 0,
                                  NULL);
        if (handles[i] == NULL)
            break;
#else
        if (pthread_create(&handles[i], NULL, parallel_thread, &workers[i]) != 0)
            break;
#endif
        ++started;
    }
    workers[0].shared = &shared;
    workers[0].worker = 0;
    parallel_work(&workers[0]);
    for (i = 1; i <= started; ++i) {
#ifdef _WIN32
        WaitForSingleObject(handles[i], INFINITE);
        CloseHandle(handles[i]);
#else
        pthread_join(handles[i], NULL);
#endif
    }
    LOCK_FREE(&shared.lock);
    free(workers);
    free(handles);
    return 1;
}
