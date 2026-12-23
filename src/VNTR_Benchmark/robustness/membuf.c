/* membuf: copy stdin to stdout through an in-memory ring buffer of SIZE bytes (default 4 GiB).
 *
 * Used between crcthin and each danbing-tk run: danbing-tk reads its input in batches and stops
 * reading while it aligns a batch; without a buffer the shared crcthin pass stalls every other
 * depth's danbing-tk meanwhile (one 64 KB pipe each), so the runs go one after another.
 *
 *   gcc -O2 -pthread -o membuf membuf.c
 *   ... | membuf [SIZE_GiB] | danbing-tk -fq /dev/stdin ...
 */
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static char *buf;
static size_t cap, head, tail, used;   /* head: next write, tail: next read */
static int eof;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t can_read = PTHREAD_COND_INITIALIZER, can_write = PTHREAD_COND_INITIALIZER;
#define CHUNK (1 << 20)

static void *reader(void *arg) {
    (void)arg;
    for (;;) {
        pthread_mutex_lock(&mu);
        while (cap - used < CHUNK) pthread_cond_wait(&can_write, &mu);
        size_t room = cap - head < cap - used ? cap - head : cap - used;
        if (room > CHUNK) room = CHUNK;
        size_t at = head;
        pthread_mutex_unlock(&mu);
        ssize_t n = read(0, buf + at, room);
        pthread_mutex_lock(&mu);
        if (n <= 0) { eof = 1; pthread_cond_signal(&can_read); pthread_mutex_unlock(&mu); return NULL; }
        head = (head + n) % cap; used += n;
        pthread_cond_signal(&can_read);
        pthread_mutex_unlock(&mu);
    }
}

int main(int argc, char **argv) {
    cap = (size_t)((argc > 1 ? atof(argv[1]) : 4.0) * 1073741824.0);
    if (cap < 2 * CHUNK) cap = 2 * CHUNK;
    buf = malloc(cap);
    if (!buf) { perror("membuf"); return 1; }
    pthread_t t;
    pthread_create(&t, NULL, reader, NULL);
    for (;;) {
        pthread_mutex_lock(&mu);
        while (used == 0 && !eof) pthread_cond_wait(&can_read, &mu);
        if (used == 0 && eof) { pthread_mutex_unlock(&mu); break; }
        size_t n = cap - tail < used ? cap - tail : used;
        if (n > CHUNK) n = CHUNK;
        size_t at = tail;
        pthread_mutex_unlock(&mu);
        size_t off = 0;
        while (off < n) {
            ssize_t w = write(1, buf + at + off, n - off);
            if (w <= 0) { perror("membuf write"); return 1; }
            off += w;
        }
        pthread_mutex_lock(&mu);
        tail = (tail + n) % cap; used -= n;
        pthread_cond_signal(&can_write);
        pthread_mutex_unlock(&mu);
    }
    pthread_join(t, NULL);
    return 0;
}
