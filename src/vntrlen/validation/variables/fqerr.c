/* fqerr: add reading errors of ONE kind to FASTQ reads (section 8 step 2 of variable_decomposition_plan.md).

   usage: fqerr MODE A B < in.fq > out.fq
     MODE sub    A = wrong-base rate at every position (B unused)
     MODE ramp   wrong-base rate rising along the read: rate(c) = A + (B - A) * (c / (L - 1))^2,
                 c = cycle 0..L-1 (A at the first base, B at the last)
     MODE hp     A = chance per base of a run of one letter (>= 4 long) to gain or lose one copy of its letter
                 (half gain, half lose); the read keeps its length: after a gain the last base is dropped, after a
                 loss the read ends one base early (real reads behave the same way)
     MODE none   copy unchanged (the twin goes through the same pipe)
   The random draws depend only on the read name and its mate number (both mates of a pair differ), so a level is
   the same every time it is made.  A wrong base is one of the other three letters, evenly; qualities are left
   as they are (vntrlen does not use them, BWA-MEM does not either).
   Build: gcc -O2 -o fqerr fqerr.c -lz */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
#include <stdint.h>

static uint64_t s;
static inline uint64_t next(void) { /* splitmix64 */
    uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline double unif(void) { return (next() >> 11) * (1.0 / 9007199254740992.0); }

static const char OTHER[4][3] = {{'C', 'G', 'T'}, {'A', 'G', 'T'}, {'A', 'C', 'T'}, {'A', 'C', 'G'}};
static int code(char b) { switch (b) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; } return -1; }

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: fqerr sub|ramp|hp|none A B\n"); return 1; }
    const char *mode = argv[1];
    double A = atof(argv[2]), B = atof(argv[3]);
    char *l[4] = {NULL, NULL, NULL, NULL}; size_t cap[4] = {0, 0, 0, 0}; ssize_t ln[4];
    char *buf = malloc(1 << 16), *qb = malloc(1 << 16);
    setvbuf(stdin, NULL, _IOFBF, 1 << 22);
    setvbuf(stdout, NULL, _IOFBF, 1 << 22);
    long mate = 0;
    for (;;) {
        int j;
        for (j = 0; j < 4; j++) { ln[j] = getline(&l[j], &cap[j], stdin); if (ln[j] <= 0) break; }
        if (j == 0) break;
        if (j < 4) { fprintf(stderr, "fqerr: truncated record\n"); return 1; }
        /* seed: read name (up to whitespace) + record parity (interleaved pairs: mate 1, mate 2) */
        size_t k = 1; while (k < (size_t)ln[0] && l[0][k] != ' ' && l[0][k] != '\t' && l[0][k] != '\n') k++;
        s = crc32(crc32(0L, Z_NULL, 0), (const Bytef *)l[0] + 1, k - 1) * 0x100000001B3ULL + (mate++ & 1) + 7;
        char *q = l[1], *qq = l[3];
        int L = (int)ln[1]; if (L > 0 && q[L - 1] == '\n') L--;
        if (strcmp(mode, "sub") == 0 || strcmp(mode, "ramp") == 0) {
            int ramp = mode[0] == 'r';
            for (int c = 0; c < L; c++) {
                double p = ramp ? A + (B - A) * ((double)c / (L > 1 ? L - 1 : 1)) * ((double)c / (L > 1 ? L - 1 : 1)) : A;
                if (unif() < p) { int x = code(q[c]); if (x >= 0) q[c] = OTHER[x][next() % 3]; }
            }
        } else if (strcmp(mode, "hp") == 0) {
            int o = 0, c = 0, done = 0;
            while (c < L) {
                int e = c; while (e + 1 < L && q[e + 1] == q[c]) e++;
                int run = e - c + 1;
                for (int t = c; t <= e; t++) { buf[o] = q[t]; qb[o] = qq[t]; o++; }
                if (!done && run >= 4 && q[c] != 'N' && unif() < A * run) {
                    done = 1;                         /* at most one event per read keeps it simple */
                    if (next() & 1) { buf[o] = q[c]; qb[o] = qq[e]; o++; }   /* gain one copy */
                    else o--;                                                /* lose one copy */
                }
                c = e + 1;
            }
            if (o > L) o = L;
            memcpy(q, buf, o); memcpy(qq, qb, o);
            q[o] = '\n'; q[o + 1] = 0; qq[o] = '\n'; qq[o + 1] = 0;
            ln[1] = ln[3] = o + 1;
        } else if (strcmp(mode, "none") != 0) { fprintf(stderr, "fqerr: unknown mode %s\n", mode); return 1; }
        for (j = 0; j < 4; j++) fwrite(l[j], 1, ln[j], stdout);
    }
    return 0;
}
