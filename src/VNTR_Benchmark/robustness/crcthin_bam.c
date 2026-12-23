/* crcthin_bam: crcthin's rule (vntrlen/extract.py _Downsampled: keep a read for an output when
   crc32(seed_string + read_name) < floor(fraction * 2^32); both mates share the name) on BAM records,
   without SAM text: reads BAM/CRAM from IN ('-' = stdin), writes one BAM (compression level 1) per
   fraction, all through one htslib thread pool.

   usage: crcthin_bam IN SEED THREADS FRAC1 OUT1 [FRAC2 OUT2 ...]
   build: gcc -O2 -I$P/include -L$P/lib -Wl,-rpath,$P/lib -o crcthin_bam crcthin_bam.c -lhts -lz
          (P = /data/miniconda3/envs/vntr_benchmark) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
#include <htslib/sam.h>
#include <htslib/thread_pool.h>

#define MAXO 16
int main(int argc, char **argv) {
    if (argc < 6 || (argc - 4) % 2) {
        fprintf(stderr, "usage: crcthin_bam IN SEED THREADS FRAC OUT [FRAC OUT ...]\n"); return 1; }
    const char *seed = argv[2];
    int nthr = atoi(argv[3]), n = (argc - 4) / 2;
    htsThreadPool tp = {NULL, 0};
    if (nthr > 0) { tp.pool = hts_tpool_init(nthr); }
    samFile *in = sam_open(argv[1], "r");
    if (!in) { perror(argv[1]); return 1; }
    if (tp.pool) hts_set_opt(in, HTS_OPT_THREAD_POOL, &tp);
    sam_hdr_t *h = sam_hdr_read(in);
    if (!h) { fprintf(stderr, "cannot read header\n"); return 1; }
    unsigned long long cut[MAXO]; samFile *out[MAXO];
    for (int i = 0; i < n; i++) {
        cut[i] = (unsigned long long)(atof(argv[4 + 2 * i]) * 4294967296.0);
        out[i] = sam_open(argv[5 + 2 * i], "wb1");
        if (!out[i]) { perror(argv[5 + 2 * i]); return 1; }
        if (tp.pool) hts_set_opt(out[i], HTS_OPT_THREAD_POOL, &tp);
        if (sam_hdr_write(out[i], h) < 0) { fprintf(stderr, "header write failed\n"); return 1; }
    }
    uLong base = crc32(crc32(0L, Z_NULL, 0), (const Bytef *)seed, strlen(seed));
    bam1_t *b = bam_init1();
    long long nin = 0, nout[MAXO] = {0};
    int r;
    while ((r = sam_read1(in, h, b)) >= 0) {
        const char *nm = bam_get_qname(b);
        uLong c = crc32(base, (const Bytef *)nm, strlen(nm));
        nin++;
        for (int i = 0; i < n; i++)
            if (c < cut[i]) {
                if (sam_write1(out[i], h, b) < 0) { fprintf(stderr, "write failed\n"); return 1; }
                nout[i]++;
            }
    }
    if (r < -1) { fprintf(stderr, "read error %d\n", r); return 1; }
    for (int i = 0; i < n; i++) {
        if (sam_close(out[i]) < 0) { fprintf(stderr, "close failed\n"); return 1; }
        fprintf(stderr, "%s\t%lld of %lld\n", argv[5 + 2 * i], nout[i], nin);
    }
    sam_close(in); bam_destroy1(b); sam_hdr_destroy(h);
    if (tp.pool) hts_tpool_destroy(tp.pool);
    return 0;
}
