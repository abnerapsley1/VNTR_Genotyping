/* crcthin: route reads to several outputs by vntrlen's read-name thinning rule
   (vntrlen/extract.py _Downsampled): a read is kept for an output when
   crc32(seed_string + read_name) < floor(fraction * 2^32). Both mates share the name, so pairs stay together.

   usage: crcthin sam|fastq SEED FRAC1 OUT1 [FRAC2 OUT2 ...] < input
   sam:   SAM text (header lines '@' copied to every output); name = field 1
   fastq: 4-line records; name = header without '@', up to the first whitespace
   An output may be a FIFO. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#define MAXO 16
int main(int argc, char **argv) {
    if (argc < 5 || (argc - 3) % 2) { fprintf(stderr, "usage: crcthin sam|fastq SEED FRAC OUT [FRAC OUT ...]\n"); return 1; }
    int fq = strcmp(argv[1], "fastq") == 0;
    const char *seed = argv[2];
    int n = (argc - 3) / 2;
    unsigned long long cut[MAXO]; FILE *out[MAXO];
    for (int i = 0; i < n; i++) {
        double f = atof(argv[3 + 2 * i]);
        cut[i] = (unsigned long long)(f * 4294967296.0);   /* int(frac * 2**32), as Python */
        out[i] = fopen(argv[4 + 2 * i], "w");
        if (!out[i]) { perror(argv[4 + 2 * i]); return 1; }
        setvbuf(out[i], NULL, _IOFBF, 1 << 22);
    }
    uLong base = crc32(0L, Z_NULL, 0);
    base = crc32(base, (const Bytef *)seed, strlen(seed));
    char *line = NULL, *rec = malloc(1 << 20); size_t cap = 0; ssize_t len;
    setvbuf(stdin, NULL, _IOFBF, 1 << 22);
    while ((len = getline(&line, &cap, stdin)) > 0) {
        if (!fq && line[0] == '@') { for (int i = 0; i < n; i++) fputs(line, out[i]); continue; }
        size_t rl = 0;
        char *nm = fq ? line + 1 : line;
        size_t k = strcspn(nm, fq ? " \t\n" : "\t\n");
        uLong c = crc32(base, (const Bytef *)nm, k);
        memcpy(rec, line, len); rl = len;
        if (fq) for (int j = 0; j < 3; j++) { len = getline(&line, &cap, stdin); if (len <= 0) break; memcpy(rec + rl, line, len); rl += len; }
        for (int i = 0; i < n; i++) if (c < cut[i]) fwrite(rec, 1, rl, out[i]);
    }
    for (int i = 0; i < n; i++) fclose(out[i]);
    return 0;
}
