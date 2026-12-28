/* fqroute: cut and/or thin FASTQ reads into several outputs in one pass.

   usage: fqroute SEED LEN1 FRAC1 OUT1 [LEN2 FRAC2 OUT2 ...] < reads.fq
   Each 4-line record is written to output i when crc32(SEED + read name) < floor(FRACi * 2^32)
   (vntrlen's read-pair thinning rule, extract._Downsampled; read name = header without '@' up to
   the first whitespace or a trailing /1 or /2, so both mates of a pair go together), with its sequence and
   quality cut to their first LENi bases (the 3' end is removed; 0 = no cut).
   An output may be '-' (stdout) or a FIFO.  Build: gcc -O2 -o fqroute fqroute.c -lz */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#define MAXO 16
int main(int argc, char **argv) {
    if (argc < 5 || (argc - 2) % 3) {
        fprintf(stderr, "usage: fqroute SEED LEN FRAC OUT [LEN FRAC OUT ...]\n");
        return 1;
    }
    const char *seed = argv[1];
    int n = (argc - 2) / 3;
    unsigned long long cut[MAXO]; FILE *out[MAXO]; long len_[MAXO];
    for (int i = 0; i < n; i++) {
        len_[i] = atol(argv[2 + 3 * i]);
        cut[i] = (unsigned long long)(atof(argv[3 + 3 * i]) * 4294967296.0);
        const char *p = argv[4 + 3 * i];
        out[i] = strcmp(p, "-") == 0 ? stdout : fopen(p, "w");
        if (!out[i]) { perror(p); return 1; }
        setvbuf(out[i], NULL, _IOFBF, 1 << 22);
    }
    uLong base = crc32(0L, Z_NULL, 0);
    base = crc32(base, (const Bytef *)seed, strlen(seed));
    char *l[4] = {NULL, NULL, NULL, NULL}; size_t cap[4] = {0, 0, 0, 0}; ssize_t ln[4];
    setvbuf(stdin, NULL, _IOFBF, 1 << 22);
    for (;;) {
        int j;
        for (j = 0; j < 4; j++) { ln[j] = getline(&l[j], &cap[j], stdin); if (ln[j] <= 0) break; }
        if (j == 0) break;
        if (j < 4) { fprintf(stderr, "fqroute: truncated record\n"); return 1; }
        char *nm = l[0] + 1;
        size_t k = strcspn(nm, " \t\n");
        if (k > 2 && nm[k - 2] == '/' && (nm[k - 1] == '1' || nm[k - 1] == '2')) k -= 2;
        uLong c = crc32(base, (const Bytef *)nm, k);
        for (int i = 0; i < n; i++) {
            if (c >= cut[i]) continue;
            for (int r = 0; r < 4; r++) {
                ssize_t s = ln[r];
                if (r == 1 || r == 3) {                /* sequence and quality: cut */
                    s -= (l[r][ln[r] - 1] == '\n');
                    if (len_[i] > 0 && s > len_[i]) s = len_[i];
                    fwrite(l[r], 1, s, out[i]); fputc('\n', out[i]);
                } else fwrite(l[r], 1, s, out[i]);
            }
        }
    }
    for (int i = 0; i < n; i++) if (fclose(out[i])) { perror("fqroute: write"); return 1; }
    return 0;
}
