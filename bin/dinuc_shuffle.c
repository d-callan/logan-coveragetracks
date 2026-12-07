/* dinuc_shuffle.c — fast dinucleotide-preserving shuffle for whole genomes.
 *
 * Same algorithm as bin/dinuc_controls.py (greedy Eulerian-ish walk with
 * restart rejection sampling), reimplemented in C because the Python version
 * is unworkable at 144Mbp panel scale. Preserves EXACT dinucleotide counts
 * by construction (every edge of the dinucleotide multigraph used once).
 * NOT a uniform Altschul-Erickson sample — composition control is what
 * matters, documented in the Python original.
 *
 * N-handling: sequence is split into ACGT-only segments at N (and any
 * non-ACGT) characters; each segment shuffled independently, non-ACGT
 * positions kept fixed in place. This preserves the assembly's gap structure
 * exactly — desirable because the N-run plateau artifact then affects
 * control and target identically and cancels in comparison.
 *
 * Usage: dinuc_shuffle <in.fa> <out.fa> [seed]
 * Output records are named DCTRL_<original name>.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned long long rng_state = 42;
static unsigned long long xorshift(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}

/* base index: A=0 C=1 G=2 T=3, other=-1 */
static inline int bidx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
    }
    return -1;
}
static const char BCHAR[] = "ACGT";

/* shuffle one ACGT segment in-place into out buffer.
 * edges: counts[from][to]; the walk consumes edges.
 * returns 1 on success, 0 on failure after max_restarts. */
static int shuffle_segment(const char *seg, long len, char *out, int max_restarts) {
    if (len < 2) { memcpy(out, seg, len); return 1; }
    static long cnt[4][4];
    memset(cnt, 0, sizeof(cnt));
    for (long i = 0; i + 1 < len; i++)
        cnt[bidx(seg[i])][bidx(seg[i + 1])]++;

    /* edge lists: preallocate flat storage per source base */
    long total_edges = len - 1;
    char *pool_store = malloc(total_edges * 4 > 0 ? total_edges : 1);
    if (!pool_store) return 0;
    char *pool_ptr[4];
    long pool_len[4], pool_pos[4];
    /* layout: four contiguous regions */
    {
        long off = 0;
        for (int b = 0; b < 4; b++) {
            long n = 0;
            for (int t = 0; t < 4; t++) n += cnt[b][t];
            pool_len[b] = n;
            pool_ptr[b] = pool_store + off;
            off += n > 0 ? n : 0;
        }
        /* fill: edges grouped by target in original multiset counts.
         * order within doesn't matter — we fisher-yates shuffle anyway */
        long fill_pos[4] = {0, 0, 0, 0};
        for (int b = 0; b < 4; b++) {
            long base_off = pool_ptr[b] - pool_store;
            (void)base_off;
            for (int t = 0; t < 4; t++)
                for (long x = 0; x < cnt[b][t]; x++)
                    pool_ptr[b][fill_pos[b]++] = (char)t;
        }
    }

    int start = bidx(seg[0]);
    for (int attempt = 0; attempt < max_restarts; attempt++) {
        /* fresh fisher-yates shuffle of each pool */
        for (int b = 0; b < 4; b++) {
            for (long i = pool_len[b] - 1; i > 0; i--) {
                long j = (long)(xorshift() % (unsigned long long)(i + 1));
                char tmp = pool_ptr[b][i];
                pool_ptr[b][i] = pool_ptr[b][j];
                pool_ptr[b][j] = tmp;
            }
            pool_pos[b] = pool_len[b]; /* pop from end */
        }
        long oi = 0;
        out[oi++] = BCHAR[start];
        int cur = start, ok = 1;
        for (long step = 0; step < total_edges; step++) {
            if (pool_pos[cur] <= 0) { ok = 0; break; }
            int nxt = (int)pool_ptr[cur][--pool_pos[cur]];
            out[oi++] = BCHAR[nxt];
            cur = nxt;
        }
        if (ok) { free(pool_store); return 1; }
    }
    free(pool_store);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: %s in.fa out.fa [seed]\n", argv[0]);
        return 2;
    }
    if (argc > 3) rng_state = strtoull(argv[3], NULL, 10);

    FILE *in = fopen(argv[1], "r");
    if (!in) { perror("open input"); return 1; }
    FILE *outf = fopen(argv[2], "w");
    if (!outf) { perror("open output"); return 1; }

    /* read whole fasta: panel is ~150MB, fine in memory */
    fseek(in, 0, SEEK_END);
    long fsz = ftell(in);
    fseek(in, 0, SEEK_SET);
    char *data = malloc(fsz + 1);
    if (!data) { fprintf(stderr, "oom\n"); return 1; }
    if (fread(data, 1, fsz, in) != (size_t)fsz) { fprintf(stderr, "read err\n"); return 1; }
    fclose(in);

    char name[4096] = "";
    /* sequence accumulation buffer: max record len — allocate generously */
    char *seq = malloc(fsz + 1);
    char *shuf = malloc(fsz + 1);
    long slen = 0;
    int in_header = 1;
    long nrecords = 0;

    /* process streaming line by line over the in-memory copy */
    long pos = 0;
    int have_record = 0;

    while (pos < fsz) {
        /* find end of line */
        long eol = pos;
        while (eol < fsz && data[eol] != '\n') eol++;
        long linelen = eol - pos;
        char *line = data + pos;
        if (linelen > 0 && line[linelen - 1] == '\r') linelen--;

        if (linelen > 0 && line[0] == '>') {
            /* flush previous record */
            if (have_record) {
                fprintf(outf, ">DCTRL_%s\n", name);
                /* shuffle segments between non-ACGT chars */
                long seg_start = -1;
                for (long i = 0; i <= slen; i++) {
                    int valid = (i < slen) && bidx(seq[i]) >= 0;
                    if (valid && seg_start < 0) seg_start = i;
                    if (!valid && seg_start >= 0) {
                        long L = i - seg_start;
                        if (!shuffle_segment(seq + seg_start, L, shuf + seg_start, 200)) {
                            fprintf(stderr, "warning: no Eulerian walk in segment of %s — copying verbatim\n", name);
                            memcpy(shuf + seg_start, seq + seg_start, L);
                        }
                        seg_start = -1;
                    }
                    if (i < slen && bidx(seq[i]) < 0) shuf[i] = seq[i];
                }
                for (long i = 0; i < slen; i += 60) {
                    long w = slen - i < 60 ? slen - i : 60;
                    fwrite(shuf + i, 1, w, outf);
                    fputc('\n', outf);
                }
                nrecords++;
                if (nrecords % 20 == 0) fprintf(stderr, "%ld records shuffled\n", nrecords);
            }
            /* parse new name (first token) */
            int ni = 0;
            for (long c = 1; c < linelen && line[c] != ' ' && line[c] != '\t' && ni < 4000; c++)
                name[ni++] = line[c];
            name[ni] = 0;
            slen = 0;
            have_record = 1;
        } else if (have_record) {
            for (long c = 0; c < linelen; c++) {
                char ch = line[c];
                if (ch >= 'a' && ch <= 'z') ch -= 32;
                seq[slen++] = ch;
            }
        }
        (void)in_header;
        pos = eol + 1;
    }
    /* final record */
    if (have_record) {
        fprintf(outf, ">DCTRL_%s\n", name);
        long seg_start = -1;
        for (long i = 0; i <= slen; i++) {
            int valid = (i < slen) && bidx(seq[i]) >= 0;
            if (valid && seg_start < 0) seg_start = i;
            if (!valid && seg_start >= 0) {
                long L = i - seg_start;
                if (!shuffle_segment(seq + seg_start, L, shuf + seg_start, 200)) {
                    fprintf(stderr, "warning: no Eulerian walk in segment of %s — copying verbatim\n", name);
                    memcpy(shuf + seg_start, seq + seg_start, L);
                }
                seg_start = -1;
            }
            if (i < slen && bidx(seq[i]) < 0) shuf[i] = seq[i];
        }
        for (long i = 0; i < slen; i += 60) {
            long w = slen - i < 60 ? slen - i : 60;
            fwrite(shuf + i, 1, w, outf);
            fputc('\n', outf);
        }
        nrecords++;
    }
    fclose(outf);
    fprintf(stderr, "done: %ld records\n", nrecords);
    return 0;
}
