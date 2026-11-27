/* SPDX-License-Identifier: Apache-2.0
 * ref/omega_dna_ref.c: Exact bit-for-bit C99 reference implementation of omega-dna
 * for head-to-head benchmarking (gcc -O3 -mcpu=native) and clinical variant +
 * FIPS 180-4 SHA-256 Merkle Chain-of-Custody parity verification.
 */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define DNA_REF_LEN       65536u
#define DNA_REF_WORDS     2048u
#define DNA_READ_LEN      128u
#define DNA_READ_WORDS    4u
#define DNA_N_LOCI        1024u
#define DNA_LOCUS_BP      64u
#define DNA_READS_PER_LOC 100u
#define DNA_N_READS       102400u
#define DNA_MAX_POS       65408u
#define DNA_HT_SIZE       65536u
#define DNA_EMPTY         0xffffffffu
#define DNA_DIRTY_START   320u
#define DNA_DIRTY_COUNT   51u

static uint64_t g_rng;
static uint64_t g_ref[DNA_REF_WORDS];
static uint8_t  g_true_snp[DNA_REF_LEN];
static uint64_t g_reads[DNA_N_READS * DNA_READ_WORDS];
static uint64_t g_delta_reads[DNA_DIRTY_COUNT * DNA_READS_PER_LOC * DNA_READ_WORDS];
static uint32_t g_ht_hd[DNA_HT_SIZE];
static uint32_t g_ht_nx[DNA_REF_LEN];
static uint32_t g_ht_km[DNA_REF_LEN];
static uint32_t g_rpos[DNA_N_READS];
static int32_t  g_rsco[DNA_N_READS];
static uint8_t  g_rfl[DNA_N_READS];
static uint32_t g_pile[DNA_REF_LEN * 4u];
static uint64_t g_call[DNA_REF_LEN];
static uint8_t  g_mtree[2048u * 32u];
static uint8_t  g_dirty[DNA_N_LOCI];
static uint8_t  g_ndirty[2048u];
static uint8_t  g_init_root[32];
static uint8_t  g_saved_root[32];
static uint64_t g_saved_call[DNA_REF_LEN];
static uint32_t g_saved_pile[DNA_REF_LEN * 4u];
static uint8_t  g_leaf_buf[524288u];

static uint64_t g_hash_ops = 0;
static uint64_t g_delta_loci_touched = 0;
static uint64_t g_delta_merkle_nodes = 0;

static inline uint64_t mono_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
}

/* --- Standalone FIPS 180-4 SHA-256 --- */
static const uint32_t SHA256_K[64] = {
    0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
    0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
    0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
    0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
    0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
    0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
    0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
    0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffau,0xa4506cebu,0xbef9a3f7u,0xc67178f2u
};

static inline uint32_t rotr32(uint32_t x, uint32_t n) {
    return (x >> n) | (x << (32u - n));
}

static void sha256_block(uint32_t h[8], const uint8_t blk[64]) {
    uint32_t w[64];
    for (int t = 0; t < 16; t++) {
        w[t] = ((uint32_t)blk[t*4] << 24) | ((uint32_t)blk[t*4+1] << 16) |
               ((uint32_t)blk[t*4+2] << 8) | (uint32_t)blk[t*4+3];
    }
    for (int t = 16; t < 64; t++) {
        uint32_t s0 = rotr32(w[t-15], 7) ^ rotr32(w[t-15], 18) ^ (w[t-15] >> 3);
        uint32_t s1 = rotr32(w[t-2], 17) ^ rotr32(w[t-2], 19) ^ (w[t-2] >> 10);
        w[t] = w[t-16] + s0 + w[t-7] + s1;
    }
    uint32_t a=h[0], b=h[1], c=h[2], d=h[3], e=h[4], f=h[5], g=h[6], hh=h[7];
    for (int t = 0; t < 64; t++) {
        uint32_t S1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = hh + S1 + ch + SHA256_K[t] + w[t];
        uint32_t S0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        hh = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    h[0]+=a; h[1]+=b; h[2]+=c; h[3]+=d; h[4]+=e; h[5]+=f; h[6]+=g; h[7]+=hh;
}

static void sha256_all(const uint8_t *data, size_t n, uint8_t dig[32]) {
    uint32_t h[8] = {
        0x6a09e667u,0xbb67ae85u,0x3c6ef372u,0xa54ff53au,
        0x510e527fu,0x9b05688cu,0x1f83d9abu,0x5be0cd19u
    };
    size_t nb = n / 64u;
    for (size_t b = 0; b < nb; b++) {
        sha256_block(h, data + b * 64u);
    }
    uint8_t pad[128];
    memset(pad, 0, sizeof(pad));
    size_t r = n % 64u;
    memcpy(pad, data + nb * 64u, r);
    pad[r] = 0x80u;
    size_t e = (r >= 56u) ? 128u : 64u;
    uint64_t bits = (uint64_t)n * 8ull;
    for (int j = 0; j < 8; j++) {
        pad[e - 1 - (size_t)j] = (uint8_t)((bits >> (j * 8)) & 0xffu);
    }
    sha256_block(h, pad);
    if (e == 128u) sha256_block(h, pad + 64u);
    for (int j = 0; j < 8; j++) {
        dig[j*4+0] = (uint8_t)((h[j] >> 24) & 0xffu);
        dig[j*4+1] = (uint8_t)((h[j] >> 16) & 0xffu);
        dig[j*4+2] = (uint8_t)((h[j] >> 8) & 0xffu);
        dig[j*4+3] = (uint8_t)(h[j] & 0xffu);
    }
}

/* --- SplitMix64 --- */
static inline uint64_t rng_next(void) {
    g_rng += 0x9e3779b97f4a7c15ull;
    uint64_t z = g_rng;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
}

static inline uint64_t dna_ref_base(uint64_t pos) {
    return (g_ref[pos >> 5] >> ((pos & 31u) * 2u)) & 3ull;
}

static void dna_gen_ref(void) {
    g_rng = 0x51a07d4a20260001ull;
    for (uint64_t w = 0; w < DNA_REF_WORDS; w++) g_ref[w] = rng_next();
    memset(g_true_snp, 0, sizeof(g_true_snp));
    for (uint64_t p = 0; p < DNA_REF_LEN; p++) {
        uint64_t r = rng_next();
        if ((r & 255ull) == 0) {
            uint64_t mut = ((r >> 8) % 3ull) + 1ull;
            uint64_t het = (r >> 16) & 1ull;
            g_true_snp[p] = (uint8_t)(mut | (het << 7));
        }
    }
}

static inline uint64_t dna_patient_base(uint64_t pos, uint64_t rid) {
    uint64_t b = dna_ref_base(pos);
    uint64_t tag = g_true_snp[pos];
    if (tag == 0) return b;
    uint64_t mut = tag & 3ull;
    if ((tag & 128ull) && ((rid & 1ull) == 0)) return b;
    return b ^ mut;
}

static void dna_gen_one_read(uint64_t rid, uint64_t loc, int is_indel) {
    uint8_t tmp[128];
    uint64_t r0 = rng_next();
    uint64_t origin = loc * 64ull + (r0 & 63ull);
    if (origin > DNA_MAX_POS) origin = DNA_MAX_POS;
    for (uint64_t j = 0; j < 128u; j++) {
        tmp[j] = (uint8_t)dna_patient_base(origin + j, rid);
    }
    if (is_indel) {
        uint64_t cut = ((r0 >> 8) & 31ull) + 48ull;
        uint64_t kind = (r0 >> 16) & 1ull;
        if (kind == 0) {
            for (uint64_t j = cut; j < 128u; j++) {
                uint64_t src = origin + j + 1ull;
                tmp[j] = (src < DNA_REF_LEN) ? (uint8_t)dna_patient_base(src, rid) : 0;
            }
        } else {
            for (uint64_t j = 127u; j > cut; j--) tmp[j] = tmp[j - 1u];
            tmp[cut] = (uint8_t)((r0 >> 24) & 3ull);
        }
    } else {
        uint64_t ecnt = (r0 >> 8) % 3ull;
        for (uint64_t e = 0; e < ecnt; e++) {
            uint64_t re = rng_next();
            uint64_t epos = re & 127ull;
            uint64_t emut = ((re >> 8) % 3ull) + 1ull;
            tmp[epos] = (uint8_t)(tmp[epos] ^ emut);
        }
    }
    uint64_t bidx = rid * 4ull;
    for (uint64_t w = 0; w < 4u; w++) {
        uint64_t word = 0;
        for (uint64_t j = 0; j < 32u; j++) {
            word |= ((uint64_t)tmp[w * 32u + j]) << (j * 2u);
        }
        g_reads[bidx + w] = word;
    }
}

static void dna_gen_reads(void) {
    g_rng = 0x51a07d4a20260002ull;
    for (uint64_t loc = 0; loc < DNA_N_LOCI; loc++) {
        for (uint64_t i = 0; i < DNA_READS_PER_LOC; i++) {
            dna_gen_one_read(loc * 100ull + i, loc, (i >= 98u));
        }
    }
}

static void dna_prep_5pct_reseq(void) {
    g_true_snp[20812] = 2;
    g_true_snp[21659] = 131;
    g_true_snp[22569] = 1;
    g_true_snp[23443] = 129;
    g_rng = 0x51a07d4a20260003ull;
    for (uint64_t d = 0; d < DNA_DIRTY_COUNT; d++) {
        uint64_t loc = DNA_DIRTY_START + d;
        for (uint64_t i = 0; i < DNA_READS_PER_LOC; i++) {
            uint64_t rid = loc * 100ull + i;
            dna_gen_one_read(rid, loc, (i >= 98u));
            memcpy(&g_delta_reads[(d * 100ull + i) * 4ull], &g_reads[rid * 4ull], 32);
        }
    }
}

static void dna_install_5pct_reads(void) {
    for (uint64_t d = 0; d < DNA_DIRTY_COUNT; d++) {
        uint64_t loc = DNA_DIRTY_START + d;
        for (uint64_t i = 0; i < DNA_READS_PER_LOC; i++) {
            memcpy(&g_reads[(loc * 100ull + i) * 4ull],
                   &g_delta_reads[(d * 100ull + i) * 4ull], 32);
        }
    }
}

/* --- k=16 Rolling K-mer Index --- */
static void dna_build_index(void) {
    for (uint64_t i = 0; i < DNA_HT_SIZE; i++) g_ht_hd[i] = DNA_EMPTY;
    uint32_t kmer = 0;
    for (uint64_t p = 0; p < DNA_REF_LEN; p++) {
        uint32_t b = (uint32_t)dna_ref_base(p);
        kmer = (kmer >> 2) | (b << 30);
        if (p >= 15u) {
            uint32_t pos = (uint32_t)(p - 15u);
            g_ht_km[pos] = kmer;
            uint32_t h = (uint32_t)(kmer * 2654435761u) >> 16;
            g_ht_nx[pos] = g_ht_hd[h];
            g_ht_hd[h] = pos;
        }
    }
}

static inline uint64_t dna_word_mm(uint64_t rw, uint64_t tw) {
    uint64_t d = rw ^ tw;
    uint64_t m = (d | (d >> 1)) & 0x5555555555555555ull;
    m = (m & 0x3333333333333333ull) + ((m >> 2) & 0x3333333333333333ull);
    m = (m + (m >> 4)) & 0x0f0f0f0f0f0f0f0full;
    return (m * 0x0101010101010101ull) >> 56;
}

static inline uint64_t dna_eval_gapless(uint64_t rid, uint64_t cand) {
    const uint64_t *r = &g_reads[rid * 4ull];
    uint64_t wi = cand >> 5;
    uint64_t sh = (cand & 31u) * 2u;
    if (sh == 0) {
        return dna_word_mm(r[0], g_ref[wi]) + dna_word_mm(r[1], g_ref[wi+1]) +
               dna_word_mm(r[2], g_ref[wi+2]) + dna_word_mm(r[3], g_ref[wi+3]);
    }
    uint64_t rsh = 64u - sh;
    uint64_t r0 = g_ref[wi], r1 = g_ref[wi+1], r2 = g_ref[wi+2], r3 = g_ref[wi+3], r4 = g_ref[wi+4];
    return dna_word_mm(r[0], (r0 >> sh) | (r1 << rsh)) +
           dna_word_mm(r[1], (r1 >> sh) | (r2 << rsh)) +
           dna_word_mm(r[2], (r2 >> sh) | (r3 << rsh)) +
           dna_word_mm(r[3], (r3 >> sh) | (r4 << rsh));
}

static uint64_t my_edit_dist128(uint64_t rid, uint64_t cand) {
    uint64_t peq[8] = {0};
    const uint64_t *rw = &g_reads[rid * 4ull];
    for (uint64_t j = 0; j < 32u; j++) {
        peq[(rw[0] >> (j*2)) & 3u] |= (1ull << j);
        peq[(rw[1] >> (j*2)) & 3u] |= (1ull << (j + 32u));
        peq[4u + ((rw[2] >> (j*2)) & 3u)] |= (1ull << j);
        peq[4u + ((rw[3] >> (j*2)) & 3u)] |= (1ull << (j + 32u));
    }
    uint64_t wstart = (cand >= 4u) ? (cand - 4u) : 0u;
    if (wstart > 65400u) wstart = 65400u;
    uint64_t pv0 = ~0ull, mv0 = 0ull, pv1 = ~0ull, mv1 = 0ull;
    uint64_t sc = 128u, best = 128u;
    for (uint64_t j = 0; j < 136u; j++) {
        uint64_t ch = dna_ref_base(wstart + j);
        uint64_t eq = peq[ch];
        uint64_t xv = eq | mv0;
        uint64_t xh = (((eq & pv0) + pv0) ^ pv0) | eq;
        uint64_t ph = mv0 | ~(xh | pv0);
        uint64_t mh = pv0 & xh;
        uint64_t pout = (ph >> 63) & 1ull;
        uint64_t mout = (mh >> 63) & 1ull;
        ph <<= 1; mh <<= 1;
        pv0 = mh | ~(xv | ph);
        mv0 = ph & xv;

        uint64_t eq1 = peq[4u + ch];
        uint64_t xv1 = eq1 | mv1;
        if (mout) eq1 |= 1ull;
        uint64_t xh1 = (((eq1 & pv1) + pv1) ^ pv1) | eq1;
        uint64_t ph1 = mv1 | ~(xh1 | pv1);
        uint64_t mh1 = pv1 & xh1;
        if ((ph1 >> 63) & 1ull) sc++;
        else if ((mh1 >> 63) & 1ull) sc--;
        ph1 = (ph1 << 1) | pout;
        mh1 = (mh1 << 1) | mout;
        pv1 = mh1 | ~(xv1 | ph1);
        mv1 = ph1 & xv1;
        if (sc < best) best = sc;
    }
    return best;
}

static int32_t sw_banded_score(uint64_t rid, uint64_t cand) {
    uint8_t rbuf[128], tbuf[136];
    const uint64_t *rw = &g_reads[rid * 4ull];
    for (uint64_t w = 0; w < 4u; w++) {
        uint64_t word = rw[w];
        for (uint64_t j = 0; j < 32u; j++) rbuf[w * 32u + j] = (uint8_t)((word >> (j*2)) & 3u);
    }
    uint64_t wstart = (cand >= 4u) ? (cand - 4u) : 0u;
    if (wstart > 65400u) wstart = 65400u;
    for (uint64_t j = 0; j < 136u; j++) tbuf[j] = (uint8_t)dna_ref_base(wstart + j);

    int32_t a[9] = {0}, b[9] = {0};
    for (uint64_t r = 0; r < 128u; r++) {
        int32_t *prev = (r & 1u) ? b : a;
        int32_t *cur  = (r & 1u) ? a : b;
        uint8_t rb = rbuf[r];
        for (uint64_t d = 0; d < 9u; d++) {
            int32_t best = prev[d] + ((rb == tbuf[r + d]) ? 2 : -4);
            if (d > 0) {
                int32_t delv = cur[d - 1] - 6;
                if (delv > best) best = delv;
            }
            if (d < 8) {
                int32_t insv = prev[d + 1] - 6;
                if (insv > best) best = insv;
            }
            cur[d] = best;
        }
    }
    int32_t best = a[0];
    for (int d = 1; d < 9; d++) if (a[d] > best) best = a[d];
    return best;
}

static void dna_align_read(uint64_t rid) {
    uint32_t best_pos = DNA_EMPTY;
    int32_t  best_sc  = -1000000;
    uint8_t  best_fl  = 0;
    int done = 0;
    const uint64_t *rw = &g_reads[rid * 4ull];
    for (uint64_t s = 0; s < 8u && !done; s++) {
        uint64_t word = rw[s >> 1];
        uint32_t kmer = (s & 1u) ? (uint32_t)(word >> 32) : (uint32_t)(word & 0xffffffffu);
        uint64_t soff = s * 16ull;
        uint32_t h = (uint32_t)(kmer * 2654435761u) >> 16;
        uint32_t hit = g_ht_hd[h];
        int steps = 0;
        while (hit != DNA_EMPTY && steps < 64) {
            steps++;
            if (g_ht_km[hit] == kmer && (uint64_t)hit >= soff) {
                uint64_t cand = (uint64_t)hit - soff;
                if (cand <= DNA_MAX_POS) {
                    uint64_t mm = dna_eval_gapless(rid, cand);
                    if (mm <= 4u) {
                        int32_t sc = 256 - (int32_t)(mm * 6u);
                        if (sc > best_sc || (sc == best_sc && (uint32_t)cand < best_pos)) {
                            best_sc = sc; best_pos = (uint32_t)cand; best_fl = 1;
                        }
                        if (mm <= 2u) { done = 1; break; }
                    } else if (best_sc < 232) {
                        uint64_t ed = my_edit_dist128(rid, cand);
                        if (ed <= 10u) {
                            int32_t sc = sw_banded_score(rid, cand);
                            if (sc >= 180) {
                                if (sc > best_sc || (sc == best_sc && (uint32_t)cand < best_pos)) {
                                    best_sc = sc; best_pos = (uint32_t)cand; best_fl = 2;
                                }
                                if (sc >= 236) { done = 1; break; }
                            }
                        }
                    }
                }
            }
            hit = g_ht_nx[hit];
        }
    }
    g_rpos[rid] = best_pos;
    g_rsco[rid] = best_sc;
    g_rfl[rid]  = best_fl;
}

static inline void dna_mark_span(uint64_t pos) {
    uint64_t l0 = pos >> 6;
    uint64_t l1 = (pos + 127u) >> 6;
    g_dirty[l0] = 1;
    if (l1 > l0) g_dirty[l0 + 1u] = 1;
    if (l1 > l0 + 1u) g_dirty[l1] = 1;
}

static inline void dna_pile_add(uint64_t rid, uint64_t pos) {
    const uint64_t *rw = &g_reads[rid * 4ull];
    uint64_t p4 = pos * 4ull;
    for (uint64_t w = 0; w < 4u; w++) {
        uint64_t word = rw[w];
        for (uint64_t j = 0; j < 32u; j++) {
            g_pile[p4 + (word & 3ull)]++;
            word >>= 2;
            p4 += 4ull;
        }
    }
}

static inline void dna_pile_sub(uint64_t rid, uint64_t pos) {
    const uint64_t *rw = &g_reads[rid * 4ull];
    uint64_t p4 = pos * 4ull;
    for (uint64_t w = 0; w < 4u; w++) {
        uint64_t word = rw[w];
        for (uint64_t j = 0; j < 32u; j++) {
            g_pile[p4 + (word & 3ull)]--;
            word >>= 2;
            p4 += 4ull;
        }
    }
}

static uint64_t dna_call_base(uint64_t p) {
    uint64_t ref_b = dna_ref_base(p);
    uint64_t p4 = p * 4ull;
    uint64_t depth = 0, alt_b = 0, alt_cnt = 0;
    for (uint64_t b = 0; b < 4u; b++) {
        uint64_t cb = g_pile[p4 + b];
        depth += cb;
        if (b != ref_b && cb > alt_cnt) {
            alt_cnt = cb; alt_b = b;
        }
    }
    uint64_t flags = 0, call_b = ref_b, qual = 0;
    if (depth >= 10u) {
        flags = 4u;
        if (alt_cnt * 100u >= depth * 25u && alt_cnt >= 4u) {
            flags = (alt_cnt * 100u < depth * 75u) ? 7u : 5u;
            call_b = alt_b;
            qual = (alt_cnt * 1000u) / depth;
        } else {
            qual = ((uint64_t)g_pile[p4 + ref_b] * 1000u) / depth;
        }
        if (qual > 999u) qual = 999u;
    }
    uint64_t dc = (depth > 65535u) ? 65535u : depth;
    uint64_t ac = (alt_cnt > 65535u) ? 65535u : alt_cnt;
    return ref_b | (call_b << 2) | (flags << 4) | (dc << 8) | (ac << 24) | (qual << 40);
}

static void dna_call_locus(uint64_t loc) {
    uint64_t base = loc * 64ull;
    for (uint64_t j = 0; j < 64u; j++) g_call[base + j] = dna_call_base(base + j);
}

static inline void put_u32_le(uint8_t *dst, uint32_t v) {
    dst[0] = (uint8_t)(v & 0xffu);
    dst[1] = (uint8_t)((v >> 8) & 0xffu);
    dst[2] = (uint8_t)((v >> 16) & 0xffu);
    dst[3] = (uint8_t)((v >> 24) & 0xffu);
}

static inline void put_u64_le(uint8_t *dst, uint64_t v) {
    for (int k = 0; k < 8; k++) dst[k] = (uint8_t)((v >> (k * 8)) & 0xffu);
}

static void mk_hash_leaf(uint64_t loc) {
    uint8_t *p = g_leaf_buf;
    memcpy(p, "OMDNA01\0", 8);
    put_u32_le(p + 8, (uint32_t)loc);
    put_u64_le(p + 12, g_ref[loc * 2u]);
    put_u64_le(p + 20, g_ref[loc * 2u + 1u]);
    size_t off = 28;
    uint64_t rbase = loc * 100ull;
    for (uint64_t i = 0; i < 100u; i++) {
        uint64_t wbase = (rbase + i) * 4ull;
        for (uint64_t w = 0; w < 4u; w++) {
            put_u64_le(p + off, g_reads[wbase + w]);
            off += 8;
        }
    }
    for (uint64_t i = 0; i < 100u; i++) {
        uint64_t rid = rbase + i;
        put_u32_le(p + off, g_rpos[rid]); off += 4;
        put_u32_le(p + off, (uint32_t)g_rsco[rid]); off += 4;
        p[off++] = g_rfl[rid];
    }
    uint64_t cbase = loc * 64ull;
    for (uint64_t j = 0; j < 64u; j++) {
        put_u64_le(p + off, g_call[cbase + j]); off += 8;
    }
    sha256_all(p, 4640u, &g_mtree[(1024u + loc) * 32u]);
    g_hash_ops++;
}

static void mk_hash_node(uint64_t idx) {
    uint8_t buf[68];
    memcpy(buf, "ND01", 4);
    memcpy(buf + 4,  &g_mtree[(idx * 2u) * 32u], 32);
    memcpy(buf + 36, &g_mtree[(idx * 2u + 1u) * 32u], 32);
    sha256_all(buf, 68u, &g_mtree[idx * 32u]);
    g_hash_ops++;
}

static void dna_run_full(uint64_t *aln_ns, uint64_t *mrk_ns) {
    uint64_t t0 = mono_ns();
    memset(g_pile, 0, sizeof(g_pile));
    g_hash_ops = 0;
    for (uint64_t rid = 0; rid < DNA_N_READS; rid++) {
        dna_align_read(rid);
        if (g_rfl[rid] == 1) dna_pile_add(rid, g_rpos[rid]);
    }
    for (uint64_t loc = 0; loc < DNA_N_LOCI; loc++) dna_call_locus(loc);
    uint64_t t1 = mono_ns();
    for (uint64_t loc = 0; loc < DNA_N_LOCI; loc++) mk_hash_leaf(loc);
    for (uint64_t idx = 1023u; idx >= 1u; idx--) mk_hash_node(idx);
    uint64_t t2 = mono_ns();
    if (aln_ns) *aln_ns = t1 - t0;
    if (mrk_ns) *mrk_ns = t2 - t1;
}

static void dna_run_delta_5pct(uint64_t *aln_ns, uint64_t *mrk_ns) {
    uint64_t t0 = mono_ns();
    memset(g_dirty, 0, sizeof(g_dirty));
    g_hash_ops = 0;
    for (uint64_t d = 0; d < DNA_DIRTY_COUNT; d++) {
        uint64_t loc = DNA_DIRTY_START + d;
        g_dirty[loc] = 1;
        for (uint64_t i = 0; i < 100u; i++) {
            uint64_t rid = loc * 100ull + i;
            if (g_rfl[rid] == 1) {
                uint64_t pos = g_rpos[rid];
                dna_pile_sub(rid, pos);
                dna_mark_span(pos);
            }
        }
    }
    dna_install_5pct_reads();
    for (uint64_t d = 0; d < DNA_DIRTY_COUNT; d++) {
        uint64_t loc = DNA_DIRTY_START + d;
        for (uint64_t i = 0; i < 100u; i++) {
            uint64_t rid = loc * 100ull + i;
            dna_align_read(rid);
            if (g_rfl[rid] == 1) {
                uint64_t pos = g_rpos[rid];
                dna_pile_add(rid, pos);
                dna_mark_span(pos);
            }
        }
    }
    for (uint64_t loc = 0; loc < DNA_N_LOCI; loc++) {
        if (g_dirty[loc]) dna_call_locus(loc);
    }
    uint64_t t1 = mono_ns();
    memset(g_ndirty, 0, sizeof(g_ndirty));
    g_delta_loci_touched = 0;
    g_delta_merkle_nodes = 0;
    for (uint64_t loc = 0; loc < DNA_N_LOCI; loc++) {
        if (g_dirty[loc]) {
            mk_hash_leaf(loc);
            g_ndirty[1024u + loc] = 1;
            g_dirty[loc] = 0;
            g_delta_loci_touched++;
        }
    }
    for (uint64_t idx = 1023u; idx >= 1u; idx--) {
        if (g_ndirty[idx * 2u] || g_ndirty[idx * 2u + 1u]) {
            mk_hash_node(idx);
            g_ndirty[idx] = 1;
            g_delta_merkle_nodes++;
        }
    }
    uint64_t t2 = mono_ns();
    if (aln_ns) *aln_ns = t1 - t0;
    if (mrk_ns) *mrk_ns = t2 - t1;
}

static void print_hex(const uint8_t d[32]) {
    for (int i = 0; i < 32; i++) printf("%02x", d[i]);
    putchar('\n');
}

int main(void) {
    dna_gen_ref();
    dna_gen_reads();
    dna_prep_5pct_reseq();
    dna_gen_ref();
    dna_gen_reads();

    uint64_t t0 = mono_ns();
    dna_build_index();
    uint64_t idx_ns = mono_ns() - t0;

    uint64_t a0 = 0, m0 = 0;
    t0 = mono_ns();
    dna_run_full(&a0, &m0);
    uint64_t full0_ns = mono_ns() - t0;
    memcpy(g_init_root, &g_mtree[32], 32);

    uint64_t d_tot = 0, d_last = 0, d_aln_tot = 0, d_mrk_tot = 0, d_hops = 0;
    for (int tr = 0; tr < 5; tr++) {
        if (tr > 0) {
            dna_gen_reads();
            dna_run_full(NULL, NULL);
        }
        uint64_t da = 0, dm = 0;
        t0 = mono_ns();
        dna_run_delta_5pct(&da, &dm);
        d_last = mono_ns() - t0;
        d_tot += d_last; d_aln_tot += da; d_mrk_tot += dm;
        d_hops = g_hash_ops;
    }
    memcpy(g_saved_root, &g_mtree[32], 32);
    memcpy(g_saved_call, g_call, sizeof(g_call));
    memcpy(g_saved_pile, g_pile, sizeof(g_pile));

    uint64_t f_tot = 0, f_last = 0, f_aln_tot = 0, f_mrk_tot = 0, f_hops = 0;
    for (int tr = 0; tr < 5; tr++) {
        uint64_t fa = 0, fm = 0;
        t0 = mono_ns();
        dna_run_full(&fa, &fm);
        f_last = mono_ns() - t0;
        f_tot += f_last; f_aln_tot += fa; f_mrk_tot += fm;
        f_hops = g_hash_ops;
    }

    uint64_t pmis = 0, cmis = 0, rmis = 0;
    for (size_t i = 0; i < DNA_REF_LEN * 4u; i++) if (g_saved_pile[i] != g_pile[i]) pmis++;
    for (size_t i = 0; i < DNA_REF_LEN; i++) if (g_saved_call[i] != g_call[i]) cmis++;
    for (size_t i = 0; i < 32; i++) if (g_saved_root[i] != g_mtree[32 + i]) rmis++;

    uint64_t mapped = 0, unmap = 0, fastp = 0, gapped = 0, snps = 0, hets = 0, homs = 0;
    int64_t scsum = 0;
    for (uint64_t rid = 0; rid < DNA_N_READS; rid++) {
        if (g_rfl[rid] == 0) unmap++;
        else {
            mapped++; scsum += g_rsco[rid];
            if (g_rfl[rid] == 1) fastp++; else gapped++;
        }
    }
    for (uint64_t p = 0; p < DNA_REF_LEN; p++) {
        uint64_t fl = (g_call[p] >> 4) & 15u;
        if (fl & 1u) { snps++; if (fl & 2u) hets++; else homs++; }
    }
    for (uint64_t p = 0; p < DNA_REF_LEN; p++) put_u64_le(g_leaf_buf + p * 8u, g_call[p]);
    uint8_t vdig[32];
    sha256_all(g_leaf_buf, DNA_REF_LEN * 8u, vdig);

    printf("C_REF_DNA_BENCH_V1\n");
    printf("REF_BP=%u\n", DNA_REF_LEN);
    printf("READS=%u\n", DNA_N_READS);
    printf("READ_BP=%u\n", DNA_READ_LEN);
    printf("LOCI=%u\n", DNA_N_LOCI);
    printf("DIRTY_COHORTS=%u\n", DNA_DIRTY_COUNT);
    printf("INDEX_NS=%llu\n", (unsigned long long)idx_ns);
    printf("FULL_INIT_NS=%llu\n", (unsigned long long)full0_ns);
    printf("DELTA_5PCT_NS=%llu\n", (unsigned long long)d_last);
    printf("FULL_POST_NS=%llu\n", (unsigned long long)f_last);
    printf("DELTA_AVG_NS=%llu\n", (unsigned long long)(d_tot / 5u));
    printf("FULL_AVG_NS=%llu\n", (unsigned long long)(f_tot / 5u));
    printf("FULL_ALIGN_CALL_AVG_NS=%llu\n", (unsigned long long)(f_aln_tot / 5u));
    printf("FULL_MERKLE_AVG_NS=%llu\n", (unsigned long long)(f_mrk_tot / 5u));
    printf("DELTA_ALIGN_CALL_AVG_NS=%llu\n", (unsigned long long)(d_aln_tot / 5u));
    printf("DELTA_MERKLE_AVG_NS=%llu\n", (unsigned long long)(d_mrk_tot / 5u));
    printf("MAPPED=%llu\n", (unsigned long long)mapped);
    printf("UNMAPPED=%llu\n", (unsigned long long)unmap);
    printf("FASTPATH_2BIT=%llu\n", (unsigned long long)fastp);
    printf("GAPPED_MYERS_SW=%llu\n", (unsigned long long)gapped);
    printf("SNPS_CALLED=%llu\n", (unsigned long long)snps);
    printf("SNPS_HET=%llu\n", (unsigned long long)hets);
    printf("SNPS_HOM_ALT=%llu\n", (unsigned long long)homs);
    printf("SCORE_SUM=%lld\n", (long long)scsum);
    printf("DELTA_SHA256_OPS=%llu\n", (unsigned long long)d_hops);
    printf("FULL_SHA256_OPS=%llu\n", (unsigned long long)f_hops);
    printf("DELTA_LOCI_TOUCHED=%llu\n", (unsigned long long)g_delta_loci_touched);
    printf("DELTA_MERKLE_NODES=%llu\n", (unsigned long long)g_delta_merkle_nodes);
    printf("ROOT_INIT="); print_hex(g_init_root);
    printf("ROOT_DELTA="); print_hex(g_saved_root);
    printf("ROOT_FULL_POST="); print_hex(&g_mtree[32]);
    printf("VARIANTS_SHA256="); print_hex(vdig);
    printf("DELTA_VS_FULL_PILEUP_MISMATCH=%llu\n", (unsigned long long)pmis);
    printf("DELTA_VS_FULL_CALL_MISMATCH=%llu\n", (unsigned long long)cmis);
    printf("DELTA_VS_FULL_ROOT_MISMATCH=%llu\n", (unsigned long long)rmis);
    return (pmis || cmis || rmis) ? 1 : 0;
}
