#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# ref/omega_dna_ref.py: Exact bit-for-bit Python 3 reference baseline of omega-dna
# using standard-library hashlib.sha256 (OpenSSL C-backed) for honest comparison.

import hashlib
import struct
import time

REF_LEN = 65536
REF_WORDS = 2048
READ_LEN = 128
N_LOCI = 1024
READS_PER_LOC = 100
N_READS = 102400
MAX_POS = 65408
EMPTY = 0xFFFFFFFF
DIRTY_START = 320
DIRTY_COUNT = 51
MASK64 = 0xFFFFFFFFFFFFFFFF
MASK32 = 0xFFFFFFFF


class SplitMix64:
    __slots__ = ("s",)
    def __init__(self, seed: int):
        self.s = seed & MASK64
    def next(self) -> int:
        self.s = (self.s + 0x9E3779B97F4A7C15) & MASK64
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return (z ^ (z >> 31)) & MASK64


def gen_ref():
    rng = SplitMix64(0x51A07D4A20260001)
    ref = [rng.next() for _ in range(REF_WORDS)]
    true_snp = bytearray(REF_LEN)
    for p in range(REF_LEN):
        r = rng.next()
        if (r & 255) == 0:
            mut = ((r >> 8) % 3) + 1
            het = (r >> 16) & 1
            true_snp[p] = mut | (het << 7)
    return ref, true_snp


def ref_base(ref, pos):
    return (ref[pos >> 5] >> ((pos & 31) << 1)) & 3


def gen_one_read(rng, ref, true_snp, rid, loc, is_indel):
    r0 = rng.next()
    origin = loc * 64 + (r0 & 63)
    if origin > MAX_POS:
        origin = MAX_POS
    tmp = [0] * 128
    for j in range(128):
        p = origin + j
        b = (ref[p >> 5] >> ((p & 31) << 1)) & 3
        tag = true_snp[p]
        if tag:
            if not ((tag & 128) and ((rid & 1) == 0)):
                b ^= (tag & 3)
        tmp[j] = b
    if is_indel:
        cut = ((r0 >> 8) & 31) + 48
        kind = (r0 >> 16) & 1
        if kind == 0:
            for j in range(cut, 128):
                src = origin + j + 1
                if src < REF_LEN:
                    b = (ref[src >> 5] >> ((src & 31) << 1)) & 3
                    tag = true_snp[src]
                    if tag and not ((tag & 128) and ((rid & 1) == 0)):
                        b ^= (tag & 3)
                    tmp[j] = b
                else:
                    tmp[j] = 0
        else:
            for j in range(127, cut, -1):
                tmp[j] = tmp[j - 1]
            tmp[cut] = (r0 >> 24) & 3
    else:
        ecnt = (r0 >> 8) % 3
        for _ in range(ecnt):
            re = rng.next()
            epos = re & 127
            emut = ((re >> 8) % 3) + 1
            tmp[epos] ^= emut
    w0 = w1 = w2 = w3 = 0
    for j in range(32):
        sh = j << 1
        w0 |= tmp[j] << sh
        w1 |= tmp[32 + j] << sh
        w2 |= tmp[64 + j] << sh
        w3 |= tmp[96 + j] << sh
    return (w0, w1, w2, w3)


def gen_reads(ref, true_snp):
    rng = SplitMix64(0x51A07D4A20260002)
    reads = [None] * N_READS
    for loc in range(N_LOCI):
        base = loc * 100
        for i in range(100):
            rid = base + i
            reads[rid] = gen_one_read(rng, ref, true_snp, rid, loc, i >= 98)
    return reads


def prep_5pct_reseq(ref, true_snp):
    ts = bytearray(true_snp)
    ts[20812] = 2
    ts[21659] = 131
    ts[22569] = 1
    ts[23443] = 129
    rng = SplitMix64(0x51A07D4A20260003)
    delta_reads = []
    for d in range(DIRTY_COUNT):
        loc = DIRTY_START + d
        for i in range(100):
            rid = loc * 100 + i
            delta_reads.append(gen_one_read(rng, ref, ts, rid, loc, i >= 98))
    return delta_reads


def build_index(ref):
    ht_hd = [EMPTY] * 65536
    ht_nx = [EMPTY] * REF_LEN
    ht_km = [0] * REF_LEN
    kmer = 0
    for p in range(REF_LEN):
        b = (ref[p >> 5] >> ((p & 31) << 1)) & 3
        kmer = ((kmer >> 2) | (b << 30)) & MASK32
        if p >= 15:
            pos = p - 15
            ht_km[pos] = kmer
            h = ((kmer * 2654435761) & MASK32) >> 16
            ht_nx[pos] = ht_hd[h]
            ht_hd[h] = pos
    return ht_hd, ht_nx, ht_km


def myers_128(rw, ref, cand):
    peq0 = [0, 0, 0, 0]
    peq1 = [0, 0, 0, 0]
    w0, w1, w2, w3 = rw
    for j in range(32):
        sh = j << 1
        peq0[(w0 >> sh) & 3] |= (1 << j)
        peq0[(w1 >> sh) & 3] |= (1 << (j + 32))
        peq1[(w2 >> sh) & 3] |= (1 << j)
        peq1[(w3 >> sh) & 3] |= (1 << (j + 32))
    wstart = cand - 4 if cand >= 4 else 0
    if wstart > 65400:
        wstart = 65400
    pv0 = pv1 = MASK64
    mv0 = mv1 = 0
    sc = best = 128
    for j in range(136):
        p = wstart + j
        ch = (ref[p >> 5] >> ((p & 31) << 1)) & 3
        eq = peq0[ch]
        xv = eq | mv0
        xh = ((((eq & pv0) + pv0) & MASK64) ^ pv0) | eq
        ph = mv0 | (~(xh | pv0) & MASK64)
        mh = pv0 & xh
        pout = (ph >> 63) & 1
        mout = (mh >> 63) & 1
        ph = (ph << 1) & MASK64
        mh = (mh << 1) & MASK64
        pv0 = mh | (~(xv | ph) & MASK64)
        mv0 = ph & xv

        eq1 = peq1[ch]
        xv1 = eq1 | mv1
        if mout:
            eq1 |= 1
        xh1 = ((((eq1 & pv1) + pv1) & MASK64) ^ pv1) | eq1
        ph1 = mv1 | (~(xh1 | pv1) & MASK64)
        mh1 = pv1 & xh1
        if (ph1 >> 63) & 1:
            sc += 1
        elif (mh1 >> 63) & 1:
            sc -= 1
        ph1 = ((ph1 << 1) & MASK64) | pout
        mh1 = ((mh1 << 1) & MASK64) | mout
        pv1 = mh1 | (~(xv1 | ph1) & MASK64)
        mv1 = ph1 & xv1
        if sc < best:
            best = sc
    return best


def sw_banded(rw, ref, cand):
    rbuf = [0] * 128
    for w in range(4):
        word = rw[w]
        off = w * 32
        for j in range(32):
            rbuf[off + j] = (word >> (j << 1)) & 3
    wstart = cand - 4 if cand >= 4 else 0
    if wstart > 65400:
        wstart = 65400
    tbuf = [(ref[(wstart + j) >> 5] >> (((wstart + j) & 31) << 1)) & 3 for j in range(136)]
    prev = [0] * 9
    cur = [0] * 9
    for r in range(128):
        rb = rbuf[r]
        for d in range(9):
            best = prev[d] + (2 if rb == tbuf[r + d] else -4)
            if d > 0:
                v = cur[d - 1] - 6
                if v > best:
                    best = v
            if d < 8:
                v = prev[d + 1] - 6
                if v > best:
                    best = v
            cur[d] = best
        prev, cur = cur, prev
    return max(prev)


def align_read(rw, ref, ht_hd, ht_nx, ht_km):
    w0, w1, w2, w3 = rw
    seeds = (
        w0 & MASK32, w0 >> 32,
        w1 & MASK32, w1 >> 32,
        w2 & MASK32, w2 >> 32,
        w3 & MASK32, w3 >> 32,
    )
    best_pos = EMPTY
    best_sc = -1000000
    best_fl = 0
    for s in range(8):
        kmer = seeds[s]
        soff = s << 4
        h = ((kmer * 2654435761) & MASK32) >> 16
        hit = ht_hd[h]
        steps = 0
        while hit != EMPTY and steps < 64:
            steps += 1
            if ht_km[hit] == kmer and hit >= soff:
                cand = hit - soff
                if cand <= MAX_POS:
                    wi = cand >> 5
                    sh = (cand & 31) << 1
                    if sh == 0:
                        d0 = w0 ^ ref[wi]
                        d1 = w1 ^ ref[wi + 1]
                        d2 = w2 ^ ref[wi + 2]
                        d3 = w3 ^ ref[wi + 3]
                    else:
                        rsh = 64 - sh
                        r0, r1, r2, r3, r4 = ref[wi], ref[wi+1], ref[wi+2], ref[wi+3], ref[wi+4]
                        d0 = w0 ^ ((r0 >> sh) | ((r1 << rsh) & MASK64))
                        d1 = w1 ^ ((r1 >> sh) | ((r2 << rsh) & MASK64))
                        d2 = w2 ^ ((r2 >> sh) | ((r3 << rsh) & MASK64))
                        d3 = w3 ^ ((r3 >> sh) | ((r4 << rsh) & MASK64))
                    mm = (
                        ((d0 | (d0 >> 1)) & 0x5555555555555555).bit_count() +
                        ((d1 | (d1 >> 1)) & 0x5555555555555555).bit_count() +
                        ((d2 | (d2 >> 1)) & 0x5555555555555555).bit_count() +
                        ((d3 | (d3 >> 1)) & 0x5555555555555555).bit_count()
                    )
                    if mm <= 4:
                        sc = 256 - mm * 6
                        if sc > best_sc or (sc == best_sc and cand < best_pos):
                            best_sc, best_pos, best_fl = sc, cand, 1
                        if mm <= 2:
                            return best_pos, best_sc, best_fl
                    elif best_sc < 232:
                        if myers_128(rw, ref, cand) <= 10:
                            sc = sw_banded(rw, ref, cand)
                            if sc >= 180:
                                if sc > best_sc or (sc == best_sc and cand < best_pos):
                                    best_sc, best_pos, best_fl = sc, cand, 2
                                if sc >= 236:
                                    return best_pos, best_sc, best_fl
            hit = ht_nx[hit]
    return best_pos, best_sc, best_fl


def pile_apply(pile, rw, pos, delta):
    p4 = pos << 2
    for word in rw:
        for _ in range(32):
            pile[p4 + (word & 3)] += delta
            word >>= 2
            p4 += 4


def call_locus(calls, pile, ref, loc):
    base = loc << 6
    for j in range(64):
        p = base + j
        rb = (ref[p >> 5] >> ((p & 31) << 1)) & 3
        p4 = p << 2
        c0, c1, c2, c3 = pile[p4], pile[p4+1], pile[p4+2], pile[p4+3]
        depth = c0 + c1 + c2 + c3
        cnts = (c0, c1, c2, c3)
        alt_b = 0
        alt_cnt = 0
        for b in range(4):
            if b != rb and cnts[b] > alt_cnt:
                alt_cnt = cnts[b]
                alt_b = b
        flags = 0
        call_b = rb
        qual = 0
        if depth >= 10:
            flags = 4
            if alt_cnt * 100 >= depth * 25 and alt_cnt >= 4:
                flags = 7 if alt_cnt * 100 < depth * 75 else 5
                call_b = alt_b
                qual = (alt_cnt * 1000) // depth
            else:
                qual = (cnts[rb] * 1000) // depth
            if qual > 999:
                qual = 999
        dc = 65535 if depth > 65535 else depth
        ac = 65535 if alt_cnt > 65535 else alt_cnt
        calls[p] = rb | (call_b << 2) | (flags << 4) | (dc << 8) | (ac << 24) | (qual << 40)


def hash_leaf(mtree, ref, reads, rpos, rsco, rfl, calls, loc):
    h = hashlib.sha256()
    h.update(struct.pack("<8sIQQ", b"OMDNA01\x00", loc, ref[loc * 2], ref[loc * 2 + 1]))
    rbase = loc * 100
    r_words = []
    for i in range(100):
        r_words.extend(reads[rbase + i])
    h.update(struct.pack("<400Q", *r_words))
    aln_parts = bytearray()
    for i in range(100):
        rid = rbase + i
        aln_parts += struct.pack("<IiB", rpos[rid], rsco[rid], rfl[rid])
    h.update(aln_parts)
    cbase = loc * 64
    h.update(struct.pack("<64Q", *calls[cbase:cbase + 64]))
    mtree[1024 + loc] = h.digest()


def hash_node(mtree, idx):
    mtree[idx] = hashlib.sha256(b"ND01" + mtree[idx * 2] + mtree[idx * 2 + 1]).digest()


def run_full(ref, reads, ht_hd, ht_nx, ht_km, rpos, rsco, rfl, calls, mtree):
    t0 = time.monotonic_ns()
    pile = [0] * (REF_LEN * 4)
    for rid in range(N_READS):
        rw = reads[rid]
        pos, sc, fl = align_read(rw, ref, ht_hd, ht_nx, ht_km)
        rpos[rid], rsco[rid], rfl[rid] = pos, sc, fl
        if fl == 1:
            pile_apply(pile, rw, pos, 1)
    for loc in range(N_LOCI):
        call_locus(calls, pile, ref, loc)
    t1 = time.monotonic_ns()
    for loc in range(N_LOCI):
        hash_leaf(mtree, ref, reads, rpos, rsco, rfl, calls, loc)
    for idx in range(1023, 0, -1):
        hash_node(mtree, idx)
    t2 = time.monotonic_ns()
    return pile, t1 - t0, t2 - t1, 2047


def run_delta_5pct(ref, reads, delta_reads, ht_hd, ht_nx, ht_km, rpos, rsco, rfl, pile, calls, mtree):
    t0 = time.monotonic_ns()
    dirty = bytearray(N_LOCI)
    for d in range(DIRTY_COUNT):
        loc = DIRTY_START + d
        dirty[loc] = 1
        for i in range(100):
            rid = loc * 100 + i
            if rfl[rid] == 1:
                pos = rpos[rid]
                pile_apply(pile, reads[rid], pos, -1)
                l0, l1 = pos >> 6, (pos + 127) >> 6
                dirty[l0] = 1
                if l1 > l0: dirty[l0 + 1] = 1
                if l1 > l0 + 1: dirty[l1] = 1
    for d in range(DIRTY_COUNT):
        loc = DIRTY_START + d
        for i in range(100):
            reads[loc * 100 + i] = delta_reads[d * 100 + i]
    for d in range(DIRTY_COUNT):
        loc = DIRTY_START + d
        for i in range(100):
            rid = loc * 100 + i
            rw = reads[rid]
            pos, sc, fl = align_read(rw, ref, ht_hd, ht_nx, ht_km)
            rpos[rid], rsco[rid], rfl[rid] = pos, sc, fl
            if fl == 1:
                pile_apply(pile, rw, pos, 1)
                l0, l1 = pos >> 6, (pos + 127) >> 6
                dirty[l0] = 1
                if l1 > l0: dirty[l0 + 1] = 1
                if l1 > l0 + 1: dirty[l1] = 1
    for loc in range(N_LOCI):
        if dirty[loc]:
            call_locus(calls, pile, ref, loc)
    t1 = time.monotonic_ns()
    ndirty = bytearray(2048)
    dloc = 0
    dnode = 0
    for loc in range(N_LOCI):
        if dirty[loc]:
            hash_leaf(mtree, ref, reads, rpos, rsco, rfl, calls, loc)
            ndirty[1024 + loc] = 1
            dloc += 1
    for idx in range(1023, 0, -1):
        if ndirty[idx * 2] or ndirty[idx * 2 + 1]:
            hash_node(mtree, idx)
            ndirty[idx] = 1
            dnode += 1
    t2 = time.monotonic_ns()
    return t1 - t0, t2 - t1, dloc + dnode, dloc, dnode


def main():
    ref, true_snp = gen_ref()
    reads = gen_reads(ref, true_snp)
    delta_reads = prep_5pct_reseq(ref, true_snp)

    t0 = time.monotonic_ns()
    ht_hd, ht_nx, ht_km = build_index(ref)
    idx_ns = time.monotonic_ns() - t0

    rpos = [EMPTY] * N_READS
    rsco = [-1000000] * N_READS
    rfl = [0] * N_READS
    calls = [0] * REF_LEN
    mtree = [b""] * 2048

    t0 = time.monotonic_ns()
    pile, f0_aln, f0_mrk, f_hops = run_full(ref, reads, ht_hd, ht_nx, ht_km, rpos, rsco, rfl, calls, mtree)
    full0_ns = time.monotonic_ns() - t0
    init_root = mtree[1]

    t0 = time.monotonic_ns()
    d_aln, d_mrk, d_hops, d_touch, d_nodes = run_delta_5pct(
        ref, reads, delta_reads, ht_hd, ht_nx, ht_km, rpos, rsco, rfl, pile, calls, mtree
    )
    delta_ns = time.monotonic_ns() - t0
    saved_root = mtree[1]
    saved_calls = list(calls)
    saved_pile = list(pile)

    t0 = time.monotonic_ns()
    pile2, f1_aln, f1_mrk, f_hops = run_full(ref, reads, ht_hd, ht_nx, ht_km, rpos, rsco, rfl, calls, mtree)
    full1_ns = time.monotonic_ns() - t0

    pmis = sum(1 for a, b in zip(saved_pile, pile2) if a != b)
    cmis = sum(1 for a, b in zip(saved_calls, calls) if a != b)
    rmis = 0 if saved_root == mtree[1] else 1

    mapped = sum(1 for fl in rfl if fl != 0)
    unmap = N_READS - mapped
    fastp = sum(1 for fl in rfl if fl == 1)
    gapped = sum(1 for fl in rfl if fl == 2)
    scsum = sum(rsco[i] for i in range(N_READS) if rfl[i] != 0)
    snps = sum(1 for c in calls if ((c >> 4) & 1))
    hets = sum(1 for c in calls if ((c >> 4) & 3) == 3)
    homs = snps - hets
    vdig = hashlib.sha256(struct.pack(f"<{REF_LEN}Q", *calls)).hexdigest()

    print("PY3_REF_DNA_BENCH_V1")
    print(f"REF_BP={REF_LEN}")
    print(f"READS={N_READS}")
    print(f"READ_BP={READ_LEN}")
    print(f"LOCI={N_LOCI}")
    print(f"DIRTY_COHORTS={DIRTY_COUNT}")
    print(f"INDEX_NS={idx_ns}")
    print(f"FULL_INIT_NS={full0_ns}")
    print(f"DELTA_5PCT_NS={delta_ns}")
    print(f"FULL_POST_NS={full1_ns}")
    print(f"DELTA_AVG_NS={delta_ns}")
    print(f"FULL_AVG_NS={full1_ns}")
    print(f"FULL_ALIGN_CALL_AVG_NS={f1_aln}")
    print(f"FULL_MERKLE_AVG_NS={f1_mrk}")
    print(f"DELTA_ALIGN_CALL_AVG_NS={d_aln}")
    print(f"DELTA_MERKLE_AVG_NS={d_mrk}")
    print(f"MAPPED={mapped}")
    print(f"UNMAPPED={unmap}")
    print(f"FASTPATH_2BIT={fastp}")
    print(f"GAPPED_MYERS_SW={gapped}")
    print(f"SNPS_CALLED={snps}")
    print(f"SNPS_HET={hets}")
    print(f"SNPS_HOM_ALT={homs}")
    print(f"SCORE_SUM={scsum}")
    print(f"DELTA_SHA256_OPS={d_hops}")
    print(f"FULL_SHA256_OPS={f_hops}")
    print(f"DELTA_LOCI_TOUCHED={d_touch}")
    print(f"DELTA_MERKLE_NODES={d_nodes}")
    print(f"ROOT_INIT={init_root.hex()}")
    print(f"ROOT_DELTA={saved_root.hex()}")
    print(f"ROOT_FULL_POST={mtree[1].hex()}")
    print(f"VARIANTS_SHA256={vdig}")
    print(f"DELTA_VS_FULL_PILEUP_MISMATCH={pmis}")
    print(f"DELTA_VS_FULL_CALL_MISMATCH={cmis}")
    print(f"DELTA_VS_FULL_ROOT_MISMATCH={rmis}")
    if pmis or cmis or rmis:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
