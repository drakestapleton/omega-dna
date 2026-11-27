# `omega-dna` — Sovereign Offline DNA Aligner, Exact Delta Variant Re-Caller & Clinical Merkle Chain-of-Custody

**Pure Seeded OM-2 (`31.19 KB` static AArch64 ELF, zero libc, zero heap allocations, zero cloud upload, zero floats)**

`omega-dna` is a self-contained, air-gapped genomic sequence aligner, deterministic integer variant caller, and cryptographic provenance engine compiled strictly by Omega's 408-byte-bootstrapped `seed/out/omc` compiler. It replaces opaque cloud genomics pipelines (Illumina cloud, 23andMe, multi-hundred-megabyte Java/Python GATK stacks) with an inspectable **`31,936-byte`** static binary whose every clinical variant call is mathematically bound to the exact raw reads via a **FIPS 180-4 SHA-256 Merkle Genomic Chain-of-Custody**.

---

## Architecture

1. **2-Bit Packed Zero-Alloc Sequence Engine (`om/dna_core.om`):**
   - Strictly validates ASCII nucleotides (`A=0, C=1, G=2, T=3`) and read length (`128 bp`), refusing invalid bases (`-1`) or truncated/oversized reads (`-2`).
   - Packs `32 bp` per 64-bit `ulong` (`4 ulongs` = `32 bytes` per `128 bp` read; `16 KB` for a `65,536 bp` targeted clinical exon panel).
   - Builds a zero-allocation `k=16` exact 32-bit rolling k-mer chained hash index (`768 KB` L2-resident `.bss`, `0.29 ms` build time).
2. **2-Bit SWAR Fast-Path + 128-Bit Myers Bit-Parallel + Exact Banded Integer Smith-Waterman:**
   - **Fast path (`mm <= 4`):** 4 aligned 64-bit word XORs + 13-op branchless SWAR 2-bit mismatch popcounts score `128 bp` in nanoseconds (`MATCH=+2, MISMATCH=-4`).
   - **Indel / high-divergence rescue (`mm > 4`):** Executes **2-word 128-bit Myers bit-parallel semi-global edit distance** (`Pv/Mv` carry-chained across two 64-bit words) followed by **Exact Banded Integer Smith-Waterman** (`band = ±4`, `MATCH=+2, MISMATCH=-4, GAP=-6`) to rescue 1-bp insertions/deletions with 100% deterministic integer scoring.
3. **Exact Algebraic Delta Re-Calling + Incremental `O(k log N)` Merkle Provenance (The Unplayable Game):**
   - Seals every locus `L ∈ [0, 1023]` (`64 bp` reference slice + `100` packed reads + `100` alignment `(pos, score, flag)` records + `64` packed integer variant calls = `4,640 bytes/leaf`) into a domain-separated **FIPS 180-4 SHA-256** binary Merkle tree (`2,047` hashes).
   - When a localized cohort (`51` cohorts = `4.98%`, `5,100` re-sequenced reads + 4 new somatic mutations, touching `53` loci = `5.18%` including read boundary overlaps) is updated, **Delta Re-Calling** subtracts only old read pileups (`-1`), re-aligns only dirty reads, adds new pileups (`+1`), re-calls only dirty loci, and re-hashes only **`112`** Merkle nodes (`53` leaves + `59` internal nodes = **`18.28×` fewer SHA-256 operations**).
   - Matches full-genome recomputation **bit-for-bit** (`0` mismatches across all `262,144` allele pileup counters, all `65,536` base call records, and all `32` bytes of the Clinical Merkle Root).
4. **Negative / Refusal & 1-Base Tamper Controls (`om/dna_gate.om`, `31.60 KB` static ELF):**
   - `8/8` passing gates proving invalid nucleotide refusal, truncated read refusal, 2-bit round-trip, SWAR exactness, 128-bit Myers + Banded SW exactness, NIST FIPS 180-4 SHA-256 KATs, Delta vs Full bit-exact parity, and **1-base clinical tamper detection** (flipping 1 base in a raw read, 1 base in the reference, or 1 bit in a called SNP immediately breaks the Clinical Merkle Root).

---

## Head-to-Head Benchmark (`MEASURED_DGX_SPARK_GRACE_A64`, `taskset -c 16`)

Measured on **NVIDIA DGX Spark (Grace AArch64)** strictly pinned to dedicated **Cortex-X925 CPU `16` @ 3.9 GHz** (`gpu_touched=false`), 3 interleaved runs × 5 internal trials for OM-2 & C (`15` trials each) and 3 runs for Python 3.
Workload: **`102,400` synthetic `128 bp` reads (`13.1072 Mbp`)** against a **`65,536 bp`** clinical reference (`1,024` loci, 98% SNP/error reads + 2% real 1-bp indel reads), followed by a **5%-locus localized re-sequencing update** (`51` cohorts / `5,100` reads / `53` touched loci).

| Engine / Mode | Median Latency | Align + Call | Merkle SHA-256 | Throughput (reads/sec) | Throughput (Mbp/sec) | Speedup vs Own Full | Binary Size (Disk) |
|---|---:|---:|---:|---:|---:|---:|---|
| **Pure OM-2 `omega-dna` — 5%-Locus Delta** | **`6.81 ms`** | `2.08 ms` | `4.73 ms` | **`15,043,375`** *(eff.)* / `749,231` *(dirty)* | — | **`17.81×`** (`5.37×` vs C Full, **`280.85×`** vs Py3 Full) | **`31.19 KB`** static ELF (0 libc) |
| **Pure OM-2 `omega-dna` — Full + Merkle** | **`121.26 ms`** | `30.94 ms` | `90.35 ms` | **`844,445`** *(align+call: `3,309,439`)* | **`108.09`** *(align+call: `423.61`)* | `1.00×` (`15.77×` vs Py3 Full, `61.14×` Align+Call) | **`31.19 KB`** static ELF (0 libc) |
| C99 `gcc -O3 -mcpu=native` — 5%-Locus Delta | `2.17 ms` | `0.88 ms` | `1.28 ms` | `47,281,739` *(eff.)* / `2,354,852` *(dirty)* | — | `16.86×` | `70.37 KB` dyn (+`1.64 MiB` glibc) / `690.23 KB` static |
| C99 `gcc -O3 -mcpu=native` — Full + Merkle | `36.52 ms` | `11.80 ms` | `24.73 ms` | `2,803,777` *(align+call: `8,680,261`)* | `358.88` *(align+call: `1,111.07`)* | `1.00×` | `70.37 KB` dyn (+`1.64 MiB` glibc) / `690.23 KB` static |
| Python 3.12 (`hashlib` OpenSSL) — 5%-Locus Delta | `133.32 ms` | `132.17 ms` | `1.15 ms` | `768,078` *(eff.)* / `38,254` *(dirty)* | — | `14.34×` | `7.48 MiB` `python3.12` + stdlib |
| Python 3.12 (`hashlib` OpenSSL) — Full + Merkle | `1,911.73 ms` | `1,891.63 ms` | `20.16 ms` | `53,564` *(align+call: `54,133`)* | `6.86` *(align+call: `6.93`)* | `1.00×` | `7.48 MiB` `python3.12` + stdlib |

### 3-Way Bit-Exact Parity (`OM-2 == C99 gcc -O3 == Python 3.12`)
All **24 verification keys** matched **100% bit-for-bit across all 9 benchmark runs**:
- **Mapped / Unmapped:** `102,397` mapped (`99,950` 2-bit SWAR fast-path + `2,447` 128-bit Myers + Banded SW gapped rescues), `3` unmapped, `SCORE_SUM = 25,369,262`.
- **Clinical Variants Called:** `250` SNPs (`110` heterozygous, `140` homozygous alt).
- **Pre-Update Merkle Root:** `deff0d718f806b8e115e9098053f05bcdce8afa9ed293fa27e07953f1e8327c6`
- **Post-Update Merkle Root (Delta == Full):** `dfcd7f083cdb3169a675555671d7435174c5ddd6efbdc1a28fd7cf8fe0cbc096`
- **Variant Table SHA-256 (`524,288 B`):** `3d41a808b2633b39177700ad879b0df92e9b285a56f238dc29bdc5ce881f952e`
- **Delta vs Full Mismatches:** `0` pileup mismatches (`262,144` counters), `0` call mismatches (`65,536` bases), `0` Merkle root byte mismatches.
- **Static Binary Size Advantage:** `omega-dna` (`31,936 B`) is **`22.13×` smaller** than statically linked C (`706,792 B`) and **`245.65×` smaller** than the `python3.12` executable alone (`7,845,048 B`).

---

## Reproducing Locally / On Spark (Linux AArch64)

```bash
# Requires pinned seed/out/omc (sha256: 28fca13d44054e26f78c33d1753fd5c005d08e9144d95985c90bd75b60885072)
# and seed/ng/sha256.om from omega-mv:
CPU=16 bash scripts/run_bench.sh
```

Verify committed evidence checksums:
```bash
shasum -a 256 -c docs/evidence/SHA256SUMS.txt
```

---

## Honest Caveats & Engineering Boundaries

1. **C `gcc -O3 -mcpu=native` vs Pure OM-2 on identical algorithms:** On Full Alignment + Merkle, `gcc -O3 -mcpu=native` (`36.52 ms`) is **`3.32×` faster** than Pure OM-2 (`121.26 ms`), and on Alignment + Calling alone (`11.80 ms` vs `30.94 ms`) C is **`2.62×` faster**; when C also runs the exact same 5%-Locus Delta algorithm, C Delta (`2.17 ms`) is **`3.14×` faster** than OM-2 Delta (`6.81 ms`). This gap is expected and architectural: `gcc -O3` performs aggressive register allocation, cross-function inlining, vectorization, and omits runtime array-bounds/overflow/loop-bound checks, whereas `seed/out/omc` is a single-pass compiler bootstrapped from a 408-byte seed that enforces runtime bounds/overflow/shift/loop traps on every access.
2. **SHA-256 dominates OM-2 Merkle time (`90.35 ms` / `74.5%` of Full runtime):** `omega-dna` composes the untouched OM-1 `seed/ng/sha256.om`, which invokes scalar helper calls (`sh_rr`, `sh_s0`, `sh_s1`, `sh_maj`, `sh_rnd`) per round without AArch64 `SHA256H`/`SHA256SU0` crypto instructions. By contrast, Python 3's `hashlib.sha256` dispatches to hardware-accelerated OpenSSL (`20.16 ms` Merkle), which is why OM-2 is `61.14×` faster than Python on Alignment + Calling but `15.77×` faster end-to-end.
3. **Targeted clinical panel scope vs whole-human genome (3 Gbp):** This benchmark models a `65,536 bp` (`64 Kbp`) targeted clinical sequencing panel (`1,024` loci × `64 bp`, `102,400` fixed `128 bp` single-end reads, ~200× depth) rather than a 3 Gbp whole-human genome FM-index/BWT with paired-end reads, FASTQ Phred base-quality weighting, structural variants, or soft-clipping.
4. **Indel pileup boundary:** Gapped reads rescued by 128-bit Myers + Banded Smith-Waterman (`2,447` reads) are mapped, scored with exact integer SW, and cryptographically sealed into each locus's Merkle leaf (`pos`, `score`, `flag`, and raw 2-bit read bases), while base-level SNP pileup counts accumulate ungapped fast-path alignments (`99,950` reads, ~195× depth) to keep exact algebraic `-1/+1` delta subtraction `O(128)` without storing per-read CIGAR tracebacks.
5. **Single-core pinned isolation:** All benchmarks ran single-threaded on dedicated Cortex-X925 CPU `16` (`taskset -c 16`) without touching `/dev/aien-gpu`. Multi-core parallelism across Grace's 10 X925 cores would scale both OM-2 and C near-linearly across independent loci/reads.

---

## Repository Layout

- `om/dna_core.om` — Pure seeded OM-2 2-bit packer, `k=16` index, SWAR fast-path, 128-bit Myers bit-parallel, Banded Integer SW, algebraic delta pileup, integer variant caller, and FIPS 180-4 Merkle tree.
- `om/omega_dna.om` — Standalone benchmark & bit-exact self-verification CLI (`31.19 KB` static ELF).
- `om/dna_gate.om` — 8-gate negative/refusal, NIST SHA-256 KAT, Delta parity, and 1-base tamper detection suite (`31.60 KB` static ELF).
- `ref/omega_dna_ref.c` — Bit-exact C99 reference implementation (`gcc -O3 -mcpu=native`).
- `ref/omega_dna_ref.py` — Bit-exact Python 3 reference baseline (`hashlib.sha256`).
- `scripts/run_bench.sh` — Reproducible Spark CPU 16 build, gate, benchmark, and 3-way parity runner.
- `docs/evidence/RECEIPT.md`, `docs/evidence/results.json`, `docs/evidence/SHA256SUMS.txt` — Hardware-measured evidence bundle.
