# `omega-dna` Hardware Verification & Head-to-Head Benchmark Receipt

- **Evidence Class:** `MEASURED_DGX_SPARK_GRACE_A64`
- **Timestamp (UTC):** `2026-11-27T00:37:03Z`
- **Host / Kernel:** `Linux spark-b87b 7.0.0-1019-nvidia #19~24.04.2-Ubuntu SMP PREEMPT_DYNAMIC Sun Sep 6 18:35:11 UTC 2 aarch64 GNU/Linux`
- **CPU Pinning:** `taskset -c 16` — dedicated ARM Cortex-X925 core (CPU `16`, socket `0`, core `6`, `3900 MHz`, `gpu_touched=false`)
- **Compiler Pin (`~/canon/omega-mv/seed/out/omc`):**
  - `sha256`: `28fca13d44054e26f78c33d1753fd5c005d08e9144d95985c90bd75b60885072`
- **SHA-256 Unit (`~/canon/omega-mv/seed/ng/sha256.om`):**
  - `sha256`: `d1493267d0c2e5f574c0a5634e81e122b17322ac05f67b3b3a8034bc39097c5e`
- **Reference Toolchains:**
  - `gcc (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0` (`-O3 -mcpu=native -std=c99`)
  - `Python 3.12.3` (`hashlib.sha256` backed by OpenSSL)

---

## 1. Static Binary Footprint & Integrity

| Artifact | Link Type | Size (Bytes) | Size (KB) | SHA-256 |
|---|---|---:|---:|---|
| `build/omega-dna` (Pure OM-2) | Static AArch64 ELF (0 libc) | `31,936` | `31.19 KB` | `20020c763db0aa3b165e16f2c517473706567b187ff2d24ad08be3d566c75460` |
| `build/dna-gate` (Pure OM-2 Gate) | Static AArch64 ELF (0 libc) | `32,360` | `31.60 KB` | `1d3e40168a01e2d4cd440ac3844fa929c6480f7bda60141a6ca29962ecfadd9a` |
| `build/omega-dna-c` (`gcc -O3`) | Dynamic PIE (+`1,722,920 B` glibc) | `72,056` | `70.37 KB` | `42dccb881d7a4c16792988760060ec15d268d2cb6872c9a322931ed3822d549b` |
| `build/omega-dna-c-static` (`gcc -O3 -static`) | Static AArch64 ELF | `706,792` | `690.23 KB` | *(footprint control; `22.13×` larger than `omega-dna`)* |
| `/usr/bin/python3.12` | Dynamic ELF (+stdlib) | `7,845,048` | `7,661.18 KB` | *(runtime footprint control)* |

---

## 2. Negative / Refusal & 1-Base Tamper Gate Suite (`om/dna_gate.om`)

Executed via `taskset -c 16 ./build/dna-gate` — **VERDICT: `PASS` (`8/8`)**:

```text
PASS gate1_invalid_nucleotide_refusal
PASS gate2_truncated_read_refusal
PASS gate3_2bit_pack_roundtrip
PASS gate4_swar_word_mismatch_exact
PASS gate5_myers128_and_banded_sw
PASS gate6_nist_fips180_4_sha256
PASS gate7_delta_5pct_bit_exact_parity
PASS gate8_1base_clinical_tamper_detection
DNA_GATE_ALL_PASS 8/8
```

- **Gate 1:** Rejects `'N'`, `'X'`, `'a'`, `'0'`, and `0xFF` (`rc = -1`).
- **Gate 2:** Rejects read lengths `0`, `64`, `127`, `129` (`rc = -2`) and accepts exact `128 bp` (`rc = 0`).
- **Gate 5:** Verifies 128-bit Myers bit-parallel edit distance + Banded Integer Smith-Waterman (`±4`, `+2/-4/-6`) on exact match (`ed=0, sc=256`), 2 SNPs (`ed=2, sc=244`), 1-bp deletion (`ed=1, sc=250`), and 1-bp insertion (`ed=1, sc=248`).
- **Gate 8:** Flips 1 base in raw read `#42,000` (locus `420`), 1 base in reference position `12,345` (locus `192`), and 1 bit in clinical SNP call record `20,812` (locus `325`); each single-base/single-bit mutation breaks the 256-bit Clinical Merkle Root immediately, and restoring each restores the exact original 64-hex root.

---

## 3. Three-Way Bit-Exact Parity (`OM-2 == C99 gcc -O3 == Python 3.12`)

**VERDICT: `PASS` — 24/24 keys identical across all 9 interleaved runs (`3 × OM-2`, `3 × C99`, `3 × Python 3.12`).**

| Verification Metric | Exact Measured Value (OM-2 == C99 == Python 3.12) |
|---|---|
| Reference / Reads / Read Length | `65,536 bp` / `102,400 reads` / `128 bp` (`13,107,200 bp` = `13.11 Mbp`) |
| Mapped / Unmapped Reads | `102,397` mapped / `3` unmapped |
| Fast-Path 2-Bit SWAR / Myers+Banded-SW | `99,950` fast-path / `2,447` gapped Myers+SW |
| Alignment Score Sum | `25,369,262` |
| SNPs Called (`Het` / `Hom-Alt`) | `250` (`110` het / `140` hom-alt) |
| Merkle SHA-256 Ops (Full vs 5%-Delta) | `2,047` full vs `112` delta (`53` leaves + `59` internal nodes = `18.28×` fewer) |
| `ROOT_INIT` (Pre-Update Merkle Root) | `deff0d718f806b8e115e9098053f05bcdce8afa9ed293fa27e07953f1e8327c6` |
| `ROOT_DELTA` (Post-Update 5%-Delta Root) | `dfcd7f083cdb3169a675555671d7435174c5ddd6efbdc1a28fd7cf8fe0cbc096` |
| `ROOT_FULL_POST` (Post-Update Full Root) | `dfcd7f083cdb3169a675555671d7435174c5ddd6efbdc1a28fd7cf8fe0cbc096` |
| `VARIANTS_SHA256` (`65,536 × 8 B`) | `3d41a808b2633b39177700ad879b0df92e9b285a56f238dc29bdc5ce881f952e` |
| Delta vs Full Mismatches (Pileup / Call / Root) | `0` / `0` / `0` |

---

## 4. Raw Interleaved Timing Data (`taskset -c 16`, Nanoseconds)

Each OM-2 and C run averages 5 internal trials; 3 interleaved runs yield 15 measured trials per binary (3 runs for Python 3.12). Machine-readable source of truth: [`results.json`](file:///Users/drakestapleton/workspace/omega-dna/docs/evidence/results.json).

### Pure OM-2 (`build/omega-dna`)
- `INDEX_NS`: `[285026, 292594, 294386]` → median **`292,594 ns`** (`0.29 ms`)
- `FULL_AVG_NS`: `[121263094, 121377899, 121257349]` → median **`121,263,094 ns`** (`121.26 ms`, `844,444.9 reads/s`, `108.09 Mbp/s`)
  - `FULL_ALIGN_CALL_AVG_NS`: `[30914083, 30958506, 30941802]` → median **`30,941,802 ns`** (`30.94 ms`, `3,309,438.8 reads/s`, `423.61 Mbp/s`)
  - `FULL_MERKLE_AVG_NS`: `[90348310, 90418501, 90314773]` → median **`90,348,310 ns`** (`90.35 ms`)
- `DELTA_AVG_NS` (5%-locus): `[6721536, 6828621, 6806983]` → median **`6,806,983 ns`** (`6.81 ms`, **`17.81×`** vs OM-2 Full, **`5.37×`** vs C Full, **`280.85×`** vs Py3 Full)
  - `DELTA_ALIGN_CALL_AVG_NS`: `[2000527, 2098604, 2078047]` → median **`2,078,047 ns`** (`2.08 ms`)
  - `DELTA_MERKLE_AVG_NS`: `[4720496, 4729415, 4728497]` → median **`4,728,497 ns`** (`4.73 ms`)

### C99 Reference (`build/omega-dna-c`, `gcc -O3 -mcpu=native`)
- `INDEX_NS`: `[204961, 209537, 209042]` → median **`209,042 ns`** (`0.21 ms`)
- `FULL_AVG_NS`: `[36522167, 36593259, 36371447]` → median **`36,522,167 ns`** (`36.52 ms`, `2,803,776.7 reads/s`, `358.88 Mbp/s`)
  - `FULL_ALIGN_CALL_AVG_NS`: `[11796880, 11839396, 11686495]` → median **`11,796,880 ns`** (`11.80 ms`, `8,680,261.2 reads/s`, `1,111.07 Mbp/s`)
  - `FULL_MERKLE_AVG_NS`: `[24725187, 24753773, 24684829]` → median **`24,725,187 ns`** (`24.73 ms`)
- `DELTA_AVG_NS` (5%-locus): `[2165741, 2213585, 2146806]` → median **`2,165,741 ns`** (`2.17 ms`, `16.86×` vs C Full)
  - `DELTA_ALIGN_CALL_AVG_NS`: `[884691, 931264, 866214]` → median **`884,691 ns`** (`0.88 ms`)
  - `DELTA_MERKLE_AVG_NS`: `[1280969, 1282269, 1280538]` → median **`1,280,969 ns`** (`1.28 ms`)

### Python 3.12 Reference (`ref/omega_dna_ref.py`, `hashlib.sha256`)
- `INDEX_NS`: `[15832249, 15769561, 15410231]` → median **`15,769,561 ns`** (`15.77 ms`)
- `FULL_AVG_NS`: `[1912806507, 1911733769, 1908866601]` → median **`1,911,733,769 ns`** (`1,911.73 ms`, `53,563.9 reads/s`, `6.86 Mbp/s`)
  - `FULL_ALIGN_CALL_AVG_NS`: `[1892545488, 1891630383, 1888698942]` → median **`1,891,630,383 ns`** (`1,891.63 ms`)
  - `FULL_MERKLE_AVG_NS`: `[20255099, 20099098, 20161755]` → median **`20,161,755 ns`** (`20.16 ms`, OpenSSL hardware-accelerated)
- `DELTA_AVG_NS` (5%-locus): `[133188908, 133398735, 133319728]` → median **`133,319,728 ns`** (`133.32 ms`, `14.34×` vs Py3 Full)
  - `DELTA_ALIGN_CALL_AVG_NS`: `[132032643, 132246055, 132170199]` → median **`132,170,199 ns`** (`132.17 ms`)
  - `DELTA_MERKLE_AVG_NS`: `[1153705, 1149736, 1146601]` → median **`1,149,736 ns`** (`1.15 ms`)

---

## 5. Summary Ratios & Honest Caveats

- **OM-2 5%-Delta vs OM-2 Full:** **`17.81×` faster** (`6.81 ms` vs `121.26 ms`)
- **OM-2 5%-Delta vs C `-O3` Full:** **`5.37×` faster** (`6.81 ms` vs `36.52 ms`)
- **OM-2 5%-Delta vs Python 3 Full:** **`280.85×` faster** (`6.81 ms` vs `1,911.73 ms`)
- **OM-2 Full vs Python 3 Full:** **`15.77×` faster** end-to-end (`61.14×` faster on Align + Call)
- **C `-O3` vs OM-2 (same algorithm):** C Full is `3.32×` faster than OM-2 Full (`2.62×` on Align + Call; `3.14×` on 5%-Delta) because `gcc -O3 -mcpu=native` optimizes registers/inlining and omits runtime bounds/overflow/loop traps, while `seed/ng/sha256.om` executes un-inlined OM-1 scalar SHA-256 rounds without ARMv8 crypto extensions.
- **Scope Caveats:** Synthetic `64 Kbp` targeted clinical panel (`102,400` fixed `128 bp` single-end reads); ungapped fast-path reads populate exact algebraic SNP pileups while Myers+SW gapped reads are scored, mapped, and sealed into the Merkle leaf without full CIGAR indel pileup realignment; single-threaded on CPU `16`.
