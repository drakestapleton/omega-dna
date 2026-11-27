#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Build, gate-verify, and run head-to-head CPU-16 benchmarks for omega-dna on DGX Spark.
set -euo pipefail

OMC="${OMC:-$HOME/canon/omega-mv/seed/out/omc}"
SHA_OM="${SHA_OM:-$HOME/canon/omega-mv/seed/ng/sha256.om}"
CPU="${CPU:-16}"
PINNED_OMC_SHA="28fca13d44054e26f78c33d1753fd5c005d08e9144d95985c90bd75b60885072"

ACTUAL_OMC_SHA="$(sha256sum "$OMC" | awk '{print $1}')"
if [ "$ACTUAL_OMC_SHA" != "$PINNED_OMC_SHA" ]; then
  echo "ERROR: omc sha256 mismatch: got $ACTUAL_OMC_SHA expected $PINNED_OMC_SHA" >&2
  exit 2
fi

mkdir -p build

# 1. Compile pure OM-2 omega-dna and dna-gate
{ printf "om2\n"; cat "$SHA_OM" om/dna_core.om om/omega_dna.om; } > build/omega_dna.unit.om
"$OMC" < build/omega_dna.unit.om > build/omega-dna.tmp
chmod +x build/omega-dna.tmp && mv -f build/omega-dna.tmp build/omega-dna

{ printf "om2\n"; cat "$SHA_OM" om/dna_core.om om/dna_gate.om; } > build/dna_gate.unit.om
"$OMC" < build/dna_gate.unit.om > build/dna-gate.tmp
chmod +x build/dna-gate.tmp && mv -f build/dna-gate.tmp build/dna-gate

# 2. Compile C reference (-O3 -mcpu=native)
gcc -O3 -mcpu=native -std=c99 -Wall -Wextra -o build/omega-dna-c.tmp ref/omega_dna_ref.c
mv -f build/omega-dna-c.tmp build/omega-dna-c

# 3. Record binary sizes
echo "=== BINARY SIZES ==="
stat -c "OMEGA_DNA_BYTES=%s" build/omega-dna
stat -c "DNA_GATE_BYTES=%s" build/dna-gate
stat -c "C_REF_BYTES=%s" build/omega-dna-c
echo "OMEGA_DNA_SHA256=$(sha256sum build/omega-dna | awk '{print $1}')"
echo "DNA_GATE_SHA256=$(sha256sum build/dna-gate | awk '{print $1}')"
echo "C_REF_SHA256=$(sha256sum build/omega-dna-c | awk '{print $1}')"

# 4. Run 8/8 negative/refusal & provenance gate suite on CPU 16
echo "=== DNA_GATE (taskset -c $CPU) ==="
taskset -c "$CPU" ./build/dna-gate | tee build/gate.out

# 5. Run head-to-head benchmarks on CPU 16
echo "=== OMEGA_DNA OM-2 (taskset -c $CPU) ==="
taskset -c "$CPU" ./build/omega-dna | tee build/om2.out

echo "=== C_REF gcc -O3 -mcpu=native (taskset -c $CPU) ==="
taskset -c "$CPU" ./build/omega-dna-c | tee build/c_ref.out

echo "=== PYTHON3_REF (taskset -c $CPU) ==="
taskset -c "$CPU" python3 ref/omega_dna_ref.py | tee build/py3_ref.out

# 6. Automated 3-way bit-exact parity assertion (OM-2 vs C vs Python 3)
python3 - << 'PY'
def parse(path):
    d = {}
    for line in open(path):
        line = line.strip()
        if "=" in line:
            k, v = line.split("=", 1)
            d[k] = v
    return d

om = parse("build/om2.out")
cr = parse("build/c_ref.out")
py = parse("build/py3_ref.out")

parity_keys = [
    "REF_BP", "READS", "READ_BP", "LOCI", "DIRTY_COHORTS",
    "MAPPED", "UNMAPPED", "FASTPATH_2BIT", "GAPPED_MYERS_SW",
    "SNPS_CALLED", "SNPS_HET", "SNPS_HOM_ALT", "SCORE_SUM",
    "DELTA_SHA256_OPS", "FULL_SHA256_OPS", "DELTA_LOCI_TOUCHED", "DELTA_MERKLE_NODES",
    "ROOT_INIT", "ROOT_DELTA", "ROOT_FULL_POST", "VARIANTS_SHA256",
    "DELTA_VS_FULL_PILEUP_MISMATCH", "DELTA_VS_FULL_CALL_MISMATCH", "DELTA_VS_FULL_ROOT_MISMATCH",
]
errors = 0
for k in parity_keys:
    if not (om.get(k) == cr.get(k) == py.get(k)):
        print(f"PARITY_FAIL {k}: om2={om.get(k)} c={cr.get(k)} py={py.get(k)}")
        errors += 1
if errors:
    raise SystemExit(1)
print(f"THREE_WAY_PARITY_PASS keys={len(parity_keys)} om2==c_ref==py3 BIT_EXACT=1")
PY
