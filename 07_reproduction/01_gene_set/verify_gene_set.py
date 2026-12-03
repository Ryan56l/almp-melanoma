"""Integrity check for the distributed ALMP gene set (no third-party input needed)."""
import csv, hashlib, sys
from pathlib import Path

EXPECTED = {
    "SEG1_ADIPOKINE_CORE": 22, "SEG2_LIPID_PATHWAY": 262, "SEG3_EXECUTOR": 39,
    "ALMP_COMPOSITIONAL_AXIS": 16, "ALMP_TUMOR_INTRINSIC_AXIS": 292, "ALMP_ALL_308": 308,
}
SHA256 = "c69e378c3201f4ab27e4066d00b9e7704ed599e2f8553bb2045cd8caad3db9ba"

here = Path(__file__).resolve().parent
gmt = here / "ALMP_gene_set_v1.gmt"
raw = gmt.read_bytes()
sets = {}
for line in raw.decode("utf-8").splitlines():
    parts = line.split("\t")
    if len(parts) > 2:
        sets[parts[0]] = parts[2:]

ok = True
if hashlib.sha256(raw).hexdigest() != SHA256:
    print("FAIL sha256 mismatch"); ok = False
for name, n in EXPECTED.items():
    got = len(sets.get(name, []))
    if got != n:
        print(f"FAIL {name}: {got} genes, expected {n}"); ok = False
known = {r["gene"] for r in csv.DictReader(open(here / "ALMP_gene_axis_assignment_v1.csv", encoding="utf-8-sig"))}
missing = sorted({g for genes in sets.values() for g in genes} - known)
if missing:
    print("FAIL genes absent from the assignment table:", missing[:10]); ok = False
print("PASS" if ok else "FAILED")
sys.exit(0 if ok else 1)
