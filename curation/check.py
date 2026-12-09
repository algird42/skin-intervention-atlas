"""Integrity checks for the curated tables in data/. Exit code 1 on any problem.

    python -I curation/check.py data
"""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

d = Path(sys.argv[1] if len(sys.argv) > 1 else "data")
rd = lambda f: list(csv.DictReader(open(d / f, encoding="utf-8")))  # noqa: E731
iv, st, ef, lr = rd("interventions.csv"), rd("studies.csv"), rd("effects.csv"), rd("lr_pairs.csv")
errors = []


def check(cond, msg):
    if not cond:
        errors.append(msg)


CELLS = {"KCb", "KCs", "TH17", "T", "NK", "DC", "MAC", "NEU", "MAST", "FIB", "END", "PER", "MEL", "tissue"}
for name, rows, key in [("interventions", iv, "intervention_id"), ("studies", st, "study_id"), ("effects", ef, "effect_id"),
                        ("lr_pairs", lr, "lr_id")]:
    dup = [k for k, n in Counter(r[key] for r in rows).items() if n > 1]
    check(not dup, f"{name}: duplicated {key}: {dup}")
    check(all(r[key] for r in rows), f"{name}: empty {key}")
iv_ids, st_ids = {r["intervention_id"] for r in iv}, {r["study_id"] for r in st}
lr_ids = {r["lr_id"] for r in lr}
for r in ef:
    e = r["effect_id"]
    check(r["intervention_id"] in iv_ids, f"{e}: unknown intervention_id {r['intervention_id']}")
    check(r["study_id"] in st_ids, f"{e}: unknown study_id {r['study_id']}")
    check(r["sign"] in {"-1", "0", "1", ""}, f"{e}: sign {r['sign']!r}")
    check(r["cell_assignment"] in {"measured", "inferred"}, f"{e}: cell_assignment {r['cell_assignment']!r}")
    bad = set(r["cell_type_model"].split(";")) - CELLS
    check(not bad, f"{e}: unknown cell_type_model {bad}")
    check(r["feature"].strip() != "", f"{e}: empty feature")
    for m in filter(None, r["model_lr"].split(";")):
        check(m.split(" ")[0] in lr_ids, f"{e}: model_lr {m!r} not in lr_pairs.csv")


for r in st:
    check(r["source_read"] != "", f"{r['study_id']}: empty source_read")
    check(r["pmid"] == "" or r["pmid"].isdigit(), f"{r['study_id']}: pmid {r['pmid']!r}")
for r in lr:
    for col in ("sources", "targets"):
        bad = set(r[col].split(";")) - CELLS
        check(not bad, f"lr {r['lr_id']}: unknown {col} {bad}")
j = json.load(open(d / "intervention_effects.json", encoding="utf-8"))
check(sum(len(i["effects"]) for i in j["interventions"]) == len(ef), "JSON and effects.csv disagree on row count")

if errors:
    print(f"{len(errors)} problem(s):", *errors, sep="\n  ")
    sys.exit(1)
print(f"ok: {len(iv)} interventions, {len(st)} studies, {len(ef)} effects, {len(lr)} ligand-receptor pairs")
