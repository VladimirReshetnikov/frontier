#!/usr/bin/env python3
"""Reproduce bounded compiler checks and uncapped two-seed corpus results."""
import csv
import hashlib
import json
from pathlib import Path
from time import perf_counter

import unknot_checkpoint as uc
from vendor_fastunknot.two_meridian import two_meridian_decide, verify_two_meridian_certificate


def run():
    root = Path(__file__).resolve().parent
    results = root/"results"
    results.mkdir(exist_ok=True)
    rows = []
    for path in sorted((root/"examples").glob("*.json")):
        model = uc.load_model(path)
        prof = uc.profile(model)
        plan = prof["selected_plan"]
        uc.verify_plan(model, plan)
        over = uc.overarc_plan(model)
        start = perf_counter()
        certificate = two_meridian_decide(model.diagram, seconds=None, max_work=None, max_attempts=None)
        if certificate["status"] != "INCONCLUSIVE":
            assert verify_two_meridian_certificate(model.diagram, certificate["certificate"], max_work=None)
        two_seconds = perf_counter()-start
        start = perf_counter()
        try:
            compiled = uc.compile_formula(model, plan, max_products=250_000,
                                          max_terms=50_000, max_degree=256,
                                          max_coefficient_bits=262_144)
            compilation = dict(status="COMPILED", **compiled["statistics"])
        except uc.CompilerLimit as exc:
            compilation = dict(status="INCONCLUSIVE", reason=str(exc))
        compile_seconds = perf_counter()-start
        rows.append(dict(name=path.stem, input_file_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                         input_pd_sha256=model.digest, crossings=model.diagram.crossings,
                         selected_plan=plan, candidate_count=len(prof["candidates"]),
                         baseline_H_hex=hex(2**max(0, model.arcs-1)),
                         overarc_seed_count=len(over["seeds"]),
                         overarc_degree_hex=over["max_degree_hex"],
                         overarc_degree_upper_bound=2*(model.arcs-len(over["seeds"]))+1,
                         compilation=compilation, compilation_seconds=compile_seconds,
                         two_seed=certificate, two_seed_seconds=two_seconds))
        print(path.stem, plan["policy"], "k=",len(plan["seeds"]),
              "D=",int(plan["max_degree_hex"],16), compilation["status"], certificate["status"], flush=True)
    result = dict(schema="unknot-checkpoint-corpus-v1", source_commit=uc.COMMIT,
                  purpose="Reproducible correctness and scope checks; not an asymptotic speed benchmark",
                  general_solver_run=False,
                  compiler_limits=dict(max_products=250_000, max_terms=50_000, max_degree=256,
                                       max_coefficient_bits=262_144),
                  rows=rows)
    (results/"corpus.json").write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    with (results/"corpus.csv").open("w", newline="") as out:
        writer=csv.writer(out)
        writer.writerow(["input", "crossings", "policy", "seeds", "formal_degree", "H", "all_seed_H",
                         "overarc_seeds", "overarc_degree", "compiler_status", "two_seed_verdict"])
        for row in rows:
            p=row["selected_plan"]
            writer.writerow([row["name"], row["crossings"], p["policy"], len(p["seeds"]),
                             int(p["max_degree_hex"],16), int(p["score_hex"],16),
                             int(row["baseline_H_hex"],16), row["overarc_seed_count"],
                             int(row["overarc_degree_hex"],16), row["compilation"]["status"], row["two_seed"]["status"]])
    for name, choice in [("trefoil", "all-seed"), ("trefoil", "best"), ("unknot", "best")]:
        model=uc.load_model(root/"examples"/(name+".json"))
        formula=uc.compile_formula(model, uc.choose_plan(model, choice))
        prefix=results/(name+"_"+choice.replace("-", "_"))
        prefix.with_suffix(".json").write_text(json.dumps(formula, indent=2, sort_keys=True)+"\n")
        prefix.with_suffix(".smt2").write_text(uc.smt2(formula))
    return result


if __name__ == "__main__":
    run()
