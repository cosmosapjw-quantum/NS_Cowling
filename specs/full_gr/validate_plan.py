#!/usr/bin/env python3
"""Validate the finite planning contract. Does not execute or certify physics."""
import argparse
import hashlib
import json
import math
from pathlib import Path

def reject_constant(value):
    raise ValueError("Non-finite JSON constant: " + value)

def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("Duplicate JSON key: " + key)
        result[key] = value
    return result

def read_json(path):
    value = json.loads(path.read_text(), object_pairs_hook=unique_object,
                       parse_constant=reject_constant)
    def finite(x):
        if isinstance(x, float):
            assert math.isfinite(x), "non-finite number"
        elif isinstance(x, list):
            for y in x: finite(y)
        elif isinstance(x, dict):
            for y in x.values(): finite(y)
    finite(value)
    return value

def validate(root):
    dag = read_json(root / "dag_lock.json")
    base = read_json(root / "baseline.json")
    bench = read_json(root / "benchmark_matrix.json")
    caps = read_json(root / "mode_support_matrix.json")
    expected = [f"G{i:02d}" for i in range(32)]
    nodes = dag["nodes"]
    ids = [n["id"] for n in nodes]
    assert ids == expected, "fixed node IDs or order changed"
    assert dag["automatic_node_creation"] is False
    assert dag["proposal_status"] == "PROPOSED"
    edges = []
    acceptance = []
    steps = []
    for n in nodes:
        assert n["status"] == "PLANNED", n["id"] + ": plan status is not execution"
        assert n["execution_status"] == "NOT_RUN", n["id"] + ": fabricated execution status"
        ds = n["depends_on"]
        assert len(ds) == len(set(ds)), "duplicate dependency"
        assert all(d in expected and d != n["id"] for d in ds), "invalid dependency"
        edges.extend([[d, n["id"]] for d in ds])
        assert n["resource_profile"] in dag["resource_profiles"]
        assert n["goal"] and n["theory_output"] and n["stop"]
        assert n["sources"] and n["proposed_paths"] and n["interfaces"]
        assert len(n["acceptance"]) == 4, n["id"] + ": AC count"
        for j, ac in enumerate(n["acceptance"], 1):
            assert ac["id"] == f"AC-{n['id']}-{j:02d}"
            assert ac["status"] == "NOT_RUN" and ac["required_evidence"] is True
            assert len(ac["criterion"]) > 20
            acceptance.append(ac["id"])
        for prefix in ("R", "C"):
            seq = n[prefix]
            assert [s["id"] for s in seq] == [f"{prefix}{i}" for i in range(1, 11)]
            for s in seq:
                assert s["status"] == "NOT_RUN"
                assert len(s["instruction"]) > 15
                steps.append((n["id"], s["id"], s["instruction"]))
        for command in n["verification_commands"]:
            assert command["status"] == "PROPOSED_NOT_RUN"
            assert "python_frontend/tests/full_gr/" in command["command"]
    assert len(acceptance) == len(set(acceptance)) == 128
    incoming = {n["id"]: set(n["depends_on"]) for n in nodes}
    order = []
    while incoming:
        ready = sorted(k for k, ds in incoming.items() if not ds)
        assert ready, "cycle detected"
        order.extend(ready)
        for k in ready: del incoming[k]
        for ds in incoming.values(): ds.difference_update(ready)
    assert len(edges) == len({tuple(e) for e in edges})
    topo = {"node_ids": ids, "edges": sorted(edges)}
    sha = hashlib.sha256(json.dumps(topo, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    assert sha == dag["topology_sha256"], "topology hash mismatch"
    assert (dag["node_count"], dag["edge_count"], dag["acceptance_count"]) == (32, len(edges), 128)
    assert dag["theory_instruction_count"] == dag["coding_instruction_count"] == 320
    assert dag["source_baseline"] == base["commit"] == "c78870f9127ef657a88f54751b6887bf5d3a5558"
    assert base["previous_epoch"]["next_node"] is None
    assert base["new_scientific_execution"] == "NOT_RUN"
    assert len(base["source_files"]) == 10
    assert [b["id"] for b in bench["cases"]] == [f"B{i:02d}" for i in range(32)]
    for case in bench["cases"]:
        assert case["execution_status"] == "NOT_RUN"
        assert all(owner in ids for owner in case["owners"])
    assert [c["id"] for c in caps["combinations"]] == [f"C{i:02d}" for i in range(1, 9)]
    assert all(c["current_status"] == "PLANNED_NOT_IMPLEMENTED" for c in caps["combinations"])
    spec = (root / "SPEC.md").read_text()
    plan = (root / "PLAN.md").read_text()
    assert spec in plan, "standalone plan does not contain the complete spec"
    assert plan.count("- [ ] **R") == plan.count("- [ ] **C") == 320
    assert all(f"## {n['id']}. {n['title']}" in plan for n in nodes)
    assert "K_0-\\omega K_1+\\omega^2K_2" in spec, "QEP convention conversion absent"
    return {
        "status": "PASS_PLAN_STRUCTURE",
        "scientific_solver_execution": "NOT_RUN",
        "scientific_acceptance_pass_count": 0,
        "nodes": 32,
        "edges": len(edges),
        "acceptance": 128,
        "R_steps": 320,
        "C_steps": 320,
        "benchmark_case_specs": 32,
        "combination_specs": 8,
        "topology_sha256": sha,
        "topological_order": order,
        "next_proposed_node": "G00",
        "meaning": "IDs, dependencies, fixed bounds, status honesty and document consistency only; not theorem or numerical-physics validation.",
    }

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--next", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = validate(args.root)
    encoded = json.dumps(result, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    print(result["next_proposed_node"] if args.next else encoded, end="\n" if args.next else "")

if __name__ == "__main__":
    main()
