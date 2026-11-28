#!/usr/bin/env python3
"""Check whether closed-loop reversal preserves the central-state filter."""

import csv
import gzip
from pathlib import Path

from test_central_unwrapped_filter import filter_trace


def audit_file(path, length):
    checked = kept_to_rejected = rejected_to_kept = 0
    witness = None
    with gzip.open(path, "rt", newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            q = int(row["q"])
            trace = [sum(1 << i for i, bit in enumerate(state) if bit == "1")
                     for state in row["state_trace"].split(">")]
            dirs = [1 if op.startswith("R") else -1 for op in row["operator_word"].split()]
            before, before_axis, before_hit = filter_trace(trace, dirs, length, True)
            pi_word = [f"P{op[1:]}" for op in row["operator_word"].split()]
            for a in range(q):
                for b in range(a + 2, q + 1):
                    if trace[a] != trace[b]:
                        continue
                    new_trace = trace[:a + 1] + trace[a + 1:b][::-1] + trace[b:]
                    new_dirs = dirs[:a] + [-d for d in dirs[a:b][::-1]] + dirs[b:]
                    after, after_axis, after_hit = filter_trace(new_trace, new_dirs, length, True)
                    checked += 1
                    if not before and after:
                        kept_to_rejected += 1
                        if witness is None:
                            witness = {
                                "x0": row["x0"], "q": q, "pi_word": pi_word,
                                "reversed_pi_word": pi_word[::-1],
                                "loop_interval": [a, b], "before_rejected": before,
                                "after_rejected": after,
                                "before_axis_T": before_axis, "before_first_hit": before_hit,
                                "after_axis_T": after_axis, "after_first_hit": after_hit,
                                "state_trace": row["state_trace"],
                            }
                    elif before and not after:
                        rejected_to_kept += 1
    return checked, kept_to_rejected, rejected_to_kept, witness


def main():
    data_dir = Path(__file__).resolve().parent / "results"
    totals = [0, 0, 0]
    for length in (4, 6):
        path = data_dir / f"exact_closed_paths_L{length}_Nf2_q_le_10.csv.gz"
        checked, kept_to_rejected, rejected_to_kept, witness = audit_file(path, length)
        totals = [a + b for a, b in zip(totals, (checked, kept_to_rejected, rejected_to_kept))]
        print(f"L={length}: reversals={checked}, allowed->rejected={kept_to_rejected}, "
              f"rejected->allowed={rejected_to_kept}")
        if witness:
            print(f"  allowed-path counterexample={witness}")
    print(f"TOTAL: reversals={totals[0]}, allowed->rejected={totals[1]}, "
          f"rejected->allowed={totals[2]}")


if __name__ == "__main__":
    main()
