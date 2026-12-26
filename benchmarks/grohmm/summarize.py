"""Summarize a fresh, verified benchmark directory downloaded from Nextflow."""

import csv
import sys
from pathlib import Path


def read(path, delimiter="\t"):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


root = Path(sys.argv[1])
print((root / "verification.txt").read_text().strip())
grid = read(root / "baseline.tuning.csv", ",")
trace = read(root / "trace.tsv")
print("\nTuning including preparation: elapsed_s estimated_cpu_s max_task_MiB")
for label, processes in [("baseline", {"BASELINE"}), ("shared", {"PREPARE", "SHARED"})]:
    tasks = [r for r in trace if r["name"].split()[0] in processes]
    if len(tasks) != len(grid) + len(processes) - 1 or any(r["status"] != "COMPLETED" for r in tasks):
        sys.exit("Expected a fresh trace with no cached or missing tuning tasks")
    elapsed = max(int(r["complete"]) for r in tasks) - min(int(r["start"]) for r in tasks)
    cpu = sum(int(r["realtime"]) * float(r["%cpu"]) / 100 for r in tasks)
    peak = max(int(r["peak_rss"]) for r in tasks)
    print(f"{label} {elapsed / 1000:.3f} {cpu / 1000:.3f} {peak / 2**20:.1f}")

print("\ndetectTranscripts only: sum_wall_s sum_cpu_s max_process_MiB")
for label, keys in [("grid", [f"{r['UTS']}_{r['LtProbB']}" for r in grid]), ("refit", ["refit"])]:
    metrics = [row for key in keys for row in read(root / "gamma" / key / "metrics.tsv")]
    for arm in ["stock", "cached"]:
        fits = [r for r in metrics if r["arm"] == arm]
        if len(fits) != len(keys):
            sys.exit(f"Incomplete {arm} metrics for {label}")
        wall = sum(float(r["wall_s"]) for r in fits)
        cpu = sum(float(r["cpu_s"]) for r in fits)
        peak = max(int(r["peak_kib"]) for r in fits)
        print(f"{label}/{arm} {wall:.3f} {cpu:.3f} {peak / 1024:.1f}")
