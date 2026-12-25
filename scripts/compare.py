"""Compare a new run with the values of the report:  python scripts/compare.py rep_bli2_mid.json [more files]"""
import csv
import json
import sys
from pathlib import Path

TABLE = Path(__file__).resolve().parent.parent / "results" / "steady_runs.csv"
LIMITS = {"MFR": ("mass_flow_ratio", 0.005), "PR": ("pressure_recovery", 0.003), "DC60_2D": ("distortion_dc60", 0.010)}


def main(files):
    reported = {r["case"]: r for r in csv.DictReader(open(TABLE))}
    bad = 0
    print(f"{'case':12s}{'quantity':24s}{'report':>9s}{'this run':>10s}{'limit':>8s}")
    for name in files:
        run = json.load(open(name))
        for key, (column, limit) in LIMITS.items():
            old, new = float(reported[run["tag"]][column]), run[key]
            ok = abs(new - old) <= limit
            bad += not ok
            print(f"{run['tag']:12s}{column:24s}{old:9.4f}{new:10.4f}{limit:8.3f}  {'ok' if ok else 'DIFFERENT'}")
    return bad


if __name__ == "__main__":
    sys.exit(1 if main(sys.argv[1:]) else 0)
