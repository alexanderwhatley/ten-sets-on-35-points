"""Run the exact arithmetic certificate for the 35-point separation."""
import argparse
from collections import Counter
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent

def run_full_graph():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        executable = tmp / "verify_graph"
        potential = tmp / "potential"
        actual = tmp / "recurrent.tsv"
        potential.write_bytes(gzip.decompress((HERE / "potential.u16le.gz").read_bytes()))
        subprocess.run([os.environ.get("CXX", "g++"), "-std=c++20", "-O3",
                        str(HERE / "verify_graph.cpp"), "-o", str(executable)], check=True)
        subprocess.run([str(executable), str(potential), str(actual)], check=True)
        observed = Counter(tuple(map(int, line.split())) for line in actual.read_text().splitlines())
        graph = json.loads((HERE / "full10_upper35.json").read_text())
        expected = Counter(map(tuple, graph["graph"]["edges"]))
        if observed != expected or graph["anchor"] != 2866577:
            raise ValueError("Regenerated graph differs from the determinant check input")
        print("All 70 recurrent arcs match the finite certificate, including both action masks.",
              flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true",
                        help="Use the supplied recurrent graph instead of regenerating it.")
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("run with Python assertions enabled")
    for script in ("verify_full10_straight.py", "explicit_wiring/verify_wiring.py", "verify_full10_pseudo.py"):
        subprocess.run([sys.executable, "-E", str(HERE / script)], check=True)
    if not args.quick:
        run_full_graph()
    subprocess.run([sys.executable, "-E", str(HERE / "verify_full10_upper.py")], check=True)
    if args.quick:
        print("Quick check passed using the supplied recurrent graph.")
    else:
        print("Full finite certificate passed.")

if __name__ == "__main__":
    main()
