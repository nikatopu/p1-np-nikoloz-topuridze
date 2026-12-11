"""Run everything: (synthetic data generation), measurement and estimation, sensitivity analysis.

Usage:
    python code/run_all.py                                # clean synthetic data (generated first)
    python code/run_all.py --data data/simulated_field    # realistic simulated photos
    python code/run_all.py --data data/real   # your photos
"""
import argparse
import os
import time

import main as pipeline
import make_synthetic
import model_check
import sensitivity

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--data", default=os.path.join(ROOT, "data", "synthetic"))
    a = p.parse_args()
    t0 = time.time()
    data = os.path.normpath(a.data)
    if os.path.basename(data) in make_synthetic.PROFILES:   # simulated data: regenerate the photos first
        make_synthetic.main([os.path.basename(data)])
    out = os.path.join(ROOT, "results", os.path.basename(data))
    pipeline.run(data, out)                    # measure, estimate, write lengths_*.csv
    import sys
    # sensitivity.main() reads its arguments from sys.argv; it reuses the lengths_*.csv above
    sys.argv = ["sensitivity.py", "--data", data, "--out", out]
    sensitivity.main()
    model_check.main(["--data", data, "--out", out])
    print(f"\nAll done in {time.time() - t0:.0f} s. Results in {out}")
