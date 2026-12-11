"""Calibrate the camera once for your real photos (the phone must not move).

Opens one photo. Click, in this order:
  1. the centre of the stick (where it stands on the ground),
  2. one mark on the ruler,
  3. another mark on the ruler.
Then type the distance between the two ruler marks in cm.
base_px and cm_per_px are written into data/real/config.json.

Usage: python code/calibrate.py data/real/equispaced/IMG_0001.jpg
"""
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

from imageproc import load_rgb

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return
    path = sys.argv[1]
    cfg_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "..", "data", "real", "config.json")
    img = load_rgb(path)                  # rotated by EXIF exactly as the detector sees it
    plt.imshow(img)
    plt.title("Click: 1) stick base, 2) ruler mark, 3) second ruler mark")
    pts = plt.ginput(3, timeout=0)
    plt.close()
    if len(pts) < 3:
        print("Need three clicks.")
        return
    base, p1, p2 = (np.array(p) for p in pts)
    cm = float(input("Distance between the two ruler marks (cm): "))
    # scale = real distance / pixel distance (Euclidean norm of the click difference).
    # One number holds for the whole image because the camera looks straight down at
    # flat ground, so there is no perspective change across the image.
    cm_per_px = cm / np.linalg.norm(p2 - p1)
    with open(cfg_path, encoding="utf-8") as fh:
        cfg = json.load(fh)
    cfg["base_px"] = [round(float(base[0]), 1), round(float(base[1]), 1)]
    cfg["cm_per_px"] = round(float(cm_per_px), 6)
    with open(cfg_path, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=2)
    print(f"base_px = {cfg['base_px']}, cm_per_px = {cfg['cm_per_px']}  -> saved to {cfg_path}")


if __name__ == "__main__":
    main()
