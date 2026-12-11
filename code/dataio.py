"""Reading the data folder: config, photos and the time each photo was taken."""
import csv
import json
import os

from PIL import Image

IMAGE_EXT = (".jpg", ".jpeg", ".png")


def load_config(data_dir):
    """Settings of a data folder (config.json): date, stick size, camera calibration
    (base_px, cm_per_px), UTC offset, batch names and the reference position."""
    with open(os.path.join(data_dir, "config.json"), encoding="utf-8") as fh:
        return json.load(fh)


def list_images(folder):
    """Image files of a folder, sorted by name."""
    return sorted(f for f in os.listdir(folder) if f.lower().endswith(IMAGE_EXT))


def clock_to_hours(s):
    """'12:45' or '12:45:30' -> 12.758...: hours + minutes / 60 + seconds / 3600."""
    parts = [float(p) for p in s.strip().split(":")]
    while len(parts) < 3:                 # missing seconds count as 0
        parts.append(0.0)
    return parts[0] + parts[1] / 60 + parts[2] / 3600


def exif_time(path):
    """Local clock time (hours) from the photo's EXIF DateTimeOriginal, or None."""
    exif = Image.open(path).getexif()
    # 0x8769 points to the Exif sub-directory, where tag 36867 is DateTimeOriginal (when the
    # photo was taken); tag 306 is the file's DateTime. Both read "YYYY:MM:DD HH:MM:SS".
    stamp = exif.get_ifd(0x8769).get(36867) or exif.get(306)   # DateTimeOriginal, else DateTime
    if not stamp:
        return None
    return clock_to_hours(stamp.split(" ")[1])   # keep the time part


def photo_times(folder):
    """Times for every photo in a folder: from times.csv if present, else EXIF.

    times.csv has two columns: filename,time  (time as HH:MM or HH:MM:SS).
    """
    names = list_images(folder)
    csv_path = os.path.join(folder, "times.csv")
    table = {}
    if os.path.exists(csv_path):
        with open(csv_path, encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                table[row["filename"]] = clock_to_hours(row["time"])
    times = []
    for n in names:
        t = table.get(n)
        if t is None:
            t = exif_time(os.path.join(folder, n))
        if t is None:
            raise ValueError(f"No time for {n}: add it to {csv_path}")
        times.append(t)
    return names, times


def load_truth(folder):
    """Optional true shadow lengths (synthetic data only): truth.csv filename,length_cm."""
    path = os.path.join(folder, "truth.csv")
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return {r["filename"]: float(r["length_cm"]) for r in csv.DictReader(fh)}
