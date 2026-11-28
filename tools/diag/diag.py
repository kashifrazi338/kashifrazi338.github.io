import csv, os, sys, shutil
sys.path.insert(0, os.path.dirname(__file__))
import shadow_height_batch as S
U = "https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer"
src = S.SecondImage(U, "out", zoom=19)
os.makedirs("out", exist_ok=True)
rows = list(csv.DictReader(open("cands.csv", encoding="utf-8-sig")))
with open("out/dates.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["name", "mosque_lat", "mosque_lon", "date"])
    for r in rows:
        la, lo = float(r["mosque_lat"]), float(r["mosque_lon"])
        d = src.date(la, lo); w.writerow([r["name"], la, lo, d]); print(r["name"], d, flush=True)
        p = src.window(la, lo, 90)
        if p:
            shutil.copy(p, f"out/{r['name']}_mosque.tif")
