"""Review sheet: World Imagery chips of missing buildings with their outline and heights (for checking the live test)."""
import csv, io, sys, math, random
import numpy as np, requests, shapefile, cv2

out, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12
only = sys.argv[3] if len(sys.argv) > 3 else ""
name = sys.argv[4] if len(sys.argv) > 4 else "review_missing_buildings.jpg"
rows = {r["id"]: r for r in csv.DictReader(open(f"{out}/etod_missing_buildings.csv", encoding="utf-8-sig"))}
sf = shapefile.Reader(f"{out}/etod_missing_buildings_polygons.shp")
flds = [f[0] for f in sf.fields[1:]]
items = []
for sr in sf.iterShapeRecords():
    rec = dict(zip(flds, sr.record))
    items.append((rec, sr.shape.points))
if only:
    items = [it for it in items if only in str(it[0].get("STATUS", ""))]
random.seed(3)
conf = [it for it in items if "confirmed" in str(it[0].get("STATUS", ""))]
other = [it for it in items if it not in conf]
pick = random.sample(conf, min(n // 2, len(conf))) + random.sample(other, min(n - min(n // 2, len(conf)), len(other)))
chips = []
for rec, pts in pick:
    pts = np.array(pts)
    cx, cy = pts[:, 0].mean(), pts[:, 1].mean()
    half = 60.0                                   # m
    dla = half / 110540.0; dlo = half / (111320.0 * math.cos(math.radians(cy)))
    bb = (cx - dlo, cy - dla, cx + dlo, cy + dla)
    S = 360
    u = ("https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/export"
         f"?bbox={bb[0]},{bb[1]},{bb[2]},{bb[3]}&bboxSR=4326&imageSR=4326&size={S},{S}&format=jpg&f=image")
    try:
        img = cv2.imdecode(np.frombuffer(requests.get(u, timeout=60).content, np.uint8), cv2.IMREAD_COLOR)
    except Exception:
        img = None
    if img is None:
        img = np.zeros((S, S, 3), np.uint8)
    img = cv2.resize(img, (S, S))
    px = np.column_stack([(pts[:, 0] - bb[0]) / (bb[2] - bb[0]) * S, (bb[3] - pts[:, 1]) / (bb[3] - bb[1]) * S]).astype(np.int32)
    cv2.polylines(img, [px], True, (0, 0, 255), 2, cv2.LINE_AA)
    t1 = f"{rec.get('ID')} area {rec.get('AREA')}"
    t2 = f"Atlas {rec.get('GBA_H')} corr {rec.get('CORR_H')} shadow {rec.get('SHADOW_H') or '-'}"
    t3 = f"final {rec.get('FINAL_H')} m  pen {rec.get('PENETR_M')} m  {str(rec.get('STATUS'))[:22]}"
    cv2.rectangle(img, (0, 0), (S, 58), (0, 0, 0), -1)
    for i, t in enumerate((t1, t2, t3)):
        cv2.putText(img, t, (5, 16 + 18 * i), cv2.FONT_HERSHEY_SIMPLEX, 0.45, (255, 255, 255), 1, cv2.LINE_AA)
    cv2.putText(img, "120 m", (S - 60, S - 8), cv2.FONT_HERSHEY_SIMPLEX, 0.45, (255, 255, 255), 1, cv2.LINE_AA)
    chips.append(img)
while len(chips) % 4:
    chips.append(np.zeros_like(chips[0]))
grid = np.vstack([np.hstack(chips[i:i + 4]) for i in range(0, len(chips), 4)])
cv2.imwrite(f"{out}/{name}", grid, [cv2.IMWRITE_JPEG_QUALITY, 88])
print("review sheet:", len(pick), "buildings")
