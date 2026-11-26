"""Tall structures from the Geofabrik OSM extract: power pylons, masts, towers, communication towers, water towers,
chimneys, minarets, storage tanks, cranes. Writes a compact csv.gz: lat, lon, radius_m, type, osm_height_m."""
import json, subprocess, sys, math, gzip, csv, io, re
from collections import Counter
pbf, w, s, e, n, out = sys.argv[1], *map(float, sys.argv[2:6]), sys.argv[6]
run = lambda c: (print("$", " ".join(c), flush=True), subprocess.run(c, check=True))
run(["osmium", "extract", "-b", f"{w},{s},{e},{n}", pbf, "-o", "box.pbf", "--overwrite", "-s", "smart"])
run(["osmium", "tags-filter", "box.pbf", "n/power=tower", "nwr/man_made=mast", "nwr/man_made=tower", "nwr/man_made=communications_tower",
     "nwr/man_made=water_tower", "nwr/man_made=chimney", "nwr/man_made=minaret", "nwr/tower:type=minaret", "nwr/building:part=minaret",
     "nwr/building=minaret", "nwr/man_made=storage_tank", "nwr/man_made=crane", "nwr/man_made=flagpole", "nwr/man_made=lighthouse",
     "nwr/building=water_tower", "nwr/man_made=antenna", "-o", "f.pbf", "--overwrite"])
run(["osmium", "export", "f.pbf", "-f", "geojsonseq", "-a", "type,id", "-o", "f.geojsonseq", "--overwrite"])

def kind(p):
    mm = p.get("man_made", ""); tt = p.get("tower:type", "")
    if p.get("power") == "tower":
        return "pylon"
    if "minaret" in (mm, tt, p.get("building", ""), p.get("building:part", "")):
        return "minaret"
    if mm == "water_tower" or p.get("building") == "water_tower":
        return "water tower"
    if mm == "storage_tank":
        return "water tank" if p.get("content", "water") == "water" else "tank"
    if mm == "communications_tower" or tt in ("communication", "telecommunication") or mm in ("mast", "antenna") and "communication" in json.dumps(p):
        return "communication tower"
    if mm in ("mast", "antenna"):
        return "mast"
    if mm == "chimney":
        return "chimney"
    if mm == "crane":
        return "crane"
    if mm == "flagpole":
        return "flagpole"
    if mm == "lighthouse":
        return "lighthouse"
    if tt == "lighting":
        return "lighting tower"
    if mm == "tower":
        return "tower"
    return None

def num(v):
    m = re.match(r"\s*([\d.]+)\s*(m|ft|')?", str(v or ""))
    if not m:
        return ""
    x = float(m.group(1)) * (0.3048 if m.group(2) in ("ft", "'") else 1.0)
    return round(x, 1) if 0 < x < 1000 else ""

rows = []
for line in open("f.geojsonseq", encoding="utf-8"):
    line = line.strip().lstrip("\x1e")
    if not line:
        continue
    f = json.loads(line); p = f["properties"]; k = kind(p)
    if not k:
        continue
    g = f["geometry"]; t = g["type"]
    cs = [g["coordinates"]] if t == "Point" else g["coordinates"] if t == "LineString" else g["coordinates"][0] if t == "Polygon" else \
        [c for poly in g["coordinates"] for c in poly[0]] if t == "MultiPolygon" else []
    if not cs:
        continue
    lo = sum(c[0] for c in cs) / len(cs); la = sum(c[1] for c in cs) / len(cs)
    kx = 111320 * math.cos(math.radians(la))
    r = max(math.hypot((c[0] - lo) * kx, (c[1] - la) * 110700) for c in cs)
    rows.append([round(la, 6), round(lo, 6), min(80, round(r)), k, num(p.get("height"))])
buf = io.StringIO(); wr = csv.writer(buf); wr.writerow(["lat", "lon", "radius_m", "type", "osm_height_m"]); wr.writerows(rows)
with gzip.open(out, "wt") as fo:
    fo.write(buf.getvalue())
print("DONE", len(rows), Counter(r[3] for r in rows).most_common(), sum(1 for r in rows if r[4] != ""), "with height tag")
