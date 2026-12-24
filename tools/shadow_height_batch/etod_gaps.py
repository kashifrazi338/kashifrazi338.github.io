"""
eTOD gap finder - buildings that should be eTOD obstacles but are missing from the eTOD data.

1. Buildings with heights come from the GlobalBuildingAtlas (GBA.LoD1, Hugging Face zhu-xlab), downloaded once per 5-degree
   tile and kept in a cache folder.
2. Every building is tested against the ICAO Annex 15 obstacle data collection surfaces:
     Area 1   whole State                                   height >= 100 m
     Area 2a  runway strip (+ clearway)                     top above 3 m over the nearest runway centreline elevation
     Area 2b  10 km from each 2a end, splay 15 %, 1.2 %     top above (runway end elevation + 1.2 % of the distance); >= 3 m
     Area 2c  within 10 km of 2a, outside 2a/2b, 1.2 %      top above (2a elevation + 1.2 % of the distance from 2a); >= 15 m
     Area 2d  up to 45 km from the aerodrome reference point height >= 100 m
   Ground elevation comes from your DTM, else from the Copernicus GLO-30 DEM (downloaded once per 1-degree tile).
3. The eTOD obstacles (shapefile / CSV / GeoJSON, or the AIXM 5.1 XML) are matched to the buildings: an obstacle building
   without an eTOD obstacle is reported as missing. Where both exist, the eTOD height corrects the Atlas heights of the area
   (the Atlas reads tall, narrow buildings low) and big differences are listed for QC.
4. With an image, the shadow of each missing building is measured from its footprint edge; the sun is calibrated on the
   matched eTOD buildings' own shadows. Shadow and corrected Atlas height agreeing = 'confirmed'.

Data: GBA.LoD1 / GBA.Polygon are CC BY-NC 4.0 (non-commercial), GBA.ODbLPolygon ODbL; Copernicus DEM (c) ESA / DLR / Airbus;
OurAirports runways public domain.
"""
import csv
import io
import json
import math
import os
import re
import sys
import time
import zipfile

import numpy as np

D2R = math.pi / 180.0
MERC_R = 6378137.0
LOD1_REPO = "zhu-xlab/GBA.LoD1"
ODBL_REPO = "zhu-xlab/GBA.ODbLPolygon"
ODBL_REPO = "zhu-xlab/GBA.ODbLPolygon"
OURAIRPORTS = "https://davidmegginson.github.io/ourairports-data/"
COPDEM = "https://copernicus-dem-30m.s3.amazonaws.com/"

DEFAULTS = dict(strip_half=150.0, strip_ext=60.0, b_len=10000.0, b_splay=0.15, slope=0.012, b_min=3.0, c_dist=10000.0, c_min=15.0,
                d_dist=45000.0, a1_min=100.0, match_m=15.0, min_h=3.0)


# ======================================================================= small helpers
class Local:
    """Equirectangular metres around a reference point (good to a few metres over 50 km)."""

    def __init__(self, lat0, lon0):
        self.lat0, self.lon0 = lat0, lon0
        self.kx = 111320.0 * math.cos(lat0 * D2R)
        self.ky = 110540.0

    def xy(self, lat, lon):
        return (np.asarray(lon, float) - self.lon0) * self.kx, (np.asarray(lat, float) - self.lat0) * self.ky


def _nk(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def _num(v):
    try:
        f = float(str(v).strip().replace(",", "."))
        return f if math.isfinite(f) else None
    except Exception:
        return None


def ring_area_centroid(xs, ys):
    """Area (same units^2) and centroid of a ring."""
    x, y = np.asarray(xs, float), np.asarray(ys, float)
    x1, y1 = np.roll(x, -1), np.roll(y, -1)
    f = x * y1 - x1 * y
    a = f.sum() / 2.0
    if abs(a) < 1e-12:
        return 0.0, float(x.mean()), float(y.mean())
    return abs(a), float(((x + x1) * f).sum() / (6 * a)), float(((y + y1) * f).sum() / (6 * a))


def point_in_ring(px, py, xs, ys):
    xj, yj = np.roll(xs, 1), np.roll(ys, 1)
    c = ((ys > py) != (yj > py)) & (px < (xj - xs) * (py - ys) / np.where(yj - ys == 0, 1e-12, yj - ys) + xs)
    return bool(c.sum() % 2)


# ======================================================================= eTOD obstacles
_H_COLS = ("heightagl", "hgtagl", "agl", "aglm", "height", "heightm", "hgt", "hgtm", "obsheight", "obshgt", "obstheight", "obstacleheight",
           "verticalextent", "vertext", "vext", "height1", "ht", "hagl")
_HFT_COLS = ("heightft", "hgtft", "aglft", "heightaglft", "obshgtft", "verticalextentft")
_E_COLS = ("elevation", "elev", "elevm", "elevamsl", "amsl", "topelev", "topelevation", "elevtop", "obselev", "obstacleelevation", "elv", "msl")
_EFT_COLS = ("elevft", "elevationft", "amslft", "topelevft", "elevamslft")


def read_etod(path, shb, log=print):
    """eTOD obstacles from a shapefile / CSV / GeoJSON (points, lines or polygons) or an AIXM 5.1 XML.
    Returns list of dict(id, name, type, lat, lon, h (m AGL or None), elev (m AMSL top or None))."""
    force, force_ft = None, False                      # "file|FIELD" or "file|FIELD|ft": the height field is given
    if "|" in str(path):
        parts = str(path).split("|")
        path, force = parts[0], (parts[1].strip() or None)
        force_ft = len(parts) > 2 and parts[2].strip().lower() in ("ft", "feet", "foot")
    if str(path).lower().endswith((".xml", ".aixm", ".gml")):
        return read_aixm(path, log)
    if str(path).lower().endswith((".geojson", ".json")):
        with open(path, encoding="utf-8-sig") as f:
            fs = json.load(f).get("features", [])
        rows, fields = [], set()
        for ft in fs:
            g = ft.get("geometry") or {}
            c = g.get("coordinates")
            while isinstance(c, list) and c and isinstance(c[0], list):
                c = c[0]
            if not c:
                continue
            d = dict(ft.get("properties") or {})
            d["_lon"], d["_lat"] = float(c[0]), float(c[1])
            rows.append(d); fields |= set(d)
        fields = list(fields)
    else:
        rows, fields = shb.read_table_any(path)
    nk = {_nk(f): f for f in fields}
    hc = next((nk[c] for c in _H_COLS if c in nk), None)
    hfc = next((nk[c] for c in _HFT_COLS if c in nk), None)
    if force:
        fld = nk.get(_nk(force)) or next((nk[k] for k in sorted(nk, key=len, reverse=True)
                                          if len(k) >= 6 and _nk(force).startswith(k)), None)   # shapefile cut the name to 10
        if fld is None:
            raise ValueError(f"{os.path.basename(path)}: height field '{force}' not found (fields: {', '.join(fields)})")
        hc, hfc = (None, fld) if force_ft else (fld, None)
    ec = next((nk[c] for c in _E_COLS if c in nk), None)
    efc = next((nk[c] for c in _EFT_COLS if c in nk), None)
    idc = next((nk[c] for c in ("obstacleid", "obstid", "obsid", "id", "identifier", "uuid", "objectid", "fid", "name") if c in nk), None)
    tc = next((nk[c] for c in ("type", "obstype", "obstacletype", "category", "featuretype", "objtype") if c in nk), None)
    out = []
    for i, d in enumerate(rows, 1):
        if "_lat" not in d:
            continue
        h = _num(d.get(hc)) if hc else None
        if h is None and hfc:
            h = (_num(d.get(hfc)) or 0) * 0.3048 or None
        e = _num(d.get(ec)) if ec else None
        if e is None and efc:
            e = (_num(d.get(efc)) or 0) * 0.3048 or None
        out.append(dict(id=str(d.get(idc) if idc else i), name=str(d.get("name") or d.get("NAME") or ""), type=str(d.get(tc) or "") if tc else "",
                        lat=float(d["_lat"]), lon=float(d["_lon"]), h=h if h and h > 0 else None, elev=e))
    log(f"eTOD obstacles: {len(out)} from {os.path.basename(path)} (height field: {hc or hfc or 'none'}, elevation field: {ec or efc or 'none'})")
    if not (hc or hfc):
        log("  no height field found - eTOD heights cannot correct the Atlas heights (name it HEIGHT or HEIGHT_AGL)")
    return out


def read_aixm(path, log=print):
    """AIXM 5.1 VerticalStructure features: top of the highest part, its height (verticalExtent) and elevation."""
    import xml.etree.ElementTree as ET

    def ln(t):
        return t.rsplit("}", 1)[-1]

    def val_m(el):
        if el is None or el.text is None:
            return None
        v = _num(el.text)
        if v is None:
            return None
        return v * 0.3048 if (el.get("uom") or "").upper() in ("FT", "[FT_I]", "FEET") else v

    out = []
    for ev, el in ET.iterparse(path, events=("end",)):
        if ln(el.tag) != "VerticalStructure":
            continue
        ident, name, typ = "", "", ""
        best = None
        for sub in el.iter():
            t = ln(sub.tag)
            if t == "identifier" and not ident:
                ident = (sub.text or "").strip()
            elif t == "name" and not name:
                name = (sub.text or "").strip()
            elif t == "type" and not typ and sub.text:
                typ = sub.text.strip()
        for part in (p for p in el.iter() if ln(p.tag) == "VerticalStructurePart"):
            ext = next((val_m(c) for c in part.iter() if ln(c.tag) == "verticalExtent"), None)
            elev = next((val_m(c) for c in part.iter() if ln(c.tag) == "elevation"), None)
            coords, lonlat_order = [], False
            for c in part.iter():
                srs_ = (c.get("srsName") or "").upper()
                if srs_ and ("CRS84" in srs_ or srs_.endswith("EPSG:4326") and "URN" not in srs_ and "::" not in srs_):
                    lonlat_order = True
                if ln(c.tag) in ("pos", "posList") and c.text:
                    nums = [float(x) for x in c.text.split()]
                    dim = int(c.get("srsDimension") or 2)
                    coords += [(nums[k], nums[k + 1]) for k in range(0, len(nums) - 1, dim)]
            if not coords:
                continue
            a_, b_ = float(np.mean([p[0] for p in coords])), float(np.mean([p[1] for p in coords]))
            lat, lon = (a_, b_) if lonlat_order is False else (b_, a_)   # EPSG::4326 urn: latitude first
            if abs(lat) > 90:
                lat, lon = lon, lat
            top = elev if elev is not None else -1e9
            if best is None or top > best[0]:
                best = (top, lat, lon, ext, elev)
        if best:
            out.append(dict(id=ident or f"VS{len(out) + 1}", name=name, type=typ, lat=float(best[1]), lon=float(best[2]),
                            h=best[3] if best[3] and best[3] > 0 else None, elev=best[4]))
        el.clear()
    log(f"eTOD obstacles: {len(out)} VerticalStructure features from the AIXM file {os.path.basename(path)}")
    return out


# ======================================================================= runways
def read_csv_any(path):
    """Rows of a CSV from Excel or any editor: UTF-8 / UTF-16 / Windows ANSI (Arabic or Western), comma / semicolon / tab.
    Returns (rows as dicts, field names)."""
    raw = open(path, "rb").read()
    text = None
    for enc in (("utf-16",) if raw[:2] in (b"\xff\xfe", b"\xfe\xff") or raw[1:200:2].count(0) > 50 else ()) + ("utf-8-sig", "cp1256", "cp1252", "latin-1"):
        try:
            t = raw.decode(enc)
        except UnicodeDecodeError:
            continue
        if "\x00" in t:
            continue
        text = t
        break
    if text is None:
        text = raw.decode("latin-1")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    first = lines[0] if lines else ""
    delim = max((",", ";", "\t", "|"), key=lambda d: first.count(d))
    rd = csv.DictReader(io.StringIO("\n".join(lines)), delimiter=delim)
    fields = [(f or "").strip() for f in (rd.fieldnames or [])]
    rows = [{(k or "").strip(): (v or "").strip() if isinstance(v, str) else v for k, v in r.items()} for r in rd]
    return rows, fields


_DMS_RE = re.compile(r"^\s*([NSEW])?\s*(\d{1,3})\s*[°:\s\-]\s*(\d{1,2})\s*['′:\s\-]\s*(\d{1,2}(?:[.,]\d+)?)\s*[\"″]?\s*([NSEW])?\s*$")
_AIP_RE = re.compile(r"^\s*([NSEW])?\s*(\d{6,7}(?:[.,]\d+)?)\s*([NSEW])?\s*$")


def parse_angle(v, is_lat):
    """Decimal degrees, DMS (24°42'18.4"N, 24 42 18.4 N, N24-42-18.4) or AIP style (244218.40N / 0464327.20E)."""
    if v is None:
        return None
    t = str(v).strip().upper().replace("º", "°").replace("’", "'").replace("”", '"').replace("''", '"')
    if not t:
        return None
    m = _DMS_RE.match(t)
    if m:
        h = m.group(1) or m.group(5) or ""
        val = float(m.group(2)) + float(m.group(3)) / 60 + float(m.group(4).replace(",", ".")) / 3600
        return -val if h in ("S", "W") else val
    m = _AIP_RE.match(t)
    if m and (m.group(1) or m.group(3) or len(m.group(2).split(".")[0].split(",")[0]) in (6, 7)):
        digits = m.group(2).replace(",", ".")
        ip = digits.split(".")[0]
        nd = 2 if is_lat else 3
        if len(ip) == nd + 4:
            h = m.group(1) or m.group(3) or ""
            val = float(ip[:nd]) + float(ip[nd:nd + 2]) / 60 + float(ip[nd + 2:] + (digits[len(ip):] or "")) / 3600
            return -val if h in ("S", "W") else val
    t2 = t.rstrip("NSEW").lstrip("NSEW").strip()
    f = _num(t2)
    if f is None:
        return None
    if t.endswith(("S", "W")) or t.startswith(("S", "W")):
        f = -abs(f)
    return f


# column names seen in runway / threshold tables (compared without case, spaces or punctuation)
_RW = dict(
    lat1=("lat1", "lat_1", "latitude1", "thr1lat", "thr1latitude", "startlat", "latstart", "le_latitude_deg", "lelat", "lowlat"),
    lon1=("lon1", "lon_1", "long1", "lng1", "longitude1", "thr1lon", "thr1long", "thr1longitude", "startlon", "lonstart",
          "le_longitude_deg", "lelon", "lowlon"),
    lat2=("lat2", "lat_2", "latitude2", "thr2lat", "thr2latitude", "endlat", "latend", "he_latitude_deg", "helat", "highlat"),
    lon2=("lon2", "lon_2", "long2", "lng2", "longitude2", "thr2lon", "thr2long", "thr2longitude", "endlon", "lonend",
          "he_longitude_deg", "helon", "highlon"),
    elev1=("elev1", "elev1_m", "elevation1", "thr1elev", "thr1elevation", "startelev", "elev1m"),
    elev2=("elev2", "elev2_m", "elevation2", "thr2elev", "thr2elevation", "endelev", "elev2m"),
    elev1ft=("elev1_ft", "elev1ft", "le_elevation_ft", "thr1elevft", "elevation1ft"),
    elev2ft=("elev2_ft", "elev2ft", "he_elevation_ft", "thr2elevft", "elevation2ft"),
    lat=("lat", "latitude", "thrlat", "thresholdlat", "thrlatitude", "y", "lat_dd", "latdd"),
    lon=("lon", "long", "lng", "longitude", "thrlon", "thrlong", "thresholdlon", "thrlongitude", "x", "lon_dd", "londd"),
    elev=("elev", "elevation", "elev_m", "elevm", "threlev", "thrElevation", "thresholdelev", "elevationm", "alt", "altitude"),
    elevft=("elev_ft", "elevft", "elevationft", "threlevft", "elevation_ft"),
    airport=("airport", "airport_ident", "airportident", "icao", "icao_code", "icaocode", "aerodrome", "ad", "location", "arpt"),
    runway=("runway", "rwy", "runway_id", "runwayid", "designator", "rwy_desig", "rwydesig", "thr", "threshold", "ident"),
    arp_lat=("arp_lat", "arplat"), arp_lon=("arp_lon", "arplon"))


def _rw_desig_pair(a, b):
    """True when two threshold designators are the two ends of one runway (01/19, 18L/36R, 09C/27C)."""
    def sp(d):
        m = re.match(r"^\s*(?:RWY\s*)?(\d{1,2})\s*([LRC]?)\s*$", str(d).upper())
        return (int(m.group(1)), m.group(2)) if m else None
    pa, pb = sp(a), sp(b)
    if not pa or not pb:
        return False
    opp = {"L": "R", "R": "L", "C": "C", "": ""}
    return (pa[0] + 18 - 1) % 36 + 1 == pb[0] and opp[pa[1]] == pb[1]


def read_runways(path, log=print):
    """Runway ends from a CSV, in either layout:
       one row per runway:   airport, runway, lat1, lon1, elev1, lat2, lon2, elev2   (elevations m; *_ft columns feet)
       one row per threshold: airport, runway (01, 19, 18L ...), lat, lon, elev    -> ends paired by designator
    Coordinates in decimal degrees, DMS or AIP style (244218.40N). OurAirports runways.csv is read too."""
    rows, fields = read_csv_any(path)
    k = {_nk(a): a for a in fields}

    def col(key):
        return next((k[_nk(n)] for n in _RW[key] if _nk(n) in k), None)

    C = {key: col(key) for key in _RW}
    # elevation columns named any other way: "THR Elev (m)", "Elevation_ft", "Elev 1 (ft)" ...
    for f in fields:
        n = _nk(f)
        if not ("elev" in n or n.startswith("alt")) or "lat" in n or "lon" in n:
            continue
        ft = "ft" in n or "feet" in n
        num = "1" if "1" in n else "2" if "2" in n else ""
        key = f"elev{num}{'ft' if ft else ''}"
        if key in C and not C[key]:
            C[key] = f

    def val(r, key, is_lat=None, ft=False):
        c = C.get(key)
        if not c:
            return None
        v = parse_angle(r.get(c), is_lat) if is_lat is not None else _num(r.get(c))
        return None if v is None else (v * 0.3048 if ft else v)

    def text(r, key):
        c = C.get(key)
        return str(r.get(c) or "").strip() if c else ""

    out = []
    if C["lat1"] and C["lon1"] and C["lat2"] and C["lon2"]:
        for r in rows:
            la1, lo1, la2, lo2 = val(r, "lat1", True), val(r, "lon1", False), val(r, "lat2", True), val(r, "lon2", False)
            if None in (la1, lo1, la2, lo2):
                continue
            e1 = val(r, "elev1") if val(r, "elev1") is not None else val(r, "elev1ft", ft=True)
            e2 = val(r, "elev2") if val(r, "elev2") is not None else val(r, "elev2ft", ft=True)
            rw = text(r, "runway")
            if not rw and "le_ident" in fields:
                rw = f"{r.get('le_ident', '')}/{r.get('he_ident', '')}"
            out.append(dict(airport=text(r, "airport"), runway=rw, lat1=la1, lon1=lo1, lat2=la2, lon2=lo2, elev1=e1, elev2=e2,
                            arp_lat=val(r, "arp_lat"), arp_lon=val(r, "arp_lon")))
    elif C["lat"] and C["lon"]:
        thr = []
        for r in rows:
            la, lo = val(r, "lat", True), val(r, "lon", False)
            if la is None or lo is None:
                continue
            e = val(r, "elev") if val(r, "elev") is not None else val(r, "elevft", ft=True)
            thr.append(dict(ap=text(r, "airport"), rw=text(r, "runway"), lat=la, lon=lo, e=e))
        used = set()
        for i, a in enumerate(thr):
            if i in used:
                continue
            for j in range(i + 1, len(thr)):
                b = thr[j]
                if j in used or a["ap"] != b["ap"] or not _rw_desig_pair(a["rw"], b["rw"]):
                    continue
                used.update((i, j))
                out.append(dict(airport=a["ap"], runway=f"{a['rw']}/{b['rw']}", lat1=a["lat"], lon1=a["lon"], lat2=b["lat"],
                                lon2=b["lon"], elev1=a["e"], elev2=b["e"], arp_lat=None, arp_lon=None))
                break
        single = [thr[i]["rw"] or f"row {i + 2}" for i in range(len(thr)) if i not in used]
        if single:
            log(f"  thresholds without their opposite end (skipped): {', '.join(single[:10])}")
    # sanity: a runway is 200 m to 8 km long (catches swapped lat/lon or a wrong end)
    good = []
    for rw in out:
        L = math.hypot((rw["lat2"] - rw["lat1"]) * 110540, (rw["lon2"] - rw["lon1"]) * 111320 * math.cos(rw["lat1"] * D2R))
        if 200 <= L <= 8000:
            good.append(rw)
        else:
            log(f"  runway {rw['airport']} {rw['runway']} skipped: ends {L:.0f} m apart (check the coordinates)")
    if not good:
        raise ValueError(
            f"{os.path.basename(path)}: no runways read. Columns found: {', '.join(fields) or '(none)'}.\n"
            "Use either  airport, runway, lat1, lon1, elev1, lat2, lon2, elev2  (one row per runway)\n"
            "or  airport, runway, lat, lon, elev  (one row per threshold: 01 and 19 on separate rows).\n"
            "Coordinates: decimal degrees, DMS (24°42'18.4\"N) or AIP style (244218.40N). Elevations in m (or *_ft columns).\n"
            "Or leave the CSV out and type the airport ICAO codes instead.")
    log(f"Runways: {len(good)} from {os.path.basename(path)}")
    for rw in good:
        log(f"  {rw['airport']} {rw['runway']}: ends {rw['lat1']:.5f},{rw['lon1']:.5f} - {rw['lat2']:.5f},{rw['lon2']:.5f}, "
            f"elevation {'-' if rw['elev1'] is None else round(rw['elev1'], 1)} / {'-' if rw['elev2'] is None else round(rw['elev2'], 1)} m")
    return good


def ourairports_runways(shb, cache, idents=None, bbox=None, log=print):
    """Runways of the given airports (ICAO idents) or of the large / medium airports in the box, from OurAirports."""
    os.makedirs(cache, exist_ok=True)
    files = {}
    for fn in ("airports.csv", "runways.csv"):
        p = os.path.join(cache, fn)
        if not os.path.exists(p) or time.time() - os.path.getmtime(p) > 30 * 86400:
            log(f"  downloading OurAirports {fn}")
            data = shb.http_get(OURAIRPORTS + fn, timeout=120)
            open(p, "wb").write(data)
        files[fn] = p
    aps = {}
    for a in csv.DictReader(open(files["airports.csv"], newline="", encoding="utf-8")):
        aps[a["ident"]] = a
    want = set(x.strip().upper() for x in (idents or []) if x.strip())
    out = []
    for r in csv.DictReader(open(files["runways.csv"], newline="", encoding="utf-8")):
        a = aps.get(r["airport_ident"])
        if not a or r.get("closed") == "1":
            continue
        if want:
            if r["airport_ident"].upper() not in want:
                continue
        else:
            if a["type"] not in ("large_airport", "medium_airport"):
                continue
            la, lo = _num(a["latitude_deg"]), _num(a["longitude_deg"])
            if bbox is None or la is None or not (bbox[1] <= la <= bbox[3] and bbox[0] <= lo <= bbox[2]):
                continue
        la1, lo1, la2, lo2 = (_num(r[c]) for c in ("le_latitude_deg", "le_longitude_deg", "he_latitude_deg", "he_longitude_deg"))
        apel = (_num(a.get("elevation_ft")) or 0) * 0.3048
        if None in (la1, lo1, la2, lo2):
            log(f"  {r['airport_ident']} runway {r['le_ident']}/{r['he_ident']}: no runway end coordinates in OurAirports - add it to a runways CSV")
            continue
        out.append(dict(airport=f"{r['airport_ident']} {a['name']}", runway=f"{r['le_ident']}/{r['he_ident']}", lat1=la1, lon1=lo1, lat2=la2, lon2=lo2,
                        elev1=(_num(r["le_elevation_ft"]) or 0) * 0.3048 or apel, elev2=(_num(r["he_elevation_ft"]) or 0) * 0.3048 or apel,
                        arp_lat=_num(a["latitude_deg"]), arp_lon=_num(a["longitude_deg"])))
    log(f"Runways: {len(out)} from OurAirports" + (f" for {', '.join(sorted(want))}" if want else " (large / medium airports in the area)"))
    return out


# ======================================================================= ground elevation
class Ground:
    """Ground elevation (m AMSL): your DTM, else Copernicus GLO-30 (a surface model - in towns it can read a few metres high)."""

    def __init__(self, shb, dtm=None, cache=None, log=print):
        self.shb, self.dtm, self.cache, self.log = shb, dtm, cache, log
        self.tiles = {}
        self.src = "DTM " + os.path.basename(dtm) if dtm else "Copernicus GLO-30"

    def _cop_tile(self, lat_i, lon_i):
        key = (lat_i, lon_i)
        if key in self.tiles:
            return self.tiles[key]
        ns = ("N" if lat_i >= 0 else "S") + f"{abs(lat_i):02d}"
        ew = ("E" if lon_i >= 0 else "W") + f"{abs(lon_i):03d}"
        name = f"Copernicus_DSM_COG_10_{ns}_00_{ew}_00_DEM"
        p = os.path.join(self.cache, name + ".tif")
        if not os.path.exists(p):
            os.makedirs(self.cache, exist_ok=True)
            self.log(f"  downloading ground elevation tile {name} (Copernicus GLO-30)")
            try:
                data = self.shb.http_get(f"{COPDEM}{name}/{name}.tif", timeout=300)
                open(p + ".part", "wb").write(data); os.replace(p + ".part", p)
            except Exception as ex:
                self.log(f"  (no ground elevation tile {name}: {str(ex)[:100]} - sea, or no internet)")
                self.tiles[key] = None
                return None
        import rasterio
        import cv2
        with rasterio.open(p) as ds:
            a = ds.read(1).astype(np.float32)
            tr = ds.transform
        # GLO-30 is a surface model: in towns it sits on the roofs. A grey opening (about 450 m) takes buildings and blocks
        # off and keeps the ground between them - the usual DSM -> DTM step (an opening keeps even slopes as they are).
        k = cv2.getStructuringElement(cv2.MORPH_RECT, (15, 15))
        g = cv2.morphologyEx(a, cv2.MORPH_OPEN, k)
        g = cv2.blur(g, (3, 3))
        self.tiles[key] = (g, tr)
        if not getattr(self, "_said", False):
            self.log("  Copernicus is a surface model: buildings taken off it (opening ~450 m). A real DTM is better in towns.")
            self._said = True
        return self.tiles[key]

    def sample(self, lats, lons):
        import rasterio
        from rasterio.warp import transform as wt
        lats, lons = np.asarray(lats, float), np.asarray(lons, float)
        out = np.full(len(lats), np.nan)
        if self.dtm:
            if not hasattr(self, "_dtm"):
                self._dtm = rasterio.open(self.dtm)
            ds = self._dtm
            xs, ys = (lons, lats) if ds.crs is None or ds.crs.is_geographic else wt("EPSG:4326", ds.crs, list(lons), list(lats))
            sc = (ds.scales or [1])[0] or 1; of = (ds.offsets or [0])[0] or 0
            for i, v in enumerate(ds.sample(list(zip(xs, ys)))):
                if ds.nodata is None or v[0] != ds.nodata:
                    out[i] = float(v[0]) * sc + of
            return out
        li, lo_ = np.floor(lats).astype(int), np.floor(lons).astype(int)
        for key in set(zip(li.tolist(), lo_.tolist())):
            t = self._cop_tile(*key)
            if t is None:
                continue
            g, tr = t
            m = (li == key[0]) & (lo_ == key[1])
            inv = ~tr
            cc, rr = inv * (lons[m], lats[m])
            r = np.clip(np.floor(rr).astype(int), 0, g.shape[0] - 1); c = np.clip(np.floor(cc).astype(int), 0, g.shape[1] - 1)
            out[np.nonzero(m)[0]] = g[r, c]
        return out


# ======================================================================= GlobalBuildingAtlas
def tile_names(bbox):
    w, s, e, n = bbox
    names = []
    lon = math.floor(w / 5) * 5
    while lon < e:
        lat = math.floor(s / 5) * 5
        while lat < n:
            def ew(v):
                return ("e" if v >= 0 else "w") + f"{abs(v):03d}"

            def ns(v):
                return ("n" if v >= 0 else "s") + f"{abs(v):02d}"
            names.append(f"{ew(lon)}_{ns(lat + 5)}_{ew(lon + 5)}_{ns(lat)}")
            lat += 5
        lon += 5
    return names


def gba_files(tiles, data_dir, log=print, download=True):
    """(tile label, heights json, [polygon geojsons]) per tile and region. Heights come from GBA.LoD1; the outlines are split over
    two repositories: GBA.LoD1/Polygon (Google, CLSM, own) and GBA.ODbLPolygon (Microsoft and OSM - most of the Gulf).
    Kept in data_dir with the Hugging Face layout: LoD1/<region>/<tile>.json, Polygon/<region>/<tile>.geojson,
    ODbLPolygon/<region>/<tile>.geojson."""
    def local(t):
        res = []
        for js in _glob(data_dir, f"LoD1/*/{t}.json"):
            reg = os.path.basename(os.path.dirname(js))
            pgs = [q for q in (os.path.join(data_dir, "Polygon", reg, t + ".geojson"), os.path.join(data_dir, "ODbLPolygon", reg, t + ".geojson"))
                   if os.path.exists(q)]
            if pgs:
                res.append((f"{reg}/{t}", js, pgs))
        return res

    out, missing = [], []
    for t in tiles:
        got = local(t)
        complete = got and all(len(g[2]) == 2 for g in got)
        if complete or (got and not download):
            out += got
        else:
            missing.append(t)
    if missing and download:
        try:
            from huggingface_hub import HfApi, hf_hub_download
        except ImportError:
            raise ValueError("The GlobalBuildingAtlas download needs the huggingface_hub package.")
        log("  listing GlobalBuildingAtlas files on Hugging Face")
        api = HfApi()
        f_lod = api.list_repo_files(LOD1_REPO, repo_type="dataset")
        try:
            f_odbl = api.list_repo_files(ODBL_REPO, repo_type="dataset")
        except Exception as e:
            log(f"  {ODBL_REPO} not reachable ({e}) - Microsoft / OSM outlines missing")
            f_odbl = []
        for t in missing:
            regs = sorted({f.split("/")[1] for f in f_lod if f.startswith("LoD1/") and f.endswith("/" + t + ".json")})
            if not regs:
                log(f"  tile {t}: not in the GlobalBuildingAtlas (no buildings, or not covered)")
                continue
            for reg in regs:
                todo = [(LOD1_REPO, f"LoD1/{reg}/{t}.json", data_dir)]
                if f"Polygon/{reg}/{t}.geojson" in f_lod:
                    todo.append((LOD1_REPO, f"Polygon/{reg}/{t}.geojson", data_dir))
                if f"{reg}/{t}.geojson" in f_odbl:
                    todo.append((ODBL_REPO, f"{reg}/{t}.geojson", os.path.join(data_dir, "ODbLPolygon")))
                for repo, f, ld in todo:
                    if os.path.exists(os.path.join(ld, f)):
                        continue
                    log(f"  downloading {repo.split('/')[-1]}/{f} (large - once, then kept in {data_dir})")
                    hf_hub_download(repo_id=repo, filename=f, repo_type="dataset", local_dir=ld)
            out += local(t)
    elif missing:
        log(f"  tiles not in {data_dir}: {', '.join(missing)}")
    return out


def _glob(d, pat):
    import glob
    return sorted(glob.glob(os.path.join(d, pat), recursive=True))


def _to_ll_arr(xy):
    xy = np.asarray(xy, float)[:, :2]
    if np.abs(xy).max() > 180:                         # GBA polygons are EPSG:3857
        return np.column_stack([xy[:, 0] / MERC_R / D2R, (2 * np.arctan(np.exp(xy[:, 1] / MERC_R)) - math.pi / 2) / D2R])
    return xy


def _ijson_items(f, prefix):
    import ijson
    try:
        return ijson.items(f, prefix, use_float=True)
    except TypeError:                                   # old ijson
        return ijson.items(f, prefix)


def _tile_buildings(label, js, pgs, min_h, cache_dir, log, progress):
    """Every building >= min_h m of one tile (all its polygon files), cached once per tile as npz."""
    safe = label.replace("/", "_")
    ck = os.path.join(cache_dir, f"gbatile_{safe}_{min_h:g}.npz")
    newest = max(os.path.getmtime(q) for q in [js] + pgs)
    if os.path.exists(ck) and os.path.getmtime(ck) >= newest:
        z = np.load(ck, allow_pickle=False)
        log(f"  {label}: {len(z['lon']):,} buildings >= {min_h:g} m (from the cache)")
        return {k: z[k] for k in z.files}
    import ijson
    t0 = time.time()
    heights = {}
    with open(js, "rb") as f:
        for k, v in ijson.kvitems(f, ""):
            h = v.get("height") if isinstance(v, dict) else None
            if h is not None and float(h) >= min_h:
                heights[k] = (float(h), float(v.get("var")) if v.get("var") is not None else -1.0)
    log(f"  {label}: {len(heights):,} buildings >= {min_h:g} m listed ({time.time() - t0:.0f} s); reading their outlines")
    tk, tlo, tla, th, tv, ta, trings = [], [], [], [], [], [], []
    tot = sum(os.path.getsize(q) for q in pgs); done = 0
    for pg in pgs:
        sz = os.path.getsize(pg)
        with open(pg, "rb") as f:
            for cnt, feat in enumerate(_ijson_items(f, "features.item")):
                if cnt % 100000 == 0:
                    progress(min(0.99, (done + f.tell()) / max(1, tot)))
                p = feat.get("properties") or {}
                k = str(p.get("source", "")) + str(p.get("id", "")) + str(p.get("region", ""))
                hv = heights.get(k)
                if hv is None:
                    continue
                g = feat.get("geometry") or {}
                c = g.get("coordinates") or []
                if g.get("type") == "MultiPolygon":
                    c = c[0] if c else []
                if not c or len(c[0]) < 3:
                    continue
                ring = _to_ll_arr(c[0])
                mx, my = ring[:, 0].mean(), ring[:, 1].mean()
                kx = 111320.0 * math.cos(my * D2R)
                a_, cx, cy = ring_area_centroid((ring[:, 0] - mx) * kx, (ring[:, 1] - my) * 110540.0)
                tk.append(k); tlo.append(mx + cx / kx); tla.append(my + cy / 110540.0); th.append(hv[0]); tv.append(hv[1]); ta.append(a_)
                trings.append(ring)
        done += sz
    del heights
    off = np.cumsum([0] + [len(r) for r in trings]).astype(np.int64)
    d = dict(keys=np.array(tk), lon=np.array(tlo, float), lat=np.array(tla, float), h=np.array(th, float), var=np.array(tv, float),
             area=np.array(ta, float), ring_off=off, ring_xy=np.concatenate(trings) if trings else np.zeros((0, 2)))
    os.makedirs(cache_dir, exist_ok=True)
    np.savez(ck, **d)
    log(f"  {label}: {len(tlo):,} buildings >= {min_h:g} m with outlines ({time.time() - t0:.0f} s, cached)")
    return d


def load_buildings(tiles_files, bbox, min_h, cache_dir, log=print, progress=lambda f: None):
    """All Atlas buildings >= min_h m with their centre inside bbox: dict of arrays + outer rings (lon/lat)."""
    w, s, e, n = bbox
    keys, lon, lat, hh, var, area, rings = [], [], [], [], [], [], []
    for ti, (label, js, pgs) in enumerate(tiles_files):
        z = _tile_buildings(label, js, pgs, min_h, cache_dir, log, lambda f: progress((ti + f) / len(tiles_files)))
        sel = np.nonzero((z["lon"] >= w) & (z["lon"] <= e) & (z["lat"] >= s) & (z["lat"] <= n))[0]
        off, xy = z["ring_off"], z["ring_xy"]
        keys += list(z["keys"][sel]); lon += list(z["lon"][sel]); lat += list(z["lat"][sel]); hh += list(z["h"][sel])
        var += list(z["var"][sel]); area += list(z["area"][sel])
        rings += [xy[off[i]:off[i + 1]] for i in sel]
        log(f"  {label}: {len(sel):,} of them in the area")
    return dict(key=np.array(keys), lon=np.array(lon, float), lat=np.array(lat, float), h=np.array(hh, float), var=np.array(var, float),
                area=np.array(area, float), rings=rings)


# ======================================================================= ICAO obstacle data collection surfaces
def classify(B, ground, runways, P, log=print):
    """For every building: the most demanding area it falls in, the collection-surface elevation there and how far its top is
    above it (penetration, m). Area 1 (>= 100 m) applies everywhere."""
    n = len(B["lon"])
    top = ground + B["h_use"]
    best_pen = np.full(n, -np.inf); best_area = np.full(n, "", dtype=object); best_surf = np.full(n, np.nan); best_rwy = np.full(n, "", dtype=object)
    a1 = B["h_use"] >= P["a1_min"]
    best_pen[a1] = B["h_use"][a1] - P["a1_min"]; best_area[a1] = "1"; best_surf[a1] = ground[a1] + P["a1_min"]

    def take(mask, pen, area, surf, rwy):
        upd = mask & ((pen > best_pen) | ((pen >= best_pen) & (best_area == "1")))   # Area 2 names the place, not Area 1
        best_pen[upd] = pen[upd]; best_area[upd] = area; best_surf[upd] = surf[upd]; best_rwy[upd] = rwy

    for rw in runways:
        loc = Local((rw["lat1"] + rw["lat2"]) / 2, (rw["lon1"] + rw["lon2"]) / 2)
        x1, y1 = loc.xy(rw["lat1"], rw["lon1"]); x2, y2 = loc.xy(rw["lat2"], rw["lon2"])
        L = math.hypot(x2 - x1, y2 - y1)
        if L < 100:
            continue
        ux, uy = (x2 - x1) / L, (y2 - y1) / L
        bx, by = loc.xy(B["lat"], B["lon"])
        u = (bx - x1) * ux + (by - y1) * uy                     # along the runway from end 1
        v = np.abs(-(bx - x1) * uy + (by - y1) * ux)            # across
        e1 = rw["elev1"] if rw["elev1"] is not None else np.nan
        e2 = rw["elev2"] if rw["elev2"] is not None else e1
        e1 = e2 if np.isnan(e1) else e1
        name = f"{rw['airport']} {rw['runway']}".strip()
        hw, ext = P["strip_half"], P["strip_ext"]
        u0, u1 = -ext, L + ext                                    # Area 2a along-runway limits
        uc = np.clip(u, 0, L)
        elev_c = e1 + (e2 - e1) * uc / L                          # nearest centreline elevation
        in2a = (u >= u0) & (u <= u1) & (v <= hw)
        take(in2a, top - (elev_c + 3.0), "2a", elev_c + 3.0, name)
        in2b = np.zeros(n, bool)
        for d_, endel in ((u - u1, e2), (u0 - u, e1)):          # beyond end 2, beyond end 1 (departure both ways)
            m = (d_ > 0) & (d_ <= P["b_len"]) & (v <= hw + P["b_splay"] * d_)
            surf = endel + P["slope"] * d_
            take(m & (B["h_use"] >= P["b_min"]), top - surf, "2b", surf, name)
            in2b |= m
        du = np.maximum(np.maximum(u0 - u, u - u1), 0); dv = np.maximum(v - hw, 0)
        d2a = np.hypot(du, dv)                                    # distance to the Area 2a rectangle
        m2c = (~in2a) & (~in2b) & (d2a <= P["c_dist"])
        surf_c = elev_c + P["slope"] * d2a
        take(m2c & (B["h_use"] >= P["c_min"]), top - surf_c, "2c", surf_c, name)
        if rw.get("arp_lat") is not None:
            ax, ay = loc.xy(rw["arp_lat"], rw["arp_lon"])
        else:
            ax, ay = (x1 + x2) / 2, (y1 + y2) / 2
        m2d = (~in2a) & (~in2b) & (~m2c) & (np.hypot(bx - ax, by - ay) <= P["d_dist"])
        take(m2d, B["h_use"] - 100.0, "2d", ground + 100.0, name)
    return best_area, best_pen, best_surf, best_rwy


# ======================================================================= matching eTOD <-> Atlas buildings
def match_etod(B, etod, P):
    """eTOD obstacle -> Atlas building that contains it, else the nearest building centre within match_m (+ its size)."""
    cell = 0.0005
    grid = {}
    for i, (la, lo) in enumerate(zip(B["lat"], B["lon"])):
        grid.setdefault((int(la / cell), int(lo / cell)), []).append(i)
    b_of = np.full(len(etod), -1); dist = np.full(len(etod), np.nan)
    for j, o in enumerate(etod):
        gi, gj = int(o["lat"] / cell), int(o["lon"] / cell)
        cand = [i for a in (-2, -1, 0, 1, 2) for b in (-2, -1, 0, 1, 2) for i in grid.get((gi + a, gj + b), [])]
        best = None
        kx = 111320.0 * math.cos(o["lat"] * D2R)
        for i in cand:
            r = B["rings"][i]
            if point_in_ring(o["lon"], o["lat"], r[:, 0], r[:, 1]):
                best = (0.0, i); break
            d = math.hypot((B["lon"][i] - o["lon"]) * kx, (B["lat"][i] - o["lat"]) * 110540.0) - 0.5 * math.sqrt(B["area"][i])
            if d <= P["match_m"] and (best is None or d < best[0]):
                best = (max(0.0, d), i)
        if best:
            b_of[j], dist[j] = best[1], best[0]
    return b_of, dist


def atlas_correction(B, etod, b_of, log=print):
    """eTOD height / Atlas height for matched buildings: a factor per area (median of the 12 nearest), clipped 0.7-2.0."""
    pairs = [(etod[j]["lat"], etod[j]["lon"], etod[j]["h"] / B["h"][i]) for j, i in enumerate(b_of)
             if i >= 0 and etod[j].get("h") and etod[j]["h"] >= 8 and B["h"][i] >= 5]
    if len(pairs) < 3:
        log(f"Atlas heights: only {len(pairs)} eTOD obstacles with a height on an Atlas building - Atlas heights used as they are")
        return np.ones(len(B["h"])), None
    P = np.array(pairs)
    med = float(np.median(P[:, 2]))
    log(f"Atlas heights vs eTOD: {len(P)} matched buildings, eTOD / Atlas median {med:.2f} "
        f"(middle half {np.percentile(P[:, 2], 25):.2f}-{np.percentile(P[:, 2], 75):.2f})")
    f = np.full(len(B["h"]), med)
    k = min(12, len(P))
    for i in range(len(f)):
        d = np.hypot((P[:, 0] - B["lat"][i]) * 110.5, (P[:, 1] - B["lon"][i]) * 111.3 * math.cos(B["lat"][i] * D2R))
        nn = np.argsort(d)[:k]
        nn = nn[d[nn] <= 10.0]
        if len(nn) >= 3:
            f[i] = float(np.median(P[nn, 2]))
    return np.clip(f, 0.7, 2.0), dict(n=len(P), median=med)


# ======================================================================= building shadows
def building_shadow(img, ring, shaz, max_m=150.0):
    """Shadow length (m) of a building from its footprint edge along the shadow direction: the dark run beyond every edge pixel
    that faces the shadow, upper-middle value. Returns (length, n_rays, dark_fraction) or None."""
    import cv2
    pm = img.pm
    cs = [img.to_pixel(la, lo) for lo, la in ring[:: max(1, len(ring) // 40)]]
    cs = np.array(cs, float)
    c0, r0 = cs.min(0); c1, r1 = cs.max(0)
    pad = int(max_m / pm) + 10
    cc, rr = (c0 + c1) / 2, (r0 + r1) / 2
    half = int(max(c1 - c0, r1 - r0) / 2 + pad)
    a, wc, wr = img.read(cc, rr, half)
    if a is None:
        return None
    L = a[:3].mean(0).astype(np.float32)
    bg = cv2.GaussianBlur(L, (0, 0), 8.0 / pm)
    dark = (L < 0.72 * bg) & (L < 120)
    poly = np.round(cs - (wc, wr)).astype(np.int32)
    fp = np.zeros(L.shape, np.uint8)
    cv2.fillPoly(fp, [poly], 1)
    if fp.sum() < 4:
        return None
    ux, uy = math.sin(shaz * D2R), -math.cos(shaz * D2R)
    # edge pixels whose next pixel along the shadow direction is outside the footprint
    ys, xs = np.nonzero(fp)
    nx, ny = np.round(xs + ux * 1.5).astype(int), np.round(ys + uy * 1.5).astype(int)
    ok = (nx >= 0) & (ny >= 0) & (nx < fp.shape[1]) & (ny < fp.shape[0])
    edge = ok.copy(); edge[ok] = fp[ny[ok], nx[ok]] == 0
    ex, ey = xs[edge], ys[edge]
    if len(ex) < 3:
        return None
    sel = np.linspace(0, len(ex) - 1, min(60, len(ex))).astype(int)
    lens = []
    gap = max(1, int(1.0 / pm))
    steps = np.arange(1, int(max_m / pm))
    for x0, y0 in zip(ex[sel], ey[sel]):
        px = np.round(x0 + ux * steps).astype(int); py = np.round(y0 + uy * steps).astype(int)
        inside = (px >= 0) & (py >= 0) & (px < fp.shape[1]) & (py < fp.shape[0])
        px, py = px[inside], py[inside]
        dk = dark[py, px] & (fp[py, px] == 0)
        last, miss = 0, 0
        for i, d_ in enumerate(dk):
            if d_:
                last, miss = i + 1, 0
            else:
                miss += 1
                if miss > gap:
                    break
        lens.append(last * pm)
    lens = np.array(lens)
    frac = float((lens > 1.0).mean())
    if frac < 0.4:
        return None, 0, frac                            # looked, but no shadow along most of the edge
    return float(np.percentile(lens[lens > 1.0], 70)), int((lens > 1.0).sum()), frac


def shadow_direction(img, rings, log=print):
    """The direction (deg, from north) in which the dark band next to the buildings is strongest."""
    import cv2
    scores = {}
    for ring in rings[:40]:
        cs = np.array([img.to_pixel(la, lo) for lo, la in ring[:: max(1, len(ring) // 20)]], float)
        cc, rr = cs.mean(0)
        half = int((cs.max(0) - cs.min(0)).max() / 2 + 20 / img.pm)
        a, wc, wr = img.read(cc, rr, half)
        if a is None:
            continue
        L = a[:3].mean(0).astype(np.float32)
        dark = (L < 0.72 * cv2.GaussianBlur(L, (0, 0), 8.0 / img.pm)).astype(np.uint8)
        fp = np.zeros(L.shape, np.uint8)
        cv2.fillPoly(fp, [np.round(cs - (wc, wr)).astype(np.int32)], 1)
        for az in range(0, 360, 5):
            ux, uy = math.sin(az * D2R), -math.cos(az * D2R)
            M = np.float32([[1, 0, ux * 4 / img.pm], [0, 1, uy * 4 / img.pm]])
            sh = cv2.warpAffine(fp, M, (fp.shape[1], fp.shape[0]))      # footprint pushed 4 m along az
            band = (sh == 1) & (fp == 0)
            if band.sum():
                scores[az] = scores.get(az, 0.0) + float(dark[band].mean())
    if not scores:
        return None
    az = max(scores, key=scores.get)
    return float(az)


# ======================================================================= main
def run(o, shb, log=print, progress=lambda f: None, stop=lambda: False):
    P = dict(DEFAULTS); P.update({k: v for k, v in (o.get("params") or {}).items() if v is not None})
    out = o["out_dir"]; os.makedirs(out, exist_ok=True)
    cache = o.get("cache") or os.path.join(os.path.expanduser("~"), "ShadowHeightBatch_data")
    log(f"--- eTOD gap finder ({shb.APP} {shb.VERSION})  {time.strftime('%Y-%m-%d %H:%M')}")
    log("STEP 1/6 eTOD obstacles and runways")
    etod = read_etod(o["etod"], shb, log) if o.get("etod") else []
    if o.get("runways"):
        runways = read_runways(o["runways"], log)
    else:
        bb = None
        if etod:
            la, lo = [e["lat"] for e in etod], [e["lon"] for e in etod]
            bb = (min(lo) - 0.5, min(la) - 0.5, max(lo) + 0.5, max(la) + 0.5)
        runways = ourairports_runways(shb, os.path.join(cache, "ourairports"), o.get("airports"), bb or o.get("bbox"), log)
    if not runways:
        raise ValueError("No runways: give a runways CSV, or airport ICAO codes (OurAirports), or eTOD obstacles near an airport.")
    for rw in runways:
        log(f"  {rw['airport']} {rw['runway']}: "
            f"ends {rw['lat1']:.5f},{rw['lon1']:.5f} - {rw['lat2']:.5f},{rw['lon2']:.5f}, elevation "
            f"{(rw['elev1'] or 0):.1f} / {(rw['elev2'] or 0):.1f} m")
    # work area: the given box, else everything within Area 2 reach of the runways (45 km)
    if o.get("bbox"):
        bbox = o["bbox"]
    else:
        lats = [r[k] for r in runways for k in ("lat1", "lat2")]; lons = [r[k] for r in runways for k in ("lon1", "lon2")]
        dla = P["d_dist"] / 110540.0; dlo = dla / math.cos(max(abs(min(lats)), abs(max(lats))) * D2R)
        bbox = (min(lons) - dlo, min(lats) - dla, max(lons) + dlo, max(lats) + dla)
    log(f"  area: lon {bbox[0]:.4f} to {bbox[2]:.4f}, lat {bbox[1]:.4f} to {bbox[3]:.4f}")
    if stop():
        raise ValueError("Stopped by user.")

    log("STEP 2/6 Buildings and heights (GlobalBuildingAtlas)")
    gdir = o.get("gba_dir") or os.path.join(cache, "gba")
    tf = gba_files(tile_names(bbox), gdir, log, download=not o.get("no_download"))
    if not tf:
        raise ValueError("No GlobalBuildingAtlas tiles for this area.")
    B = load_buildings(tf, bbox, P["min_h"], os.path.join(cache, "gba_cache"), log, lambda f: progress(0.05 + 0.4 * f))
    n = len(B["lon"])
    if n == 0:
        raise ValueError("No Atlas buildings in the area.")
    log(f"  {n:,} buildings of {P['min_h']:g} m or more in the area")

    log("STEP 3/6 eTOD obstacles on the buildings")
    if etod:
        b_of, mdist = match_etod(B, etod, P)
        log(f"  {int((b_of >= 0).sum())} of {len(etod)} eTOD obstacles sit on an Atlas building")
    else:
        b_of, mdist = np.full(0, -1), np.full(0, np.nan)
    fac, corr = atlas_correction(B, etod, b_of, log)
    B["h_use"] = B["h"] * fac
    progress(0.5)

    log("STEP 4/6 ICAO obstacle collection surfaces")
    gr = Ground(shb, o.get("dtm"), os.path.join(cache, "dem"), log)
    ground = gr.sample(B["lat"], B["lon"])
    for rw in runways:                                   # runways without an elevation: ground at the runway
        for k, (la, lo) in (("elev1", (rw["lat1"], rw["lon1"])), ("elev2", (rw["lat2"], rw["lon2"]))):
            if not rw.get(k):
                g_ = gr.sample([la], [lo])[0]
                rw[k] = float(g_) if np.isfinite(g_) else None
    if np.isnan(ground).all():
        raise ValueError("No ground elevation: give a DTM (or allow the Copernicus DEM download).")
    ground = np.where(np.isnan(ground), np.nanmedian(ground), ground)
    log(f"  ground elevation from {gr.src}")
    area_, pen, surf, rwy = classify(B, ground, runways, P, log)
    obst = pen > 0
    in_etod = np.zeros(n, bool); etod_of_b = {}
    for j, i in enumerate(b_of):
        if i >= 0:
            in_etod[i] = True; etod_of_b.setdefault(int(i), []).append(j)
    miss = np.nonzero(obst & ~in_etod)[0]
    from collections import Counter
    cnt = Counter(area_[obst])
    log(f"  {int(obst.sum())} buildings are obstacles: " + ", ".join(f"Area {k}: {v}" for k, v in sorted(cnt.items())))
    log(f"  {int((obst & in_etod).sum())} of them are in the eTOD data, {len(miss)} are MISSING")
    progress(0.6)

    # STEP 5: shadows
    sh_h = np.full(n, np.nan); sh_note = np.full(n, "", dtype=object)
    if o.get("image") and len(miss):
        log("STEP 5/6 Shadow check of the missing buildings")
        try:
            sh_h, sh_note = shadow_check(o, shb, B, etod, b_of, miss, log, lambda f: progress(0.6 + 0.3 * f), stop)
        except Exception as ex:
            log(f"  shadow check not possible: {ex}")
    else:
        log("STEP 5/6 Shadow check: no image given - skipped")

    log("STEP 6/6 Writing results")
    res = write_results(o, B, etod, b_of, mdist, area_, pen, surf, rwy, ground, obst, in_etod, miss, sh_h, sh_note, fac, runways, P, log)
    progress(1.0)
    log("Done.")
    return res


def shadow_check(o, shb, B, etod, b_of, miss, log, progress, stop):
    n = len(B["lon"])
    sh_h = np.full(n, np.nan); note = np.full(n, "", dtype=object)
    spec = o["image"]
    if shb.is_service(spec):
        idx = list(miss) + [int(i) for i in b_of if i >= 0]
        la0, la1 = float(B["lat"][idx].min()) - 0.002, float(B["lat"][idx].max()) + 0.002
        lo0, lo1 = float(B["lon"][idx].min()) - 0.002, float(B["lon"][idx].max()) + 0.002
        area_csv = os.path.join(o["out_dir"], "_shadow_area.csv")
        with open(area_csv, "w") as f:
            f.write(f"name,lat,lon\na,{la0},{lo0}\nb,{la1},{lo1}\n")
        img, dates = shb.open_service_image(dict(image=spec, area=area_csv, out_dir=o["out_dir"]), log)
        try:
            os.remove(area_csv)
        except OSError:
            pass
    else:
        img, dates = shb.Img(spec), []
    try:
        return _shadow_check(o, shb, B, etod, b_of, miss, log, progress, stop, img, dates, n, sh_h, note)
    finally:
        try:
            img.close()
        except Exception:
            pass


def _shadow_check(o, shb, B, etod, b_of, miss, log, progress, stop, img, dates, n, sh_h, note):
    ref = [(int(i), etod[j]["h"]) for j, i in enumerate(b_of) if i >= 0 and etod[j].get("h") and etod[j]["h"] >= 6]
    shaz = o.get("shadow_az")
    if shaz is None:
        shaz = shadow_direction(img, [B["rings"][i] for i, _ in ref] or [B["rings"][i] for i in miss], log)
    if shaz is None:
        raise ValueError("shadow direction not found")
    log(f"  shadow direction {shaz:.0f} deg")
    ratios = []
    for k, (i, h) in enumerate(ref[:200]):
        r = building_shadow(img, B["rings"][i], shaz)
        if r and r[0] and r[0] > 1:
            ratios.append((B["lat"][i], B["lon"][i], h / r[0]))
        progress(0.3 * k / max(1, len(ref)))
    calibrated = len(ratios) >= 3
    if not calibrated:
        la_c, lo_c = float(np.median(B["lat"][miss])), float(np.median(B["lon"][miss]))
        days = sorted({d[:8] for d in (dates or []) if re.match(r"\d{8}", d)})
        if o.get("sun_elev"):
            log(f"  {len(ratios)} eTOD buildings with a clear shadow - using the sun elevation given ({o['sun_elev']} deg)")
            ratios = [(la_c, lo_c, math.tan(o["sun_elev"] * D2R))]
        elif len(days) == 1:
            import datetime as _dt
            day = _dt.date(int(days[0][:4]), int(days[0][4:6]), int(days[0][6:8]))
            el, saz, hhmm, nt = shb.sun_for_acquisition(day, round(lo_c / 15.0), la_c, lo_c, shaz)
            log(f"  only {len(ratios)} eTOD buildings with a clear shadow - sun from the acquisition date {day} "
                f"(about {hhmm} local, shadow {saz:.0f} deg): {el:.1f} deg" + (f" - {nt}" if nt else ""))
            log("  (building shadows are often cut by the next building: without eTOD calibration the shadow heights read low)")
            ratios = [(la_c, lo_c, math.tan(el * D2R))]
        else:
            raise ValueError(f"only {len(ratios)} eTOD buildings with a clear shadow to calibrate the sun and no single "
                             f"acquisition date (give the sun elevation)")
    R = np.array(ratios)
    med = float(np.median(R[:, 2]))
    if calibrated:
        log(f"  sun from {len(R)} eTOD buildings' shadows: {math.degrees(math.atan(med)):.1f} deg "
            f"(middle half {math.degrees(math.atan(np.percentile(R[:, 2], 25))):.1f}-{math.degrees(math.atan(np.percentile(R[:, 2], 75))):.1f})")
    for k, i in enumerate(miss):
        if stop():
            raise ValueError("Stopped by user.")
        progress(0.3 + 0.7 * k / max(1, len(miss)))
        r = building_shadow(img, B["rings"][i], shaz)
        d = np.hypot((R[:, 0] - B["lat"][i]) * 110.5, (R[:, 1] - B["lon"][i]) * 111.3 * math.cos(B["lat"][i] * D2R))
        nn = np.argsort(d)[:6]
        t_ = float(np.median(R[nn, 2])) if len(R) >= 3 else med
        if not r or not r[0]:
            # a building this tall should throw a shadow of h / tan(sun); none at all along its edge = check it still stands
            if r and r[2] < 0.15 and B["h_use"][i] / t_ >= 5:
                note[i] = "no shadow seen"
            else:
                note[i] = "no clear shadow"
            continue
        sh_h[i] = r[0] * t_
        note[i] = f"shadow {r[0]:.1f} m"
    log(f"  shadow heights for {int(np.isfinite(sh_h).sum())} of {len(miss)} missing buildings")
    return sh_h, note


def write_results(o, B, etod, b_of, mdist, area_, pen, surf, rwy, ground, obst, in_etod, miss, sh_h, sh_note, fac, runways, P, log):
    import shapefile
    out = o["out_dir"]
    prj = shapefile_prj()
    rows = []
    for i in miss:
        gh = B["h"][i]; ch = B["h_use"][i]; sh = sh_h[i]
        if np.isfinite(sh):
            agree = abs(sh - ch) <= max(4.0, 0.25 * ch)
            final = (sh + ch) / 2 if agree else ch
            status = "missing - confirmed by shadow" if agree else f"missing - check (shadow {sh:.0f} m, Atlas {ch:.0f} m)"
        else:
            final = ch
            status = ("check on the image - no shadow seen (building may be gone or hidden)" if sh_note[i] == "no shadow seen"
                      else "missing - Atlas height" + (f" ({sh_note[i]})" if sh_note[i] else ""))
        top = ground[i] + final
        rows.append(dict(i=int(i), id=f"GBA-{len(rows) + 1:05d}", gba_key=str(B["key"][i]), area=area_[i], runway=rwy[i],
                         lat=round(float(B["lat"][i]), 7), lon=round(float(B["lon"][i]), 7), footprint_m2=round(float(B["area"][i]), 1),
                         gba_h=round(float(gh), 1), factor=round(float(fac[i]), 3), corr_h=round(float(ch), 1),
                         shadow_h=round(float(sh), 1) if np.isfinite(sh) else "", final_h=round(float(final), 1), final_ft=round(float(final) * 3.28084, 1),
                         ground_m=round(float(ground[i]), 1), top_elev_m=round(float(top), 1), top_elev_ft=round(float(top) * 3.28084, 1),
                         surface_m=round(float(surf[i]), 1), penetration_m=round(float(top - surf[i]), 1), status=status))
    rows.sort(key=lambda r: -r["penetration_m"])
    base = os.path.join(out, "etod_missing_buildings")
    cols = ["id", "area", "runway", "lat", "lon", "footprint_m2", "gba_h", "factor", "corr_h", "shadow_h", "final_h", "final_ft", "ground_m",
            "top_elev_m", "top_elev_ft", "surface_m", "penetration_m", "status", "gba_key"]
    with open(base + ".csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    flds = (("ID", "C", 12, 0), ("AREA", "C", 3, 0), ("RUNWAY", "C", 60, 0), ("FOOTPR_M2", "F", 10, 1), ("GBA_H", "F", 7, 1), ("FACTOR", "F", 6, 3),
            ("CORR_H", "F", 7, 1), ("SHADOW_H", "F", 7, 1), ("FINAL_H", "F", 7, 1), ("FINAL_FT", "F", 8, 1), ("GROUND_M", "F", 8, 1),
            ("TOP_EL_M", "F", 8, 1), ("TOP_EL_FT", "F", 8, 1), ("SURF_M", "F", 8, 1), ("PENETR_M", "F", 8, 1), ("STATUS", "C", 80, 0))

    def rec(r):
        return (r["id"], r["area"], str(r["runway"])[:60], r["footprint_m2"], r["gba_h"], r["factor"], r["corr_h"],
                r["shadow_h"] if r["shadow_h"] != "" else None, r["final_h"], r["final_ft"], r["ground_m"], r["top_elev_m"], r["top_elev_ft"],
                r["surface_m"], r["penetration_m"], r["status"][:80])
    for kind in ("points", "polygons"):
        w = shapefile.Writer(base + "_" + kind, shapeType=shapefile.POINT if kind == "points" else shapefile.POLYGON)
        for fd in flds:
            w.field(*fd)
        for r in rows:
            if kind == "points":
                w.point(r["lon"], r["lat"])
            else:
                ring = B["rings"][r["i"]]
                pts = [(float(x), float(y)) for x, y in ring]
                if pts[0] != pts[-1]:
                    pts.append(pts[0])
                if _signed_area(pts) > 0:
                    pts = pts[::-1]                                  # shapefile outer rings are clockwise
                w.poly([pts])
            w.record(*rec(r))
        w.close()
        open(base + "_" + kind + ".prj", "w").write(prj)
    # KML (extruded by the final height)
    with open(base + ".kml", "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>eTOD missing buildings</name>'
                '<Style id="m"><LineStyle><color>ff0000ff</color><width>2</width></LineStyle><PolyStyle><color>990000ff</color></PolyStyle></Style>')
        for r in rows:
            ring = B["rings"][r["i"]]
            coords = " ".join(f"{x:.7f},{y:.7f},{r['final_h']}" for x, y in list(ring) + [ring[0]])
            f.write(f"<Placemark><name>{r['id']} {r['final_h']} m (Area {r['area']})</name><description>{r['status']}; penetration "
                    f"{r['penetration_m']} m; {r['runway']}</description><styleUrl>#m</styleUrl><Polygon><extrude>1</extrude>"
                    f"<altitudeMode>relativeToGround</altitudeMode><outerBoundaryIs><LinearRing><coordinates>{coords}</coordinates>"
                    "</LinearRing></outerBoundaryIs></Polygon></Placemark>")
        f.write("</Document></kml>")
    # eTOD height QC
    qc = []
    for j, e in enumerate(etod):
        i = int(b_of[j]) if len(b_of) else -1
        d = dict(etod_id=e["id"], type=e["type"], lat=round(e["lat"], 7), lon=round(e["lon"], 7), etod_h=e["h"] if e["h"] else "",
                 gba_h="", corr_gba_h="", diff_m="", flag="")
        if i >= 0:
            d.update(gba_h=round(float(B["h"][i]), 1), corr_gba_h=round(float(B["h_use"][i]), 1))
            if e["h"]:
                df = e["h"] - B["h_use"][i]
                d["diff_m"] = round(float(df), 1)
                if abs(df) > max(5.0, 0.25 * e["h"]):
                    d["flag"] = ("eTOD higher than the building - a rooftop structure, or a height error" if df > 0
                                 else "eTOD lower than the building - check the eTOD height")
        else:
            d["flag"] = "not on an Atlas building (mast / pylon / crane, or a building the Atlas lacks)"
        qc.append(d)
    if qc:
        qb = os.path.join(out, "etod_height_qc")
        with open(qb + ".csv", "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(qc[0])); w.writeheader(); w.writerows(qc)
        w = shapefile.Writer(qb, shapeType=shapefile.POINT)
        for fd in (("ETOD_ID", "C", 40, 0), ("TYPE", "C", 30, 0), ("ETOD_H", "F", 8, 1), ("GBA_H", "F", 8, 1), ("CORR_GBA", "F", 8, 1),
                   ("DIFF_M", "F", 8, 1), ("FLAG", "C", 90, 0)):
            w.field(*fd)
        for d in qc:
            w.point(d["lon"], d["lat"])
            w.record(str(d["etod_id"])[:40], str(d["type"])[:30], d["etod_h"] or None, d["gba_h"] or None, d["corr_gba_h"] or None,
                     d["diff_m"] if d["diff_m"] != "" else None, d["flag"][:90])
        w.close(); open(qb + ".prj", "w").write(prj)
    # the collection areas, for the map
    write_surfaces(os.path.join(out, "etod_collection_areas"), runways, P, prj)
    # summary
    from collections import Counter
    c = Counter(r["area"] for r in rows)
    nflag = sum(1 for d in qc if d["flag"] and d["flag"].startswith("eTOD"))
    summ = [f"eTOD gap finder - {time.strftime('%Y-%m-%d %H:%M')}",
            f"Buildings that are obstacles (ICAO Area 1 / 2a-2d): {int(obst.sum())}",
            f"  in the eTOD data: {int((obst & in_etod).sum())}",
            f"  MISSING from the eTOD data: {len(rows)}  (" + ", ".join(f"Area {k}: {v}" for k, v in sorted(c.items())) + ")",
            f"  of these confirmed by the image shadow: {sum(1 for r in rows if 'confirmed' in r['status'])}",
            f"  no shadow at all on the image (check the building still stands): {sum(1 for r in rows if 'no shadow seen' in r['status'])}",
            f"eTOD obstacles checked against the Atlas: {len(qc)}; height differences flagged: {nflag}",
            "", "Files:", "  etod_missing_buildings_points.shp / _polygons.shp / .csv / .kml - the missing obstacles, tallest penetration first",
            "  etod_height_qc.shp / .csv - every eTOD obstacle with the Atlas height of its building and a flag",
            "  etod_collection_areas.shp - Areas 2a, 2b, 2c and 2d used",
            "", "Heights: GBA = GlobalBuildingAtlas; CORR = corrected with the eTOD heights nearby; SHADOW = from the image; FINAL = used.",
            "GlobalBuildingAtlas LoD1 is CC BY-NC 4.0 - check the licence before using it in a commercial delivery."]
    open(os.path.join(out, "etod_gap_summary.txt"), "w", encoding="utf-8").write("\n".join(summ) + "\n")
    for s in summ[:6]:
        log(s)
    return dict(missing=len(rows), obstacles=int(obst.sum()), in_etod=int((obst & in_etod).sum()), qc=len(qc), flagged=nflag,
                csv=base + ".csv")


def _signed_area(pts):
    return sum(x1 * y2 - x2 * y1 for (x1, y1), (x2, y2) in zip(pts, pts[1:])) / 2.0


def write_surfaces(base, runways, P, prj):
    import shapefile
    w = shapefile.Writer(base, shapeType=shapefile.POLYGON)
    w.field("AREA", "C", 3, 0); w.field("RUNWAY", "C", 60, 0); w.field("RULE", "C", 90, 0)
    for rw in runways:
        loc = Local((rw["lat1"] + rw["lat2"]) / 2, (rw["lon1"] + rw["lon2"]) / 2)
        x1, y1 = loc.xy(rw["lat1"], rw["lon1"]); x2, y2 = loc.xy(rw["lat2"], rw["lon2"])
        L = math.hypot(x2 - x1, y2 - y1)
        if L < 100:
            continue
        ux, uy = (x2 - x1) / L, (y2 - y1) / L
        nx, ny = -uy, ux
        hw, ext = P["strip_half"], P["strip_ext"]

        def ll(u, v):
            x = x1 + ux * u + nx * v; y = y1 + uy * u + ny * v
            return (loc.lon0 + x / loc.kx, loc.lat0 + y / loc.ky)
        name = f"{rw['airport']} {rw['runway']}"[:60]
        rect = [ll(-ext, -hw), ll(-ext, hw), ll(L + ext, hw), ll(L + ext, -hw)]
        _poly(w, rect); w.record("2a", name, "top above 3 m over the runway centreline")
        for s_, u0 in ((1, L + ext), (-1, -ext)):
            bl = P["b_len"]; ww = hw + P["b_splay"] * bl
            tr = [ll(u0, -hw), ll(u0, hw), ll(u0 + s_ * bl, ww), ll(u0 + s_ * bl, -ww)]
            _poly(w, tr); w.record("2b", name, "1.2 % from the runway end, 10 km, splay 15 %; >= 3 m")
        cd = P["c_dist"]                                         # stadium 10 km around Area 2a
        pts = [ll(L + ext + cd * math.sin(math.radians(k)), (hw + cd) * math.cos(math.radians(k))) for k in range(0, 181, 10)] + \
              [ll(-ext - cd * math.sin(math.radians(k)), -(hw + cd) * math.cos(math.radians(k))) for k in range(0, 181, 10)]
        _poly(w, pts); w.record("2c", name, "within 10 km of 2a, 1.2 % from 2a; >= 15 m")
        if rw.get("arp_lat") is not None:
            ax, ay = rw["arp_lon"], rw["arp_lat"]
        else:
            ax, ay = (rw["lon1"] + rw["lon2"]) / 2, (rw["lat1"] + rw["lat2"]) / 2
        circ = [(ax + P["d_dist"] * math.sin(math.radians(k)) / loc.kx, ay + P["d_dist"] * math.cos(math.radians(k)) / loc.ky) for k in range(0, 360, 5)]
        _poly(w, circ); w.record("2d", name, "45 km from the aerodrome reference point; >= 100 m")
    w.close()
    open(base + ".prj", "w").write(prj)


def _poly(w, pts):
    pts = [(float(x), float(y)) for x, y in pts]
    if pts[0] != pts[-1]:
        pts.append(pts[0])
    if _signed_area(pts) > 0:
        pts = pts[::-1]
    w.poly([pts])


def shapefile_prj():
    return ('GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],'
            'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]]')


# ======================================================================= self-test (no internet)
def selftest(folder, shb, log=print):
    """A runway, Atlas tiles, a flat DTM, eTOD obstacles (shapefile and AIXM) and an image with building shadows, all made up.
    Checks: areas and penetrations, matching, height correction from eTOD, shadow heights, outputs."""
    import cv2
    import rasterio
    import shapefile
    from rasterio.transform import from_origin
    from rasterio.warp import transform as wt
    d = os.path.join(folder, "etod_gaps_test"); os.makedirs(d, exist_ok=True)
    lat0, lon0 = 24.60, 46.70
    rw = dict(airport="TEST", runway="01/19", lat1=lat0, lon1=lon0, lat2=lat0 + 0.03, lon2=lon0 + 0.0, elev1=600.0, elev2=600.0)
    with open(os.path.join(d, "runways.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["airport", "runway", "lat1", "lon1", "elev1", "lat2", "lon2", "elev2"])
        w.writerow([rw["airport"], rw["runway"], rw["lat1"], rw["lon1"], rw["elev1"], rw["lat2"], rw["lon2"], rw["elev2"]])
    # the same runway as Excel saves a threshold table: ANSI, semicolons, AIP coordinates, a dash in a header
    def aip(v, nd, h):
        dd = int(v); mm = int((v - dd) * 60); ss = ((v - dd) * 60 - mm) * 60
        return f"{dd:0{nd}d}{mm:02d}{ss:05.2f}{h}"
    with open(os.path.join(d, "runways_thresholds_excel.csv"), "wb") as f:
        f.write(("ICAO;RWY;THR Lat;THR Long;THR Elev (m);Remark \u2013 source\r\n"
                 f"TEST;01;{aip(rw['lat1'], 2, 'N')};{aip(rw['lon1'], 3, 'E')};600;AIP \u2013 test\r\n"
                 f"TEST;19;{aip(rw['lat2'], 2, 'N')};{aip(rw['lon2'], 3, 'E')};600;AIP \u2013 test\r\n").encode("cp1252"))
    loc = Local(lat0, lon0)

    def ll(x, y):
        return lat0 + y / loc.ky, lon0 + x / loc.kx
    # buildings: (x, y) metres from runway end 1 (runway runs north, 3.3 km), size, TRUE height, in eTOD?, expected area / obstacle
    T = []
    T.append(dict(x=60, y=1500, s=20, t=12.0, e=False, area="2a", obst=True))            # in the strip
    T.append(dict(x=0, y=3320 + 60 + 2000, s=30, t=36.0, e=False, area="2b", obst=True))  # 2 km past end 2: surface 624, top 636
    T.append(dict(x=0, y=3320 + 60 + 2000 + 400, s=30, t=24.0, e=False, area="2b", obst=False))  # surface 628.8, top 624
    T.append(dict(x=30000, y=1500, s=40, t=150.0, e=False, area="2d", obst=True))
    T.append(dict(x=30000, y=3000, s=40, t=80.0, e=False, area="2d", obst=False))
    T.append(dict(x=6000, y=1500, s=30, t=50.0, e=False, area="2c", obst=False))         # 2c surface ~ 600 + 70 = 670 > 650
    # a cluster 1 km east of the strip (2c, surface ~ 610.2): 6 in eTOD, 3 missing - inside the test image
    cl = [(1200, 1000, 40.0, True), (1260, 1000, 55.0, True), (1320, 1000, 30.0, True), (1200, 1080, 70.0, True), (1260, 1080, 45.0, True),
          (1320, 1080, 60.0, True), (1200, 1160, 50.0, False), (1260, 1160, 35.0, False), (1320, 1160, 65.0, False)]
    for x, y, t, e in cl:
        T.append(dict(x=x, y=y, s=20, t=t, e=e, area="2c", obst=True))
    T.append(dict(x=1420, y=1250, s=20, t=45.0, e=False, area="2c", obst=True, ghost=True))   # in the Atlas, not on the image
    # Atlas files: heights = TRUE / 1.25 (the Atlas reads low); polygons in Web Mercator
    tile = "e045_n25_e050_n20"
    os.makedirs(os.path.join(d, "gba", "LoD1", "asiaeast"), exist_ok=True); os.makedirs(os.path.join(d, "gba", "Polygon", "asiaeast"), exist_ok=True)
    hj, feats = {}, []
    for k, b in enumerate(T):
        hj[f"t{k}x"] = {"height": b["t"] / 1.25, "var": 1.0}
        ring = []
        for dx, dy in ((-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1)):
            la, lo = ll(b["x"] + dx * b["s"] / 2, b["y"] + dy * b["s"] / 2)
            ring.append([lo * D2R * MERC_R, math.log(math.tan(math.pi / 4 + la * D2R / 2)) * MERC_R])
        feats.append({"type": "Feature", "properties": {"source": "t", "id": k, "region": "x"}, "geometry": {"type": "Polygon", "coordinates": [ring]}})
    json.dump(hj, open(os.path.join(d, "gba", "LoD1", "asiaeast", tile + ".json"), "w"))
    os.makedirs(os.path.join(d, "gba", "ODbLPolygon", "asiaeast"), exist_ok=True)      # outlines split over the two repositories
    json.dump({"type": "FeatureCollection", "features": feats[0::2]}, open(os.path.join(d, "gba", "Polygon", "asiaeast", tile + ".geojson"), "w"))
    json.dump({"type": "FeatureCollection", "features": feats[1::2]}, open(os.path.join(d, "gba", "ODbLPolygon", "asiaeast", tile + ".geojson"), "w"))
    # flat DTM at 600 m
    with rasterio.open(os.path.join(d, "dtm.tif"), "w", driver="GTiff", width=800, height=800, count=1, dtype="float32", crs="EPSG:4326",
                       transform=from_origin(lon0 - 0.4, lat0 + 0.45, 0.001, 0.001)) as ds:
        ds.write(np.full((1, 800, 800), 600.0, np.float32))
    # eTOD: shapefile points (true heights) and the same as AIXM
    w = shapefile.Writer(os.path.join(d, "etod"), shapeType=shapefile.POINT)
    w.field("OBST_ID", "C", 20, 0); w.field("TYPE", "C", 20, 0); w.field("HEIGHT", "F", 8, 1); w.field("ELEV", "F", 8, 1)
    aixm = ['<?xml version="1.0"?><message:AIXMBasicMessage xmlns:message="http://www.aixm.aero/schema/5.1/message" '
            'xmlns:aixm="http://www.aixm.aero/schema/5.1" xmlns:gml="http://www.opengis.net/gml/3.2">']
    ne = 0
    for k, b in enumerate(T):
        if not b["e"]:
            continue
        la, lo = ll(b["x"] + 3, b["y"] - 2)
        ne += 1
        w.point(lo, la); w.record(f"OB{ne:03d}", "BUILDING", b["t"], 600 + b["t"])
        aixm.append(f'<message:hasMember><aixm:VerticalStructure gml:id="vs{ne}"><gml:identifier codeSpace="urn:uuid:">OB{ne:03d}</gml:identifier>'
                    f'<aixm:timeSlice><aixm:VerticalStructureTimeSlice gml:id="ts{ne}"><aixm:type>BUILDING</aixm:type><aixm:part>'
                    f'<aixm:VerticalStructurePart gml:id="p{ne}"><aixm:verticalExtent uom="FT">{b["t"] * 3.28084:.1f}</aixm:verticalExtent>'
                    f'<aixm:horizontalProjection_location><aixm:ElevatedPoint srsName="urn:ogc:def:crs:EPSG::4326" gml:id="e{ne}">'
                    f'<gml:pos>{la:.7f} {lo:.7f}</gml:pos><aixm:elevation uom="M">{600 + b["t"]:.1f}</aixm:elevation></aixm:ElevatedPoint>'
                    '</aixm:horizontalProjection_location></aixm:VerticalStructurePart></aixm:part></aixm:VerticalStructureTimeSlice>'
                    '</aixm:timeSlice></aixm:VerticalStructure></message:hasMember>')
    w.close(); open(os.path.join(d, "etod.prj"), "w").write(shapefile_prj())
    aixm.append("</message:AIXMBasicMessage>")
    open(os.path.join(d, "etod.xml"), "w").write("".join(aixm))
    # image (UTM 38N, 0.5 m) over the cluster: roofs, shadows towards 300 deg with sun 55 deg
    cla, clo = ll(1260, 1080)
    cx, cy = wt("EPSG:4326", "EPSG:32638", [clo], [cla]); cx, cy = cx[0], cy[0]
    W = H = 1000; pm = 0.5
    tr = from_origin(cx - W * pm / 2, cy + H * pm / 2, pm, pm)
    img = np.full((H, W), 175, np.uint8)
    sx, sy = math.sin(300 * D2R), -math.cos(300 * D2R)
    for b in T:
        if b["area"] != "2c" or b["x"] < 1000 or b["x"] > 1400 or b.get("ghost"):
            continue
        corners = []
        for dx, dy in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
            la, lo = ll(b["x"] + dx * b["s"] / 2, b["y"] + dy * b["s"] / 2)
            X, Y = wt("EPSG:4326", "EPSG:32638", [lo], [la])
            corners.append(((X[0] - tr.c) / pm, (tr.f - Y[0]) / pm))
        c = np.array(corners)
        L = b["t"] / math.tan(55 * D2R) / pm
        hull = cv2.convexHull(np.vstack([c, c + (sx * L, sy * L)]).astype(np.float32)).astype(np.int32)
        cv2.fillPoly(img, [hull], 55)
        b["px"] = c
    for b in T:
        if "px" in b:
            cv2.fillPoly(img, [b["px"].astype(np.int32)], 225)
    with rasterio.open(os.path.join(d, "image.tif"), "w", driver="GTiff", width=W, height=H, count=3, dtype="uint8", crs="EPSG:32638", transform=tr) as ds:
        for k in (1, 2, 3):
            ds.write(img, k)
    ok = True
    for src in ("etod.shp", "etod.xml"):
        out = os.path.join(d, "out_" + src.split(".")[1])
        rwf = "runways.csv" if src == "etod.shp" else "runways_thresholds_excel.csv"
        res = run(dict(etod=os.path.join(d, src), runways=os.path.join(d, rwf), dtm=os.path.join(d, "dtm.tif"), image=os.path.join(d, "image.tif"),
                       out_dir=out, cache=os.path.join(d, "cache"), gba_dir=os.path.join(d, "gba"), no_download=True), shb, log=log)
        rows = list(csv.DictReader(open(os.path.join(out, "etod_missing_buildings.csv"), encoding="utf-8-sig")))
        want = [b for b in T if b["obst"] and not b["e"]]
        got_areas = sorted(r["area"] for r in rows)
        exp_areas = sorted(b["area"] for b in want)
        err = []
        for b in want:
            la, lo = ll(b["x"], b["y"])
            r = min(rows, key=lambda r: abs(float(r["lat"]) - la) + abs(float(r["lon"]) - lo)) if rows else None
            if r is None:
                err.append(99); continue
            err.append(abs(float(r["final_h"]) - b["t"]))
        conf = sum(1 for r in rows if "confirmed" in r["status"])
        gl, go = ll(1420, 1250)
        gone = [r for r in rows if "no shadow seen" in r["status"]]
        ghost_ok = len(gone) == 1 and abs(float(gone[0]["lat"]) - gl) < 1e-4 and abs(float(gone[0]["lon"]) - go) < 1e-4
        good = got_areas == exp_areas and max(err) <= 3.0 and conf >= 3 and res["in_etod"] == 6 and ghost_ok
        log(f"eTOD gap finder ({src}): missing {len(rows)} (areas {got_areas}, expected {exp_areas}), height error max {max(err):.1f} m, "
            f"{conf} confirmed by shadow, {len(gone)} without a shadow ({'the right one' if ghost_ok else 'WRONG'}), "
            f"{res['in_etod']} obstacles in eTOD " + ("OK" if good else "FAILED"))
        ok = ok and good
    return ok
