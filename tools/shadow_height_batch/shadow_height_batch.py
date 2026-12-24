# -*- coding: utf-8 -*-
"""
Shadow Height Batch - heights of minarets, towers, masts and poles from one satellite image.

For each input point the tool searches nearby for the object's thin shadow streak, measures its
length along the sun direction and converts it to height:  height = shadow length x tan(sun elevation).

Sun elevation, in order of preference:
  1. known heights of a few points in the input (column known_height_m)  -> calibrated from the image
  2. a value you type (from the image metadata)
  3. the image date (+ optional time): solved from the shadow direction (NOAA solar position)

Inputs : GeoTIFF / JP2 / IMG image (ECW: export to GeoTIFF or JP2 first), points as CSV, shapefile or KML.
Outputs: CSV, point + shadow-line shapefiles, KML, review sheet JPG.
"""
import csv
import datetime as dt
import math
import os
import re
import sys
import threading
import time
import io
import traceback
import zipfile



def _use_own_geo_data():
    """Use the PROJ and GDAL data shipped with this program. Other GIS software (ArcGIS, QGIS, PostGIS, OSGeo4W) often sets
    PROJ_LIB / PROJ_DATA / GDAL_DATA / GDAL_DRIVER_PATH system-wide; an older proj.db then gives 'SQLite error',
    'DATABASE.LAYOUT.VERSION' or 'cannot create CRS / geodetic CRS' errors, and foreign GDAL plugins can crash."""
    import importlib.util
    cands = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "rasterio")]
    try:
        sp = importlib.util.find_spec("rasterio")
        if sp and sp.submodule_search_locations:
            cands += list(sp.submodule_search_locations)
    except Exception:
        pass
    found = None
    for d in cands:
        pd_ = os.path.join(d, "proj_data")
        if os.path.isfile(os.path.join(pd_, "proj.db")):
            found = d; break
    for k in ("GDAL_DRIVER_PATH", "GDAL_SKIP", "PROJ_CURL_CA_BUNDLE", "PROJ_USER_WRITABLE_DIRECTORY", "PROJ_AUX_DB"):
        os.environ.pop(k, None)
    if found:
        os.environ["PROJ_DATA"] = os.environ["PROJ_LIB"] = os.path.join(found, "proj_data")
        gd = os.path.join(found, "gdal_data")
        if os.path.isdir(gd):
            os.environ["GDAL_DATA"] = gd
        else:
            os.environ.pop("GDAL_DATA", None)
    os.environ["PROJ_NETWORK"] = "OFF"
    return found


GEO_DATA_DIR = _use_own_geo_data()
import ssl as _ssl
_ORIG_SSLCTX = _ssl.SSLContext


def _PLAIN_SSL_CONTEXT():
    """Python's own TLS (it also reads the Windows certificate store) - what worked up to 3.9.5; used by the fallback."""
    c = _ORIG_SSLCTX(_ssl.PROTOCOL_TLS_CLIENT)
    c.load_default_certs()
    return c
try:                                              # trust the certificates Windows trusts (company CAs), like ArcGIS Pro
    import truststore
    truststore.inject_into_ssl()
except Exception:
    pass
import warnings
warnings.filterwarnings("ignore", message=".*not georeferenced.*")
warnings.filterwarnings("ignore", message=".*no geotransform.*")

import numpy as np
import cv2
import rasterio
import rasterio.crs
import rasterio.coords
from rasterio.windows import Window
from rasterio.warp import transform as warp_transform
import shapefile
from PIL import Image, ImageDraw, ImageFont

APP = "Shadow Height Batch"
VERSION = "3.14.1"
D2R, R2D = math.pi / 180.0, 180.0 / math.pi
FT = 3.28084
# automatic modes: minaret / mast shadows are 1.4-2.5 m wide; gaps between buildings and kerb lines are thinner
AUTO_MIN_WIDTH, AUTO_OK_WIDTH = 1.3, 1.4


# ======================================================================= solar position (NOAA)
def sun_position(t_utc, lat, lon):
    jd = (t_utc - dt.datetime(1970, 1, 1)).total_seconds() / 86400.0 + 2440587.5
    jc = (jd - 2451545.0) / 36525.0
    L0 = (280.46646 + jc * (36000.76983 + jc * 0.0003032)) % 360.0
    M = 357.52911 + jc * (35999.05029 - 0.0001537 * jc)
    e = 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc)
    C = (math.sin(M * D2R) * (1.914602 - jc * (0.004817 + 0.000014 * jc)) + math.sin(2 * M * D2R) * (0.019993 - 0.000101 * jc)
         + math.sin(3 * M * D2R) * 0.000289)
    om = 125.04 - 1934.136 * jc
    app = L0 + C - 0.00569 - 0.00478 * math.sin(om * D2R)
    obl = 23 + (26 + (21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))) / 60) / 60 + 0.00256 * math.cos(om * D2R)
    dec = math.asin(math.sin(obl * D2R) * math.sin(app * D2R))
    y = math.tan(obl * D2R / 2) ** 2
    eot = 4 * R2D * (y * math.sin(2 * L0 * D2R) - 2 * e * math.sin(M * D2R) + 4 * e * y * math.sin(M * D2R) * math.cos(2 * L0 * D2R)
                     - 0.5 * y * y * math.sin(4 * L0 * D2R) - 1.25 * e * e * math.sin(2 * M * D2R))
    utc_min = t_utc.hour * 60 + t_utc.minute + t_utc.second / 60.0
    tst = (utc_min + eot + 4 * lon) % 1440.0
    ha = (tst / 4 + 180 if tst / 4 < 0 else tst / 4 - 180) * D2R
    la = lat * D2R
    cz = max(-1.0, min(1.0, math.sin(la) * math.sin(dec) + math.cos(la) * math.cos(dec) * math.cos(ha)))
    el = 90 - math.acos(cz) * R2D
    az = (math.atan2(math.sin(ha), math.cos(ha) * math.sin(la) - math.tan(dec) * math.cos(la)) * R2D + 180 + 360) % 360
    if el <= 85:
        te = math.tan(el * D2R)
        if el > 5:
            r = 58.1 / te - 0.07 / te ** 3 + 0.000086 / te ** 5
        elif el > -0.575:
            r = 1735 + el * (-518.2 + el * (103.4 + el * (-12.79 + el * 0.711)))
        else:
            r = -20.772 / te
        el += r / 3600.0
    return el, az


def wrap180(a):
    a %= 360.0
    return a - 360.0 if a > 180 else a


def elevation_from_date(day, tz, lat, lon, shadow_az, t_local=None):
    """Sun elevation on 'day' when the sun stood opposite the measured shadow direction."""
    sun_az = (shadow_az + 180) % 360
    start = dt.datetime(day.year, day.month, day.day) - dt.timedelta(hours=tz)
    sols, step = [], dt.timedelta(minutes=2)
    tp, fp = start, wrap180(sun_position(start, lat, lon)[1] - sun_az)
    for i in range(1, 721):
        t = start + step * i
        f = wrap180(sun_position(t, lat, lon)[1] - sun_az)
        if (fp == 0 or (fp < 0) != (f < 0)) and abs(f - fp) < 90:
            a, b, fa = tp, t, fp
            for _ in range(30):
                m = a + (b - a) / 2
                fm = wrap180(sun_position(m, lat, lon)[1] - sun_az)
                if (fa < 0) != (fm < 0):
                    b = m
                else:
                    a, fa = m, fm
            tm = a + (b - a) / 2
            el, _ = sun_position(tm, lat, lon)
            if el > 1:
                sols.append((tm, el))
        tp, fp = t, f
    if not sols:
        return None, None
    if t_local is not None:
        t_utc = dt.datetime(day.year, day.month, day.day, t_local.hour, t_local.minute) - dt.timedelta(hours=tz)
        tm, el = min(sols, key=lambda s: abs((s[0] - t_utc).total_seconds()))
    else:
        tm, el = sols[0]
    return el, (tm + dt.timedelta(hours=tz)).strftime("%H:%M")


# ======================================================================= input points
def parse_coord_text(s):
    """'24.57, 46.84' | '46.84 24.57' | DMS '46°50'39"E 24°34'22"N' -> (lat, lon) or None"""
    u = s.upper().replace("′", "'").replace("″", '"').replace("”", '"').replace("’", "'").replace("º", "°")
    dms = re.findall(r"(\d{1,3})\s*[°D\s]\s*(\d{1,2})\s*['M\s]\s*(\d+(?:\.\d+)?)\s*[\"S]?\s*([NSEW])", u)
    if len(dms) >= 2:
        vals = {}
        for d_, m_, s_, h in dms[:2]:
            v = float(d_) + float(m_) / 60 + float(s_) / 3600
            vals[h] = -v if h in "SW" else v
        la = vals.get("N", vals.get("S"))
        lo = vals.get("E", vals.get("W"))
        return (la, lo) if la is not None and lo is not None else None
    nums = [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", u)]
    if len(nums) >= 2:
        a, b = nums[0], nums[1]
        if abs(a) > 90 or ("E" in u.split()[0] if u.split() else False):
            a, b = b, a
        return a, b
    return None


OBSTACLE_TYPES = (("communication tower", "communication tower"), ("telecom", "communication tower"), ("electric tower", "electric tower"),
                  ("electric pole", "pole"), ("lighting", "lighting structure"), ("light pole", "pole"), ("pole", "pole"),
                  ("minaret", "minaret"), ("pylon", "pylon"), ("smokestack", "smokestack"), ("chimney", "smokestack"), ("stack", "smokestack"),
                  ("cooling tower", "cooling tower"), ("water tank", "tank"), ("storage tank", "tank"), ("storage tower", "tank"), ("tank", "tank"),
                  ("building", "building"), ("buiding", "building"), ("stadium", "building"), ("superstructure", "building"), ("bridge", "building"),
                  ("gate", "building"), ("mast", "mast"), ("antenna", "mast"), ("tower", "tower"), ("crane", "crane"))
THIN_TYPES = ("minaret", "pole", "lighting structure", "smokestack", "mast", "tower", "crane")
LATTICE_TYPES = ("pylon", "electric tower", "communication tower")
WIDE_TYPES = ("building", "tank", "cooling tower")


def obstacle_type(text):
    t = (text or "").lower()
    for k, v in OBSTACLE_TYPES:
        if k in t:
            return v
    return "unknown"


def claimed_height(text):
    """Height threshold written in a remark ('above 15 m', 'more than 46m') -> 15.0 / 46.0, else None."""
    m_ = re.search(r"(?:above|more than|over|>)\s*(\d{2,3})\s*m", (text or "").lower())
    return float(m_.group(1)) if m_ else None


def read_points(path):
    """Returns list of dict(name, lat, lon, known_height or None)."""
    ext = os.path.splitext(path)[1].lower()
    pts = []
    if ext in (".csv", ".txt"):
        with open(path, newline="", encoding="utf-8-sig") as f:
            sample = f.read(4096)
            f.seek(0)
            delim = "\t" if "\t" in sample else (";" if sample.count(";") > sample.count(",") else ",")
            rd = csv.DictReader(f, delimiter=delim)
            cols = {c.lower().strip(): c for c in (rd.fieldnames or [])}
            def col(*names):
                for n in names:
                    if n in cols:
                        return cols[n]
                return None
            cn, cla, clo = col("name", "id", "object", "label", "serialnumb", "oid_"), col("lat", "latitude", "y", "northing", "point_y"), col("lon", "long", "longitude", "x", "easting", "point_x")
            cc, ch = col("coord", "coordinates", "dms", "location"), col("known_height_m", "known_height", "height_known", "reference_height")
            ct = col("type", "object_type", "obst_type", "obstacle_type", "remarks", "remark", "description", "desc", "class", "feature")
            for i, r in enumerate(rd, 1):
                ll = None
                if cla and clo and r.get(cla, "").strip() and r.get(clo, "").strip():
                    try:
                        ll = (float(r[cla]), float(r[clo]))
                    except ValueError:
                        ll = parse_coord_text(r[cla] + " " + r[clo])
                elif cc:
                    ll = parse_coord_text(r[cc])
                if not ll:
                    continue
                kh = None
                if ch and str(r.get(ch, "")).strip():
                    try:
                        kh = float(r[ch])
                    except ValueError:
                        kh = None
                if abs(ll[0]) < 1e-9 and abs(ll[1]) < 1e-9:
                    continue                                         # 0,0 = no location
                txt = str(r.get(ct, "")) if ct else ""
                pts.append(dict(name=(r.get(cn) if cn else None) or f"P{i}", lat=ll[0], lon=ll[1], known_height=kh, text=txt,
                                otype=obstacle_type(txt), min_claim=claimed_height(txt)))
    elif ext == ".shp":
        prj = os.path.splitext(path)[0] + ".prj"
        if os.path.exists(prj):
            t = open(prj).read().upper()
            if "PROJCS" in t:
                raise ValueError("The points shapefile is projected. Export it in WGS 1984 (geographic) first.")
        r = shapefile.Reader(path)
        fl = [f[0] for f in r.fields[1:]]
        low = {f.lower(): f for f in fl}
        nf = next((low[k] for k in ("name", "id", "object", "label", "serialnumb") if k in low), None)
        hf = next((low[k] for k in ("known_h", "known_heig", "known_height_m", "ref_height") if k in low), None)
        tf = next((low[k] for k in ("type", "obst_type", "remarks", "remark", "descriptio", "class", "feature") if k in low), None)
        for i, sr in enumerate(r.iterShapeRecords(), 1):
            if not sr.shape.points:
                continue
            x, y = sr.shape.points[0]
            rec = dict(zip(fl, sr.record))
            kh = rec.get(hf) if hf else None
            if abs(x) < 1e-9 and abs(y) < 1e-9:
                continue
            txt = str(rec.get(tf, "")) if tf else ""
            pts.append(dict(name=str(rec.get(nf)) if nf else f"P{i}", lat=y, lon=x, known_height=float(kh) if kh not in (None, "", 0) else None,
                            text=txt, otype=obstacle_type(txt), min_claim=claimed_height(txt)))
    elif ext in (".kml", ".kmz"):
        if ext == ".kmz":
            with zipfile.ZipFile(path) as z:
                name = next(n for n in z.namelist() if n.lower().endswith(".kml"))
                text = z.read(name).decode("utf-8", "replace")
        else:
            text = open(path, encoding="utf-8", errors="replace").read()
        for i, pm in enumerate(re.findall(r"<Placemark[\s\S]*?</Placemark>", text), 1):
            m = re.search(r"<coordinates>\s*([-\d.]+),([-\d.]+)", pm)
            if not m:
                continue
            nm = re.search(r"<name>([\s\S]*?)</name>", pm)
            pts.append(dict(name=(nm.group(1).strip() if nm else f"P{i}"), lat=float(m.group(2)), lon=float(m.group(1)), known_height=None))
    else:
        raise ValueError("Points must be CSV, TXT, SHP, KML or KMZ.")
    if not pts:
        raise ValueError("No points could be read from " + os.path.basename(path))
    return pts


# ======================================================================= image helpers
class Img:
    def __init__(self, path):
        try:
            self.ds = rasterio.open(path)
        except Exception as ex:
            if path.lower().endswith((".ecw", ".sid")):
                raise ValueError("ECW / MrSID can only be read through ArcGIS Pro (Hexagon/LizardTech licence). The program converts it "
                                 "automatically when ArcGIS Pro is installed; otherwise export it to GeoTIFF/JP2. (" + str(ex) + ")")
            raise ValueError(f"Cannot open the image {os.path.basename(path)}: {ex}")
        d = self.ds
        if d.crs is None and d.transform == rasterio.Affine.identity():
            raise ValueError(f"{os.path.basename(path)} has no georeference. For a Google Earth screenshot give its view KML "
                             "(Google Earth view box); for other images add a world file / use a GeoTIFF.")
        self.crs = d.crs
        self.geographic = bool(d.crs and d.crs.is_geographic)
        latc = (d.bounds.top + d.bounds.bottom) / 2
        if self.geographic:
            self.mx = abs(d.res[0]) * 111320 * math.cos(latc * D2R)
            self.my = abs(d.res[1]) * 110574
        else:
            f = 1.0
            try:
                f = d.crs.linear_units_factor[1]
            except Exception:
                pass
            self.mx, self.my = abs(d.res[0]) * f, abs(d.res[1]) * f
        self.pm = (self.mx + self.my) / 2
        self.bands = (1, 2, 3) if d.count >= 3 else (1,)

    def to_pixel(self, lat, lon):
        if self.geographic:
            x, y = lon, lat
        else:
            xs, ys = warp_transform("EPSG:4326", self.crs, [lon], [lat])
            x, y = xs[0], ys[0]
        r, c = self.ds.index(x, y)
        return c, r

    def to_latlon(self, col, row):
        x, y = self.ds.xy(row, col)
        if self.geographic:
            return y, x
        lons, lats = warp_transform(self.crs, "EPSG:4326", [x], [y])
        return lats[0], lons[0]

    def read(self, col, row, half):
        c0, r0 = int(col - half), int(row - half)
        # read the part that lies inside the image; pad the rest bright (never looks like shadow)
        ic0, ir0 = max(0, c0), max(0, r0)
        ic1, ir1 = min(self.ds.width, c0 + 2 * half), min(self.ds.height, r0 + 2 * half)
        if ic1 - ic0 < half or ir1 - ir0 < half:
            return None, c0, r0
        part = self.ds.read(self.bands, window=Window(ic0, ir0, ic1 - ic0, ir1 - ir0)).astype(np.float32)
        if part.max() > 255:
            part = part / max(1.0, np.percentile(part, 99.5)) * 255.0
        part[:, (part <= 0).all(0)] = 255.0                    # no-data pixels
        a = np.full((part.shape[0], 2 * half, 2 * half), 255.0, np.float32)
        a[:, ir0 - r0:ir1 - r0, ic0 - c0:ic1 - c0] = part
        if a.shape[0] == 1:
            a = np.repeat(a, 3, 0)
        return a, c0, r0


def shadow_mask(L, G=None, R=None):
    small = cv2.resize(np.clip(L, 0, 255).astype(np.uint8), None, fx=0.25, fy=0.25, interpolation=cv2.INTER_AREA)
    med = cv2.resize(cv2.medianBlur(small, 31), (L.shape[1], L.shape[0])).astype(np.float32)
    m = (L < 80) | ((L < 100) & (L < med - 25))
    if G is not None:
        m &= G >= R - 4
    return m


# ======================================================================= shadow direction
def detect_shadow_azimuth(img, pix_points, log):
    """Direction in which shadows lie next to bright roofs (degrees, object -> shadow tip)."""
    R0 = 30
    acc = np.zeros((2 * R0 + 1, 2 * R0 + 1))
    used = 0
    pts_ = [(int(c), int(r)) for (c, r) in pix_points[:: max(1, len(pix_points) // 25)]]
    key_ = tuple(pts_)
    cache_ = getattr(img, "_az_cache", None)
    if cache_ is None:
        try:
            img._az_cache = cache_ = {}
        except Exception:
            cache_ = {}
    if key_ in cache_:
        if cache_[key_] is not None:
            log(f"Shadow direction (measured before): {cache_[key_]:.0f} deg")
        return cache_[key_]
    # service imagery is fetched over the network: ~120 m around each point (plenty of roofs) instead of 400 px
    hw_ = max(250, int(120 / img.pm)) if hasattr(img, "prefetch_point") else 400
    if hasattr(img, "prefetch_point"):
        for c, r in pts_:
            img.prefetch_point(c, r, hw_)
    for (c, r) in pts_:
        a, _, _ = img.read(c, r, hw_)
        if a is None:
            continue
        L = a.mean(0)
        S = (L < np.percentile(L, 10)).astype(np.float32)
        B = (L > np.percentile(L, 80)).astype(np.float32)
        S -= S.mean(); B -= B.mean()
        C = np.fft.irfft2(np.fft.rfft2(B).conj() * np.fft.rfft2(S), s=S.shape)
        C = np.roll(np.roll(C, R0, 0), R0, 1)[:2 * R0 + 1, :2 * R0 + 1]
        acc += C / (np.abs(C).max() + 1e-9)
        used += 1
    if used == 0:
        cache_[key_] = None
        return None
    best = None
    for az in np.arange(0, 360, 1.0):
        dx, dy = math.sin(az * D2R) / img.mx, -math.cos(az * D2R) / img.my
        n = math.hypot(dx, dy); dx, dy = dx / n, dy / n
        v = 0.0
        for rr in range(2, 16):
            for s in (1, -1):
                v += s * cv2.getRectSubPix(acc.astype(np.float32), (1, 1), (R0 + s * rr * dx, R0 + s * rr * dy))[0, 0]
        if best is None or v > best[0]:
            best = (v, az)
    log(f"Shadow direction detected from {used} image windows: {best[1]:.0f} deg")
    cache_[key_] = best[1]
    return best[1]


# ======================================================================= thin-shadow streak search
def find_streak(img, col, row, shaz, search_m, max_m, spread=25, step=2, dist_weight=2.0, collect=False, min_len=4.0, bridge_m=0.0,
                detach=False):
    """Longest thin dark streak along ~shaz starting within search_m of the point.
    bridge_m: join pieces of one shadow separated by up to bridge_m of other shadow (a minaret shadow crossing a building's
    shadow is invisible there) - only through dark pixels, never across bright ground.
    Returns dict(length_m, width_m, az, start=(col,row), end=(col,row)) or None."""
    half = int((search_m + max_m + 10) / img.pm)
    a, c0, r0 = img.read(col, row, half)
    if a is None:
        return [] if collect else None
    L = a.mean(0)
    best, allc = None, []
    for az in np.arange(shaz - spread, shaz + spread + 0.1, step):
        ang = math.degrees(math.atan2(-math.cos(az * D2R) / img.my, math.sin(az * D2R) / img.mx))
        M = cv2.getRotationMatrix2D((half, half), ang, 1.0)
        Lr = cv2.warpAffine(L, M, (2 * half, 2 * half), flags=cv2.INTER_LINEAR, borderValue=255)
        k = max(2, int(round(3.0 / img.pm)))
        contrast = np.minimum(np.roll(Lr, k, 0), np.roll(Lr, -k, 0)) - Lr
        dark = ((Lr < 95) & (contrast > 18)).astype(np.uint8)
        if bridge_m > 0:
            g_ = max(1, int(bridge_m / img.pm))
            closed = cv2.morphologyEx(dark, cv2.MORPH_CLOSE, np.ones((1, g_), np.uint8))
            dark = np.where((closed > 0) & (dark == 0) & ~(Lr < 95), 0, closed).astype(np.uint8)
        n, lab, st, _ = cv2.connectedComponentsWithStats(dark, connectivity=8)
        inv = cv2.invertAffineTransform(M)
        # cheap vectorised rejects from the bounding boxes (same tests as below) - thousands of specks per angle
        sx, sy, sw, sh, sa = (st[1:, j].astype(np.float64) for j in range(5))
        tall_v = (sh - 1) * img.pm > np.maximum(3.5, 0.15 * (sw - 1) * img.pm)
        okv = (sa >= 6) & ((sw - 1) * img.pm >= min_len)
        if not detach:
            okv &= ~tall_v
        ext_px = (12.0 / img.pm) * tall_v                 # a detached start can move back up to 12 m
        dxl = np.maximum(0.0, np.maximum((sx - ext_px) - half, half - (sx + sw)))
        dyl = np.maximum(0.0, np.maximum(sy - half, half - (sy + sh)))
        okv &= np.hypot(dxl, dyl) * img.pm <= search_m + 0.5
        for i in (np.nonzero(okv)[0] + 1):
            bx, by, bw, bh, area = st[i]
            tall = bool(tall_v[i - 1])
            ys, xs = np.nonzero(lab[by:by + bh, bx:bx + bw] == i)
            ys = ys + by; xs = xs + bx
            if len(xs) < 6:
                continue
            if tall:
                # detach: a minaret shadow touching another shadow (its base inside the building's shadow, or a crossing
                # line) forms one blob with it. Keep the strongest straight band along the shadow direction and its
                # longest unbroken stretch.
                hb = max(2, int(1.6 / img.pm))
                cnt = np.bincount(ys - by, minlength=bh).astype(np.float32)
                cnt = np.convolve(cnt, np.ones(2 * hb + 1), "same")
                yc = by + int(np.argmax(cnt))
                keep = np.abs(ys - yc) <= hb
                ys, xs = ys[keep], xs[keep]
                if len(xs) < 6:
                    continue
                cols = np.unique(xs)
                brk = np.nonzero(np.diff(cols) > 3)[0]
                segs = np.split(cols, brk + 1)
                seg = max(segs, key=len)
                keep = (xs >= seg[0]) & (xs <= seg[-1])
                ys, xs = ys[keep], xs[keep]
                if len(xs) < 6:
                    continue
                # the cut-off base part lies inside the other shadow: extend the start back through dark pixels (<= 12 m)
                yr = int(np.median(ys[xs <= xs.min() + 2])); xb = xs.min()
                ext = 0
                while ext < int(12.0 / img.pm) and xb - ext - 1 >= 0 and Lr[yr, xb - ext - 1] < 95:
                    ext += 1
                if ext:
                    xs = np.concatenate([xs, np.arange(xb - ext, xb)]); ys = np.concatenate([ys, np.full(ext, yr)])
            length = (xs.max() - xs.min()) * img.pm
            width = len(xs) / max(1, xs.max() - xs.min() + 1) * img.pm
            if length < min_len or width > 3.5 or length > max_m:
                continue
            if np.ptp(ys) * img.pm > max(3.5, 0.15 * length):
                continue
            x0 = xs.min(); y0 = int(np.median(ys[xs <= x0 + 2]))
            dist = math.hypot(x0 - half, y0 - half) * img.pm
            if dist > search_m:
                continue
            x1 = xs.max(); y1 = int(np.median(ys[xs >= x1 - 2]))
            p0 = inv @ np.array([x0, y0, 1.0]); p1 = inv @ np.array([x1, y1, 1.0])
            score = length - dist_weight * dist          # prefer the shadow that starts at the point
            cand = dict(score=score, length_m=length, width_m=width, az=float(az), start_dist_m=dist,
                        start=(c0 + p0[0], r0 + p0[1]), end=(c0 + p1[0], r0 + p1[1]),
                        contrast=float(contrast[ys, xs].mean()))
            if collect:
                allc.append(cand)
            elif best is None or score > best["score"]:
                best = cand
    return allc if collect else best


# ======================================================================= main batch
def run_batch(opt, log=print, progress=lambda f: None):
    img = open_image(opt["image"])
    pts = read_points(opt["points"])
    log(f"{len(pts)} points read; image {img.ds.width} x {img.ds.height} px, {img.mx:.2f} x {img.my:.2f} m per pixel")
    dn, de = opt.get("offset_n", 0.0) or 0.0, opt.get("offset_e", 0.0) or 0.0
    if dn or de:
        log(f"Reference offset: your data is {dn:+.1f} m north, {de:+.1f} m east of the image; inputs shifted onto the image, outputs shifted back")
    pix = []
    for p in pts:
        ila = p["lat"] - dn / 110700.0
        ilo = p["lon"] - de / (111320.0 * math.cos(p["lat"] * D2R))
        c, r = img.to_pixel(ila, ilo)
        p["col"], p["row"] = c, r
        p["inside"] = 0 <= c < img.ds.width and 0 <= r < img.ds.height
        if p["inside"]:
            pix.append((c, r))
    if not pix:
        raise ValueError("None of the points fall inside the image. Check that points and image cover the same area.")
    outside = sum(1 for p in pts if not p["inside"])
    if outside:
        log(f"{outside} points are outside the image and will be reported as such")
    meta = opt.get("_meta")
    if meta:
        _meta_defaults(opt, float(np.mean([p["lat"] for p in pts if p["inside"]])), float(np.mean([p["lon"] for p in pts if p["inside"]])), log)
        meta_verify_directions(meta, img, [(p["lat"], p["lon"], p["col"], p["row"]) for p in pts if p["inside"]], log)
        if "shadow_az" in (opt.get("_meta_auto") or ()):
            opt["shadow_az"] = None                         # measured in the image (or the strip's own direction per point)
    shaz = opt.get("shadow_az")
    if shaz is None:
        shaz = detect_shadow_azimuth(img, pix, log)
        if shaz is None:
            raise ValueError("Could not detect the shadow direction; enter it manually (degrees, object -> shadow tip).")
    # measure (with metadata footprints: the sun and shadow direction of each point's own strip)
    for i, p in enumerate(pts):
        progress(i / max(1, len(pts)))
        p["meta"] = meta.summary_at(p["lat"], p["lon"]) if meta and p["inside"] else None
        sh_p = p["meta"][1] if p["meta"] and p["meta"][1] is not None else shaz
        p["streak"] = find_streak(img, p["col"], p["row"], sh_p, opt["search_m"], opt["max_shadow_m"]) if p["inside"] else None
    opt["_calib"] = known_object_calibration(
        img, opt, lambda la_, lo_: ((meta.summary_at(la_, lo_) or (0, None))[1] if meta else None) or shaz, log)
    if opt["_calib"]:                     # the points are the objects: measure each shadow from its foot, in the calibrated direction
        cal_ = opt["_calib"]; n_cl = 0
        for p in pts:
            if not p["inside"]:
                continue
            az_l = _local_az(cal_, p["lat"], p["lon"])
            m = measure_anchored(img, p["col"], p["row"], az_l, opt["max_shadow_m"], spread=12)
            if m and m["score"] >= 15 and m["side"] <= 0.45:
                L_ = m["length_m"] / img.pm
                p["streak"] = dict(length_m=m["length_m"], az=m["az"], start=(p["col"], p["row"]), width_m=1.5, start_dist_m=0.0, anchored=True,
                                   end=(p["col"] + L_ * math.sin(m["az"] * D2R), p["row"] - L_ * math.cos(m["az"] * D2R)))
                n_cl += 1
            elif p["streak"] is not None:
                p["streak"]["start_dist_m"] = max(p["streak"].get("start_dist_m", 0.0), 0.61 * opt["search_m"])  # -> 'check'
        log(f"  {n_cl} of {sum(1 for p in pts if p['inside'])} points: clean shadow from the object's foot in the calibrated direction")
    if meta:
        from collections import Counter
        for src_, n_ in Counter(p["meta"][2] for p in pts if p.get("meta")).most_common():
            log(f"  {n_} points: {src_}")
        nout_ = sum(1 for p in pts if p["inside"] and not p.get("meta"))
        if nout_:
            log(f"  {nout_} points outside every footprint: provisional sun {opt['sun_elev']:.2f} deg")
    progress(1.0)
    # sun elevation
    known = [p for p in pts if p.get("known_height") and p["streak"]]
    el, el_src = None, ""
    if len(known) >= 2 and opt.get("use_known", True):
        ratios = [p["known_height"] / p["streak"]["length_m"] for p in known]
        el = math.degrees(math.atan(float(np.median(ratios))))
        spread = [math.degrees(math.atan(x)) for x in ratios]
        el_src = f"calibrated from {len(known)} known heights (spread {min(spread):.1f}-{max(spread):.1f} deg)"
    elif opt.get("sun_elev") is not None:
        el = float(opt["sun_elev"]); el_src = opt.get("_meta_src") or "entered by user (metadata)"
    elif opt.get("date") is not None:
        lat_c = float(np.mean([p["lat"] for p in pts if p["inside"]])); lon_c = float(np.mean([p["lon"] for p in pts if p["inside"]]))
        el, tloc = elevation_from_date(opt["date"], opt.get("tz", 3.0), lat_c, lon_c, shaz, opt.get("time"))
        if el is None:
            raise ValueError("On that date the sun never stands opposite the measured shadow direction. Check the date.")
        el_src = f"from date {opt['date']} and shadow direction (sun at {tloc} local)"
    else:
        raise ValueError("Give the sun elevation, the image date, or known heights for at least 2 points.")
    log(f"Sun elevation used: {el:.2f} deg  ({el_src})")
    tan = math.tan(el * D2R)
    rows = []
    el_all, src_all = el, el_src
    for p in pts:
        s = p["streak"]
        el, el_src = (p["meta"][0], p["meta"][2]) if p.get("meta") and not el_src_known(el_src) else (el_all, src_all)
        tan = math.tan(el * D2R)
        r = dict(name=p["name"], input_lat=round(p["lat"], 7), input_lon=round(p["lon"], 7), known_height_m=p.get("known_height"))
        if not p["inside"]:
            r.update(status="outside image")
        elif not s:
            r.update(status="no thin shadow found near this point")
        else:
            h = s["length_m"] * tan
            lo_ = max(0.0, (s["length_m"] - 1) * math.tan((el - 2) * D2R)); hi_ = (s["length_m"] + 1) * math.tan((el + 2) * D2R)
            bl, bo = img.to_latlon(*s["start"]); tl, to = img.to_latlon(*s["end"])
            bl += dn / 110700; bo += de / (111320 * math.cos(bl * D2R)); tl += dn / 110700; to += de / (111320 * math.cos(tl * D2R))
            r.update(status="ok" if (opt.get("min_height") is None or h > opt["min_height"]) else "below minimum height",
                     height_m=round(h, 1), height_low_m=round(lo_, 1), height_high_m=round(hi_, 1), height_ft=round(h * FT, 1),
                     shadow_m=round(s["length_m"], 2), shadow_az=round(s["az"], 1), sun_elev=round(el, 2),
                     lat=round(bl, 7), lon=round(bo, 7), dms=f"{dms(bo, 'E', 'W')} {dms(bl, 'N', 'S')}",
                     tip_lat=round(tl, 7), tip_lon=round(to, 7), width_m=round(s["width_m"], 2))
            if p.get("known_height"):
                r["error_vs_known_m"] = round(h - p["known_height"], 1)
        r["sun_source"] = el_src
        rows.append((r, p))
    # plausibility: a streak far longer than the rest is usually a kerb, wall or road edge
    hs = [r["height_m"] for r, _ in rows if r.get("height_m") is not None]
    if len(hs) >= 3:
        med = float(np.median(hs))
        for r, p in rows:
            h = r.get("height_m")
            if h is not None and (h > 2 * med or h > 60) and r["status"] == "ok" and not (p["streak"] or {}).get("anchored"):
                r["status"] = "check: unusually long shadow - verify on review sheet"
            elif h is not None and p["streak"]["start_dist_m"] > 0.6 * opt["search_m"] and r["status"] == "ok":
                r["status"] = "check: shadow starts far from the point - verify on review sheet"
    el, el_src = el_all, src_all
    if opt.get("second"):
        second_view_check(rows, img, opt, el, log=log, progress=progress)
    write_outputs(rows, img, opt, shaz, el, el_src, log)
    return [r for r, _ in rows]


def el_src_known(src):
    return str(src).startswith("calibrated from")


def dms(v, pos, neg):
    h = pos if v >= 0 else neg
    v = abs(v); d = int(v); m = int((v - d) * 60); s = (v - d - m / 60) * 3600
    if s >= 59.995:
        s = 0; m += 1
    return f"{d}°{m:02d}'{s:05.2f}\"{h}"


PRJ = ('GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],'
       'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]]')


# ======================================================================= correction with reference heights
# Heights from shadows carry two systematic errors that a few objects of known height reveal:
#   - the sun elevation (image date / time not exact, or a re-served mosaic): every height off by the same FACTOR
#   - the measured shadow too long / short (shadow edge blur, base merged with a wall shadow): every height off by about
#     the same number of METRES (at a 68 deg sun, 1 m of shadow = 2.5 m of height)
# The correction fits both from reference heights (eTOD / survey obstacles, or your own corrected values) and applies
# it to every result. Leave-one-out error tells how good it is.
_REF_EXPLICIT = ("actualh", "actualhm", "actualheight", "actualheightm", "actual", "refh", "refhm", "refheight", "refheightm", "referenceh",
                 "referenceheight", "referenceheightm", "refhgt", "trueh", "truehm", "trueheight", "trueheightm", "correcth", "correcthm",
                 "correctheight", "correctheightm", "correct", "knownh", "knownhm", "knownheight", "knownheightm", "knownheig", "realh",
                 "realheight", "realheightm", "surveyh", "surveyheight", "etodh", "etodheight", "checkh", "qch", "qcheight")
_REF_GENERIC = ("agl", "aglm", "heightagl", "hgtagl", "aglheight", "aglhgt", "obsheight", "obsthgt", "obshgt", "obstheight", "obstacleheight",
                "obstaclehe", "heightm", "height", "hgt", "hgtm")


def _nk(k):
    return re.sub(r"[^a-z0-9]", "", str(k).lower())


def _fnum(v):
    try:
        f = float(str(v).strip().replace(",", "."))
        return f if math.isfinite(f) else None
    except Exception:
        return None


def _ref_column(fields, own_result):
    nk = {_nk(f): f for f in fields}
    for c in _REF_EXPLICIT + (() if own_result else _REF_GENERIC):
        if c in nk:
            return nk[c]
    return None


def _shp_lonlat(path, shape):
    pts = shape.points
    if not pts:
        return None
    x = sum(p[0] for p in pts) / len(pts); y = sum(p[1] for p in pts) / len(pts)
    prj = os.path.splitext(path)[0] + ".prj"
    if os.path.exists(prj) and "PROJCS" in open(prj, errors="replace").read().upper():
        if not hasattr(_shp_lonlat, "_crs") or _shp_lonlat._crs[0] != prj:
            _shp_lonlat._crs = (prj, rasterio.crs.CRS.from_wkt(open(prj, errors="replace").read()))
        xs, ys = warp_transform(_shp_lonlat._crs[1], "EPSG:4326", [x], [y])
        x, y = xs[0], ys[0]
    return y, x


def read_table_any(path):
    """CSV / TXT / shapefile -> (list of dict with lower-case keys and _lat/_lon, field names)."""
    ext = os.path.splitext(path)[1].lower()
    if ext == ".shp":
        r = shapefile.Reader(path)
        try:
            fl = [f[0] for f in r.fields[1:]]
            out = []
            for sr in r.iterShapeRecords():
                d = {k.lower(): v for k, v in zip(fl, sr.record)}
                ll = _shp_lonlat(path, sr.shape)
                if ll:
                    d["_lat"], d["_lon"] = ll
                out.append(d)
        finally:
            r.close()
        return out, [f.lower() for f in fl]
    if ext not in (".csv", ".txt"):
        raise ValueError("Use a CSV or a shapefile (in ArcGIS Pro: Export Features / Export Table).")
    rows, fields = _read_table(path)
    nk = {_nk(f): f for f in fields}
    cla = next((nk[c] for c in ("lat", "latitude", "y", "pointy", "ycoord", "lat_dd") if c in nk), None)
    clo = next((nk[c] for c in ("lon", "long", "longitude", "x", "pointx", "xcoord", "lon_dd") if c in nk), None)
    cc = next((nk[c] for c in ("dms", "coord", "coordinates", "location") if c in nk), None)
    for d in rows:
        ll = None
        if cla and clo and _fnum(d.get(cla)) is not None and _fnum(d.get(clo)) is not None:
            ll = (_fnum(d[cla]), _fnum(d[clo]))
        elif cc and d.get(cc):
            ll = parse_coord_text(d[cc])
        if ll and not (abs(ll[0]) < 1e-9 and abs(ll[1]) < 1e-9):
            d["_lat"], d["_lon"] = ll
    return rows, fields


def read_reference_heights(path, log=print):
    """Objects with correct heights: list of dict(name, lat, lon, h)."""
    rows, fields = read_table_any(path)
    own = "shadow_m" in fields or "shadow_m" in [f.lower() for f in fields]
    col = _ref_column(fields, own)
    if not col:
        raise ValueError(f"{os.path.basename(path)}: no height column found. Name it ACTUAL_H (or REF_H / HEIGHT_M / AGL) - "
                         + ("in a result of this program the field must be ACTUAL_H, REF_H or CORRECT_H (HEIGHT_M is the measured one)." if own else ""))
    out = []
    for i, d in enumerate(rows, 1):
        h = _fnum(d.get(col))
        if h is None or h <= 0 or "_lat" not in d:
            continue
        nm = next((str(d[k]) for k in ("name", "id", "obst_id", "objectid", "fid", "serialnumb") if d.get(k) not in (None, "")), f"R{i}")
        out.append(dict(name=nm, lat=d["_lat"], lon=d["_lon"], h=h))
    log(f"Reference heights: {len(out)} objects from {os.path.basename(path)} (column '{col}')")
    return out


def _m_between(la1, lo1, la2, lo2):
    return math.hypot((la1 - la2) * 110700.0, (lo1 - lo2) * 111320.0 * math.cos(la1 * D2R))


def _cal_ok(r):
    return all(_fnum(r.get(k)) is not None for k in ("shadow_m", "sun_elev", "height_m", "lat", "lon")) and 1 < _fnum(r["sun_elev"]) < 89.5


def match_references(rows, refs, max_dist=25.0):
    """Each reference -> the nearest result (shadow base or tip) within max_dist m; every result used once."""
    cand = [r for r, _ in rows if _cal_ok(r)]
    pairs, used = [], set()
    order = []
    for q in refs:
        best = None
        for r in cand:
            d_ = _m_between(q["lat"], q["lon"], _fnum(r["lat"]), _fnum(r["lon"]))
            if _fnum(r.get("tip_lat")) is not None and _fnum(r.get("tip_lon")) is not None:
                d_ = min(d_, _m_between(q["lat"], q["lon"], _fnum(r["tip_lat"]), _fnum(r["tip_lon"])) + 3.0)
            st_ = str(r.get("status", ""))
            d_ += 8.0 if st_.startswith("unlikely") else 0.0         # prefer the reported candidate at the same place
            if d_ <= max_dist + (8.0 if st_.startswith("unlikely") else 0.0) and (best is None or d_ < best[0]):
                best = (d_, r)
        if best:
            order.append((best[0], q, best[1]))
    for d_, q, r in sorted(order, key=lambda t: t[0]):
        if id(r) in used:
            continue
        used.add(id(r)); pairs.append((r, q, d_))
    return pairs


def fit_correction(pairs):
    """pairs: (shadow s, tan(sun) t, reference R). Returns dict(k, b, model, rmse_fit, rmse_loo, keep) - corrected height
    = k * t * (s - b)."""
    s = np.array([p[0] for p in pairs], float); t = np.array([p[1] for p in pairs], float); R = np.array([p[2] for p in pairs], float)
    n = len(s)

    def fit(idx, model):
        si, ti, Ri = s[idx], t[idx], R[idx]
        if model == "sun":
            k = float((Ri * ti * si).sum() / max(1e-9, ((ti * si) ** 2).sum())); b = 0.0
        elif model == "shadow":
            k = 1.0; b = float((ti * (ti * si - Ri)).sum() / max(1e-9, (ti ** 2).sum()))
        else:
            A = np.c_[ti * si, ti]
            (a_, c_), *_ = np.linalg.lstsq(A, Ri, rcond=None)
            if a_ <= 0:
                return None
            k, b = float(a_), float(-c_ / a_)
        if not (0.5 <= k <= 1.7 and -6.0 <= b <= 8.0):
            return None
        return k, b

    def pred(kb, idx):
        return kb[0] * t[idx] * np.maximum(0.0, s[idx] - kb[1])

    def loo(model):
        if n < (4 if model == "both" else 2):
            return None
        e = []
        for i in range(n):
            idx = np.array([j for j in range(n) if j != i])
            kb = fit(idx, model)
            if kb is None:
                return None
            e.append(float(pred(kb, np.array([i]))[0] - R[i]))
        return float(np.sqrt(np.mean(np.square(e))))

    keep = np.arange(n)
    res = {}
    for model in ("sun", "shadow", "both"):
        if n < (4 if model == "both" else 1):
            continue
        kb = fit(keep, model)
        if kb is None:
            continue
        res[model] = dict(k=kb[0], b=kb[1], loo=loo(model), fit=float(np.sqrt(np.mean((pred(kb, keep) - R) ** 2))))
    if not res:
        return None
    if n == 1:
        model = "sun"
    else:
        one = [m for m in ("sun", "shadow") if m in res and res[m]["loo"] is not None]
        model = min(one, key=lambda m: res[m]["loo"]) if one else next(iter(res))
        if "both" in res and res["both"]["loo"] is not None and res["both"]["loo"] < 0.85 * (res[model]["loo"] or 1e9):
            model = "both"
    out = dict(res[model]); out["model"] = model; out["n"] = n
    out["before"] = float(np.sqrt(np.mean((t * s - R) ** 2)))
    out["all"] = res
    return out


def apply_reference_heights(rows, opt, log=print, refs=None, pairs=None):
    """Correct the heights of rows [(r, p)] with reference heights (opt['ref_heights'] file, or refs / pairs given).
    Returns the fit or None. Rows are changed in place (once)."""
    st = opt.setdefault("_ref_state", {})              # shared by the copies of opt made in one run (structures + minarets)
    todo = [(r, p) for r, p in rows if not r.get("_cal")]
    if not todo:
        return st.get("fit")
    if pairs is None:
        if refs is None:
            if not opt.get("ref_heights"):
                return None
            refs = st.get("refs")
            if refs is None:
                refs = st["refs"] = read_reference_heights(opt["ref_heights"], log)
        pairs = match_references(todo, refs, opt.get("ref_dist", 25.0))
    good, bad = [], []
    for r, q, d_ in pairs:
        h = _fnum(r["height_m"])
        (good if 0.4 <= q["h"] / max(0.1, h) <= 2.5 else bad).append((r, q, d_))
    for r, q, d_ in bad:
        log(f"  reference {q['name']} ({q['h']:.1f} m) next to {r.get('name')} ({_fnum(r['height_m']):.1f} m): too different - "
            "probably another object's shadow, not used")
    fit = None
    if good:
        fit = fit_correction([(_fnum(r["shadow_m"]), math.tan(_fnum(r["sun_elev"]) * D2R), q["h"]) for r, q, _ in good])
        if fit and fit["n"] >= 5:                       # one wrong match must not bend the correction: drop clear outliers, refit
            res_ = [abs(fit["k"] * math.tan(_fnum(r["sun_elev"]) * D2R) * max(0.0, _fnum(r["shadow_m"]) - fit["b"]) - q["h"]) for r, q, _ in good]
            lim = max(4.0, 3.0 * 1.4826 * float(np.median(res_)))
            out_ = [g for g, e in zip(good, res_) if e > lim]
            if out_ and len(good) - len(out_) >= 4:
                for r, q, _ in out_:
                    log(f"  reference {q['name']} ({q['h']:.1f} m) vs {r.get('name')} ({_fnum(r['height_m']):.1f} m): far off the others - not used")
                good = [g for g, e in zip(good, res_) if e <= lim]
                fit = fit_correction([(_fnum(r["shadow_m"]), math.tan(_fnum(r["sun_elev"]) * D2R), q["h"]) for r, q, _ in good])
    if fit is None and st.get("fit"):
        fit = st["fit"]
        log(f"  no reference object among these results - using the correction found before on this image")
    if fit is None:
        if opt.get("ref_heights") or refs is not None or pairs:
            log(f"Reference heights: none of the {len(refs or pairs or [])} reference objects lies within {opt.get('ref_dist', 25.0):.0f} m of a "
                "result here - heights NOT corrected.")
        return None
    st["fit"] = fit
    k, b = fit["k"], fit["b"]
    before = {id(r): _fnum(r["height_m"]) for r, _, _ in good}
    for r, p in todo:
        r["_cal"] = True
        if not _cal_ok(r):
            continue
        s0, el0 = _fnum(r["shadow_m"]), _fnum(r["sun_elev"])
        s1 = max(0.0, s0 - b); el1 = math.degrees(math.atan(k * math.tan(el0 * D2R)))
        h = s1 * math.tan(el1 * D2R)
        r.update(height_m=round(h, 1), height_ft=round(h * FT, 1), shadow_m=round(s1, 2), sun_elev=round(el1, 2),
                 height_low_m=round(max(0.0, (s1 - 1) * math.tan((el1 - 1) * D2R)), 1), height_high_m=round((s1 + 1) * math.tan((el1 + 1) * D2R), 1))
        note = f"corrected with {fit['n']} reference heights"
        r["sun_source"] = (str(r.get("sun_source") or "") + "; " if r.get("sun_source") else "") + note
    for r, q, d_ in good:
        r["known_height_m"] = round(q["h"], 1); r["error_vs_known_m"] = round(_fnum(r["height_m"]) - q["h"], 1)
    what = {"sun": f"sun elevation was off: every height x {k:.3f}",
            "shadow": f"shadows measured {b:+.1f} m too long: shadow length {-b:+.1f} m",
            "both": f"sun factor x {k:.3f} and shadow length {-b:+.1f} m"}[fit["model"]]
    log(f"STEP Heights corrected with {fit['n']} reference heights - {what}")
    log(f"  error against the references: before {fit['before']:.1f} m RMS -> after {fit['fit']:.1f} m"
        + (f" (checked by leaving each reference out in turn: {fit['loo']:.1f} m)" if fit.get("loo") is not None else
           "  - only 1 reference: add 3 or more for a reliable correction"))
    for r, q, d_ in sorted(good, key=lambda g: str(g[0].get("name"))):
        log(f"    {str(r.get('name')):<12} measured {before[id(r)]:6.1f} m   reference {q['h']:6.1f} m   corrected {_fnum(r['height_m']):6.1f} m   ({d_:.0f} m apart)")
    if fit["model"] != "sun" and fit["n"] >= 2 and b > 0.3:
        log("  The shadows of thin objects are measured too long here (the base merges with a wall / roof shadow, or the edge is soft).")
    elif fit["model"] != "sun" and fit["n"] >= 2 and b < -0.3:
        log("  The shadows are measured too short here (soft shadow end, or the base partly hidden).")
    try:
        base = os.path.join(opt["out_dir"], opt.get("out_name", "shadow_heights"))
        os.makedirs(opt["out_dir"], exist_ok=True)
        with open(base + "_reference_check.csv", "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f); w.writerow(["result", "reference", "reference_m", "measured_m", "corrected_m", "error_after_m", "apart_m"])
            for r, q, d_ in good:
                w.writerow([r.get("name"), q["name"], q["h"], before[id(r)], r["height_m"], r["error_vs_known_m"], round(d_, 1)])
    except Exception:
        pass
    return fit


# ======================================================================= light versions: nDSM and metadata footprints
# The nDSM in a file geodatabase (float32, often several GB) and the strip shapefiles are made into light files:
#   <name>_light.tif        nDSM as 16-bit decimetres (0.1 m steps, lossless for heights), DEFLATE, tiled, with overviews
#                           - about 4-8x smaller, opens fast in ArcGIS Pro and in this program
#   <name>_peaks.geojson    tall, slender objects found in the nDSM (local highest points with a small footprint:
#                           minarets, pylons, towers, masts, water tanks) - a few hundred KB for a whole city
#   <name>_light.geojson    footprints in WGS 84 with only the sun / satellite / date fields, outlines simplified
# A raster inside a .gdb is read through ArcGIS Pro's Python (arcpy, Copy Raster) - the open-source reader in this
# program does not read geodatabase rasters.
import json as _json_l
import subprocess as _sp

_META_STD = (("el", "SUN_ELEV"), ("sun_az", "SUN_AZ"), ("sat_az", "SAT_AZ"), ("sat_el", "SAT_ELEV"), ("off_nadir", "OFF_NADIR"),
             ("incidence", "INCIDENCE"), ("date", "ACQ_DATE"), ("id", "CAT_ID"), ("sensor", "SENSOR"))


def gdb_raster_parts(path):
    """'F:\\x\\a.gdb\\raster' -> ('F:\\x\\a.gdb', 'raster'); None if the path is not inside a geodatabase."""
    m = re.match(r"^(.*?\.gdb)[\\/]+([^\\/]+)[\\/]*$", str(path or "").strip().strip('"'), re.I)
    return (m.group(1), m.group(2)) if m else None


def arcgis_python():
    """ArcGIS Pro's Python (propy.bat or the arcgispro-py3 python.exe), or None."""
    dirs = []
    if os.name == "nt":
        try:
            import winreg
            for hive in (winreg.HKEY_LOCAL_MACHINE, winreg.HKEY_CURRENT_USER):
                try:
                    with winreg.OpenKey(hive, r"SOFTWARE\ESRI\ArcGISPro") as k:
                        dirs.append(winreg.QueryValueEx(k, "InstallDir")[0])
                except OSError:
                    pass
        except Exception:
            pass
        dirs += [r"C:\Program Files\ArcGIS\Pro", os.path.expandvars(r"%LOCALAPPDATA%\Programs\ArcGIS\Pro")]
    for d in dirs:
        for rel in (r"bin\Python\Scripts\propy.bat", r"bin\Python\envs\arcgispro-py3\python.exe"):
            p = os.path.join(d, rel)
            if os.path.exists(p):
                return p
    return None


_ARCPY_EXPORT = r'''
import sys, arcpy
arcpy.env.overwriteOutput = True
arcpy.env.compression = "LZ77"
arcpy.env.pyramid = "NONE"
arcpy.env.rasterStatistics = "NONE"
src, dst = sys.argv[1], sys.argv[2]
d = arcpy.Describe(src)
if d.dataType in ("FeatureClass", "ShapeFile"):
    dst = dst[:-4] + ".shp"
    print("arcpy: %s  feature class, %s, %s" % (d.name, d.shapeType, d.spatialReference.name), flush=True)
    arcpy.management.CopyFeatures(src, dst)
else:
    print("arcpy: %s  %d x %d  cell %s  %s" % (d.name, d.width, d.height, d.meanCellWidth, d.spatialReference.name), flush=True)
    arcpy.management.CopyRaster(src, dst, format="TIFF")
print("arcpy: copied -> " + dst, flush=True)
'''


def export_gdb_raster(path, out_tif, log=print, stop=lambda: False):
    py = arcgis_python()
    if not py:
        raise ValueError("The nDSM is inside a file geodatabase and ArcGIS Pro was not found on this computer. In ArcGIS Pro export it "
                         "once (Copy Raster to .tif, or Export Features to .shp) and choose that file here.")
    script = out_tif + ".arcpy_export.py"
    with open(script, "w") as f:
        f.write(_ARCPY_EXPORT)
    cmd = (["cmd", "/c", py] if py.lower().endswith(".bat") else [py]) + [script, path, out_tif]
    log(f"  reading the geodatabase raster with ArcGIS Pro ({os.path.basename(py)}) - can take a few minutes for a large nDSM")
    try:
        pr = _sp.Popen(cmd, stdout=_sp.PIPE, stderr=_sp.STDOUT, text=True, errors="replace",
                       creationflags=getattr(_sp, "CREATE_NO_WINDOW", 0))
        tail = []
        for line in pr.stdout:
            line = line.rstrip()
            if line:
                tail = (tail + [line])[-12:]
                if line.startswith("arcpy:"):
                    log("  " + line[6:].strip())
            if stop():
                pr.kill(); raise ValueError("Stopped by user.")
        pr.wait()
    finally:
        try:
            os.remove(script)
        except OSError:
            pass
    shp = out_tif[:-4] + ".shp"
    if pr.returncode == 0 and os.path.exists(shp):
        return shp
    if pr.returncode != 0 or not os.path.exists(out_tif):
        raise ValueError("ArcGIS Pro could not copy the data:\n" + "\n".join(tail))
    return out_tif


def _pixel_m(ds):
    if ds.crs is not None and ds.crs.is_geographic:
        lat = (ds.bounds.top + ds.bounds.bottom) / 2
        return abs(ds.transform.a) * 111320.0 * math.cos(lat * D2R), abs(ds.transform.e) * 110700.0
    f = 1.0
    try:
        f = ds.crs.linear_units_factor[1]
    except Exception:
        pass
    return abs(ds.transform.a) * f, abs(ds.transform.e) * f


def make_light_ndsm(path, out_dir=None, min_h=8.0, log=print, progress=lambda f: None, stop=lambda: False, slender=1.4):
    """nDSM (raster file or raster inside a .gdb) -> <name>_light.tif + <name>_peaks.geojson. Returns (tif, geojson, n_peaks).
    Objects with an nDSM height (points / polygons: shapefile, CSV, feature class in a .gdb) -> <name>_light.geojson."""
    path, vfield = _split_field(str(path).strip().strip('"'))
    g = gdb_raster_parts(path)
    name = g[1] if g else os.path.splitext(os.path.basename(path))[0]
    out_dir = out_dir or (os.path.dirname(g[0]) if g else os.path.dirname(os.path.abspath(path)))
    os.makedirs(out_dir, exist_ok=True)
    light, peaks_p = os.path.join(out_dir, name + "_light.tif"), os.path.join(out_dir, name + "_peaks.geojson")
    log(f"STEP Light nDSM from {path}")
    tmp = None
    src_path = path
    if g:
        try:
            rasterio.open(path).close()
        except Exception:
            tmp = os.path.join(out_dir, name + "_arcgis_export_tmp.tif")
            src_path = export_gdb_raster(path, tmp, log, stop)
    try:
        if is_ndsm_vector(src_path):                     # objects with an nDSM height (VO points / polygons)
            arr, col = read_ndsm_vector(src_path, log, field=vfield)
            lp = os.path.join(out_dir, name + "_light.geojson")
            feats = [{"type": "Feature", "geometry": {"type": "Point", "coordinates": [round(lo, 7), round(la, 7)]},
                      "properties": {"id": i + 1, "height_m": round(float(h), 2), "footprint_m2": int(round(a_))}}
                     for i, (la, lo, h, a_) in enumerate(arr)]
            with open(lp, "w", encoding="utf-8") as f:
                _json_l.dump({"type": "FeatureCollection", "name": name + "_light",
                              "description": f"nDSM heights from {os.path.basename(path)} (field {col}); polygons as their centre with footprint_m2",
                              "features": feats}, f, separators=(",", ":"))
            stem_ = os.path.splitext(src_path)[0]
            sz_in = sum(os.path.getsize(stem_ + e) for e in (".shp", ".dbf", ".shx", ".prj") if os.path.exists(stem_ + e)) if src_path.lower().endswith(".shp") \
                else os.path.getsize(src_path)
            log(f"  {os.path.basename(lp)}: {len(feats)} objects, {os.path.getsize(lp) / 1e3:.0f} KB (from {sz_in / 1e3:.0f} KB)")
            progress(1.0)
            return lp, None, len(feats)
        with rasterio.open(src_path) as ds:
            if ds.crs is None:
                raise ValueError("The nDSM has no coordinate system.")
            pmx, pmy = _pixel_m(ds); pm = (pmx + pmy) / 2
            sc = (ds.scales or [1.0])[0] or 1.0; of = (ds.offsets or [0.0])[0] or 0.0
            nod = ds.nodata
            W, H = ds.width, ds.height
            log(f"  {W} x {H} cells of {pm:.2f} m, {ds.dtypes[0]}, {ds.crs.to_string()[:40]}")
            prof = dict(driver="GTiff", width=W, height=H, count=1, dtype="int16", nodata=-32768, crs=ds.crs, transform=ds.transform,
                        tiled=True, blockxsize=512, blockysize=512, compress="deflate", predictor=2, zlevel=6, BIGTIFF="IF_SAFER")
            kpk = 2 * int(math.ceil(3.5 / pm)) + 1                     # one peak per ~7 m
            R = int(math.ceil(25.0 / pm))                               # footprint disc 25 m
            disc = np.zeros((2 * R + 1, 2 * R + 1), bool)
            ov = R + kpk
            T = 2048
            peaks = []
            tiles = [(r0, c0) for r0 in range(0, H, T) for c0 in range(0, W, T)]
            with rasterio.open(light, "w", **prof) as dst:
                dst.scales = (0.1,); dst.offsets = (0.0,)
                dst.update_tags(1, UNITS="metres", NOTE="height above ground in decimetres (x 0.1 m)")
                for ti, (r0, c0) in enumerate(tiles):
                    if stop():
                        raise ValueError("Stopped by user.")
                    progress(0.9 * ti / len(tiles))
                    h_, w_ = min(T, H - r0), min(T, W - c0)
                    win = Window(c0 - ov, r0 - ov, w_ + 2 * ov, h_ + 2 * ov)
                    a = ds.read(1, window=win, boundless=True, fill_value=nod if nod is not None else 0).astype(np.float32)
                    valid = np.isfinite(a)
                    if nod is not None:
                        valid &= a != np.float32(nod)
                    a = np.where(valid, a * sc + of, 0.0).astype(np.float32)
                    valid &= (a > -500) & (a < 3000)
                    a[~valid] = 0.0
                    inner = (slice(ov, ov + h_), slice(ov, ov + w_))
                    q = np.clip(np.round(a[inner] * 10.0), -32767, 32767).astype(np.int16)
                    q[~valid[inner]] = -32768
                    dst.write(q, 1, window=Window(c0, r0, w_, h_))
                    if not (a[inner] >= min_h).any():
                        continue
                    dil = cv2.dilate(a, np.ones((kpk, kpk), np.uint8))
                    cand = (a >= min_h) & (a >= dil - 1e-3) & valid
                    cand[:ov, :] = False; cand[ov + h_:, :] = False; cand[:, :ov] = False; cand[:, ov + w_:] = False
                    cy_, cx_ = np.nonzero(cand)
                    claimed = np.zeros(a.shape, bool)
                    for k in np.argsort(-a[cy_, cx_]):           # highest first; one peak per object
                        cy, cx = int(cy_[k]), int(cx_[k])
                        if claimed[cy, cx]:
                            continue
                        h = float(a[cy, cx])
                        sub = a[cy - R:cy + R + 1, cx - R:cx + R + 1]
                        if sub.shape != disc.shape:
                            continue
                        hi = (sub >= 0.7 * h).astype(np.uint8)
                        _, lab = cv2.connectedComponents(hi, connectivity=8)
                        comp = lab == lab[R, R]
                        claimed[cy - R:cy + R + 1, cx - R:cx + R + 1] |= comp
                        if comp[0, :].any() or comp[-1, :].any() or comp[:, 0].any() or comp[:, -1].any():
                            continue                                # larger than 50 m: a building block
                        area = float(comp.sum()) * pmx * pmy
                        if h / math.sqrt(max(area, pmx * pmy)) < slender:
                            continue                                # low and wide: a roof, not a slender object
                        ys_, xs_ = np.nonzero(comp)                 # object centre (a tank's flat top: its middle)
                        peaks.append((r0 + cy - ov + int(round(ys_.mean())) - R, c0 + cx - ov + int(round(xs_.mean())) - R, h, area))
                log("  building overviews")
                dst.build_overviews([f for f in (2, 4, 8, 16, 32, 64) if max(W, H) / f >= 256] or [2], rasterio.enums.Resampling.nearest)
                dst.update_tags(ns="rio_overview", resampling="nearest")
            # peaks: merge the halves of a plateau cut by a tile edge, then to WGS 84
            peaks.sort(key=lambda p: -p[2])
            kept, grid = [], {}
            cell = max(1, int(round(4.0 / pm)))
            for r, c, h, fm in peaks:
                gk = (r // cell, c // cell)
                if any(abs(r - kr) * pmy < 4.0 and abs(c - kc) * pmx < 4.0 for dr in (-1, 0, 1) for dc in (-1, 0, 1)
                       for kr, kc in grid.get((gk[0] + dr, gk[1] + dc), [])):
                    continue
                grid.setdefault(gk, []).append((r, c)); kept.append((r, c, h, fm))
            feats = []
            for i in range(0, len(kept), 20000):
                part = kept[i:i + 20000]
                xs, ys = rasterio.transform.xy(ds.transform, [p[0] for p in part], [p[1] for p in part])
                lons, lats = warp_transform(ds.crs, "EPSG:4326", list(np.atleast_1d(xs)), list(np.atleast_1d(ys)))
                for (r, c, h, fm), lo, la in zip(part, lons, lats):
                    feats.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [round(lo, 7), round(la, 7)]},
                                  "properties": {"id": len(feats) + 1, "height_m": round(h, 1), "footprint_m2": int(round(fm))}})
        with open(peaks_p, "w", encoding="utf-8") as f:
            _json_l.dump({"type": "FeatureCollection", "name": name + "_peaks",
                          "description": f"slender objects >= {min_h:g} m from the nDSM: highest cell, footprint = area above 70% of its height, "
                                         f"height >= {slender:g} x footprint width",
                          "features": feats}, f, separators=(",", ":"))
        progress(1.0)
        try:
            sz_in = os.path.getsize(src_path) if os.path.isfile(src_path) else None
        except OSError:
            sz_in = None
        log(f"  {os.path.basename(light)}: {os.path.getsize(light) / 1e6:.1f} MB" + (f" (from {sz_in / 1e6:.1f} MB)" if sz_in else ""))
        log(f"  {os.path.basename(peaks_p)}: {len(feats)} slender objects >= {min_h:g} m, {os.path.getsize(peaks_p) / 1e3:.0f} KB")
        return light, peaks_p, len(feats)
    finally:
        if tmp:
            import glob as _glob
            for f_ in _glob.glob(os.path.splitext(tmp)[0] + ".*"):
                try:
                    os.remove(f_)
                except OSError:
                    pass


def _dp(pts, tol):
    """Douglas-Peucker simplification of a ring of (x, y) with tolerance tol (same units)."""
    a = np.asarray(pts, float)
    if len(a) <= 4:
        return a
    x0, y0 = a[:, 0].min(), a[:, 1].min()
    c = cv2.approxPolyDP(((a - (x0, y0)) / tol).astype(np.float32).reshape(-1, 1, 2), 1.0, True).reshape(-1, 2).astype(float) * tol + (x0, y0)
    return c if len(c) >= 3 else a


def read_footprints(path):
    """Polygons with attributes from a shapefile (any CRS) or GeoJSON: list of (props dict, rings [(xs, ys)] in lon/lat)."""
    ext = os.path.splitext(path)[1].lower()
    out = []
    if ext in (".geojson", ".json"):
        with open(path, encoding="utf-8-sig") as f:
            gj = _json_l.load(f)
        for ft in gj.get("features", []):
            geom = ft.get("geometry") or {}
            polys = [geom.get("coordinates")] if geom.get("type") == "Polygon" else (geom.get("coordinates") or []) if geom.get("type") == "MultiPolygon" else []
            rings = [(np.array([p[0] for p in ring], float), np.array([p[1] for p in ring], float)) for poly in polys for ring in (poly or []) if len(ring) >= 3]
            if rings:
                out.append((dict(ft.get("properties") or {}), rings))
        return out
    r = shapefile.Reader(path)
    try:
        fields = [f[0] for f in r.fields[1:]]
        prj = os.path.splitext(path)[0] + ".prj"
        crs = None
        if os.path.exists(prj):
            wkt = open(prj, errors="replace").read()
            if "PROJCS" in wkt.upper():
                crs = rasterio.crs.CRS.from_wkt(wkt)
        for sr in r.iterShapeRecords():
            pts = sr.shape.points
            if len(pts) < 3:
                continue
            xs = np.array([p[0] for p in pts], float); ys = np.array([p[1] for p in pts], float)
            if crs is not None:
                xs, ys = map(np.array, warp_transform(crs, "EPSG:4326", list(xs), list(ys)))
            parts = list(sr.shape.parts) + [len(pts)]
            out.append((dict(zip(fields, sr.record)), [(xs[parts[i]:parts[i + 1]], ys[parts[i]:parts[i + 1]]) for i in range(len(parts) - 1)]))
    finally:
        r.close()
    return out


def _meta_columns(names):
    nk = {_nk(f): f for f in names}
    cols = {}
    for key, cand in _META_FIELDS.items():
        col = next((nk[n] for n in cand if n in nk), None)
        if col is None and key in ("el", "sun_az", "sat_az", "sat_el", "off_nadir"):
            want = {"el": ("sun", "el"), "sun_az": ("sun", "az"), "sat_az": ("sat", "az"), "sat_el": ("sat", "el"), "off_nadir": ("off", "nad")}[key]
            col = next((f for k_, f in nk.items() if all(w in k_ for w in want)), None)
        cols[key] = col
    return cols


def make_light_metadata(paths, out_dir=None, log=print, tol_m=1.0):
    """Footprint shapefiles -> <name>_light.geojson each (+ metadata_strips_all_light.geojson when several)."""
    outs, allf = [], []
    for path in paths:
        path = path.strip().strip('"')
        recs = read_footprints(path)
        names = list(recs[0][0].keys()) if recs else []
        cols = _meta_columns(names)
        if not cols["el"]:
            raise ValueError(f"{os.path.basename(path)}: no sun elevation field (fields: {', '.join(names)}).")
        feats = []
        for props, rings in recs:
            pr = {}
            for key, std in _META_STD:
                v = props.get(cols[key]) if cols[key] else None
                if hasattr(v, "isoformat"):
                    v = v.isoformat()
                if isinstance(v, (bytes, bytearray)):
                    v = v.decode(errors="replace")
                if v not in (None, ""):
                    pr[std] = round(v, 4) if isinstance(v, float) else (str(v).strip() if not isinstance(v, int) else v)
            if "SUN_ELEV" not in pr:
                continue
            pr["SRC_FILE"] = os.path.splitext(os.path.basename(path))[0]
            coords = []
            for xs, ys in rings:
                ring = _dp(np.c_[xs, ys], tol_m / 111000.0)
                ring = [[round(float(x), 6), round(float(y), 6)] for x, y in ring]
                if ring[0] != ring[-1]:
                    ring.append(ring[0])
                if len(ring) >= 4:
                    coords.append(ring)
            if coords:
                feats.append({"type": "Feature", "geometry": {"type": "MultiPolygon", "coordinates": [[c] for c in coords]}, "properties": pr})
        od = out_dir or os.path.dirname(os.path.abspath(path))
        os.makedirs(od, exist_ok=True)
        op = os.path.join(od, os.path.splitext(os.path.basename(path))[0] + "_light.geojson")
        with open(op, "w", encoding="utf-8") as f:
            _json_l.dump({"type": "FeatureCollection", "name": os.path.basename(op)[:-8], "features": feats}, f, separators=(",", ":"))
        sz = sum(os.path.getsize(os.path.splitext(path)[0] + e) for e in (".shp", ".dbf", ".shx", ".prj") if os.path.exists(os.path.splitext(path)[0] + e)) \
            if path.lower().endswith(".shp") else os.path.getsize(path)
        got = ", ".join(f"{std}<-{cols[k]}" for k, std in _META_STD if cols[k])
        log(f"  {os.path.basename(op)}: {len(feats)} footprints, {os.path.getsize(op) / 1e3:.0f} KB (from {sz / 1e3:.0f} KB)  [{got}]")
        outs.append(op); allf += feats
    if len(paths) > 1:
        od = out_dir or os.path.dirname(os.path.abspath(outs[0]))
        op = os.path.join(od, "metadata_strips_all_light.geojson")
        with open(op, "w", encoding="utf-8") as f:
            _json_l.dump({"type": "FeatureCollection", "name": "metadata_strips_all_light", "features": allf}, f, separators=(",", ":"))
        log(f"  {os.path.basename(op)}: all {len(allf)} footprints in one file, {os.path.getsize(op) / 1e3:.0f} KB")
        outs.append(op)
    return outs


def split_paths(txt):
    return [p.strip().strip('"') for p in re.split(r'[;|\n]+', str(txt or "")) if p.strip().strip('"')]


def make_light_files(ndsm=None, metas=None, out_dir=None, min_h=8.0, log=print, progress=lambda f: None, stop=lambda: False):
    log(f"--- {APP} {VERSION}  light files  {dt.datetime.now():%Y-%m-%d %H:%M}")
    res = {}
    if metas:
        log("STEP Light metadata footprints")
        res["meta"] = make_light_metadata(metas, out_dir, log)
    if ndsm:
        res["ndsm"], res["peaks"], _ = make_light_ndsm(ndsm, out_dir, min_h, log, progress, stop)
    log("Done. Use the _light files in the nDSM and metadata boxes (the _peaks.geojson can also go in the nDSM box).")
    return res


def resolve_ndsm(path, log=print, stop=lambda: False):
    """A raster inside a .gdb is used through its light copy next to the geodatabase (made once)."""
    g = gdb_raster_parts(path)
    if not g:
        return path
    try:
        rasterio.open(path).close()
        return path
    except Exception:
        pass
    if not os.path.isdir(g[0]):
        raise ValueError(f"Geodatabase not found: {g[0]}")
    newest = max([os.path.getmtime(os.path.join(g[0], f)) for f in os.listdir(g[0])] or [0])
    for ext in ("_light.tif", "_light.geojson"):
        light = os.path.join(os.path.dirname(g[0]), g[1] + ext)
        if os.path.exists(light) and os.path.getmtime(light) >= newest:
            log(f"nDSM: using {light} (light copy of the geodatabase data)")
            return light
    log("nDSM is inside a geodatabase - making its light copy next to it (once)")
    return make_light_ndsm(path, None, 8.0, log, stop=stop)[0]


# ======================================================================= image metadata footprints (strips)
# Satellite imagery is delivered with a footprint shapefile: one polygon per strip / scene with its sun and satellite
# angles. Every object then gets the exact sun of the strip it lies in (no date guessing, no shadow-direction detection),
# and the satellite angle tells how much of the shadow the leaning object itself hides.
_META_FIELDS = {
    "el": ("sunelev", "sunel", "sunelevation", "sunelevati", "sunelevat", "meansunel", "meansunelev", "sunelevavg", "avgsunelev",
           "sunelevmean", "sunangle", "solarelev", "solarelevation", "solarel", "sunelevang", "sunelevationangle", "sunalt", "sunaltitude"),
    "sun_az": ("sunaz", "sunazimuth", "sunazimut", "sunazim", "meansunaz", "meansunazim", "sunazavg", "avgsunaz", "sunazmean", "solaraz",
               "solarazimuth", "solarazim", "sunazimuthangle"),
    "sat_az": ("sataz", "satazimuth", "satazimut", "satazim", "meansataz", "meansatazim", "sataz", "sensoraz", "sensorazimuth", "viewaz",
               "viewazimuth", "satelliteaz", "satelliteazimuth", "satelliteaz", "sataznadir", "satazavg", "avgsataz"),
    "sat_el": ("satel", "satelev", "satelevation", "satelevati", "meansatel", "meansatelev", "sensorel", "sensorelevation", "viewel",
               "viewelevation", "satelliteel", "satelliteelevation", "satelevavg", "avgsatel"),
    "off_nadir": ("offnadir", "offnadirangle", "offnadira", "offnadiran", "meanoffnad", "meanoffnadir", "offnadiravg", "avgoffnadir",
                  "offnadirmean", "ona", "viewangle", "nadirangle", "offnadirang"),
    "incidence": ("incidence", "incidenceangle", "incidencea", "meanincide", "meanincidence", "incangle"),
    "date": ("acqdate", "acquisitiondate", "acquisitio", "acqdatetime", "acqtime", "acquired", "collectiondate", "collectdate",
             "imagedate", "imgdate", "firstlinetime", "datetime", "date", "acqdt", "datacq", "dateacq", "capturedate", "srcdate"),
    "id": ("catid", "catalogid", "imageid", "stripid", "sceneid", "scene", "imgid", "productid", "id", "name", "featureid"),
    "sensor": ("sensor", "satellite", "platform", "vehicle", "satname", "source", "mission"),
}


def sun_azimuth_from_elevation(date_txt, el, lat, lon):
    """Sun azimuth on the acquisition date at the morning moment the sun stood at elevation el (satellites pass ~09:30-12:30
    local), or None."""
    try:
        day = dt.date.fromisoformat(str(date_txt)[:10])
    except Exception:
        return None
    tz = round(lon / 15.0)
    best = None
    for mnt in range(6 * 60, 15 * 60):
        t = dt.datetime.combine(day, dt.time()) + dt.timedelta(minutes=mnt - tz * 60)
        e, a = sun_position(t, lat, lon)
        d = abs(e - el)
        if best is None or d < best[0]:
            best = (d, a, mnt)
        if e > el + 2 and mnt > 12 * 60 + 30:
            break
    return best[1] if best and best[0] < 1.0 else None


def meta_verify_directions(meta, img, sites, log=print):
    """sites: (lat, lon, col, row). For every strip with 5+ sites: compare the shadow direction measured in the image with
    the strip's sun; a clear disagreement means the image is not from that strip there - its sun is flagged."""
    groups = {}
    for la, lo, c, r in sites:
        m = meta.at(la, lo)
        if m is not None:
            groups.setdefault(id(m), (m, []))[1].append((int(c), int(r)))
    for m, pix in groups.values():
        if "checked" in m:
            continue
        m["checked"] = True
        if len(pix) < 5:
            continue
        pick = pix[:: max(1, len(pix) // 25)][:25]
        az_ = detect_shadow_azimuth(img, pick, lambda *a: None)
        if az_ is None:
            continue
        if m["sun_az"] is None:
            m["sun_az"], m["az_src"] = (az_ + 180.0) % 360.0, "measured in the image"
            continue
        exp_ = (m["sun_az"] + 180.0) % 360.0
        d_ = abs((az_ - exp_ + 180) % 360 - 180)
        if d_ > 25:                                  # the window-based direction is rough (~10-20 deg in dense areas)
            if d_ > 40:
                m["meas_shaz"] = az_
            log(f"  CHECK {m['label']}: the image's shadows point about {az_:.0f} deg, but sun {m['el']:.1f} deg on {m['date'][:10]} gives "
                f"{exp_:.0f} deg - this image may not be from this strip (give the nDSM objects to confirm)")


class MetadataStrips:
    """Footprint polygons (shapefile, any CRS) with sun / satellite angles. at(lat, lon) -> dict or None."""

    def __init__(self, path, log=print):
        paths = split_paths(path) if isinstance(path, str) else list(path)
        self.path = ";".join(paths)
        self.strips = []; self.cols = {}
        for pth in paths:
            if not os.path.exists(pth):
                raise ValueError(f"Metadata footprints not found: {pth}")
            recs = read_footprints(pth)
            names = list(recs[0][0].keys()) if recs else []
            cols = _meta_columns(names)
            if not cols["el"]:
                raise ValueError(f"{os.path.basename(pth)}: no sun elevation field found (fields: {', '.join(names)}). Name it SUN_ELEV.")
            for k_, v_ in cols.items():
                self.cols.setdefault(k_, v_) if v_ else None
            n0 = len(self.strips)
            for d, rings in recs:
                el = _fnum(d.get(cols["el"]))
                if el is None or not (0 < el < 90) or not rings:
                    continue
                xs = np.concatenate([r_[0] for r_ in rings]); ys = np.concatenate([r_[1] for r_ in rings])
                m = dict(el=el, rings=rings, bbox=(xs.min(), ys.min(), xs.max(), ys.max()))
                for key in ("sun_az", "sat_az", "sat_el", "off_nadir", "incidence"):
                    m[key] = _fnum(d.get(cols[key])) if cols[key] else None
                if m["sat_el"] is None:                    # satellite elevation from the incidence / off-nadir angle (~620 km orbit)
                    inc = m["incidence"]
                    if inc is None and m["off_nadir"] is not None:
                        inc = math.degrees(math.asin(min(1.0, math.sin(m["off_nadir"] * D2R) * (6371.0 + 620.0) / 6371.0)))
                    if inc is not None:
                        m["sat_el"] = 90.0 - inc
                dv = d.get(cols["date"]) if cols["date"] else None
                m["date"] = (dv.isoformat() if hasattr(dv, "isoformat") else str(dv or "")).strip()[:19]
                m["id"] = str(d.get(cols["id"]) or "").strip() if cols["id"] else ""
                m["sensor"] = str(d.get(cols["sensor"]) or "").strip() if cols["sensor"] else ""
                m["label"] = " ".join(x for x in (m["sensor"], m["date"][:10], m["id"][:20]) if x) or f"strip {len(self.strips) + 1}"
                m["order"] = len(self.strips)
                m["az_src"] = "metadata" if m["sun_az"] is not None else None
                if m["sun_az"] is None and m["date"][:10]:   # no azimuth field: the sun stood at this elevation once in the morning
                    az_ = sun_azimuth_from_elevation(m["date"], m["el"], (m["bbox"][1] + m["bbox"][3]) / 2, (m["bbox"][0] + m["bbox"][2]) / 2)
                    if az_ is not None:
                        m["sun_az"], m["az_src"] = az_, "date + elevation"
                self.strips.append(m)
            got = ", ".join(f"{k}={v}" for k, v in cols.items() if v and k in ("el", "sun_az", "sat_az", "sat_el", "off_nadir", "incidence", "date", "sensor", "id"))
            log(f"Image metadata: {len(self.strips) - n0} footprints from {os.path.basename(pth)} ({got})")
            if not cols["sun_az"]:
                n_az = sum(1 for m_ in self.strips[n0:] if m_.get("az_src") == "date + elevation")
                log(f"  no sun azimuth field - shadow direction worked out from acquisition date + sun elevation for {n_az} footprints"
                    + ("" if n_az == len(self.strips) - n0 else ", measured from the image for the rest"))
            if not (cols["sat_az"] and (cols["sat_el"] or cols["off_nadir"] or cols["incidence"])):
                log("  no satellite azimuth / elevation - the hidden-shadow correction is not possible there")
        if not self.strips:
            raise ValueError("No footprint polygons with a sun elevation in the metadata.")
        self.cache = {}; self.overlaps = 0

    @staticmethod
    def _inside(m, lat, lon):
        x0, y0, x1, y1 = m["bbox"]
        if not (x0 <= lon <= x1 and y0 <= lat <= y1):
            return False
        n = 0
        for xs, ys in m["rings"]:                          # even-odd over all rings: holes handled
            xj, yj = np.roll(xs, 1), np.roll(ys, 1)
            c = ((ys > lat) != (yj > lat)) & (lon < (xj - xs) * (lat - ys) / np.where(yj - ys == 0, 1e-12, yj - ys) + xs)
            n += int(c.sum())
        return n % 2 == 1

    def at(self, lat, lon):
        key = (round(lat, 4), round(lon, 4))
        if key in self.cache:
            return self.cache[key]
        hit = [m for m in self.strips if self._inside(m, lat, lon)]
        if len(hit) > 1:                                   # overlapping strips: the newest is normally on top of a mosaic
            if len({round(m["el"], 1) for m in hit}) > 1:
                self.overlaps += 1
            hit.sort(key=lambda m: (m["date"], m["order"]), reverse=True)
        m = hit[0] if hit else None
        if m is None:                                      # just outside every footprint: the nearest one within ~1 km
            best = None
            for s in self.strips:
                x0, y0, x1, y1 = s["bbox"]
                dx = max(x0 - lon, 0, lon - x1) * 111320 * math.cos(lat * D2R); dy = max(y0 - lat, 0, lat - y1) * 110700
                d_ = math.hypot(dx, dy)
                if d_ < 1000 and (best is None or d_ < best[0]):
                    best = (d_, s)
            m = best[1] if best else None
        self.cache[key] = m
        return m

    def near(self, lat, lon, km=3.0):
        out = []
        for m in self.strips:
            x0, y0, x1, y1 = m["bbox"]
            dx = max(x0 - lon, 0, lon - x1) * 111.32 * math.cos(lat * D2R); dy = max(y0 - lat, 0, lat - y1) * 110.7
            if math.hypot(dx, dy) <= km:
                out.append(m)
        return out

    def summary_at(self, lat, lon):
        m = self.at(lat, lon)
        if m is None:
            return None
        if m.get("meas_shaz") is not None:          # the image's shadows disagree with this strip: their direction is used
            return m["el"], m["meas_shaz"], (f"metadata {m['label']}: sun {m['el']:.2f} deg - CHECK: the image's shadows point "
                                             f"{m['meas_shaz']:.0f} deg, the strip's sun gives {(m['sun_az'] + 180) % 360:.0f}: "
                                             "this image may not be from this strip")
        sh = (m["sun_az"] + 180.0) % 360.0 if m["sun_az"] is not None else None
        return m["el"], sh, f"metadata {m['label']}: sun {m['el']:.2f} deg" + (f", shadow dir {sh:.0f}" if sh is not None else "")

    def median(self):
        el = float(np.median([m["el"] for m in self.strips]))
        az = [m["sun_az"] for m in self.strips if m["sun_az"] is not None]
        sh = None
        if az:
            v = np.exp(1j * np.radians(az)).mean()
            sh = (math.degrees(math.atan2(v.imag, v.real)) + 180.0) % 360.0
        return el, sh


def _meta_defaults(opt, la_c, lo_c, log):
    """The sun / shadow direction of the strip at the centre of the work area replace the provisional values."""
    meta = opt.get("_meta")
    if not meta or not opt.get("_meta_auto"):
        return
    s_ = meta.summary_at(la_c, lo_c)
    if not s_:
        log("  the work area lies outside the metadata footprints - using their median sun")
        return
    el, sh, src = s_
    if "sun_elev" in opt["_meta_auto"]:
        opt["sun_elev"] = el
    if "shadow_az" in opt["_meta_auto"] and sh is not None:
        opt["shadow_az"] = sh
    opt["_meta_src"] = src


def apply_view_correction(rows, opt, log=print):
    """Satellite on the sun side: the leaning object (top displaced away from the satellite) lies over the first part of its
    own shadow, so the visible shadow is shorter: visible = h/tan(sun) - h*cos(sat_az - sun_az)/tan(sat_el)."""
    meta = opt.get("_meta")
    if not meta or not opt.get("view_correction", True):
        return
    n = 0; big = 0
    for r, p in rows:
        if r.get("_vc") or not _cal_ok(r):
            continue
        r["_vc"] = True
        m = meta.at(_fnum(r["lat"]), _fnum(r["lon"]))
        if not m or m.get("sat_az") is None or m.get("sat_el") is None or m.get("sun_az") is None or not (5 < m["sat_el"] < 89.9):
            continue
        cosd = math.cos((m["sat_az"] - m["sun_az"]) * D2R)
        r["sat_az"], r["sat_elev"] = round(m["sat_az"], 1), round(m["sat_el"], 1)
        if cosd <= 0.05:
            continue                                       # satellite on the other side: the whole shadow is visible
        el = _fnum(r["sun_elev"]); s = _fnum(r["shadow_m"])
        k = 1.0 / math.tan(el * D2R) - cosd / math.tan(m["sat_el"] * D2R)
        k = max(k, 0.35 / math.tan(el * D2R))              # never more than about 3x
        h = s / k; h0 = _fnum(r["height_m"])
        if h - h0 < 0.2:
            continue
        lo_ = max(0.0, (s - 1) / k * math.tan((el - 1) * D2R) / math.tan(el * D2R)); hi_ = (s + 1) / k * math.tan((el + 1) * D2R) / math.tan(el * D2R)
        r.update(height_m=round(h, 1), height_ft=round(h * FT, 1), height_low_m=round(lo_, 1), height_high_m=round(hi_, 1),
                 view_corr_m=round(h - h0, 1))
        r["sun_source"] = (str(r.get("sun_source") or "") + "; " if r.get("sun_source") else "") + \
            f"+{h - h0:.1f} m for the shadow part hidden by the leaning object (satellite az {m['sat_az']:.0f}, elev {m['sat_el']:.0f})"
        n += 1
        if k <= 0.35 / math.tan(el * D2R) + 1e-9 and str(r.get("status", "")).startswith(("ok", "likely", "possible")):
            r["status"] = "check: shadow mostly hidden by the object (satellite on the sun side)"; big += 1
    if n:
        log(f"Satellite view: {n} heights raised for the part of the shadow hidden under the leaning object" +
            (f" ({big} mostly hidden - marked 'check')" if big else ""))


def use_metadata(o, path, log=print, view_correction=True):
    """Load the footprint shapefile into the run options: provisional sun / shadow direction (replaced by the strip at the
    work area and by each object's own strip)."""
    o["_meta"] = MetadataStrips(path, log)
    o["view_correction"] = view_correction
    el_, sh_ = o["_meta"].median()
    auto = {"sun_elev"}; o["sun_elev"] = el_
    o.pop("date", None); o.pop("time", None)
    o["_meta_auto"] = auto; o["use_known"] = False
    o["_meta_src"] = f"metadata footprints (median sun {el_:.2f} deg)"
    return o


# ======================================================================= sun calibration from objects of known height
# Objects whose height is known (nDSM = DSM - DTM features, or points with a known height) are found in the image, their
# own shadow is measured from their foot, and each gives the sun of its place: tan(sun) = height / shadow. Only clean
# shadows count (a narrow dark band with lit ground on both sides - not a building's shadow or a street). Every other object
# then gets the median sun of the 4 nearest calibration objects with the same shadow direction (same acquisition), so a
# mosaic of strips is handled without knowing where the seamlines are. Each calibration object is also predicted from the
# others (leave-one-out): that is the accuracy to expect for the other objects.
def measure_anchored(img, c, r, az0, s_max, spread=15, base_tol=3.0, gap=1.5, half_w=0.75, side=2.5):
    """Shadow of the object standing at pixel (c, r): the dark band that starts within base_tol m of it, along az0 +- spread.
    Returns dict(length_m, az, score, side, fill) or None. side = darkness beside the band (high = a wall / street shadow)."""
    pm = img.pm
    half = int((s_max + side + 6) / pm) + 2
    a, c0, r0 = img.read(c, r, half)
    if a is None:
        return None
    L = a[:3].mean(0).astype(np.float32) if a.shape[0] >= 3 else a[0].astype(np.float32)
    bg = cv2.GaussianBlur(L, (0, 0), 6.0 / pm)
    dark = (L < 0.72 * bg).astype(np.float32)
    cx, cy = c - c0, r - r0
    ds = np.arange(0, s_max, 0.25) / pm
    offs = np.arange(-half_w, half_w + 1e-6, 0.25) / pm
    nb, g = int(base_tol / 0.25), int(gap / 0.25)
    best = None
    for az in np.arange(az0 - spread, az0 + spread + 0.1, 1.0):
        ux, uy = math.sin(az * D2R), -math.cos(az * D2R)
        vx, vy = -uy, ux

        def band(o_):
            X = (cx + ds[None, :] * ux + o_[:, None] * vx).astype(np.float32)
            Y = (cy + ds[None, :] * uy + o_[:, None] * vy).astype(np.float32)
            return cv2.remap(dark, X, Y, cv2.INTER_LINEAR, borderValue=0).mean(0)
        f = band(offs)
        fs = np.maximum(band(offs + side / pm), band(offs - side / pm))
        on = f >= 0.5
        if not on[:nb + 1].any():
            continue
        last, miss = None, 0
        for i in range(int(np.argmax(on[:nb + 1])), len(on)):
            if on[i]:
                last, miss = i, 0
            else:
                miss += 1
                if miss > g:
                    break
        if last is None:
            continue
        sc = float(np.sum((f - fs)[:last + 1]))
        if best is None or sc > best[0]:
            best = (sc, last * 0.25, float(az), float(np.mean(fs[:last + 1])), float(np.mean(f[:last + 1])))
    if not best or best[1] < 2:
        return None
    return dict(length_m=best[1], az=best[2] % 360, score=best[0], side=best[3], fill=best[4])


def known_objects(opt, img, log=print, min_h=12.0, max_foot=150.0):
    """Objects of known height inside the image: nDSM features (points / polygons) and points with a known height."""
    objs = []
    src = opt.get("ndsm")
    if src and is_ndsm_vector(src):
        arr, col = read_ndsm_vector(src, log=lambda *a: None)
        for i, (la, lo, h, foot) in enumerate(arr):
            objs.append(dict(name=f"nDSM-{i + 1}", lat=float(la), lon=float(lo), h=float(h), foot=float(foot), src="nDSM"))
    if opt.get("points") and opt.get("use_known", True):
        try:
            for p in read_points(opt["points"]):
                if p.get("known_height"):
                    objs.append(dict(name=p["name"], lat=p["lat"], lon=p["lon"], h=float(p["known_height"]), foot=0.0, src="points"))
        except Exception:
            pass
    objs = [o for o in objs if o["h"] >= min_h and o["foot"] <= max_foot]   # buildings: no thin band from one foot point
    try:                                               # only what lies on this image
        W_, H_ = img.ds.width, img.ds.height
        cs = [img.to_latlon(c_, r_) for c_, r_ in ((0, 0), (W_, 0), (0, H_), (W_, H_))]
        la0, la1 = min(c_[0] for c_ in cs) - 0.001, max(c_[0] for c_ in cs) + 0.001
        lo0, lo1 = min(c_[1] for c_ in cs) - 0.001, max(c_[1] for c_ in cs) + 0.001
        objs = [o for o in objs if la0 <= o["lat"] <= la1 and lo0 <= o["lon"] <= lo1]
    except Exception:
        pass
    if len(objs) > 1:                                  # Raster-to-Polygon nDSM: one object = several polygons; keep the top one
        objs.sort(key=lambda o: -o["h"])
        kept, grid = [], {}
        for o in objs:
            k_ = (int(o["lat"] / 0.0001), int(o["lon"] / 0.0001))
            if any(abs(q["lat"] - o["lat"]) * 110700 < 6 and abs(q["lon"] - o["lon"]) * 101000 < 6
                   for a in (-1, 0, 1) for b in (-1, 0, 1) for q in grid.get((k_[0] + a, k_[1] + b), [])):
                continue
            grid.setdefault(k_, []).append(o); kept.append(o)
        objs = kept
    out = []
    for o in objs:
        try:
            c, r = img.to_pixel(o["lat"], o["lon"])
        except Exception:
            continue
        if 0 <= c < img.ds.width and 0 <= r < img.ds.height:
            o["col"], o["row"] = c, r
            out.append(o)
    if len(out) > 400:                                 # many objects: the tallest per ~1 km cell, spread over the image
        cells = {}
        for o in out:
            cells.setdefault((int(o["lat"] / 0.01), int(o["lon"] / 0.01)), []).append(o)
        pick, rnd = [], 0
        while len(pick) < 400:
            add = [v[rnd] for v in cells.values() if len(v) > rnd]
            if not add:
                break
            pick += add; rnd += 1
        log(f"Sun calibration: {len(out)} slender known objects in the image - using {min(400, len(pick))} spread over it")
        out = pick[:400]
    return out


def known_object_calibration(img, opt, shaz_at, log=print, progress=lambda f: None, stop=lambda: False):
    """Measure the shadows of the known-height objects in the image -> local sun table (or None). When the sun was only
    provisional (nothing else given), a failed calibration stops the run instead of giving wrong heights."""
    cal = _known_object_calibration(img, opt, shaz_at, log, progress, stop)
    if cal is None and opt.get("_sun_provisional"):
        raise ValueError("The sun could not be measured from the nDSM objects here (too few clean shadows - see the log). "
                         "Add the image metadata footprints, or type the sun elevation or the image date.")
    return cal


def _known_object_calibration(img, opt, shaz_at, log=print, progress=lambda f: None, stop=lambda: False):
    if not opt.get("calibrate_known", True):
        return None
    objs = known_objects(opt, img, log)
    if len(objs) < 3:
        if opt.get("ndsm") and is_ndsm_vector(opt["ndsm"]):
            log(f"Sun calibration: only {len(objs)} slender objects of known height (>= 12 m, footprint <= 150 m2) in the image - not used")
        return None
    log(f"STEP Sun calibration from {len(objs)} objects of known height in the image")
    def _clean(o, m):
        if not m:
            return "no shadow from its foot"
        if m["score"] < 15:
            return "shadow not clear"
        if m["side"] > 0.45:
            return "shadow runs along a wall / street shadow"
        el_ = math.degrees(math.atan(o["h"] / m["length_m"]))
        return "" if 30 <= el_ <= 85 else f"implies sun {el_:.0f} deg - not plausible"
    # pass 1: a wide fan around the expected direction; the clean shadows give the real direction(s)
    for i, o in enumerate(objs):
        if stop():
            raise ValueError("Stopped by user.")
        progress(0.1 * i / len(objs))
        o["az0"] = shaz_at(o["lat"], o["lon"])
        o["m"] = measure_anchored(img, o["col"], o["row"], o["az0"], o["h"] / math.tan(30 * D2R) + 5, spread=30)
    c1 = [o for o in objs if not _clean(o, o["m"])]
    for o in c1:
        o["az_p1"] = o["m"]["az"]
    for o in objs:                                  # pass 2: +-12 deg around the direction of the clean shadows nearby
        near = sorted(c1, key=lambda q: (q["lat"] - o["lat"]) ** 2 + ((q["lon"] - o["lon"]) * math.cos(o["lat"] * D2R)) ** 2)[:7]
        near = [q for q in near if abs((q["az0"] - o["az0"] + 180) % 360 - 180) <= 15] or near
        if len(near) >= 3:
            v = np.exp(1j * np.radians([q["az_p1"] for q in near])).sum()
            o["az1"] = math.degrees(math.atan2(v.imag, v.real)) % 360
            o["m"] = measure_anchored(img, o["col"], o["row"], o["az1"], o["h"] / math.tan(30 * D2R) + 5, spread=12)
    for i, o in enumerate(objs):
        progress(0.1 + 0.05 * i / len(objs))
        m = o["m"]
        o["why"] = _clean(o, m)
    good = [o for o in objs if not o["why"]]
    if len(good) >= 4:                               # one wrong shadow must not move the sun: drop values far off the others
        els_ = np.array([math.degrees(math.atan(o["h"] / o["m"]["length_m"])) for o in good])
        med_, mad_ = float(np.median(els_)), float(np.median(np.abs(els_ - np.median(els_))))
        lim_ = max(6.0, 3.0 * 1.4826 * mad_)
        for o, e_ in zip(good, els_):
            if abs(e_ - med_) > lim_:
                o["why"] = f"implies sun {e_:.0f} deg, far from the others ({med_:.0f})"
        good = [o for o in objs if not o["why"]]
    if len(good) < 3:
        log(f"  only {len(good)} of {len(objs)} have a clean shadow - sun calibration not used")
        return None
    P = np.array([(o["lat"], o["lon"], o["h"] / o["m"]["length_m"], o["m"]["az"]) for o in good], float)
    cal = dict(P=P, k=4, radius_km=5.0, az_tol=12.0, median_tan=float(np.median(P[:, 2])))
    meta = opt.get("_meta")
    if meta:                                         # the known objects' shadows tell which strip each place really is
        groups = {}
        for o in good:
            m = meta.at(o["lat"], o["lon"])
            if m is not None:
                groups.setdefault(id(m), (m, []))[1].append(o)
        for m, os_ in groups.values():
            v = np.exp(1j * np.radians([o["m"]["az"] for o in os_])).sum()
            az_k = math.degrees(math.atan2(v.imag, v.real)) % 360
            el_k = float(np.median([math.degrees(math.atan(o["h"] / o["m"]["length_m"])) for o in os_]))
            exp_ = (m["sun_az"] + 180.0) % 360.0 if m.get("sun_az") is not None else None
            ok_dir = exp_ is None or abs((az_k - exp_ + 180) % 360 - 180) <= 12
            ok_el = abs(el_k - m["el"]) <= 4
            if ok_dir:
                m.pop("meas_shaz", None)
            else:
                m["meas_shaz"] = az_k
            log(f"  footprint {m['label']}: {len(os_)} known objects - shadows {az_k:.0f} deg / sun {el_k:.1f} deg; metadata "
                + (f"{exp_:.0f} deg / " if exp_ is not None else "") + f"{m['el']:.1f} deg -> "
                + ("confirmed" if ok_dir and ok_el else "does NOT match this image here"))
    errs = []
    for i, o in enumerate(good):                       # leave-one-out: each one predicted from the others
        t_ = _local_tan(cal, o["lat"], o["lon"], o["m"]["az"], exclude=i)
        o["loo_h"] = o["m"]["length_m"] * t_
        errs.append(o["loo_h"] - o["h"])
    errs = np.array(errs)
    cal["loo_rms"] = float(np.sqrt(np.mean(errs ** 2))); cal["loo_med"] = float(np.median(np.abs(errs))); cal["n"] = len(good)
    el_med = math.degrees(math.atan(cal["median_tan"]))
    els = [math.degrees(math.atan(t_)) for t_ in P[:, 2]]
    log(f"  {len(good)} of {len(objs)} with a clean shadow: sun {el_med:.1f} deg (local values {min(els):.1f}-{max(els):.1f})")
    log(f"  check - each calibration object predicted from the others: {cal['loo_med']:.1f} m typical, {cal['loo_rms']:.1f} m RMS")
    from collections import Counter
    for w_, n_ in Counter(o["why"] for o in objs if o["why"]).most_common():
        log(f"  not used: {n_} - {w_}")
    try:
        os.makedirs(opt["out_dir"], exist_ok=True)
        cp = os.path.join(opt["out_dir"], opt.get("out_name", "shadow_heights") + "_sun_calibration.csv")
        with open(cp, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(["object", "source", "lat", "lon", "known_height_m", "footprint_m2", "shadow_m", "shadow_az", "sun_from_this_object",
                        "used", "height_from_other_objects_m", "difference_m"])
            for o in objs:
                m = o.get("m")
                w.writerow([o["name"], o["src"], round(o["lat"], 7), round(o["lon"], 7), round(o["h"], 1), round(o["foot"], 1),
                            round(m["length_m"], 2) if m else "", round(m["az"], 1) if m else "",
                            round(math.degrees(math.atan(o["h"] / m["length_m"])), 2) if m and m["length_m"] > 0 else "",
                            "yes" if not o["why"] else "no: " + o["why"],
                            round(o["loo_h"], 1) if "loo_h" in o else "", round(o["loo_h"] - o["h"], 1) if "loo_h" in o else ""])
        log(f"  table: {os.path.basename(cp)}")
    except Exception as ex:
        log(f"  (calibration table not written: {ex})")
    return cal


def _local_tan(cal, lat, lon, az=None, exclude=None):
    P = cal["P"]
    idx = np.arange(len(P))
    if exclude is not None:
        idx = idx[idx != exclude]
    if az is not None:
        same = idx[np.abs((P[idx, 3] - az + 180) % 360 - 180) <= cal["az_tol"]]
        if len(same) >= 3:
            idx = same
    d = np.hypot((P[idx, 0] - lat) * 110.7, (P[idx, 1] - lon) * 111.32 * math.cos(lat * D2R))
    near = idx[np.argsort(d)[:cal["k"]]]
    near = near[np.hypot((P[near, 0] - lat) * 110.7, (P[near, 1] - lon) * 111.32 * math.cos(lat * D2R)) <= cal["radius_km"]]
    if len(near) < 2:
        return float(np.median(P[idx, 2]))
    return float(np.median(P[near, 2]))


def _local_az(cal, lat, lon):
    P = cal["P"]
    d = np.hypot((P[:, 0] - lat) * 110.7, (P[:, 1] - lon) * 111.32 * math.cos(lat * D2R))
    near = np.argsort(d)[:cal["k"] + 2]
    v = np.exp(1j * np.radians(P[near, 3])).sum()
    return math.degrees(math.atan2(v.imag, v.real)) % 360


def apply_local_calibration(rows, opt, log=print):
    cal = opt.get("_calib")
    if not cal:
        return
    n = n_conf = n_dis = 0
    for r, p in rows:
        if r.get("_lc") or not _cal_ok(r):
            continue
        r["_lc"] = True
        az = _fnum(r.get("shadow_az"))
        t_ = _local_tan(cal, _fnum(r["lat"]), _fnum(r["lon"]), az)
        s = _fnum(r["shadow_m"]); el = math.degrees(math.atan(t_))
        mel = _fnum(r.get("meta_sun"))
        meta = opt.get("_meta")
        best = None
        if meta is not None:                           # the strip whose sun and shadow direction match the shadows here
            az_r = az if az is not None else _local_az(cal, _fnum(r["lat"]), _fnum(r["lon"]))
            for m in meta.near(_fnum(r["lat"]), _fnum(r["lon"]), 3.0):
                d_el = abs(m["el"] - el) / 4.0
                d_az = abs((((m["sun_az"] + 180) % 360) - az_r + 180) % 360 - 180) / 12.0 if m.get("sun_az") is not None else 0.5
                sc_ = max(d_el, d_az)
                if sc_ <= 1.0 and (best is None or sc_ < best[0]):
                    best = (sc_, m)
        if best is not None:                           # metadata confirmed by the known objects: its exact sun is used
            m = best[1]; el = m["el"]; n_conf += 1
            same = mel is not None and str(r.get("meta_id")) == m["id"] and abs(mel - m["el"]) < 1e-6
            r["sun_source"] = (f"metadata {m['label']}: sun {m['el']:.2f} deg (matches the shadows of known objects nearby, "
                               f"{math.degrees(math.atan(t_)):.1f})" + ("" if same else
                               f" - NOTE the footprint covering this place is {r.get('meta_sensor', '')} {r.get('meta_date', '')} sun {mel}"))
            r["meta_used"] = m["label"]
        elif mel is not None:
            n_dis += 1
            r["sun_source"] = (f"calibrated from {cal['n']} objects of known height nearby: sun {el:.1f} deg - the metadata strip says {mel:.1f} "
                               f"({r.get('meta_date', '')}), which does not match the shadows here")
        else:
            r["sun_source"] = f"calibrated from {cal['n']} objects of known height nearby (check {cal['loo_rms']:.1f} m RMS)"
        h = s * math.tan(el * D2R)
        r.update(height_m=round(h, 1), height_ft=round(h * FT, 1), sun_elev=round(el, 2),
                 height_low_m=round(max(0.0, (s - 1) * math.tan((el - 2) * D2R)), 1), height_high_m=round((s + 1) * math.tan((el + 2) * D2R), 1))
        n += 1
    if n:
        log(f"Sun calibration applied to {n} results (each with the sun of the nearest calibration objects)")
        if n_conf or n_dis:
            log(f"  metadata sun: confirmed by the known objects for {n_conf} results (metadata value used), "
                f"contradicted for {n_dis} (calibrated value used - the footprint shapefile does not match this image there)")


def apply_ndsm(rows, opt, log=print):
    """nDSM height next to every shadow height (NDSM_M); with no reference file, the solid objects whose nDSM height is
    reliable (footprint >= 25 m2 at 70% of the height - tanks, solid towers, wide minarets) correct the shadow heights."""
    if not opt.get("ndsm"):
        return
    todo = [(r, p) for r, p in rows if not r.get("_nd") and _cal_ok(r) and r.get("ndsm_height_m") in (None, "")]
    if not todo:
        return
    try:
        opt["ndsm"] = resolve_ndsm(opt["ndsm"], log)
        nd = ndsm_heights(opt["ndsm"], [dict(lat=_fnum(r["lat"]), lon=_fnum(r["lon"])) for r, _ in todo], opt.get("ndsm_match_m", 6.0))
    except Exception as ex:
        log(f"nDSM not used: {ex}"); return
    refs = []
    for (r, p), v in zip(todo, nd):
        r["_nd"] = True
        if v and v["h"] > 0.5:
            r["ndsm_height_m"] = round(v["h"], 1)
            if v.get("foot_m2", 0) >= 25.0 and v["h"] >= 6.0:
                refs.append((r, dict(name=f"nDSM@{r.get('name')}", lat=_fnum(r["lat"]), lon=_fnum(r["lon"]), h=v["h"]), 0.0))
    n_ = sum(1 for (r, _), v in zip(todo, nd) if v and v["h"] > 0.5)
    log(f"nDSM: height at {n_} of {len(todo)} results (highest cell within {opt.get('ndsm_match_m', 6.0):g} m of the shadow base) -> NDSM_M")
    if opt.get("ref_heights") or not opt.get("ndsm_correct", True) or opt.get("_calib"):
        return
    if len(refs) >= 4:
        log(f"  {len(refs)} solid objects with a reliable nDSM height - used as reference heights for all shadow heights")
        fit = apply_reference_heights(rows, dict(opt, ref_heights=None), log, pairs=refs)
        if fit and fit.get("loo") is not None and fit["loo"] > 0.8 * fit["before"]:
            log("  (the correction improves little - check the nDSM and the image are of the same date)")
    else:
        log(f"  {len(refs)} solid objects with a reliable nDSM height - 4 or more are needed to correct the shadow heights from the nDSM")


def annotate_metadata(rows, opt):
    meta = opt.get("_meta")
    if not meta:
        return
    for r, p in rows:
        if r.get("meta_sun") not in (None, "") or _fnum(r.get("lat")) is None:
            continue
        m = meta.at(_fnum(r["lat"]), _fnum(r["lon"]))
        if m:
            r.update(meta_sun=round(m["el"], 2), meta_date=m["date"][:10], meta_sensor=m["sensor"], meta_id=m["id"],
                     meta_off_nadir=round(m["off_nadir"], 1) if m.get("off_nadir") is not None else "")


def finalize_heights(rows, opt, log=print):
    annotate_metadata(rows, opt)
    apply_local_calibration(rows, opt, log)
    apply_view_correction(rows, opt, log)
    apply_ndsm(rows, opt, log)
    if opt.get("ref_heights"):
        apply_reference_heights(rows, opt, log)


def read_result_rows(path):
    """A result of this program (CSV, or the _points shapefile) -> rows [(r, {})] with numbers."""
    tab, fields = read_table_any(path)
    shp = {"name": "name", "status": "status", "height_m": "height_m", "h_low_m": "height_low_m", "h_high_m": "height_high_m",
           "shadow_m": "shadow_m", "shadow_az": "shadow_az", "sun_elev": "sun_elev", "dms": "dms", "model": "model_score", "type": "type",
           "ndsm_m": "ndsm_height_m"}
    rows = []
    for d in tab:
        r = {}
        for k, v in d.items():
            r[shp.get(k, k) if path.lower().endswith(".shp") else k] = v
        if "_lat" in d:
            r["lat"], r["lon"] = d["_lat"], d["_lon"]
        for k in ("height_m", "height_low_m", "height_high_m", "height_ft", "shadow_m", "shadow_az", "sun_elev", "lat", "lon", "tip_lat",
                  "tip_lon", "model_score", "ndsm_height_m", "known_height_m"):
            if k in r:
                r[k] = _fnum(r[k]) if str(r[k]).strip() not in ("", "None") else ""
        if r.get("height_m") in ("", None) or r.get("lat") in ("", None):
            continue
        if r.get("tip_lat") in ("", None) and _fnum(r.get("shadow_m")) and _fnum(r.get("shadow_az")) is not None:
            a_ = _fnum(r["shadow_az"]) * D2R; s_ = _fnum(r["shadow_m"])
            r["tip_lat"] = r["lat"] + s_ * math.cos(a_) / 110700.0
            r["tip_lon"] = r["lon"] + s_ * math.sin(a_) / (111320.0 * math.cos(r["lat"] * D2R))
        r["status"] = str(r.get("status") or "ok"); r["name"] = str(r.get("name") or f"R{len(rows) + 1}")
        r.setdefault("dms", f"{dms(r['lon'], 'E', 'W')} {dms(r['lat'], 'N', 'S')}")
        rows.append((r, {}))
    if not rows:
        raise ValueError(f"No results with a height could be read from {os.path.basename(path)}.")
    return rows, fields


def correct_result_file(result_path, ref_path=None, log=print, out_dir=None):
    """Correct an existing result (CSV or _points.shp) with reference heights - no new run. The references are a column
    ACTUAL_H / REF_H / CORRECT_H typed into the result itself, or a separate file (eTOD / survey obstacles), matched by place."""
    rows, fields = read_result_rows(result_path)
    log(f"--- {APP} {VERSION}  correct heights of {os.path.basename(result_path)} ({len(rows)} results)")
    stem = os.path.splitext(os.path.basename(result_path))[0]
    for suf in ("_points", "_shadow_lines", "_all_candidates_points"):
        if stem.endswith(suf):
            stem = stem[: -len(suf)]
    opt = dict(out_dir=out_dir or os.path.dirname(os.path.abspath(result_path)), out_name=stem + "_corrected", show_unlikely=True)
    own = _ref_column(fields, True)
    if ref_path and os.path.abspath(ref_path) != os.path.abspath(result_path):
        refs = read_reference_heights(ref_path, log)
        fit = apply_reference_heights(rows, opt, log, refs=refs)
    elif own:
        pairs = []
        for r, _ in rows:
            h = _fnum(r.get(own.lower()))
            if h and h > 0 and _cal_ok(r):
                pairs.append((r, dict(name=r["name"], lat=r["lat"], lon=r["lon"], h=h), 0.0))
        log(f"Reference heights: {len(pairs)} results have a value in '{own}'")
        if not pairs:
            raise ValueError(f"Type the correct height into '{own}' for 3 or more results (or give a reference file).")
        fit = apply_reference_heights(rows, opt, log, pairs=pairs)
    else:
        raise ValueError("No reference heights: add a field ACTUAL_H to the result (in ArcGIS Pro: Add Field, Double) and type the correct "
                         "height for 3 or more objects - or choose a reference file (eTOD / survey obstacles with a height column).")
    if not fit:
        raise ValueError("No result could be matched with a reference height - nothing corrected.")
    write_outputs(rows, None, opt, None, None, "", log)
    return os.path.join(opt["out_dir"], opt["out_name"] + ".csv"), fit


def write_outputs(rows, img, opt, shaz, el, el_src, log):
    out = opt["out_dir"]; os.makedirs(out, exist_ok=True)
    base = os.path.join(out, opt.get("out_name", "shadow_heights"))
    finalize_heights(rows, opt, log)
    all_rows = rows
    # automatic modes: candidates the model rates 'unlikely' are not results - keep them out of the CSV / shapefiles / KML /
    # review sheet (they stay in <name>_unlikely.csv and on the review page, where they can be labelled for training)
    unl = [(r, p) for r, p in rows if str(r.get("status", "")).startswith("unlikely")]
    if unl and not opt.get("show_unlikely"):
        rows = [(r, p) for r, p in rows if not str(r.get("status", "")).startswith("unlikely")]
        with open(base + "_unlikely.csv", "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=["name", "status", "height_m", "lat", "lon", "shadow_m", "shadow_az", "model_score"], extrasaction="ignore")
            w.writeheader()
            for r, _ in unl:
                w.writerow(r)
        log(f"{len(unl)} candidates rated 'unlikely' (walls, kerbs, car rows, building edges) are left out of the results "
            f"- listed in {os.path.basename(base)}_unlikely.csv and on the review page.")
        if not rows:
            # never hand back empty results: the best candidate of each site (or the best 25) is kept, clearly marked
            best = {}
            for r, p in unl:
                k_ = r.get("mosque") if r.get("mosque") is not None else id(r)
                sc_ = r.get("model_score") if r.get("model_score") not in ("", None) else -99
                if k_ not in best or sc_ > best[k_][0]:
                    best[k_] = (sc_, r, p)
            keep = sorted(best.values(), key=lambda t: -t[0])[:25 if all(r.get("mosque") is None for r, _ in unl) else 10 ** 6]
            for _, r, p in keep:
                r["status"] = "low confidence - best candidate here, check it (" + str(r["status"]).replace("unlikely", "rated unlikely")[:40] + ")"
            rows = [(r, p) for _, r, p in keep]
            log(f"No candidate reached 'possible' - the best candidate of each site ({len(rows)}) is kept in the results as 'low confidence'. "
                "Check them on the review page; training with your Yes/No improves this.")
    cols = ["name", "status", "height_m", "height_low_m", "height_high_m", "height_ft", "dms", "lat", "lon", "shadow_m", "shadow_az",
            "sun_elev", "known_height_m", "error_vs_known_m", "tip_lat", "tip_lon", "input_lat", "input_lon", "width_m", "mosque_lat", "mosque_lon", "model_score", "h2_m", "second_check", "second_date", "confirm", "sat_az", "sat_elev", "view_corr_m", "ndsm_height_m", "meta_sun", "meta_date", "meta_sensor", "meta_id", "meta_off_nadir", "meta_used", "sun_source"]
    with open(base + ".csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader()
        for r, _ in rows:
            w.writerow(r)
    ok = [(r, p) for r, p in rows if r.get("height_m") is not None]
    for kind in ("points", "shadow_lines"):
        sw = shapefile.Writer(f"{base}_{kind}", shapeType=shapefile.POINT if kind == "points" else shapefile.POLYLINE, encoding="utf-8")
        for fd in (("NAME", "C", 40, 0), ("STATUS", "C", 60, 0), ("HEIGHT_M", "F", 8, 1), ("H_LOW_M", "F", 8, 1), ("H_HIGH_M", "F", 8, 1),
                   ("SHADOW_M", "F", 8, 2), ("SHADOW_AZ", "F", 6, 1), ("SUN_ELEV", "F", 6, 2), ("DMS", "C", 40, 0),
                   ("MODEL", "F", 8, 2), ("CONFIRM", "C", 3, 0), ("TYPE", "C", 24, 0), ("NDSM_M", "F", 8, 1), ("REF_H_M", "F", 8, 1),
                   ("META_SUN", "F", 6, 2), ("META_DATE", "C", 10, 0), ("SENSOR", "C", 12, 0), ("OFF_NADIR", "F", 6, 1)):
            sw.field(*fd)
        for r, _ in ok:
            if kind == "points":
                sw.point(r["lon"], r["lat"])
            elif r.get("tip_lat") is not None:
                sw.line([[[r["lon"], r["lat"]], [r["tip_lon"], r["tip_lat"]]]])
            else:
                continue
            nv = lambda k: r.get(k) if r.get(k) not in ("", None) else None
            sw.record(str(r["name"])[:40], r["status"][:60], r["height_m"], nv("height_low_m"), nv("height_high_m"), nv("shadow_m"), nv("shadow_az"), nv("sun_elev"),
                      r.get("dms", ""), nv("model_score"), "", str(r.get("type", ""))[:24], nv("ndsm_height_m"), nv("known_height_m"),
                      nv("meta_sun"), str(r.get("meta_date") or "")[:10], str(r.get("meta_sensor") or "")[:12], nv("meta_off_nadir"))
        sw.close()
        open(f"{base}_{kind}.prj", "w").write(PRJ); open(f"{base}_{kind}.cpg", "w").write("UTF-8")
    if unl and not opt.get("show_unlikely"):           # every candidate with its rating, for checking in GIS
        sw = shapefile.Writer(f"{base}_all_candidates_points", shapeType=shapefile.POINT, encoding="utf-8")
        for fd in (("NAME", "C", 40, 0), ("STATUS", "C", 60, 0), ("HEIGHT_M", "F", 8, 1), ("SHADOW_AZ", "F", 6, 1), ("MODEL", "F", 8, 2)):
            sw.field(*fd)
        for r, _ in all_rows:
            if r.get("lat") in ("", None) or r.get("height_m") in ("", None):
                continue
            sw.point(r["lon"], r["lat"])
            sw.record(str(r["name"])[:40], str(r["status"])[:60], r["height_m"], r.get("shadow_az") or None,
                      r.get("model_score") if r.get("model_score") not in ("", None) else None)
        sw.close()
        open(f"{base}_all_candidates_points.prj", "w").write(PRJ); open(f"{base}_all_candidates_points.cpg", "w").write("UTF-8")
    with open(base + ".kml", "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>Shadow heights</name>'
                '<Style id="ok"><IconStyle><color>ff00ffff</color></IconStyle><LineStyle><color>ffffff00</color><width>3</width></LineStyle></Style>'
                '<Style id="low"><IconStyle><color>ff999999</color></IconStyle><LineStyle><color>ff999999</color><width>2</width></LineStyle></Style>')
        for r, _ in ok:
            nm = str(r["name"]).replace("&", "&amp;").replace("<", "&lt;")
            st = "ok" if (r["status"] == "ok" or r["status"].startswith("likely")) else "low"
            st = "ok" if (r["status"].startswith("ok") or r["status"].startswith("likely")) else "low"
            desc = (f'{r.get("type", "")} ' if r.get("type") else "") + (f'nDSM {r["ndsm_height_m"]} m; ' if r.get("ndsm_height_m") not in ("", None) else "")
            if r.get("shadow_m") not in ("", None):
                desc += f'{r.get("height_low_m")}-{r.get("height_high_m")} m; shadow {r["shadow_m"]} m at {r["shadow_az"]} deg; sun {r["sun_elev"]} deg'
            line = (f'<LineString><tessellate>1</tessellate><coordinates>{r["lon"]},{r["lat"]},0 {r["tip_lon"]},{r["tip_lat"]},0</coordinates></LineString>'
                    if r.get("tip_lat") is not None else "")
            f.write(f'<Placemark><name>{nm} {r["height_m"]:.0f} m</name><description>{desc} | {r["status"]}</description>'
                    f'<styleUrl>#{st}</styleUrl><MultiGeometry><Point><extrude>1</extrude><altitudeMode>relativeToGround</altitudeMode><coordinates>{r["lon"]},{r["lat"]},{r["height_m"]}</coordinates></Point>'
                    f'{line}</MultiGeometry></Placemark>')
        f.write("</Document></kml>")
    # review sheet
    try:
        font = ImageFont.truetype("arialbd.ttf", 13)
    except Exception:
        try:
            font = ImageFont.truetype("DejaVuSans-Bold.ttf", 13)
        except Exception:
            font = ImageFont.load_default()
    tiles = []
    for r, p in rows:
        if img is None or not p.get("inside"):
            continue
        half = int(35 / img.pm)
        a, c0, r0 = img.read(p["col"], p["row"], half)
        if a is None:
            continue
        Z = 260 / (2 * half)
        im = Image.fromarray(np.moveaxis(np.clip(a, 0, 255).astype(np.uint8), 0, -1)).resize((260, 260), Image.LANCZOS)
        dr = ImageDraw.Draw(im)
        x, y = (p["col"] - c0) * Z, (p["row"] - r0) * Z
        dr.ellipse([x - 5, y - 5, x + 5, y + 5], outline=(255, 0, 255), width=2)
        s = p["streak"]
        if s:
            xs, ys = (s["start"][0] - c0) * Z, (s["start"][1] - r0) * Z
            xe, ye = (s["end"][0] - c0) * Z, (s["end"][1] - r0) * Z
            dr.line([(xs, ys), (xe, ye)], fill=(0, 255, 255), width=2)
            dr.ellipse([xs - 4, ys - 4, xs + 4, ys + 4], outline=(255, 255, 0), width=2)
        lab = f"{str(r['name'])[:14]}  " + (f"{r['height_m']:.0f} m" if r.get("height_m") is not None else "no shadow")
        st_ = str(r.get("status", ""))
        cls_ = st_.split()[0] if st_ else ""
        col_ = {"likely": (60, 220, 60), "possible": (255, 200, 0), "unlikely": (255, 70, 70), "ok": (255, 255, 0)}.get(cls_, (255, 255, 255))
        dr.rectangle([0, 0, 260, 17], fill=(0, 0, 0)); dr.text((3, 2), lab, fill=(255, 255, 0), font=font)
        if cls_ in ("likely", "possible", "unlikely"):
            dr.rectangle([0, 243, 260, 260], fill=(0, 0, 0)); dr.text((3, 245), st_[:40], fill=col_, font=font)
            dr.rectangle([0, 0, 259, 259], outline=col_, width=3)
        tiles.append(im)
    if tiles:
        cols_, per = 6, 240                                  # JPEG height limit: several sheets of 40 rows
        for k in range(0, len(tiles), per):
            part = tiles[k:k + per]
            sheet = Image.new("RGB", (260 * min(cols_, len(part)), 260 * ((len(part) + cols_ - 1) // cols_)))
            for i, t in enumerate(part):
                sheet.paste(t, ((i % cols_) * 260, (i // cols_) * 260))
            sheet.save(base + ("_review.jpg" if k == 0 else f"_review_{k // per + 1}.jpg"), quality=88)
    # candidate chips (for training) and the clickable review page
    chips = [(str(r["name"]), p["chip"], p["vec"]) for r, p in all_rows if p.get("chip") is not None and p.get("vec") is not None]
    if chips:
        np.savez_compressed(base + "_chips.npz", names=np.array([c[0] for c in chips]), chips=np.array([c[1] for c in chips], np.uint8),
                            vecs=np.array([c[2] for c in chips], np.float32))
    if img is not None and any(p.get("streak") for r, p in all_rows):
        try:
            n_html = write_review_html(all_rows, img, base, os.path.basename(base))
            log(f"Review page: {os.path.basename(base)}_review.html ({n_html} cards) - open it in a browser, mark Yes/No, press 'Save labels'"
                + (" - then TRAIN with the saved CSV (Add file...) to teach the model." if chips else "."))
        except Exception as ex:
            log("Review page could not be written: " + str(ex))
    from collections import Counter
    cnt = Counter(str(r.get("status", "")).split(" - ")[0].split(" / ")[0].split(":")[0] for r, _ in rows)
    log(f"Done: {len(rows)} rows (" + ", ".join(f"{v} {k}" for k, v in cnt.most_common()) + f"). Outputs in {out}")
    log("   " + ", ".join(os.path.basename(base) + s for s in (".csv", "_points.shp", "_shadow_lines.shp", ".kml", "_review.jpg") if os.path.exists(base + s)))


# ======================================================================= wide shadows (buildings, tanks) and lattice towers
def _rotated(img, col, row, az, half):
    a, c0, r0 = img.read(col, row, half)
    if a is None:
        return None
    L = cv2.GaussianBlur(a.mean(0).astype(np.float32), (0, 0), 0.7)
    ang = math.degrees(math.atan2(-math.cos(az * D2R) / img.my, math.sin(az * D2R) / img.mx))
    M = cv2.getRotationMatrix2D((col - c0, row - r0), ang, 1.0)
    Lr = cv2.warpAffine(L, M, (2 * half, 2 * half), flags=cv2.INTER_LINEAR, borderValue=255)
    bx, by = M @ np.array([col - c0, row - r0, 1.0])
    return Lr, bx, by, cv2.invertAffineTransform(M), c0, r0


def wide_shadow(img, col, row, shaz, max_m=120, spread=6, step=2):
    """Building / tank: walk from the object (point on or next to it) along the shadow direction: roof/body (lit),
    then the shadow it casts (dark), then lit ground again. Shadow length = dark run, median of parallel rays."""
    half = int((max_m + 40) / img.pm)
    best = None
    for az in np.arange(shaz - spread, shaz + spread + 0.1, step):
        rr = _rotated(img, col, row, az, half)
        if rr is None:
            return None
        Lr, bx, by, inv, c0, r0 = rr
        ref = float(np.percentile(Lr[max(0, int(by) - int(40 / img.pm)):int(by) + int(40 / img.pm), max(0, int(bx) - int(40 / img.pm)):int(bx) + int(40 / img.pm)], 70))
        thr = min(95.0, 0.6 * ref)
        lens, starts = [], []
        for dy_m in np.arange(-4.0, 4.01, 1.0):
            y = int(round(by + dy_m / img.pm))
            if not (0 <= y < Lr.shape[0]):
                continue
            prof = Lr[y, int(bx):min(Lr.shape[1], int(bx + max_m / img.pm))]
            dark = prof < thr
            # dark runs, bridging gaps under 1 m (cars, kerbs inside the shadow); keep the longest that starts within 45 m
            gap = max(1, int(round(1.0 / img.pm)))
            runs_, i = [], 0
            while i < len(dark):
                if dark[i]:
                    j = i; last = i
                    while j < len(dark) and (dark[j] or (j - last) <= gap):
                        if dark[j]:
                            last = j
                        j += 1
                    runs_.append((i, last + 1)); i = j
                else:
                    i += 1
            runs_ = [(a_, b_) for a_, b_ in runs_ if a_ * img.pm <= 45 and b_ < len(dark) - 2]
            if not runs_:
                continue
            big = [ab for ab in runs_ if (ab[1] - ab[0]) * img.pm >= 3.0]      # first real shadow (rooftop clutter is shorter)
            if not big:
                continue
            i0, i1 = big[0]
            lens.append((i1 - i0) * img.pm); starts.append(i0 * img.pm)
        if len(lens) >= 4:
            L_ = float(np.median(lens)); sp = float(np.percentile(lens, 75) - np.percentile(lens, 25))
            score = len(lens) - sp
            if best is None or score > best["score"]:
                s0 = float(np.median(starts))
                p0 = inv @ np.array([bx + s0 / img.pm, by, 1.0]); p1 = inv @ np.array([bx + (s0 + L_) / img.pm, by, 1.0])
                best = dict(score=score, length_m=L_, spread_m=sp, rays=len(lens), az=float(az), width_m=8.0, start_dist_m=s0,
                            start=(c0 + p0[0], r0 + p0[1]), end=(c0 + p1[0], r0 + p1[1]), contrast=40.0)
    return best


def lattice_tip(img, col, row, shaz, max_m=110, spread=8, step=2):
    """Lattice pylon / tower: its shadow is a triangle - two edges converging from the base to the apex (shadow of the top).
    Fit apex distance and base width to the dark lattice edges."""
    half = int((max_m + 25) / img.pm)
    a, c0, r0 = img.read(col, row, half)
    if a is None:
        return None
    L = a.mean(0).astype(np.float32)
    k = int(round(15.0 / img.pm)) | 1
    bg = cv2.medianBlur(np.clip(L, 0, 255).astype(np.uint8), min(k, 255)).astype(np.float32)
    E = cv2.dilate(np.clip((bg - L - 6) / 25.0, 0, 1).astype(np.float32), np.ones((3, 3), np.uint8))
    best = None; pm = img.pm; t = np.linspace(0.12, 0.97, 40)
    for az in np.arange(shaz - spread, shaz + spread + 0.1, step):
        ang = math.degrees(math.atan2(-math.cos(az * D2R) / img.my, math.sin(az * D2R) / img.mx))
        M = cv2.getRotationMatrix2D((col - c0, row - r0), ang, 1.0)
        Er = cv2.warpAffine(E, M, (2 * half, 2 * half), flags=cv2.INTER_LINEAR, borderValue=0)
        bx, by = M @ np.array([col - c0, row - r0, 1.0])
        lim = 2 * half - 1
        for Lm in np.arange(8.0, max_m, 0.5):
            Lp = Lm / pm; xs = bx + t * Lp
            if xs[-1] >= lim - 1:
                break
            xi = xs.astype(int)
            xb = np.clip((bx + Lp + np.linspace(1.0, 5.0, 8) / pm).astype(int), 0, lim)
            xa = np.clip((bx + Lp - np.linspace(0.5, 3.0, 6) / pm).astype(int), 0, lim)
            beyond = Er[int(by), xb].mean(); apex = Er[int(by), xa].mean()
            for Wm in (5.0, 7.0, 9.0, 11.0, 13.0, 15.0):
                hw = Wm / 2 / pm * (1 - t); out = 2.0 / pm
                yu = np.clip((by - hw).astype(int), 0, lim); yd = np.clip((by + hw).astype(int), 0, lim)
                You = np.clip((by - hw - out).astype(int), 0, lim); Yod = np.clip((by + hw + out).astype(int), 0, lim)
                edge = 0.5 * (Er[yu, xi] + Er[yd, xi]).mean(); outside = 0.5 * (Er[You, xi] + Er[Yod, xi]).mean()
                score = edge - outside + 0.5 * (apex - beyond)
                if best is None or score > best["score"]:
                    inv = cv2.invertAffineTransform(M); tip = inv @ np.array([bx + Lp, by, 1.0])
                    best = dict(score=float(score), length_m=float(Lm), width_m=Wm, az=float(az), start=(col, row),
                                end=(c0 + tip[0], r0 + tip[1]), start_dist_m=0.0, contrast=float(edge * 100))
    return best


def on_roof_area(img, col, row):
    """Area (m2) of the bright, flat patch the point sits on - large = the point is on a building roof."""
    half = int(40 / img.pm)
    a, c0, r0 = img.read(col, row, half)
    if a is None:
        return 0.0
    L = cv2.GaussianBlur(a.mean(0).astype(np.float32), (0, 0), 1.0)
    thr = np.percentile(L, 55)
    m = (L > thr).astype(np.uint8)
    m = cv2.morphologyEx(m, cv2.MORPH_OPEN, np.ones((3, 3), np.uint8))
    n, lab = cv2.connectedComponents(m)
    cx, cy = int(col - c0), int(row - r0)
    rr = max(1, int(3 / img.pm))
    ids = np.unique(lab[max(0, cy - rr):cy + rr + 1, max(0, cx - rr):cx + rr + 1]); ids = ids[ids > 0]
    if len(ids) == 0:
        return 0.0
    return float(max((lab == i).sum() for i in ids) * img.pm * img.pm)


def measure_object(img, col, row, otype, shaz, opt, min_len=4.0, claim=None, tan_el=None):
    """Height-measuring method by object type. Returns (streak dict or None, method).
    Candidates: thin streak (minarets, poles, masts), lattice triangle (pylons, towers), wide shadow (buildings, tanks).
    The type decides the first choice; for an unknown type a large roof under the point means a building. If the first
    choice is clearly below the height the remark states, another method that agrees with it is used (flagged 'verify')."""
    mx = opt.get("max_shadow_m", 80)
    search = opt.get("search_m", 25)
    res = {}
    def thin():
        if "thin" not in res:
            res["thin"] = find_streak(img, col, row, shaz, search, mx, min_len=min_len)
        return res["thin"]
    def lattice():
        if "lattice" not in res:
            t = lattice_tip(img, col, row, shaz, max_m=max(mx, 100))
            res["lattice"] = t if (t is not None and t["score"] > 0.08) else None
        return res["lattice"]
    def wide():
        if "wide" not in res:
            res["wide"] = wide_shadow(img, col, row, shaz, max_m=max(mx, 120))
        return res["wide"]
    names = {"thin": "thin shadow", "lattice": "lattice triangle (pylon/tower)", "wide": "wide shadow (building/tank)"}
    if otype in WIDE_TYPES:
        order = ["wide", "thin"]
    elif otype in LATTICE_TYPES or otype == "tower":
        order = ["thin", "lattice", "wide"]
    elif otype in THIN_TYPES:
        order = ["thin", "lattice"]
    else:                                                    # unknown: roof under the point -> building
        order = ["wide", "thin"] if on_roof_area(img, col, row) > 250 else ["thin", "lattice", "wide"]
    fn = {"thin": thin, "lattice": lattice, "wide": wide}
    first = None
    for k in order:
        s_ = fn[k]()
        if s_ is not None and s_["length_m"] >= 3:
            first = (s_, names[k]); break
    # the remark's height may pick between methods only when the type is known (for unknown objects in built-up areas the
    # lattice / thin search otherwise finds some street edge of the 'right' length - agreement by construction, not evidence)
    if claim and tan_el and otype not in ("unknown", "", None) and (first is None or first[0]["length_m"] * tan_el < 0.85 * claim):
        for k in order:
            s_ = fn[k]()
            if s_ is not None and 0.85 * claim <= s_["length_m"] * tan_el <= 4 * claim:
                return s_, names[k] + " - alternative method agrees with the remark"
    return first if first else (None, names[order[0]])


def sun_for_acquisition(day, tz, lat, lon, detected_az=None):
    """Sun for an imaging satellite pass on a known date. Earth-observation satellites image between about 09:30 and 12:30
    local time: take the time in that window whose shadow direction is closest to the measured one (or 10:45 if none).
    Returns (elevation, shadow azimuth, 'HH:MM', note)."""
    best = None
    for minute in range(9 * 60 + 30, 12 * 60 + 31, 3):
        t_utc = dt.datetime(day.year, day.month, day.day) + dt.timedelta(minutes=minute) - dt.timedelta(hours=tz)
        e_, a_ = sun_position(t_utc, lat, lon)[:2]
        sa = (a_ + 180) % 360
        d_ = abs(wrap180(sa - detected_az)) if detected_az is not None else abs(minute - 645)
        if best is None or d_ < best[0]:
            best = (d_, e_, sa, minute)
    d_, e_, sa, minute = best
    note = ""
    if detected_az is None:
        note = "time assumed 10:45 (no shadow direction measured)"
    elif d_ > 15:
        note = f"measured shadow direction {detected_az:.0f} deg is {d_:.0f} deg off the sun path - sun estimated"
    return e_, sa, f"{minute // 60:02d}:{minute % 60:02d}", note


# ----------------------------------------------------------------------- nDSM heights as points / polygons (shapefile, CSV)
_NDSM_COLS = ("ndsm", "ndsmh", "ndsmm", "ndsmhm", "ndsmhgt", "ndsmheight", "ndsmheightm", "ndsmmax", "maxndsm", "ndsmmaxm", "zmax", "maxz",
              "hmax", "maxheight", "maxhgt", "maxh", "max", "gridcode", "gridcod", "gridval", "value", "val", "dn", "pixelvalue")
                                                     # gridcode / value: ArcGIS Raster to Polygon of the nDSM


def _split_field(path):
    """'file.shp|gridcode' -> ('file.shp', 'gridcode')"""
    p_, _, f_ = str(path or "").partition("|")
    return p_.strip().strip('"'), (f_.strip() or None)


def read_ndsm_vector(path, log=print, field=None):
    """Objects with an nDSM height (points or polygons; shapefile any CRS, CSV, GeoJSON):
    array of (lat, lon, height, footprint m2 - 0 for points) and the height field used. path may end with |FIELD."""
    path, f2 = _split_field(path)
    field = field or f2
    ck = (path, os.path.getmtime(path), field)
    if ck in _NDSM_READ_CACHE:
        return _NDSM_READ_CACHE[ck]
    res = _read_ndsm_vector(path, log, field)
    _NDSM_READ_CACHE.clear(); _NDSM_READ_CACHE[ck] = res
    return res


_NDSM_READ_CACHE = {}


def _read_ndsm_vector(path, log, field):
    ext = os.path.splitext(path)[1].lower()
    rows = []
    if ext in (".geojson", ".json"):
        with open(path, encoding="utf-8-sig") as f:
            fs = __import__('json').load(f).get("features", [])
        names = list((fs[0].get("properties") or {}).keys()) if fs else []
        recs = []
        for ft in fs:
            g_ = ft.get("geometry") or {}
            if g_.get("type") == "Point":
                recs.append((ft.get("properties") or {}, g_["coordinates"][1], g_["coordinates"][0], 0.0))
            elif g_.get("type") in ("Polygon", "MultiPolygon"):
                polys = [g_["coordinates"]] if g_["type"] == "Polygon" else g_["coordinates"]
                ring = np.array(polys[0][0], float)
                recs.append((ft.get("properties") or {}, float(ring[:, 1].mean()), float(ring[:, 0].mean()), _ring_area_m2(ring[:, 0], ring[:, 1])))
    elif ext == ".shp":
        r = shapefile.Reader(path)
        try:
            names = [f_[0] for f_ in r.fields[1:]]
            prj = os.path.splitext(path)[0] + ".prj"
            crs = None
            if os.path.exists(prj):
                wkt = open(prj, errors="replace").read()
                if "PROJCS" in wkt.upper():
                    crs = rasterio.crs.CRS.from_wkt(wkt)
            recs, geo = [], []
            for sr in r.iterShapeRecords():
                pts = sr.shape.points
                if not pts:
                    continue
                geo.append((dict(zip(names, sr.record)), pts, list(sr.shape.parts)))
            # one transform for all vertices
            allx = [p[0] for _, pts, _ in geo for p in pts]; ally = [p[1] for _, pts, _ in geo for p in pts]
            if crs is not None and allx:
                allx, ally = warp_transform(crs, "EPSG:4326", allx, ally)
            i = 0
            for d, pts, parts in geo:
                xs = np.array(allx[i:i + len(pts)], float); ys = np.array(ally[i:i + len(pts)], float); i += len(pts)
                if len(pts) >= 3:
                    end = parts[1] if len(parts) > 1 else len(pts)
                    recs.append((d, float(ys[:end].mean()), float(xs[:end].mean()), _ring_area_m2(xs[:end], ys[:end])))
                else:
                    recs.append((d, float(ys.mean()), float(xs.mean()), 0.0))
        finally:
            r.close()
    else:
        tab, names = read_table_any(path)
        recs = [(d, d["_lat"], d["_lon"], 0.0) for d in tab if "_lat" in d]
    nk = {_nk(f_): f_ for f_ in names}
    col = next((nk[c] for c in _NDSM_COLS + _REF_EXPLICIT + _REF_GENERIC if c in nk), None) or \
        next((f_ for k_, f_ in nk.items() if "ndsm" in k_), None)
    if field:
        col = nk.get(_nk(field))
        if not col:
            raise ValueError(f"{os.path.basename(path)}: field '{field}' not found (fields: {', '.join(names)}).")
    if not col:
        raise ValueError(f"{os.path.basename(path)}: no nDSM height field found (fields: {', '.join(names)}). Name it NDSM_H, or "
                         f"write the field after the file name: {os.path.basename(path)}|FIELD")
    out = [(la, lo, _fnum(d.get(col)), a_) for d, la, lo, a_ in recs if _fnum(d.get(col)) is not None and _fnum(d.get(col)) > 0]
    log(f"nDSM: {len(out)} objects with a height from {os.path.basename(path)} (field '{col}'"
        + (", polygons" if any(o_[3] > 0 for o_ in out) else ", points") + ")")
    return np.array(out, float).reshape(-1, 4), col


def _ring_area_m2(xs, ys):
    lat0 = float(np.mean(ys))
    x = (np.asarray(xs) - xs[0]) * 111320.0 * math.cos(lat0 * D2R); y = (np.asarray(ys) - ys[0]) * 110700.0
    return float(abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) / 2.0)


_NDSM_VEC_CACHE = {}


def is_ndsm_vector(path):
    return _split_field(path)[0].lower().endswith((".shp", ".csv", ".txt", ".geojson", ".json"))


def _grid_index(pk, cell=0.001):
    idx = {}
    for i, (la, lo) in enumerate(zip((pk[:, 0] / cell).astype(np.int64), (pk[:, 1] / cell).astype(np.int64))):
        idx.setdefault((int(la), int(lo)), []).append(i)
    return {k: np.array(v) for k, v in idx.items()}


def ndsm_heights(path, pts, radius_m=15.0):
    """Height above ground from an nDSM raster (DSM - DTM, any CRS): highest cell within radius_m of each point.
    Returns one dict(h, lat, lon) per point (the location of the highest cell) or None outside the raster."""
    from rasterio.warp import transform as _tr
    out = []
    if is_ndsm_vector(path):          # points / polygons with an nDSM height (light peaks, VO features, CSV)
        key = (path, os.path.getmtime(_split_field(path)[0]))
        if key not in _NDSM_VEC_CACHE:
            arr, col = read_ndsm_vector(path)
            if str(col).lower() == "height_m" and str(path).lower().endswith(".geojson"):     # light peaks keep their footprint
                with open(path, encoding="utf-8-sig") as f:
                    fs = [ft for ft in __import__("json").load(f).get("features", []) if (ft.get("geometry") or {}).get("type") == "Point"]
                if len(fs) == len(arr) and fs and "footprint_m2" in (fs[0].get("properties") or {}):
                    arr[:, 3] = [float(ft["properties"].get("footprint_m2") or 0) for ft in fs]
            _NDSM_VEC_CACHE[key] = (arr, _grid_index(arr))
        pk, gi = _NDSM_VEC_CACHE[key]
        big = float(np.sqrt(pk[:, 3].max())) if len(pk) else 0.0
        for p in pts:
            if not len(pk):
                out.append(None); continue
            reach = (radius_m + 0.5 * big) / 110700.0
            c0, c1 = int((p["lat"] - reach) / 0.001), int((p["lat"] + reach) / 0.001)
            r0, r1 = int((p["lon"] - reach * 1.2) / 0.001), int((p["lon"] + reach * 1.2) / 0.001)
            cand = [gi[(a, b)] for a in range(c0 - 1, c1 + 2) for b in range(r0 - 1, r1 + 2) if (a, b) in gi]
            if not cand:
                out.append(None); continue
            cand = np.concatenate(cand)
            d = np.hypot((pk[cand, 0] - p["lat"]) * 110700.0, (pk[cand, 1] - p["lon"]) * 111320.0 * math.cos(p["lat"] * D2R))
            near = cand[d <= radius_m + 0.5 * np.sqrt(pk[cand, 3])]          # polygons: from their edge, not their centre
            if not len(near):
                out.append(None); continue
            k = near[np.argmax(pk[near, 2])]
            out.append(dict(h=float(pk[k, 2]), lat=float(pk[k, 0]), lon=float(pk[k, 1]), foot_m2=float(pk[k, 3])))
        return out
    with rasterio.open(path) as ds:
        crs = ds.crs
        if crs is None:
            raise ValueError("The nDSM raster has no coordinate system.")
        xs, ys = _tr("EPSG:4326", crs, [p["lon"] for p in pts], [p["lat"] for p in pts]) if pts else ([], [])
        if crs.is_geographic:
            pm = abs(ds.transform.a) * 111320.0
        else:
            pm = abs(ds.transform.a) * (crs.linear_units_factor[1] if hasattr(crs, "linear_units_factor") else 1.0)
        rad = max(1, int(math.ceil(radius_m / max(pm, 1e-6))))
        nod = ds.nodata
        sc = (ds.scales or [1.0])[0] or 1.0; of = (ds.offsets or [0.0])[0] or 0.0     # light nDSM: decimetres x 0.1
        for p, x, y in zip(pts, xs, ys):
            r, c = ds.index(x, y)
            if r < -rad or c < -rad or r >= ds.height + rad or c >= ds.width + rad:
                out.append(None); continue
            win = rasterio.windows.Window(c - rad, r - rad, 2 * rad + 1, 2 * rad + 1)
            a = ds.read(1, window=win, boundless=True, fill_value=nod if nod is not None else -9999).astype(np.float64)
            yy, xx = np.mgrid[-rad:rad + 1, -rad:rad + 1]
            ok = (yy ** 2 + xx ** 2 <= rad * rad) & np.isfinite(a) & (a > -1000) & (a < 2000)
            if nod is not None:
                ok &= a != nod
            if not ok.any():
                out.append(None); continue
            a = a * sc + of
            a[~ok] = -1e9
            k = int(np.argmax(a)); rr, cc = divmod(k, a.shape[1])
            hmax = max(0.0, float(a[rr, cc]))
            foot = float(((a >= 0.7 * hmax) & ok).sum()) * pm * pm if hmax > 0 else 0.0
            mx, my = ds.xy(r - rad + rr, c - rad + cc)
            lo, la = _tr(crs, "EPSG:4326", [mx], [my])
            out.append(dict(h=hmax, lat=la[0], lon=lo[0], foot_m2=foot))
    return out


def run_points_service(opt, log=print, progress=lambda f: None, stop=lambda: False):
    """Points spread over a large region, measured from an imagery service: every point gets its own image window,
    acquisition date and sun (grouped per acquisition and ~10 km cell), and a method that fits its object type."""
    pts = read_points(opt["points"])
    log(f"{len(pts)} points; types: " + ", ".join(f"{k} {v}" for k, v in __import__("collections").Counter(p.get("otype", "unknown") for p in pts).most_common()))
    nd = None
    if opt.get("ndsm"):
        opt["ndsm"] = resolve_ndsm(opt["ndsm"], log)
        nd = ndsm_heights(opt["ndsm"], pts, opt.get("ndsm_radius", 15.0))
        log(f"nDSM: height found for {sum(1 for v in nd if v)} of {len(pts)} points (highest cell within {opt.get('ndsm_radius', 15.0):g} m)")
        for p, v in zip(pts, nd):
            p["_ndsm"] = v
    os.makedirs(opt["out_dir"], exist_ok=True)
    if not opt.get("image"):                          # nDSM only: no imagery
        if nd is None:
            raise ValueError("Choose the image (file or service URL) or an nDSM raster.")
        rows = []
        for p in pts:
            v = p.get("_ndsm"); claim = p.get("min_claim")
            row = dict(name=p["name"], type=p.get("otype", ""), claimed_above_m=claim or "", remarks=p.get("text", "")[:120],
                       lat=round(p["lat"], 7), lon=round(p["lon"], 7), dms=f"{dms(p['lon'], 'E', 'W')} {dms(p['lat'], 'N', 'S')}",
                       method="nDSM (highest cell within radius)")
            if v is None:
                row["status"] = "outside the nDSM"
            else:
                row.update(height_m=round(v["h"], 1), height_ft=round(v["h"] * FT, 1), ndsm_height_m=round(v["h"], 1),
                           tip_lat=round(v["lat"], 7), tip_lon=round(v["lon"], 7))
                row["status"] = f"check: nDSM {v['h']:.0f} m, remark says above {claim:.0f} m" if (claim and v["h"] < 0.85 * claim) else "ok"
            rows.append((row, dict(inside=False, streak=None)))
        return _points_service_outputs(rows, [], opt, log)
    src = SecondImage(opt["image"], opt.get("out_dir"), zoom=opt.get("service_zoom", 19), token=opt.get("service_token") or opt.get("second_token"), log=log)
    # image windows around the points: fetched 4 at a time, kept in a temporary folder that is deleted at the end
    # ("keep imagery" keeps them in point_windows)
    import tempfile, shutil
    keep_dir = os.path.join(opt["out_dir"], "point_windows") if opt.get("keep_image") else tempfile.mkdtemp(prefix=".shb_win_", dir=opt["out_dir"])
    os.makedirs(keep_dir, exist_ok=True)
    half_m = max(60.0, opt.get("search_m", 25) + max(opt.get("max_shadow_m", 80), 100) + 20)
    wins = [None] * len(pts)
    log("STEP Downloading image windows around the points")
    from concurrent.futures import ThreadPoolExecutor

    def _get(i):
        p = pts[i]; wp = None; err = None
        try:
            wp = src.window(p["lat"], p["lon"], half_m)
        except Exception as ex:
            err = ex
        zoom = getattr(src, "last_zoom", None) if wp else None
        if wp:
            dst = os.path.join(keep_dir, f"{i:05d}_{re.sub(r'[^A-Za-z0-9_-]', '_', str(p['name']))[:40]}.tif")
            os.replace(wp, dst); wp = dst
        return i, wp, zoom, (src.date(p["lat"], p["lon"]) if wp else ""), err
    try:
        done_n = 0
        with ThreadPoolExecutor(max_workers=4) as ex_:
            futs = [ex_.submit(_get, i) for i in range(len(pts))]
            for f in futs:
                if stop():
                    for g in futs:
                        g.cancel()
                    raise ValueError("Stopped by user.")
                i, wp, zoom, d_, err = f.result()
                if err is not None and done_n == 0:
                    log("  fetch failed: " + str(err))
                pts[i]["_zoom"] = zoom
                wins[i] = (pts[i], wp, d_)
                done_n += 1
                progress(0.5 * done_n / len(pts))
                if done_n % 25 == 0 or done_n == len(pts):
                    log(f"  {done_n} of {len(pts)} windows downloaded")
    finally:
        src.close()
    groups = {}
    opened_ = []
    meta = opt.get("_meta")
    for p, wp, d in wins:
        if wp:
            m_ = meta.at(p["lat"], p["lon"]) if meta else None
            key_ = ("strip " + m_["label"] + f"#{m_['order']}", 0, 0) if m_ else (d, round(p["lat"] / 0.1), round(p["lon"] / 0.1))
            groups.setdefault(key_, []).append((p, wp, d))
    rows = []; tiles = []
    gi = 0; done_ = 0; n_meas = sum(len(v) for v in groups.values()); t0 = time.time(); t_log = t0
    log(f"STEP Measuring heights ({n_meas} points)")
    for (d, _, _), items in groups.items():
        gi += 1
        if stop():
            raise ValueError("Stopped by user.")
        imgs = [(p, Img(wp), wp) for p, wp, _ in items]
        opened_.extend(im for _, im, _ in imgs)
        shaz = opt.get("shadow_az")
        if shaz is None:                                  # shadow direction from up to 5 windows of this acquisition
            azs = [detect_shadow_azimuth(im, [(im.ds.width // 2, im.ds.height // 2)], lambda *a: None) for _, im, _ in imgs[:5]]
            azs = [a for a in azs if a is not None]
            shaz = float(np.median(azs)) if azs else None
        el, src_txt = None, ""
        ms_ = meta.summary_at(items[0][0]["lat"], items[0][0]["lon"]) if meta else None
        if ms_:
            el, src_txt = ms_[0], ms_[2]
            shaz = ms_[1] if ms_[1] is not None else shaz
        elif opt.get("sun_elev") is not None:
            el, src_txt = float(opt["sun_elev"]), "entered by user"
        else:
            mm = re.match(r"(\d{4})(\d{2})(\d{2})", d or "")
            day = dt.date(int(mm.group(1)), int(mm.group(2)), int(mm.group(3))) if mm else opt.get("date")
            if day is not None:
                tz_ = opt.get("tz") if opt.get("tz_fixed") else round(items[0][0]["lon"] / 15.0)    # local solar time zone
                el, sa, tl, note = sun_for_acquisition(day, tz_, items[0][0]["lat"], items[0][0]["lon"], shaz)
                src_txt = f"acquisition {d or day} ~{tl} (UTC{tz_:+.0f}), sun {el:.1f} deg, shadow dir {sa:.0f}" + (f" - {note}" if note else "")
                shaz = sa                                     # search along the sun's real shadow direction
        for p, im, wp in imgs:
            done_ += 1
            progress(0.5 + 0.5 * done_ / max(1, n_meas))
            if time.time() - t_log > 20 or done_ == n_meas:
                t_log = time.time()
                log(f"  all {n_meas} points measured" if done_ == n_meas else
                    f"  {done_} of {n_meas} points measured - about {int((t_log - t0) / done_ * (n_meas - done_) / 60) + 1} min left")
            if stop():
                raise ValueError("Stopped by user.")
            c, r = im.to_pixel(p["lat"], p["lon"])
            st = None; method = ""
            if shaz is not None:
                try:
                    ml = max(4.0, 0.5 * p["min_claim"] / math.tan(el * D2R)) if (p.get("min_claim") and el) else 4.0
                    st, method = measure_object(im, c, r, p.get("otype", "unknown"), shaz, opt, min_len=ml,
                                                claim=p.get("min_claim"), tan_el=math.tan(el * D2R) if el else None)
                except Exception as ex:
                    st, method = None, "error: " + str(ex)[:60]
            row = dict(name=p["name"], type=p.get("otype", ""), claimed_above_m=p.get("min_claim") or "", remarks=p.get("text", "")[:120],
                       lat=round(p["lat"], 7), lon=round(p["lon"], 7), dms=f"{dms(p['lon'], 'E', 'W')} {dms(p['lat'], 'N', 'S')}",
                       acquisition=d, method=method, sun_source=src_txt,
                       pixel_m=round(156543.03 * math.cos(math.radians(p["lat"])) / 2 ** p["_zoom"], 2) if p.get("_zoom") else "")
            if el is None:
                row["status"] = "no sun: service gave no date here - enter sun elevation" if shaz is not None else "no shadow direction"
            elif st is None:
                row["status"] = "no shadow found"
            else:
                h = st["length_m"] * math.tan(el * D2R)
                tl_, tl2 = im.to_latlon(*st["end"])
                row.update(height_m=round(h, 1), height_ft=round(h * FT, 1), shadow_m=round(st["length_m"], 2), shadow_az=round(st["az"], 1),
                           sun_elev=round(el, 2), tip_lat=round(tl_, 7), tip_lon=round(tl2, 7),
                           height_low_m=round(max(0, (st["length_m"] - 1.5) * math.tan((el - 2) * D2R)), 1),
                           height_high_m=round((st["length_m"] + 1.5) * math.tan((el + 2) * D2R), 1))
                claim = p.get("min_claim")
                v = p.get("_ndsm")
                if v is not None:
                    row["shadow_height_m"] = row["height_m"]
                if v is not None and abs(h - v["h"]) <= max(3.0, 0.2 * v["h"]):
                    row["status"] = "ok - shadow and nDSM agree"
                elif v is not None:
                    row["status"] = f"check: shadow {h:.0f} m, nDSM {v['h']:.0f} m"
                elif claim and h < 0.85 * claim:
                    row["status"] = f"check: measured {h:.0f} m, remark says above {claim:.0f} m"
                elif "alternative" in method or "lattice" in method or "wide" in method:
                    row["status"] = "ok - verify (" + method.split(" (")[0] + ")"
                else:
                    row["status"] = "ok"
            v = p.get("_ndsm")
            if v is not None:                         # the nDSM value is the reference height; the shadow is the cross-check
                row.update(ndsm_height_m=round(v["h"], 1), height_m=round(v["h"], 1), height_ft=round(v["h"] * FT, 1))
                if st is None:
                    row["status"] = "ok - nDSM only (no shadow found)"
            rows.append((row, dict(inside=False, streak=None)))
            # review tile
            try:
                half = int(45 / im.pm); a, c0, r0 = im.read(c, r, half)
                if a is not None:
                    T = 260; Z = T / (2 * half)
                    ti = Image.fromarray(np.moveaxis(np.clip(a, 0, 255).astype(np.uint8), 0, -1)).resize((T, T), Image.LANCZOS)
                    dr = ImageDraw.Draw(ti)
                    dr.ellipse([(c - c0) * Z - 5, (r - r0) * Z - 5, (c - c0) * Z + 5, (r - r0) * Z + 5], outline=(255, 0, 255), width=2)
                    if st is not None:
                        dr.line([((st["start"][0] - c0) * Z, (st["start"][1] - r0) * Z), ((st["end"][0] - c0) * Z, (st["end"][1] - r0) * Z)], fill=(0, 255, 255), width=2)
                    dr.rectangle([0, 0, T, 16], fill=(0, 0, 0))
                    dr.text((3, 2), f"{str(p['name'])[:10]} {p.get('otype', '')[:12]} " + (f"{row['height_m']:.0f} m" if row.get("height_m") is not None else "-"), fill=(255, 255, 0))
                    tiles.append(ti)
            except Exception:
                pass
    for p, wp, d in wins:
        if not wp:
            r_ = dict(name=p["name"], type=p.get("otype", ""), status="no imagery from the service here", lat=p["lat"], lon=p["lon"])
            if p.get("_ndsm"):
                r_.update(status="ok - nDSM only (no imagery)", height_m=round(p["_ndsm"]["h"], 1), ndsm_height_m=round(p["_ndsm"]["h"], 1))
            rows.append((r_, dict(inside=False, streak=None)))
    for im in opened_:
        try:
            im.ds.close()
        except Exception:
            pass
    if not opt.get("keep_image"):
        shutil.rmtree(keep_dir, ignore_errors=True)
    return _points_service_outputs(rows, tiles, opt, log)


def _points_service_outputs(rows, tiles, opt, log):
    opt = dict(opt); opt.setdefault("out_name", "obstacle_heights")
    write_outputs(rows, None, opt, None, None, "", log)
    base = os.path.join(opt["out_dir"], opt["out_name"])
    with open(base + ".csv", "w", newline="", encoding="utf-8-sig") as f:      # full table with type / remark / method columns
        cols = ["name", "type", "claimed_above_m", "status", "height_m", "ndsm_height_m", "shadow_height_m", "height_low_m", "height_high_m", "height_ft", "shadow_m", "shadow_az",
                "sun_elev", "acquisition", "pixel_m", "method", "dms", "lat", "lon", "tip_lat", "tip_lon", "remarks", "sun_source"]
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader()
        for r_, _ in rows:
            w.writerow(r_)
    for k in range(0, len(tiles), 240):
        part = tiles[k:k + 240]
        sh = Image.new("RGB", (260 * min(6, len(part)), 260 * ((len(part) + 5) // 6)))
        for i, t_ in enumerate(part):
            sh.paste(t_, ((i % 6) * 260, (i // 6) * 260))
        sh.save(base + ("_review.jpg" if k == 0 else f"_review_{k // 240 + 1}.jpg"), quality=88)
    from collections import Counter
    log("Results: " + ", ".join(f"{v} {k}" for k, v in Counter(r_["status"].split(":")[0].split(" - ")[0] for r_, _ in rows).most_common()))
    return [r_ for r_, _ in rows]


# ======================================================================= shadow lines drawn in Google Earth (no image needed)
def read_lines(path):
    """Paths (LineString) from KML/KMZ, or polylines from a WGS84 shapefile: list of dict(name, coords=[(lat, lon), ...])."""
    out = []
    ext = os.path.splitext(path)[1].lower()
    if ext in (".kml", ".kmz"):
        t = _kml_text(path)
        for pm in re.findall(r"<Placemark[\s\S]*?</Placemark>", t):
            nm = _tag(pm, "name", "") or ""
            for blk in re.findall(r"<LineString>[\s\S]*?<coordinates>([\s\S]*?)</coordinates>", pm):
                cs = [(float(c.split(",")[1]), float(c.split(",")[0])) for c in blk.split() if len(c.split(",")) >= 2]
                if len(cs) >= 2:
                    out.append(dict(name=nm.strip() or f"L{len(out) + 1}", coords=cs))
    elif ext == ".shp":
        prj = os.path.splitext(path)[0] + ".prj"
        if os.path.exists(prj) and "PROJCS" in open(prj).read().upper():
            raise ValueError("The lines shapefile is projected. Export it in WGS 1984 (geographic) first.")
        r = shapefile.Reader(path)
        fl = [f[0] for f in r.fields[1:]]; low = {f.lower(): f for f in fl}
        nf = next((low[k] for k in ("name", "id", "label") if k in low), None)
        for i, sr in enumerate(r.iterShapeRecords(), 1):
            if sr.shape.shapeType in (3, 13, 23) and len(sr.shape.points) >= 2:
                rec = dict(zip(fl, sr.record))
                out.append(dict(name=str(rec.get(nf)) if nf else f"L{i}", coords=[(y, x) for x, y in sr.shape.points]))
    return out


def has_lines(path):
    try:
        return bool(path) and os.path.exists(path) and len(read_lines(path)) > 0
    except Exception:
        return False


def _geo_len_az(la1, lo1, la2, lo2):
    k = 111320.0 * math.cos(math.radians((la1 + la2) / 2))
    dx, dy = (lo2 - lo1) * k, (la2 - la1) * 110700.0
    return math.hypot(dx, dy), (math.degrees(math.atan2(dx, dy)) + 360) % 360


def run_lines(opt, log=print, progress=lambda f: None):
    """Each path = one shadow, drawn from the object base to the shadow tip (Google Earth ruler / Add Path).
    Height = shadow length x tan(sun elevation). Sun: typed elevation; or the imagery date (+ time); with the date only,
    the time is solved from each line's own direction."""
    lines = read_lines(opt["points"])
    if not lines:
        raise ValueError("No paths (lines) found in " + os.path.basename(opt["points"]))
    log(f"{len(lines)} shadow lines from {os.path.basename(opt['points'])}")
    tz = opt.get("tz", 3.0)
    rows = []
    for i, ln in enumerate(lines):
        progress(i / len(lines))
        (la1, lo1), (la2, lo2) = ln["coords"][0], ln["coords"][-1]
        L, az = _geo_len_az(la1, lo1, la2, lo2)
        if len(ln["coords"]) > 2:                              # bent path: follow it
            L = sum(_geo_len_az(*ln["coords"][j], *ln["coords"][j + 1])[0] for j in range(len(ln["coords"]) - 1))
        el, src, note, flip = None, "", "", False
        if opt.get("sun_elev") is not None:
            el, src = float(opt["sun_elev"]), "entered by user (metadata)"
        elif opt.get("date") is not None:
            if opt.get("time") is not None:
                t_utc = dt.datetime.combine(opt["date"], opt["time"]) - dt.timedelta(hours=tz)
                el, sa = sun_position(t_utc, la1, lo1)[:2]
                exp = (sa + 180) % 360
                src = f"date {opt['date']} {opt['time'].strftime('%H:%M')}"
                if abs(wrap180(az - exp)) > 90:
                    flip = True
                if min(abs(wrap180(az - exp)), abs(wrap180(az + 180 - exp))) > 20:
                    note = f" - line direction is {min(abs(wrap180(az - exp)), abs(wrap180(az + 180 - exp))):.0f} deg off the sun's shadow direction"
            else:
                el, tl = elevation_from_date(opt["date"], tz, la1, lo1, az, None)
                if el is None:
                    el2, tl2 = elevation_from_date(opt["date"], tz, la1, lo1, (az + 180) % 360, None)
                    if el2 is not None:
                        el, tl, flip = el2, tl2, True
                src = f"date {opt['date']}, time from line direction ({tl} local)" if el is not None else ""
        if el is None:
            rows.append((dict(name=ln["name"], status="no sun: give the sun elevation or the imagery date", height_m=None, lat=la1, lon=lo1,
                              shadow_m=round(L, 2), shadow_az=round(az, 1)), dict(inside=False, streak=None)))
            continue
        if flip:                                               # drawn tip -> base: swap
            (la1, lo1), (la2, lo2) = (la2, lo2), (la1, lo1); az = (az + 180) % 360
            note = " - drawn tip to base, swapped" + note
        h = L * math.tan(el * D2R)
        lo_, hi_ = (L * 0.98 - 0.5) * math.tan((el - 1) * D2R), (L * 1.02 + 0.5) * math.tan((el + 1) * D2R)
        st = ("ok" if h >= (opt.get("min_height") or 0) else "below minimum height") + note
        rows.append((dict(name=ln["name"], status=st, height_m=round(h, 1), height_low_m=round(max(0, lo_), 1), height_high_m=round(hi_, 1),
                          height_ft=round(h * FT, 1), dms=f"{dms(lo1, 'E', 'W')} {dms(la1, 'N', 'S')}", lat=round(la1, 7), lon=round(lo1, 7),
                          shadow_m=round(L, 2), shadow_az=round(az, 1), sun_elev=round(el, 2), tip_lat=round(la2, 7), tip_lon=round(lo2, 7),
                          sun_source=src), dict(inside=False, streak=None)))
    progress(1.0)
    ok = [r for r, _ in rows if r.get("height_m") is not None]
    log(f"{len(ok)} heights from shadow lines" + (f" (sun {ok[0]['sun_elev']} deg)" if ok and opt.get("sun_elev") is not None else ""))
    opt = dict(opt); opt.setdefault("out_name", "shadow_line_heights")
    write_outputs(rows, None, opt, None, None, "", log)
    return [r for r, _ in rows]


# ======================================================================= learned shadow classifier
CHIP_U0, CHIP_U1, CHIP_V, CHIP_RES = -12.0, 36.0, 8.0, 0.5         # chip: 12 m before the shadow start to 36 m after, +-8 m across
CHIP_W, CHIP_H = int((CHIP_U1 - CHIP_U0) / CHIP_RES), int(2 * CHIP_V / CHIP_RES)


def make_chip(img, start, end, width):
    """Shadow-aligned image chip (shadow points right), 0.5 m pixels, RGB + streak mask. uint8 (32, 96, 4)."""
    sc, sr = start; ec, er = end
    vx, vy = ec - sc, er - sr; n = math.hypot(vx, vy) or 1.0
    ux, uy = vx / n, vy / n
    s = CHIP_RES / img.pm
    half = int(45 / img.pm)
    a, x0, y0 = img.read(sc, sr, half)
    if a is None:
        return None
    rgb = np.moveaxis(np.clip(a, 0, 255), 0, -1).astype(np.float32)
    M = np.array([[ux * s, -uy * s, (sc - x0) + ux * CHIP_U0 / img.pm + uy * CHIP_V / img.pm],
                  [uy * s, ux * s, (sr - y0) + uy * CHIP_U0 / img.pm - ux * CHIP_V / img.pm]], np.float32)
    c = cv2.warpAffine(rgb, M, (CHIP_W, CHIP_H), flags=cv2.WARP_INVERSE_MAP | cv2.INTER_LINEAR, borderValue=(255, 255, 255))
    m = np.zeros((CHIP_H, CHIP_W), np.uint8)
    L = n * img.pm
    i0, i1 = int(-CHIP_U0 / CHIP_RES), int(min(CHIP_W - 1, (L - CHIP_U0) / CHIP_RES))
    hw = max(1, int(round(width / 2 / CHIP_RES)))
    m[CHIP_H // 2 - hw:CHIP_H // 2 + hw + 1, i0:i1 + 1] = 255
    return np.dstack([c.astype(np.uint8), m])


def chip_vector(ch, length, width, contrast, dist):
    """Feature vector: normalised grey thumbnail + gradient-orientation histograms + shape numbers."""
    g = ch[:, :, :3].astype(np.float32).mean(2)
    g = (g - g.mean()) / (g.std() + 8.0)
    thumb = cv2.resize(g, (CHIP_W // 2, CHIP_H // 2), interpolation=cv2.INTER_AREA).ravel()
    gx = cv2.Sobel(g, cv2.CV_32F, 1, 0, ksize=3); gy = cv2.Sobel(g, cv2.CV_32F, 0, 1, ksize=3)
    mag = np.hypot(gx, gy); ang = (np.degrees(np.arctan2(gy, gx)) % 180.0)
    b = np.minimum((ang / 20.0).astype(int), 8)
    hog = []
    for cy in range(0, CHIP_H, 8):
        for cx in range(0, CHIP_W, 8):
            h = np.bincount(b[cy:cy + 8, cx:cx + 8].ravel(), weights=mag[cy:cy + 8, cx:cx + 8].ravel(), minlength=9)
            hog.append(h / (np.linalg.norm(h) + 1e-3))
    raw = ch[:, :, :3].astype(np.float32).mean(2)
    yc = CHIP_H // 2; hw = max(1, int(round(width / 2 / CHIP_RES)))
    cols = np.nonzero(ch[:, :, 3].max(0))[0]
    i0, i1 = (cols.min(), cols.max()) if len(cols) else (24, 30)
    up = raw[max(0, yc - hw - 5):yc - hw - 1, i0:i1 + 1].mean() if yc - hw - 1 > 0 else 128
    dn = raw[yc + hw + 2:yc + hw + 6, i0:i1 + 1].mean()
    beyond = (raw[yc - 1:yc + 2, min(CHIP_W - 1, i1 + 3):min(CHIP_W, i1 + 15)] < 95).mean() if i1 + 4 < CHIP_W else 0.0
    before = (raw[yc - 1:yc + 2, max(0, i0 - 10):max(1, i0 - 2)] < 95).mean()
    sc = np.array([length / 30.0, width / 3.0, contrast / 60.0, dist / 30.0, up / 255.0, dn / 255.0, abs(up - dn) / 255.0,
                   beyond, before, min(length, 60) ** 0.5 / 8.0], np.float32)
    return np.concatenate([thumb, np.concatenate(hog), sc]).astype(np.float32)


def train_classifier(X, y, l2=None, iters=600, log=print, weights=None):
    """L2-regularised logistic regression (numpy, Adam). Returns model dict. Positives are up-weighted to balance.
    weights: trust per example (your newest reviews count more, never-reviewed starter examples less).
    'likely' = top 10% of candidate scores, 'possible' = next 10%, the rest hidden; the log reports how many of your confirmed
    and rejected examples each class keeps (cross-validated)."""
    X = np.asarray(X, np.float32); y = np.asarray(y, np.float32)
    mu = X.mean(0); sd = X.std(0) + 1e-3
    Z = (X - mu) / sd
    tw = np.ones(len(y), np.float32) if weights is None else np.asarray(weights, np.float32)
    wpos = (tw * (1 - y)).sum() / max(1e-6, (tw * y).sum())
    sw = (np.where(y > 0, wpos, 1.0) * tw).astype(np.float32); sw /= sw.mean()

    def fit(Zt, yt, swt, lam):
        w = np.zeros(Zt.shape[1], np.float32); b = 0.0
        m1 = np.zeros_like(w); v1 = np.zeros_like(w); mb = vb = 0.0
        for t in range(1, iters + 1):
            p = 1 / (1 + np.exp(-np.clip(Zt @ w + b, -30, 30)))
            g = (p - yt) * swt
            gw = Zt.T @ g / len(yt) + lam * w; gb = g.mean()
            m1 = 0.9 * m1 + 0.1 * gw; v1 = 0.999 * v1 + 0.001 * gw * gw
            mb = 0.9 * mb + 0.1 * gb; vb = 0.999 * vb + 0.001 * gb * gb
            lr = 0.01
            w -= lr * (m1 / (1 - 0.9 ** t)) / (np.sqrt(v1 / (1 - 0.999 ** t)) + 1e-8)
            b -= lr * (mb / (1 - 0.9 ** t)) / (np.sqrt(vb / (1 - 0.999 ** t)) + 1e-8)
        return w, b

    def auc(sc, yt):
        P = sc[yt > 0]; N = sc[yt == 0]
        if len(P) == 0 or len(N) == 0:
            return float("nan")
        r = np.argsort(np.argsort(np.concatenate([P, N])))
        return float((r[:len(P)].sum() - len(P) * (len(P) - 1) / 2) / (len(P) * len(N)))

    rng = np.random.default_rng(0)
    folds = rng.permutation(len(y)) % 5
    cv = {}
    for lam in ([l2] if l2 else [0.3, 0.1, 0.03, 0.01]):
        sc = np.zeros(len(y), np.float32)
        for f in range(5):
            tr, te = folds != f, folds == f
            w, b = fit(Z[tr], y[tr], sw[tr], lam)
            sc[te] = Z[te] @ w + b
        cv[lam] = auc(sc, y)
    lam = max(cv, key=lambda k: (cv[k] if cv[k] == cv[k] else -1))
    sc = np.zeros(len(y), np.float32)
    for f in range(5):
        tr, te = folds != f, folds == f
        w, b = fit(Z[tr], y[tr], sw[tr], lam)
        sc[te] = Z[te] @ w + b
    # thresholds from out-of-fold scores. The examples are mostly candidates as the search produces them, so their score
    # spread stands for a real run: 'likely' = the top 10% of candidates, 'possible' = the next 10%; the rest is hidden.
    t_l = float(np.percentile(sc, 90)); t_p = float(np.percentile(sc, 80))
    r_l = float((sc[y > 0] >= t_l).mean()) if y.sum() else 0.0
    r_p = float((sc[y > 0] >= t_p).mean()) if y.sum() else 0.0
    rev_n = (tw >= 1) & (y == 0)
    f_l = float((sc[rev_n] >= t_l).mean()) if rev_n.any() else 0.0
    f_p = float((sc[rev_n] >= t_p).mean()) if rev_n.any() else 0.0
    p_l = float(((sc >= t_l) & (y > 0)).sum() / max(1, (sc >= t_l).sum()))
    p_p = float(((sc >= t_p) & (y > 0)).sum() / max(1, (sc >= t_p).sum()))
    log(f"Expected (cross-validated): 'likely' keeps {100 * r_l:.0f}% of the real objects you confirmed and {100 * f_l:.0f}% of the candidates "
        f"you rejected; 'possible' adds up to {100 * r_p:.0f}% / {100 * f_p:.0f}%; everything else is hidden as 'unlikely'.")
    if r_l < 0.6 or f_l > 0.15:
        log("  The model still confuses real objects with look-alikes (mostly shadow strips along building walls). Reviewing more "
            "candidates - 100+ Yes and 100+ No from your own imagery - is what improves it. See the training report.")
    w, b = fit(Z, y, sw, lam)
    log(f"Trained on {int(y.sum())} confirmed / {int(len(y) - y.sum())} rejected examples; cross-validated AUC "
        + ", ".join(f"{cv[k]:.2f} (l2={k})" for k in cv) + f"; using l2={lam}")
    return dict(w=w, b=np.float32(b), mu=mu, sd=sd, n_pos=int(y.sum()), n_neg=int(len(y) - y.sum()), cv_auc=np.float32(cv[lam]),
                t_likely=np.float32(t_l), t_possible=np.float32(t_p), p_likely=np.float32(p_l), r_likely=np.float32(r_l),
                p_possible=np.float32(p_p), r_possible=np.float32(r_p), f_likely=np.float32(f_l), f_possible=np.float32(f_p),
                cv_scores=sc.astype(np.float32))


def _model_dirs():
    """Where trained models live: next to the program (shared), the user's folder, then the built-in starter model."""
    return [os.path.dirname(os.path.abspath(sys.argv[0])), os.path.join(os.path.expanduser("~"), "ShadowHeightBatch"),
            os.path.dirname(os.path.abspath(__file__))]


def model_path_default():
    for d in _model_dirs():
        f = os.path.join(d, "shadow_model.npz")
        if os.path.exists(f):
            return f
    return None


def model_save_dir():
    for d in _model_dirs()[:2]:
        try:
            os.makedirs(d, exist_ok=True)
            t = os.path.join(d, ".write_test"); open(t, "w").write("x"); os.remove(t)
            return d
        except Exception:
            continue
    return os.getcwd()


def load_model(path=None):
    path = path or model_path_default()
    if not path or not os.path.exists(path):
        return None
    z = np.load(path)
    return {k: z[k] for k in z.files}


def model_score(model, vec):
    """Raw model score (log-odds). Compare with model['t_likely'] / model['t_possible']."""
    zz = (vec - model["mu"]) / model["sd"]
    return float(zz @ model["w"] + model["b"])


def model_prob(model, vec):
    return float(1 / (1 + math.exp(-max(-30.0, min(30.0, model_score(model, vec))))))


def model_class(model, score):
    if score >= float(model["t_likely"]):
        return "likely"
    if score >= float(model["t_possible"]):
        return "possible"
    return "unlikely"


def _read_table(path):
    """Rows of a CSV saved by the review page, Excel (comma / semicolon / tab, UTF-8 / UTF-16 / ANSI) or a text editor."""
    raw = open(path, "rb").read()
    for enc in (("utf-16",) if raw[:2] in (b"\xff\xfe", b"\xfe\xff") or raw[1:200:2].count(0) > 50 else ()) + ("utf-8-sig", "cp1252", "cp1256", "latin-1"):
        try:
            text = raw.decode(enc)
            if "\x00" in text:
                continue
            break
        except Exception:
            continue
    first = text.splitlines()[0] if text.strip() else ""
    delim = max((",", ";", "\t"), key=lambda d: first.count(d))
    rd = csv.DictReader(io.StringIO(text), delimiter=delim)
    return [{(k or "").strip().lower(): (v or "").strip() for k, v in r.items()} for r in rd], [(f or "").strip().lower() for f in (rd.fieldnames or [])]


def _norm_label(v):
    v = str(v or "").strip().lower()
    if v in ("y", "yes", "1", "true", "ok", "correct", "minaret", "tower", "pylon", "pole", "correct "):
        return 1
    if v in ("n", "no", "0", "false", "wrong", "x", "not", "incorrect"):
        return 0
    return None


def is_labels_file(path):
    """A review-page export / labelled results table: has 'name' and 'label' (or 'confirm') columns."""
    try:
        _, flds = _read_table(path)
        return "name" in flds and ("label" in flds or "confirm" in flds)
    except Exception:
        return False


def read_labels(folder, vecs=None):
    """Labels Y/N per candidate name from review-page exports (*_labels.csv) or the 'confirm' column of the results CSV/DBF.
    folder may also be one CSV file. Vectors embedded in the export (column 'vec') are put into vecs (name -> vector)."""
    import base64
    lab = {}
    files = [folder] if os.path.isfile(folder) else [os.path.join(folder, fn) for fn in sorted(os.listdir(folder))]
    for f in files:
        fn = os.path.basename(f)
        if fn.lower().endswith(".csv"):
            try:
                rows_, flds = _read_table(f)
                key = "label" if "label" in flds else "confirm" if "confirm" in flds else None
                if not key or "name" not in flds:
                    continue
                for r in rows_:
                    v = _norm_label(r.get(key))
                    if v is not None and r.get("name"):
                        lab[r["name"]] = v
                        if vecs is not None and r.get("vec"):
                            try:
                                vecs[r["name"]] = np.frombuffer(base64.b64decode(r["vec"]), np.float16).astype(np.float32)
                            except Exception:
                                pass
            except Exception:
                pass
        elif fn.lower().endswith("_points.dbf"):
            try:
                rd = shapefile.Reader(dbf=open(f, "rb"))
                names = [fd[0].upper() for fd in rd.fields[1:]]
                if "CONFIRM" in names and "NAME" in names:
                    for rec in rd.records():
                        d = dict(zip(names, rec))
                        v = _norm_label(d.get("CONFIRM"))
                        if v is not None:
                            lab[str(d["NAME"]).strip()] = v
            except Exception:
                pass
    return lab


def _find_chips(start, names):
    """The *_chips.npz written with these candidates: in the folder, else up to two folders up and their sub-folders."""
    seen = set(); cands = []
    base = start if os.path.isdir(start) else os.path.dirname(start)
    roots = [base, os.path.dirname(base), os.path.dirname(os.path.dirname(base))]
    for rt in roots:
        if not rt or not os.path.isdir(rt):
            continue
        for dp, dn, fns in os.walk(rt):
            if dp[len(rt):].count(os.sep) > 2:
                dn[:] = []; continue
            for fn in fns:
                if fn.endswith("_chips.npz"):
                    f = os.path.join(dp, fn)
                    if f not in seen:
                        seen.add(f); cands.append(f)
    # names repeat between runs (MNR-0001 ...): most names in common, then the run made last before the labels were saved
    want = set(names); t_lab = os.path.getmtime(start) if os.path.isfile(start) else time.time()
    scored = []
    for f in cands:
        try:
            nn = set(str(x) for x in np.load(f, allow_pickle=False)["names"])
        except Exception:
            continue
        k = len(nn & want)
        if k:
            dtm = t_lab - os.path.getmtime(f)
            scored.append((k, dtm >= 0, -abs(dtm), f))
    return [max(scored)[3]] if scored else []


def run_train(folders, log=print, model_out=None):
    """Learn from confirmed (Y) / rejected (N) candidates in one or more result folders; adds to earlier training data."""
    md = os.path.dirname(model_out) if model_out else model_save_dir()
    data_f = os.path.join(md, "shadow_training_data.npz")
    keys, X, y = [], [], []
    src = data_f if os.path.exists(data_f) else None
    if src is None:                                   # start from the built-in starter examples
        for d in _model_dirs()[2:]:
            f = os.path.join(d, "shadow_training_data.npz")
            if os.path.exists(f):
                src = f
    if src:
        z = np.load(src, allow_pickle=False)
        keys, X, y = list(z["keys"]), list(z["X"]), list(z["y"])
        log(f"Earlier training data: {int(np.sum(y))} confirmed / {len(y) - int(np.sum(y))} rejected ({os.path.basename(src)})")
    index = {k: i for i, k in enumerate(keys)}
    added = 0
    dim = len(X[0]) if len(X) else None
    new_keys = set(); chips_ = {}; meta_ = {}
    for folder in folders:
        if not os.path.exists(folder):
            log(f"  {folder}: not found - skipped"); continue
        emb = {}
        lab = read_labels(folder, emb)
        for lf in ([folder] if os.path.isfile(folder) else [os.path.join(folder, f_) for f_ in os.listdir(folder)
                                                            if f_.lower().endswith(("_picks.csv", "_labels.csv"))]):
            try:
                write_confirmed(lf, log)
            except Exception as ex:
                log(f"  (confirmed results not written from {os.path.basename(lf)}: {ex})")
        if not lab:
            log(f"  {folder}: no labels found - it needs the CSV saved with 'Save labels' on the review page (columns name,label), "
                "or the results CSV with the 'confirm' column filled with Y/N - skipped"); continue
        vecs = {nm: v for nm, v in emb.items() if dim is None or len(v) == dim}
        src_ = "labels file" if vecs else ""
        missing = [nm for nm in lab if nm not in vecs]
        if missing:                                   # older review pages: vectors are in the run's *_chips.npz
            fdir = folder if os.path.isdir(folder) else os.path.dirname(folder)
            npzs = [os.path.join(fdir, f) for f in os.listdir(fdir) if f.endswith("_chips.npz")] or _find_chips(folder, missing)
            for f in npzs:
                z = np.load(f, allow_pickle=False)
                zc = z["chips"] if "chips" in z.files else None
                for j_, (nm, vec) in enumerate(zip(z["names"], z["vecs"])):
                    nm = str(nm)
                    if nm in lab and nm not in vecs:
                        vecs[nm] = vec
                        if zc is not None:
                            chips_[f"{os.path.abspath(folder)}|{nm}"] = zc[j_]
            if npzs:
                src_ = (src_ + " + " if src_ else "") + ", ".join(os.path.basename(f) for f in npzs)
        if not vecs:
            log(f"  {folder}: {len(lab)} labels read, but the candidates' shadow pictures (<name>_chips.npz) were not found. Put the "
                "labels CSV into the output folder of the run that made the review page (where <name>_chips.npz is) - skipped"); continue
        for nm, vec in vecs.items():
            k = f"{os.path.abspath(folder)}|{nm}"
            new_keys.add(k); meta_[k] = (os.path.basename(folder.rstrip("/\\")), nm)
            if k in index:
                X[index[k]] = vec; y[index[k]] = lab[nm]
            else:
                index[k] = len(keys); keys.append(k); X.append(vec); y.append(lab[nm]); added += 1
        dim = dim or len(next(iter(vecs.values())))
        nl = [lab[nm] for nm in vecs]
        log(f"  {folder}: {sum(nl)} confirmed, {len(nl) - sum(nl)} rejected used ({src_})"
            + (f"; {len(lab) - len(vecs)} labels had no matching candidate" if len(lab) > len(vecs) else ""))
    y = np.array(y, np.float32)
    if y.sum() < 5 or (len(y) - y.sum()) < 5:
        raise ValueError("Need at least 5 confirmed and 5 rejected examples to train.")
    # trust: the reviews just added count 3x (your imagery, your eye), starter examples nobody reviewed count 0.3x
    wts = np.array([3.0 if k in new_keys else (0.3 if (str(k).startswith("starter") and yy == 0) else 1.0) for k, yy in zip(keys, y)], np.float32)
    model = train_classifier(np.array(X, np.float32), y, log=log, weights=wts)
    out = model_out or os.path.join(md, "shadow_model.npz")
    np.savez_compressed(out, **model)
    try:
        rep_ = write_training_report(model, np.array(X, np.float32), y, keys, new_keys, chips_, meta_, os.path.join(md, "training_report.html"))
        log(f"Training report: {rep_} - shows what the model still gets wrong among your reviews (open it in a browser).")
    except Exception as ex:
        log(f"  (training report not written: {ex})")
    np.savez_compressed(data_f, keys=np.array(keys), X=np.array(X, np.float32), y=y)
    log(f"Model saved: {out}  ({added} new examples). Automatic modes use it from now on. "
        f"Share it with colleagues by copying shadow_model.npz next to their ShadowHeightBatch.exe.")
    return out


def write_training_report(model, X, y, keys, new_keys, chips, meta, path):
    """HTML page: expected quality and the reviewed candidates the model still disagrees with (cross-validated)."""
    import base64, html as _html
    sc = np.asarray(model["cv_scores"]); tl, tp_ = float(model["t_likely"]), float(model["t_possible"])
    idx = [i for i, k in enumerate(keys) if k in new_keys] or [i for i, k in enumerate(keys) if not str(k).startswith("starter")]

    def pic(i):
        ch = chips.get(keys[i])
        if ch is not None:
            im = Image.fromarray(np.asarray(ch)[:, :, :3].astype(np.uint8))
        else:                                           # no picture saved: the grey thumbnail inside the feature vector
            t = np.asarray(X[i][:(CHIP_W // 2) * (CHIP_H // 2)]).reshape(CHIP_H // 2, CHIP_W // 2)
            im = Image.fromarray(np.clip(128 + 45 * t, 0, 255).astype(np.uint8))
        im = im.resize((CHIP_W * 3, CHIP_H * 3), Image.LANCZOS); b = io.BytesIO(); im.save(b, "JPEG", quality=80)
        return base64.b64encode(b.getvalue()).decode()

    def cls(v):
        return "likely" if v >= tl else "possible" if v >= tp_ else "hidden"
    groups = [("Confirmed by you, but the model would HIDE them (missed objects)", [i for i in idx if y[i] > 0 and sc[i] < tp_]),
              ("Rejected by you, but the model would still show them as LIKELY (false alarms)", [i for i in idx if y[i] == 0 and sc[i] >= tl]),
              ("Rejected by you, shown as POSSIBLE", [i for i in idx if y[i] == 0 and tp_ <= sc[i] < tl]),
              ("Agrees with you", [i for i in idx if (y[i] > 0 and sc[i] >= tp_) or (y[i] == 0 and sc[i] < tp_)])]
    n_y = int(sum(y[i] for i in idx)); n_n = len(idx) - n_y
    hit = sum(1 for i in idx if (y[i] > 0) == (sc[i] >= tp_))
    h = [f"""<!doctype html><html><head><meta charset="utf-8"><title>Training report</title><style>
body{{font-family:Segoe UI,Arial,sans-serif;background:#1d1f22;color:#eee;margin:16px}} h2{{margin-top:28px}}
.c{{display:inline-block;margin:6px;background:#2b2e33;padding:6px;border-radius:6px;font-size:12px;vertical-align:top}}
.c img{{display:block}} .y{{color:#6f6}} .n{{color:#f77}} table td{{padding:2px 10px}}</style></head><body>
<h1>Training report - {dt.datetime.now():%Y-%m-%d %H:%M}</h1>
<table><tr><td>Examples in the model</td><td>{int(y.sum())} confirmed / {int(len(y) - y.sum())} rejected</td></tr>
<tr><td>Your reviews in this training</td><td>{n_y} confirmed / {n_n} rejected</td></tr>
<tr><td>Cross-validated AUC (0.5 = guessing, 1 = perfect)</td><td>{float(model['cv_auc']):.2f}</td></tr>
<tr><td>'likely' keeps</td><td>{100 * float(model['r_likely']):.0f}% of the objects you confirmed, {100 * float(model['f_likely']):.0f}% of the candidates you rejected</td></tr>
<tr><td>'likely' + 'possible' keep</td><td>{100 * float(model['r_possible']):.0f}% of confirmed, {100 * float(model['f_possible']):.0f}% of rejected</td></tr>
<tr><td>Model agrees with your reviews</td><td>{hit} of {len(idx)} ({100 * hit / max(1, len(idx)):.0f}%) - each judged by a model that did not see it</td></tr></table>
<p>Pictures: the shadow runs left to right; the object stands at its left end (magenta marks where saved pictures exist).
The groups below show where the model still differs from you. Typical false alarms are dark strips along a building wall
and gaps between buildings - review more of those (No) and more real objects (Yes); 100+ of each makes a clear difference.</p>"""]
    for title, ids in groups:
        h.append(f"<h2>{_html.escape(title)}: {len(ids)}</h2>")
        for i in sorted(ids, key=lambda i: -sc[i])[:300]:
            fo, nm = meta.get(keys[i], ("", str(keys[i]).split("|")[-1]))
            h.append(f'<div class="c"><img src="data:image/jpeg;base64,{pic(i)}"><span class="{"y" if y[i] > 0 else "n"}">'
                     f'{_html.escape(nm)} - you: {"YES" if y[i] > 0 else "NO"}</span><br>model: {cls(sc[i])} ({sc[i]:.2f}) {_html.escape(fo)}</div>')
    h.append("</body></html>")
    open(path, "w", encoding="utf-8").write("".join(h))
    return path


PICK_COLORS = [(255, 230, 0), (0, 230, 255), (255, 60, 255), (255, 140, 0)]


def write_pick_html(rows, img, base, title):
    """Minaret review in one click per mosque: each card shows the mosque with its best candidates numbered 1-4 in colour.
    Press the number of the real minaret shadow, or 0 if none is right. 'Save picks' downloads <name>_picks.csv - TRAIN
    with it: the picked shadows become the confirmed results (<name>_picks_confirmed.csv/.shp/.kml) and the model learns
    from every pick (picked = Yes, the others at that mosque = No)."""
    import base64, html as _html, json as _json
    groups = {}
    for r, p in rows:
        if p.get("streak") is not None and r.get("mosque") is not None:
            groups.setdefault(r["mosque"], []).append((r, p))
    cards = []
    for mid, lst in groups.items():
        lst.sort(key=lambda t: -(t[1]["streak"].get("mscore", -99.0)))
        lst = lst[:4]
        r0_ = lst[0][0]
        mc, mr = img.to_pixel(float(r0_["mosque_lat"]), float(r0_["mosque_lon"]))
        xs_ = [mc] + [v for _, p in lst for v in (p["streak"]["start"][0], p["streak"]["end"][0])]
        ys_ = [mr] + [v for _, p in lst for v in (p["streak"]["start"][1], p["streak"]["end"][1])]
        cx, cy = (min(xs_) + max(xs_)) / 2, (min(ys_) + max(ys_)) / 2
        half = int(max(max(xs_) - min(xs_), max(ys_) - min(ys_)) / 2 + 15 / img.pm)
        half = max(half, int(45 / img.pm))
        a, c0, rr0 = img.read(cx, cy, half)
        if a is None:
            continue
        T = 460; Z = T / (2 * half)
        im = Image.fromarray(np.moveaxis(np.clip(a, 0, 255).astype(np.uint8), 0, -1)).resize((T, T), Image.LANCZOS)
        dr = ImageDraw.Draw(im)
        dr.line([((mc - c0) * Z - 7, (mr - rr0) * Z), ((mc - c0) * Z + 7, (mr - rr0) * Z)], fill=(255, 255, 255), width=2)
        dr.line([((mc - c0) * Z, (mr - rr0) * Z - 7), ((mc - c0) * Z, (mr - rr0) * Z + 7)], fill=(255, 255, 255), width=2)
        cands = []
        for k, (r, p) in enumerate(lst):
            st_ = p["streak"]; col = PICK_COLORS[k]
            x0, y0 = (st_["start"][0] - c0) * Z, (st_["start"][1] - rr0) * Z; x1, y1 = (st_["end"][0] - c0) * Z, (st_["end"][1] - rr0) * Z
            dr.line([(x0, y0), (x1, y1)], fill=col, width=2)
            dr.ellipse([x0 - 5, y0 - 5, x0 + 5, y0 + 5], outline=col, width=2)
            tx, ty = x0 + 7, y0 - 7
            dr.rectangle([tx - 1, ty - 1, tx + 9, ty + 11], fill=(0, 0, 0)); dr.text((tx + 1, ty), str(k + 1), fill=col)
            vec_ = p.get("vec")
            cands.append(dict(name=str(r["name"]), h=r.get("height_m"), st=str(r.get("status", ""))[:40], lat=r.get("lat"), lon=r.get("lon"),
                              tlat=r.get("tip_lat"), tlon=r.get("tip_lon"), az=r.get("shadow_az"), el=r.get("sun_elev"),
                              v=base64.b64encode(np.asarray(vec_, np.float16).tobytes()).decode() if vec_ is not None else ""))
        b1 = io.BytesIO(); im.save(b1, "JPEG", quality=82)
        cards.append(dict(m=int(mid), mlat=r0_["mosque_lat"], mlon=r0_["mosque_lon"], img=base64.b64encode(b1.getvalue()).decode(), c=cands))
    if not cards:
        return None
    key = os.path.basename(base)
    page = """<!doctype html><html><head><meta charset="utf-8"><title>%TITLE% - pick the minaret</title><style>
body{font-family:Segoe UI,Arial,sans-serif;background:#1d1f22;color:#eee;margin:0}
#top{position:sticky;top:0;background:#111;padding:8px 14px;z-index:2} button{margin:0 3px;padding:4px 10px}
.card{display:inline-block;vertical-align:top;margin:8px;background:#2b2e33;border:3px solid #2b2e33;border-radius:8px;padding:6px;width:466px}
.card.cur{border-color:#fff} .card.done{opacity:.55} .card img{display:block}
.opt{display:inline-block;margin:3px 4px 0 0;padding:2px 7px;border-radius:4px;cursor:pointer;background:#3a3e44;font-size:13px}
.opt.sel{outline:3px solid #fff}</style></head><body>
<div id="top"><b>%TITLE%</b> - click a card (or use arrows), then press <b>1-4</b> for the real minaret shadow (colour = number),
<b>0</b> if none is right. <span id="cnt"></span>
<button onclick="save()">Save picks</button> <span style="color:#aaa">then TRAIN with the saved %KEY%_picks.csv</span></div>
<div id="cards"></div><script>
const D=%DATA%; const COL=["#ffe600","#00e6ff","#ff3cff","#ff8c00"];
let P=JSON.parse(localStorage.getItem("shb_pick_%KEY%")||"{}"); let cur=0;
function draw(){const w=document.getElementById("cards"); w.innerHTML="";
D.forEach((d,i)=>{const e=document.createElement("div"); e.className="card"+(i==cur?" cur":"")+((d.m in P)?" done":""); e.id="c"+i;
let h='<img src="data:image/jpeg;base64,'+d.img+'" width=460 height=460><div>Mosque '+d.m+': ';
d.c.forEach((c,k)=>{h+='<span class="opt'+(P[d.m]==k+1?' sel':'')+'" style="color:'+COL[k]+'" onclick="pick('+i+','+(k+1)+')">'+(k+1)+': '+c.h+' m</span>'});
h+='<span class="opt'+(P[d.m]===0?' sel':'')+'" onclick="pick('+i+',0)">0: none</span></div>'; e.innerHTML=h;
e.onclick=()=>{cur=i; mark()}; w.appendChild(e)}); cnt()}
function mark(){D.forEach((d,i)=>{const e=document.getElementById("c"+i); e.className="card"+(i==cur?" cur":"")+((d.m in P)?" done":"")})}
function cnt(){document.getElementById("cnt").textContent=Object.keys(P).length+" of "+D.length+" mosques done"}
function pick(i,k){const d=D[i]; if(k>d.c.length) return; P[d.m]=k; localStorage.setItem("shb_pick_%KEY%",JSON.stringify(P));
draw(); cur=Math.min(D.length-1,i+1); mark(); document.getElementById("c"+cur).scrollIntoView({block:"center"})}
document.addEventListener("keydown",ev=>{if(ev.key>="0"&&ev.key<="4"){pick(cur,parseInt(ev.key))}
else if(ev.key=="ArrowRight"||ev.key=="ArrowDown"){cur=Math.min(D.length-1,cur+1);mark();document.getElementById("c"+cur).scrollIntoView({block:"center"})}
else if(ev.key=="ArrowLeft"||ev.key=="ArrowUp"){cur=Math.max(0,cur-1);mark();document.getElementById("c"+cur).scrollIntoView({block:"center"})}});
function save(){let t="name,label,pick,mosque,height_m,lat,lon,tip_lat,tip_lon,shadow_az,sun_elev,vec\\n";
D.forEach(d=>{if(!(d.m in P))return; d.c.forEach((c,k)=>{const y=(P[d.m]==k+1);
t+=c.name+","+(y?"Y":"N")+","+(y?k+1:"")+","+d.m+","+c.h+","+c.lat+","+c.lon+","+c.tlat+","+c.tlon+","+c.az+","+c.el+","+c.v+"\\n"})});
const a=document.createElement("a"); a.href=URL.createObjectURL(new Blob([t],{type:"text/csv"})); a.download="%KEY%_picks.csv"; a.click()}
draw();</script></body></html>"""
    page = page.replace("%TITLE%", _html.escape(title)).replace("%KEY%", key).replace("%DATA%", _json.dumps(cards))
    path = base + "_pick_review.html"
    open(path, "w", encoding="utf-8").write(page)
    return path


def write_confirmed(labels_path, log=print):
    """Confirmed results from a review / pick file: rows marked Y that carry positions -> <file>_confirmed.csv/.shp/.kml."""
    rows_, flds = _read_table(labels_path)
    need = {"lat", "lon", "tip_lat", "tip_lon", "height_m"}
    if not need <= set(flds):
        return None
    ok_ = []
    for r in rows_:
        if _norm_label(r.get("label")) != 1:
            continue
        try:
            la, lo, tl, to, h = (float(r[k]) for k in ("lat", "lon", "tip_lat", "tip_lon", "height_m"))
        except Exception:
            continue
        ok_.append(dict(name=r.get("name", ""), height_m=round(h, 1), height_ft=round(h * FT, 1), lat=la, lon=lo, tip_lat=tl, tip_lon=to,
                        mosque=r.get("mosque", ""), shadow_az=r.get("shadow_az", ""), sun_elev=r.get("sun_elev", ""),
                        dms=f"{dms(lo, 'E', 'W')} {dms(la, 'N', 'S')}", status="confirmed by review"))
    if not ok_:
        return None
    base = os.path.splitext(labels_path)[0] + "_confirmed"
    cols = ["name", "status", "height_m", "height_ft", "lat", "lon", "tip_lat", "tip_lon", "dms", "mosque", "shadow_az", "sun_elev"]
    with open(base + ".csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader(); w.writerows(ok_)
    for kind in ("points", "shadow_lines"):
        sw = shapefile.Writer(f"{base}_{kind}", shapeType=shapefile.POINT if kind == "points" else shapefile.POLYLINE, encoding="utf-8")
        for fd in (("NAME", "C", 40, 0), ("STATUS", "C", 40, 0), ("HEIGHT_M", "F", 8, 1), ("HEIGHT_FT", "F", 8, 1), ("DMS", "C", 40, 0)):
            sw.field(*fd)
        for r in ok_:
            if kind == "points":
                sw.point(r["lon"], r["lat"])
            else:
                sw.line([[[r["lon"], r["lat"]], [r["tip_lon"], r["tip_lat"]]]])
            sw.record(str(r["name"])[:40], r["status"], r["height_m"], r["height_ft"], r["dms"])
        sw.close()
        open(f"{base}_{kind}.prj", "w").write(PRJ); open(f"{base}_{kind}.cpg", "w").write("UTF-8")
    with open(base + ".kml", "w", encoding="utf-8") as f:
        f.write('<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/kml/2.2"><Document>')
        for r in ok_:
            f.write(f'<Placemark><name>{r["name"]} {r["height_m"]:.0f} m</name><MultiGeometry><Point><extrude>1</extrude>'
                    f'<altitudeMode>relativeToGround</altitudeMode><coordinates>{r["lon"]},{r["lat"]},{r["height_m"]}</coordinates></Point>'
                    f'<LineString><coordinates>{r["lon"]},{r["lat"]},0 {r["tip_lon"]},{r["tip_lat"]},0</coordinates></LineString></MultiGeometry></Placemark>')
        f.write("</Document></kml>")
    log(f"Confirmed results: {len(ok_)} objects -> {os.path.basename(base)}.csv / _points.shp / _shadow_lines.shp / .kml")
    return base + ".csv"


def write_review_html(rows, img, base, title):
    """Self-contained review page: one card per candidate, Yes/No buttons, saves <name>_labels.csv for training."""
    import base64, io, html as _html
    cards = []
    for r, p in rows:
        s = p.get("streak")
        if not s:
            continue
        half = int(max(18.0, s["length_m"] * 0.8 + 8) / img.pm)
        a, c0, r0 = img.read((s["start"][0] + s["end"][0]) / 2, (s["start"][1] + s["end"][1]) / 2, half)
        if a is None:
            continue
        T = 230; Z = T / (2 * half)
        im = Image.fromarray(np.moveaxis(np.clip(a, 0, 255).astype(np.uint8), 0, -1)).resize((T, T), Image.LANCZOS)
        dr = ImageDraw.Draw(im)
        vx, vy = s["end"][0] - s["start"][0], s["end"][1] - s["start"][1]; n = math.hypot(vx, vy) or 1
        px_, py_ = -vy / n, vx / n; o = 4.0 / img.pm
        for (cx, cy), col in ((s["start"], (255, 0, 255)), (s["end"], (0, 255, 255))):
            dr.line([((cx - c0 + px_ * o) * Z, (cy - r0 + py_ * o) * Z), ((cx - c0 + px_ * o * 2) * Z, (cy - r0 + py_ * o * 2) * Z)], fill=col, width=3)
        b1 = io.BytesIO(); im.save(b1, "JPEG", quality=80)
        imgs = [base64.b64encode(b1.getvalue()).decode()]
        ch = p.get("chip")
        if ch is not None:
            ci = Image.fromarray(ch[:, :, :3]).resize((CHIP_W * 3, CHIP_H * 3), Image.LANCZOS)
            d2 = ImageDraw.Draw(ci); cols_ = np.nonzero(ch[:, :, 3].max(0))[0]; rws = np.nonzero(ch[:, :, 3].max(1))[0]
            if len(cols_):
                x0_, x1_ = cols_.min() * 3, (cols_.max() + 1) * 3; y0_, y1_ = rws.min() * 3 - 8, (rws.max() + 1) * 3 + 8
                d2.line([x0_, y0_, x1_, y0_], fill=(255, 0, 255), width=2); d2.line([x0_, y1_, x1_, y1_], fill=(255, 0, 255), width=2)
            b2 = io.BytesIO(); ci.save(b2, "JPEG", quality=80); imgs.append(base64.b64encode(b2.getvalue()).decode())
        vec_ = p.get("vec")
        cards.append(dict(name=str(r["name"]), h=r.get("height_m"), st=r.get("status", ""), sc=r.get("model_score", ""),
                          lat=r.get("lat"), lon=r.get("lon"), imgs=imgs,
                          v=base64.b64encode(np.asarray(vec_, np.float16).tobytes()).decode() if vec_ is not None else ""))
    import json as _json
    page = """<!doctype html><html><head><meta charset="utf-8"><title>Review - %(title)s</title><style>
body{font-family:Segoe UI,Arial,sans-serif;background:#1d1f22;color:#eee;margin:0}
header{position:sticky;top:0;background:#111;padding:10px 14px;display:flex;gap:14px;align-items:center;flex-wrap:wrap;z-index:2}
header b{color:#ffd54a} button{font:inherit;border:0;border-radius:6px;padding:6px 12px;cursor:pointer}
.grid{display:flex;flex-wrap:wrap;gap:10px;padding:12px}
.card{background:#2a2d31;border:3px solid #2a2d31;border-radius:8px;padding:6px;width:530px}
.card.sel{border-color:#ffd54a}.card.y{background:#1f3a24}.card.n{background:#3a1f1f}
.card img{display:block;border-radius:4px}.row{display:flex;gap:6px;align-items:flex-start}
.meta{font-size:13px;margin:4px 0}.yes{background:#2e7d32;color:#fff}.no{background:#c62828;color:#fff}.un{background:#555;color:#fff}
.help{font-size:12px;color:#bbb}</style></head><body>
<header><b>%(title)s</b><span id="cnt"></span>
<button class="yes" onclick="save()">Save labels (CSV for training)</button>
<label>Show <select id="flt" onchange="draw()"><option value="all">all</option><option value="u">not labelled</option><option value="y">yes</option><option value="n">no</option></select></label>
<span class="help">Click a card, then press <b>Y</b> = real tall thin object (minaret / tower / pylon / pole), <b>N</b> = not (wall, gap, tree, car), <b>U</b> = unsure. Arrow keys move.
Left picture: north up, magenta tick = shadow start (object base), cyan tick = shadow tip. Right: same shadow turned to point right.</span></header>
<div class="grid" id="g"></div>
<script>
const C=%(cards)s; const KEY="shb_labels_%(key)s"; let L={}; try{L=JSON.parse(localStorage.getItem(KEY)||"{}")}catch(e){}
let sel=0;
function store(){try{localStorage.setItem(KEY,JSON.stringify(L))}catch(e){}}
function draw(){const f=document.getElementById("flt").value;const g=document.getElementById("g");g.innerHTML="";
C.forEach((c,i)=>{const v=L[c.name]||"";if(f=="u"&&v)return;if(f=="y"&&v!="Y")return;if(f=="n"&&v!="N")return;
const d=document.createElement("div");d.className="card"+(i==sel?" sel":"")+(v=="Y"?" y":v=="N"?" n":"");d.id="c"+i;
d.innerHTML=`<div class="meta"><b>${c.name}</b> &nbsp; ${c.h==null?"":c.h+" m"} &nbsp; <span style="color:#aaa">${c.st}</span></div>
<div class="row"><img src="data:image/jpeg;base64,${c.imgs[0]}" width="230" height="230">${c.imgs[1]?`<img src="data:image/jpeg;base64,${c.imgs[1]}" width="288" height="96">`:""}</div>
<div class="meta"><button class="yes" onclick="lab(${i},'Y')">Yes (Y)</button> <button class="no" onclick="lab(${i},'N')">No (N)</button> <button class="un" onclick="lab(${i},'')">Unsure (U)</button>
&nbsp; ${v?("<b>"+(v=="Y"?"YES":"NO")+"</b>"):""} <span style="color:#888;font-size:12px">${c.lat}, ${c.lon}</span></div>`;
d.onclick=()=>{sel=i;mark()};g.appendChild(d)});count()}
function mark(){document.querySelectorAll(".card").forEach(e=>e.classList.remove("sel"));const e=document.getElementById("c"+sel);if(e){e.classList.add("sel");e.scrollIntoView({block:"nearest"})}}
function lab(i,v){if(v)L[C[i].name]=v;else delete L[C[i].name];store();sel=Math.min(C.length-1,i+1);draw();mark()}
function count(){const y=Object.values(L).filter(v=>v=="Y").length,n=Object.values(L).filter(v=>v=="N").length;
document.getElementById("cnt").textContent=`${C.length} candidates | yes ${y} | no ${n} | open ${C.length-y-n}`}
function save(){const M={};C.forEach(c=>M[c.name]=c);let t="name,label,height_m,lat,lon,vec\\n";
for(const k in L){const c=M[k]||{};t+=k+","+L[k]+","+(c.h==null?"":c.h)+","+(c.lat==null?"":c.lat)+","+(c.lon==null?"":c.lon)+","+(c.v||"")+"\\n"};const a=document.createElement("a");
a.href=URL.createObjectURL(new Blob([t],{type:"text/csv"}));a.download="%(key)s_labels.csv";a.click()}
document.addEventListener("keydown",e=>{const k=e.key.toLowerCase();if(k=="y")lab(sel,"Y");else if(k=="n")lab(sel,"N");else if(k=="u")lab(sel,"");
else if(k=="arrowright"||k=="arrowdown"){sel=Math.min(C.length-1,sel+1);mark();e.preventDefault()}else if(k=="arrowleft"||k=="arrowup"){sel=Math.max(0,sel-1);mark();e.preventDefault()}});
draw();
</script></body></html>"""
    key = os.path.basename(base)
    with open(base + "_review.html", "w", encoding="utf-8") as f:
        f.write(page % dict(title=_html.escape(title), cards=_json.dumps(cards), key=key))
    return len(cards)


# ======================================================================= second image (basemap / WMS / WMTS / file) check
def is_wms_url(u):
    """WMS endpoints: ...?SERVICE=WMS..., ArcGIS Server .../MapServer/WMSServer, GeoServer/MapServer .../wms,
    ERDAS APOLLO .../ogc/wms/..., or any URL with REQUEST=GetMap / GetCapabilities for a WMS."""
    ul = (u or "").lower()
    return ("service=wms" in ul or "/wmsserver" in ul or re.search(r"/wms(/|\?|$)", ul) is not None
            or "request=getmap" in ul or ("wms" in ul and "{z}" not in ul and "/tile/" not in ul and "wmts" not in ul))


# ------------------------------------------------------------------ sign-in for protected imagery services
SERVICE_AUTH = {"user": None, "password": None, "windows": False, "token": None}
_HTTP = {"session": None, "key": None, "arcgis_token": {}}


def set_service_auth(user=None, password=None, windows=False, token=None):
    """How to sign in to protected WMS / WMTS / ArcGIS services - the same account you use in ArcGIS Pro:
    user + password (HTTP Basic, or an ArcGIS Server / Portal token made from them), 'windows' = your Windows login
    (Integrated Windows Authentication: NTLM / Kerberos, as on company servers), or a ready ArcGIS token."""
    SERVICE_AUTH.update(user=user or None, password=password or None, windows=bool(windows), token=token or None)
    _HTTP["session"] = None; _HTTP["arcgis_token"] = {}


def _windows_auth():
    try:
        from requests_negotiate_sspi import HttpNegotiateAuth   # Windows only (uses your logged-on account)
        return HttpNegotiateAuth()
    except Exception:
        return None


def _session():
    key = (SERVICE_AUTH["user"], SERVICE_AUTH["password"], SERVICE_AUTH["windows"])
    if _HTTP["session"] is not None and _HTTP["key"] == key:
        return _HTTP["session"]
    import requests
    s = requests.Session()
    s.headers["User-Agent"] = f"{APP} {VERSION}"
    s.trust_env = False                               # proxies are given per request from the Windows settings (_proxies_for)
    if SERVICE_AUTH["windows"]:
        s.auth = _windows_auth()
    elif SERVICE_AUTH["user"]:
        s.auth = (SERVICE_AUTH["user"], SERVICE_AUTH["password"] or "")
    _HTTP["session"], _HTTP["key"] = s, key
    return s


def _proxies_for(url):
    """Windows / environment proxy for this URL, as urllib (and ArcGIS Pro) use it: the bypass list is honoured, and a
    proxy written 'https://host:port' by Windows is a plain HTTP proxy (requests would otherwise try TLS to the proxy)."""
    import urllib.request, urllib.parse
    try:
        host = urllib.parse.urlsplit(url).hostname or ""
        if host in ("localhost", "127.0.0.1") or urllib.request.proxy_bypass(host):
            return {}
        out = {}
        for k, v in urllib.request.getproxies().items():
            if k in ("http", "https") and v:
                out[k] = "http://" + v.split("://", 1)[1] if v.lower().startswith("https://") else (v if "://" in v else "http://" + v)
        return out
    except Exception:
        return {}


def _arcgis_token_for(url):
    """ArcGIS Server / Portal: make a token from user + password (as ArcGIS Pro does when you sign in)."""
    if not SERVICE_AUTH["user"]:
        return None
    m_ = re.match(r"(https?://[^/]+/[^/]+)/(rest|services)/", url, re.I)
    if not m_:
        return None
    root = m_.group(1)
    if root in _HTTP["arcgis_token"]:
        return _HTTP["arcgis_token"][root]
    s = _session(); tok = None
    try:
        info = s.get(root + "/rest/info?f=json", timeout=20, proxies=_proxies_for(root)).json()
        tsu = (info.get("authInfo") or {}).get("tokenServicesUrl") or root + "/tokens/generateToken"
        r = s.post(tsu, data=dict(username=SERVICE_AUTH["user"], password=SERVICE_AUTH["password"] or "", client="requestip",
                                  expiration=600, f="json"), timeout=30, proxies=_proxies_for(tsu)).json()
        tok = r.get("token")
    except Exception:
        tok = None
    _HTTP["arcgis_token"][root] = tok
    return tok


def _urllib_get(url, timeout=20):
    """Fallback without the 'requests' package: urllib (proxy from Windows settings; HTTP Basic sign-in only)."""
    import urllib.request, urllib.error, base64 as _b64
    tok = SERVICE_AUTH["token"]
    u = url + (("&" if "?" in url else "?") + "token=" + tok if tok and "token=" not in url else "")
    h = {"User-Agent": f"{APP} {VERSION}"}
    if SERVICE_AUTH["user"]:
        h["Authorization"] = "Basic " + _b64.b64encode(f"{SERVICE_AUTH['user']}:{SERVICE_AUTH['password'] or ''}".encode()).decode()
    try:
        try:
            ctx = _PLAIN_SSL_CONTEXT()
        except Exception:
            ctx = None
        return urllib.request.urlopen(urllib.request.Request(u, headers=h), timeout=timeout, context=ctx).read()
    except urllib.error.HTTPError as e:
        if e.code in (401, 403):
            raise PermissionError(f"The service needs a sign-in (HTTP {e.code}, method: {e.headers.get('WWW-Authenticate', 'unknown').split(' ')[0]}).")
        raise


def http_get(url, timeout=20):
    """GET with the service sign-in, Windows proxy settings and the Windows certificate store. Raises with a clear message."""
    try:
        import requests
    except ImportError:
        return _urllib_get(url, timeout)
    if _HTTP.get("urllib_only") and not SERVICE_AUTH["windows"]:
        return _urllib_get(url, timeout)
    s = _session()
    tok = SERVICE_AUTH["token"]
    u = url + (("&" if "?" in url else "?") + "token=" + tok if tok and "token=" not in url else "")
    try:
        r = s.get(u, timeout=timeout, proxies=_proxies_for(u))
    except (requests.exceptions.SSLError, requests.exceptions.ProxyError, requests.exceptions.ConnectionError) as ex:
        if SERVICE_AUTH["windows"]:
            raise
        data = _urllib_get(url, timeout)              # what worked before 3.9.6: keep using it on this PC
        _HTTP["urllib_only"] = True
        _HTTP["urllib_reason"] = f"{type(ex).__name__}: {str(ex)[:160]}"
        return data
    r = _retry_auth(r, u, url, tok, timeout)
    return r.content


def _retry_auth(r, u, url, tok, timeout):
    s = _session()
    if r.status_code in (401, 403) or (r.status_code == 200 and b'"code":499' in r.content[:300].replace(b" ", b"")):
        www = r.headers.get("WWW-Authenticate", "")
        if ("negotiate" in www.lower() or "ntlm" in www.lower()) and not SERVICE_AUTH["windows"] and not SERVICE_AUTH["user"]:
            a_ = _windows_auth()                          # company server asking for the Windows login: use it, like ArcGIS Pro
            if a_ is not None:
                SERVICE_AUTH["windows"] = True; _HTTP["session"] = None
                r = _session().get(u, timeout=timeout, proxies=_proxies_for(u))
        elif SERVICE_AUTH["user"] and not tok:
            t2 = _arcgis_token_for(url)
            if t2:
                u2 = url + ("&" if "?" in url else "?") + "token=" + t2
                r = s.get(u2, timeout=timeout, proxies=_proxies_for(u2))
    if r.status_code in (401, 403) or (r.status_code == 200 and b'"code":499' in r.content[:300].replace(b" ", b"")):
        www = r.headers.get("WWW-Authenticate", "")
        scheme = www.split(" ")[0] if www else ("ArcGIS token" if b"499" in r.content[:300] else "unknown")
        raise PermissionError(f"The service needs a sign-in (HTTP {r.status_code}, method: {scheme}). Enter the user name and password "
                              "you use in ArcGIS Pro, or tick 'Use my Windows login' (company servers), or paste a token.")
    r.raise_for_status()
    return r


def test_service(url, log=print):
    """Check a service URL step by step and say what is wrong (sign-in, certificate, proxy, format)."""
    u = normalize_service_url(url)
    log(f"URL as understood: {u}")
    kind = "WMS" if is_wms_url(u) else "ArcGIS MapServer/ImageServer" if re.search(r"/(map|image)server", u, re.I) else \
        "XYZ / WMTS tiles" if "{z}" in u.lower() or "{tilematrix}" in u.lower() else "unknown"
    log(f"Service type: {kind}")
    try:
        if kind == "WMS":
            import urllib.parse as up
            sp = up.urlsplit(u); q = [(k, v) for k, v in up.parse_qsl(sp.query) if k.lower() not in ("service", "request", "version")]
            cap_u = up.urlunsplit((sp.scheme, sp.netloc, sp.path, up.urlencode(q), "")); cap_u += ("&" if "?" in cap_u else "?") + "SERVICE=WMS&REQUEST=GetCapabilities"
            data = http_get(cap_u)
            names = re.findall(r"<Name>([^<]+)</Name>", data.decode("utf-8", "replace"))
            log(f"GetCapabilities: OK ({len(data)} bytes); layers: {', '.join(names[1:13] if len(names) > 1 else names)}")
        elif kind.startswith("ArcGIS"):
            data = http_get(u.split("?")[0] + "?f=json")
            log("Service info: " + data[:200].decode("utf-8", "replace"))
        else:
            log("Tile URL: will be tested on the first tile.")
        log("Sign-in: " + ("Windows login" if SERVICE_AUTH["windows"] else "user/password" if SERVICE_AUTH["user"] else
                           "token" if SERVICE_AUTH["token"] else "none needed"))
        return True
    except Exception as ex:
        msg = str(ex)
        if "CERTIFICATE" in msg.upper() or "SSL" in msg.upper():
            msg += "  -> the server's certificate is not trusted by Windows on this PC (ask IT to install the company CA)."
        elif "ProxyError" in type(ex).__name__ or "proxy" in msg.lower():
            msg += "  -> proxy problem: check Windows proxy settings."
        log("FAILED: " + msg)
        return False


def normalize_service_url(u):
    """Accept what people copy: a Map Viewer / Scene Viewer link (...?url=<service>), a REST page URL with ?f=..., spaces."""
    import urllib.parse
    u = (u or "").strip().strip('"')
    if re.search(r"arcgis\.com/.*[?&]id=10df2279f9684e4a9f6a7f08febac2a9", u, re.I):     # the World Imagery item page
        return "https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer"
    m_ = re.search(r"[?&]url=(https?(?:%3A|:)[^&\s]+)", u, re.I)
    if m_:
        return normalize_service_url(urllib.parse.unquote(m_.group(1)))
    if not u.lower().startswith("http"):
        return u
    q = urllib.parse.urlparse(u)
    qs = urllib.parse.parse_qs(q.query)
    for k in ("url", "URL", "layers_url", "service"):
        if k in qs and qs[k] and qs[k][0].lower().startswith("http"):
            return normalize_service_url(urllib.parse.unquote(qs[k][0]))
    if is_wms_url(u):
        return u
    if "/mapserver" in u.lower() or "/imageserver" in u.lower():
        base = u.split("?")[0].rstrip("/")
        keep = {k: v for k, v in qs.items() if k.lower() == "token"}
        return base + ("?" + urllib.parse.urlencode({k: v[0] for k, v in keep.items()}) if keep else "")
    return u


class SecondImage:
    """A second, independent view: an image file, an ArcGIS MapServer (cached tiles), an XYZ/WMTS tile URL with {z}/{x}/{y},
    or a WMS GetMap URL. Small windows are fetched around each candidate and saved as temporary GeoTIFFs (EPSG:4326)."""
    R = 6378137.0

    def __init__(self, spec, workdir, zoom=19, token=None, log=print):
        import tempfile
        self.spec = normalize_service_url(spec); self.zoom = int(zoom); self.token = token; self.log = log
        self.dir = tempfile.mkdtemp(prefix="shb2_", dir=workdir if workdir and os.path.isdir(workdir) else None)
        self.kind = "file"
        u = self.spec.lower()
        if u.startswith("http"):
            if is_wms_url(self.spec):
                self.kind = "wms"
            elif ("/mapserver" in u or "/imageserver" in u) and "{z}" not in u:
                self.kind = "arcgis"; self.base = self.spec.split("?")[0].rstrip("/")
                m_ms = re.match(r"(.+?/(?:MapServer|ImageServer))(?:/.*)?$", self.base, re.I)   # .../MapServer/WMTS/..., /tile, /0
                if m_ms:
                    self.base = m_ms.group(1)
            elif "{z}" in u or "{tilematrix}" in u:
                self.kind = "xyz"
            elif "wms" in u:
                self.kind = "wms"
            else:
                raise ValueError("Second image URL not recognised. Use an ArcGIS .../MapServer URL, an XYZ/WMTS URL with {z}/{x}/{y}, or a WMS URL.")
        elif not os.path.exists(self.spec):
            raise ValueError("Second image file not found: " + self.spec)
        self.n = 0; self._meta = {}

    def _get(self, url):
        if self.token and "token=" not in url:
            url += ("&" if "?" in url else "?") + "token=" + self.token
        last = None
        for k in range(3):
            try:
                return http_get(url, timeout=20)
            except PermissionError:
                raise                                     # wrong / missing sign-in: retrying will not help
            except Exception as e:
                last = e
                if "404" in str(e) or "400" in str(e):
                    break
                time.sleep(1 + k)
        raise last

    def _wms_getmap(self):
        """GetMap URL prefix (WMS 1.1.1, EPSG:4326 lon/lat). Accepts a GetCapabilities link or a bare endpoint; the layer is
        taken from LAYERS= in the URL, else the first named layer of the capabilities document."""
        if getattr(self, "_wms_u", None):
            return self._wms_u
        import urllib.parse as up
        sp = up.urlsplit(self.spec)
        q = [(k, v) for k, v in up.parse_qsl(sp.query, keep_blank_values=True)]
        keep = [(k, v) for k, v in q if k.lower() not in ("service", "request", "version", "srs", "crs", "bbox", "width", "height", "format",
                                                          "styles", "layer", "layers")]
        base = up.urlunsplit((sp.scheme, sp.netloc, sp.path, up.urlencode(keep), ""))
        layers = next((v for k, v in q if k.lower() in ("layers", "layer") and v), None)
        if not layers:                                # tolerate typos like ...VERSION=1.3.0/LAYER=name
            m_ = re.search(r"(?i)[?&/;]layers?=([^&/?;]+)", self.spec)
            layers = up.unquote(m_.group(1)) if m_ else None
        fmt = next((v for k, v in q if k.lower() == "format"), None)
        given = layers
        try:
            cap = self._get(base + ("&" if "?" in base else "?") + "SERVICE=WMS&REQUEST=GetCapabilities&VERSION=1.1.1").decode("utf-8", "replace")
            import xml.etree.ElementTree as ET
            try:
                root_ = ET.fromstring(cap.encode("utf-8"))
            except Exception:
                raise ValueError("The WMS did not return a capabilities document: " + cap[:200])
            tag = lambda e: e.tag.split("}")[-1]
            lays = [e for e in root_.iter() if tag(e) == "Layer"]
            nm = lambda e: next((c.text.strip() for c in e if tag(c) == "Name" and c.text), None)
            names = [nm(e) for e in lays if nm(e)]
            leaf = [nm(e) for e in lays if nm(e) and not any(tag(c) == "Layer" for c in e)]
            if not layers:
                if not names:
                    raise ValueError("The WMS capabilities list no named layer - add LAYERS=<name> to the URL.")
                layers = (leaf or names)[0]
            elif names and layers not in names and self.log:
                self.log(f"WMS: layer '{layers}' is not in the capabilities (layers offered: {', '.join(names[:12])})")
            try:                                          # acquisition date published with the layer (time dimension / title)
                el_ = next((e for e in lays if nm(e) == layers), None)
                txt_ = ""
                if el_ is not None:
                    for c in el_.iter():
                        if tag(c) in ("Dimension", "Extent") and (c.get("name") or "").lower() == "time":
                            txt_ += " " + (c.get("default") or "") + " " + (c.text or "")
                        elif tag(c) in ("Title", "Abstract", "Name"):
                            txt_ += " " + (c.text or "")
                m_ = re.search(r"((?:19|20)\d\d)-?(0[1-9]|1[0-2])-?(0[1-9]|[12]\d|3[01])", txt_)
                self.wms_date = f"{m_.group(1)}{m_.group(2)}{m_.group(3)}" if m_ else None
            except Exception:
                self.wms_date = None
            srs_ = set(re.findall(r"<(?:SRS|CRS)>\s*([^<\s]+)\s*</(?:SRS|CRS)>", cap.upper()))
            if srs_ and "EPSG:4326" not in srs_ and ({"EPSG:3857", "EPSG:900913", "EPSG:102100"} & srs_):
                self._wms_srs = "EPSG:3857"
            fm = re.findall(r"<Format>(image/[^<]+)</Format>", cap)
            fmt = fmt or next((f for f in ("image/jpeg", "image/png") if f in fm), "image/png")
            if self.log and not given:
                self.log(f"WMS layer: {layers} (layers offered: {', '.join(names[:12])}{' ...' if len(names) > 12 else ''}) - add LAYERS=<name> to the URL to choose another")
        except Exception:
            if not layers:
                raise
        lk = [k for k, v in keep if k.lower() == "layers"]
        if lk:
            keep = [(k, v) for k, v in keep if k.lower() != "layers"]
            base = up.urlunsplit((sp.scheme, sp.netloc, sp.path, up.urlencode(keep), ""))
        self._wms_u = (base + ("&" if "?" in base else "?") + "SERVICE=WMS&VERSION=1.1.1&REQUEST=GetMap&STYLES=&SRS=" + getattr(self, "_wms_srs", "EPSG:4326")
                       + "&LAYERS=" + up.quote(layers, safe=",:") + "&FORMAT=" + up.quote(fmt or "image/jpeg", safe="/"))
        return self._wms_u

    def _rest_base(self):
        """ArcGIS REST MapServer behind this service - also for its tile / WMTS / WMS URLs. Esri hosts that only serve tiles
        (clarity / wayback maptiles, ibasemaps-api) use World Imagery's own metadata on services.arcgisonline.com."""
        m_ = re.match(r"(https?://.+?)/services/(.+?/MapServer)/WMSServer", self.spec, re.I)
        if m_:
            root = m_.group(1)
            return (root if root.lower().endswith("/rest") else root + "/rest") + "/services/" + m_.group(2)
        m_ = re.search(r"(https?://[^?#\s]+?/rest/services/(?:[^/?#\s]+/)*?[^/?#\s]+/MapServer)", self.spec, re.I)
        if m_:
            base = m_.group(1)
            host = re.sub(r"^https?://", "", base).split("/")[0].lower()
            if "world_imagery" in base.lower() and ("maptiles.arcgis.com" in host or "ibasemaps" in host):
                return WORLD_IMAGERY
            return base
        if self.kind == "arcgis":
            return self.base
        return None

    def date(self, lat, lon):
        """Acquisition date / source of the image at this place (ArcGIS identify: World Imagery and similar), else ''.
        The reason of a failure is kept in self.date_error."""
        base = self._rest_base()
        if not base:
            self.date_error = "this service type does not report acquisition dates"
            return ""
        key = (round(lat, 3), round(lon, 3))
        if key in self._meta:
            return self._meta[key]
        val = ""
        try:
            import json as _j
            u = (f"{base}/identify?geometry={lon},{lat}&geometryType=esriGeometryPoint&sr=4326&layers=all&tolerance=1"
                 f"&mapExtent={lon - .001},{lat - .001},{lon + .001},{lat + .001}&imageDisplay=400,400,96&returnGeometry=false&f=json")
            raw_ = tile_cache_get(u); fresh_ = raw_ is None
            if fresh_:
                raw_ = self._get(u)
            js_ = _j.loads(raw_)
            if fresh_ and "error" not in js_:
                tile_cache_put(u, raw_)
            if "error" in js_:
                self.date_error = "identify: " + str(js_["error"])[:160]
            for r in js_.get("results", []):
                a = r.get("attributes", {})
                d = a.get("DATE (YYYYMMDD)") or a.get("SRC_DATE") or a.get("SRC_DATE2") or a.get("AcquisitionDate") or a.get("ACQ_DATE")
                if not d:
                    for k_, v_ in a.items():
                        if "DATE" in k_.upper() and re.match(r"^(19|20)\d{6}$", str(v_).strip()):
                            d = str(v_).strip(); break
                if d and str(d).isdigit() and len(str(d)) >= 12:          # epoch milliseconds
                    d = dt.datetime.utcfromtimestamp(int(d) / 1000).strftime("%Y%m%d")
                if d and d != "Null":
                    val = f"{d} {a.get('DESCRIPTION', '') or a.get('NICE_DESC', '')}".strip(); break
            if not val and not getattr(self, "date_error", None):
                self.date_error = "the service has no date field at this place"
        except Exception as ex:
            self.date_error = f"{type(ex).__name__}: {str(ex)[:160]}"
        if not val and "world_imagery" in self.spec.lower() and base.rstrip("/").lower() != WORLD_IMAGERY.lower() and not getattr(self, "_wi_retry", False):
            try:                                     # an Esri World Imagery URL whose host gives no metadata: ask World Imagery itself
                self._wi_retry = True
                if getattr(SecondImage, "_wi_inst", None) is None:
                    SecondImage._wi_inst = SecondImage(WORLD_IMAGERY, None, log=lambda *a: None)
                val = SecondImage._wi_inst.date(lat, lon)
                if val:
                    self.date_error = None
            finally:
                self._wi_retry = False
        self._meta[key] = val
        return val

    def fetch_grid(self, T, w, h):
        """Imagery on a geographic grid (affine T in EPSG:4326, w x h pixels) as float32 (3, h, w); zeros where missing."""
        from rasterio.warp import reproject, Resampling
        from rasterio.transform import from_origin
        import io
        out = np.zeros((3, h, w), np.float32)
        l, t = T.c, T.f; r_, b_ = l + w * T.a, t + h * T.e
        if self.kind == "file":
            with rasterio.open(self.spec) as s:
                bands = [1, 2, 3] if s.count >= 3 else [1, 1, 1]
                for i, b in enumerate(bands):
                    reproject(rasterio.band(s, b), out[i], dst_transform=T, dst_crs="EPSG:4326", resampling=Resampling.bilinear)
            return out
        if self.kind == "wms":
            u = self._wms_getmap()
            if getattr(self, "_wms_srs", "EPSG:4326") == "EPSG:3857":      # server without EPSG:4326: ask in Web Mercator, warp back
                xs_, ys_ = warp_transform("EPSG:4326", "EPSG:3857", [l, r_], [b_, t])
                data = self._get(u + f"&BBOX={xs_[0]},{ys_[0]},{xs_[1]},{ys_[1]}&WIDTH={w}&HEIGHT={h}")
                try:
                    im = np.array(Image.open(io.BytesIO(data)).convert("RGB").resize((w, h))).astype(np.float32)
                except Exception:
                    raise ValueError("WMS did not return an image: " + data[:300].decode("utf-8", "replace"))
                sT = from_origin(xs_[0], ys_[1], (xs_[1] - xs_[0]) / w, (ys_[1] - ys_[0]) / h)
                for i in range(3):
                    reproject(im[:, :, i], out[i], src_transform=sT, src_crs="EPSG:3857", dst_transform=T, dst_crs="EPSG:4326",
                              resampling=Resampling.bilinear)
                return out
            u = u + f"&BBOX={l},{b_},{r_},{t}&WIDTH={w}&HEIGHT={h}"
            data = self._get(u)
            try:
                im = Image.open(io.BytesIO(data)).convert("RGB")
            except Exception:
                raise ValueError("WMS did not return an image: " + data[:300].decode("utf-8", "replace"))
            return np.moveaxis(np.array(im.resize((w, h))).astype(np.float32), -1, 0)
        O = math.pi * self.R
        mx = lambda lo: self.R * math.radians(lo)
        my = lambda la: self.R * math.log(math.tan(math.pi / 4 + math.radians(la) / 2))
        if not hasattr(self, "_cache"):
            self._cache = {}
        if not hasattr(self, "_lock"):
            self._lock = threading.Lock()

        def placeholder(tile):
            # 'Map data not yet available' / blank tiles: almost uniform light grey or empty
            if tile is None:
                return True
            g = tile[::4, ::4].mean(2)
            return float((np.abs(g - np.median(g)) < 6).mean()) > 0.85

        for Z in range(self.zoom, max(14, self.zoom - 4) - 1, -1):
            ts = 2 * O / 2 ** Z
            tx0, tx1 = int((mx(l) + O) // ts), int((mx(r_) + O) // ts)
            ty0, ty1 = int((O - my(t)) // ts), int((O - my(b_)) // ts)
            mos = np.zeros(((ty1 - ty0 + 1) * 256, (tx1 - tx0 + 1) * 256, 3), np.uint8)
            n_ph = n_all = 0

            def _one(key):
                Z_, tx_, ty_ = key
                if self.kind == "arcgis":
                    u = f"{self.base}/tile/{Z_}/{ty_}/{tx_}"
                else:
                    u = (self.spec.replace("{z}", str(Z_)).replace("{x}", str(tx_)).replace("{y}", str(ty_))
                         .replace("{TileMatrix}", str(Z_)).replace("{TileCol}", str(tx_)).replace("{TileRow}", str(ty_)))
                try:
                    data = tile_cache_get(u); fresh = data is None
                    if fresh:
                        data = self._get(u)
                    arr = np.array(Image.open(io.BytesIO(data)).convert("RGB"))[:256, :256]
                    if fresh:
                        tile_cache_put(u, data)               # only real images are kept
                    return key, arr
                except PermissionError:
                    raise
                except Exception:
                    return key, None
            keys_ = [(Z, tx, ty) for ty in range(ty0, ty1 + 1) for tx in range(tx0, tx1 + 1)]
            with self._lock:
                got = {k_: self._cache[k_] for k_ in keys_ if k_ in self._cache}
            need = [k_ for k_ in keys_ if k_ not in got]
            if need:                                          # tiles in parallel (8 at a time)
                from concurrent.futures import ThreadPoolExecutor
                with ThreadPoolExecutor(max_workers=min(8, len(need))) as ex_:
                    res_ = list(ex_.map(_one, need))
                with self._lock:
                    for key, tile_ in res_:
                        got[key] = tile_
                        self._cache[key] = tile_
                        self.n_tiles = getattr(self, "n_tiles", 0) + 1
                        if tile_ is None:
                            self.n_failed = getattr(self, "n_failed", 0) + 1
                    while len(self._cache) > 500:              # ~100 MB of decoded tiles at most (bytes are cached separately)
                        self._cache.pop(next(iter(self._cache)))
            for ty in range(ty0, ty1 + 1):
                for tx in range(tx0, tx1 + 1):
                    key = (Z, tx, ty)
                    tile = got.get(key)
                    n_all += 1
                    if placeholder(tile):
                        n_ph += 1
                        continue
                    mos[(ty - ty0) * 256:(ty - ty0) * 256 + tile.shape[0], (tx - tx0) * 256:(tx - tx0) * 256 + tile.shape[1]] = tile
            if n_all and n_ph <= 0.3 * n_all:
                break                                         # this zoom has real imagery here
        self.last_zoom = Z
        if mos.max() == 0:
            return out
        src_T = from_origin(tx0 * ts - O, O - ty0 * ts, ts / 256, ts / 256)
        for i in range(3):
            reproject(mos[:, :, i].astype(np.float32), out[i], src_transform=src_T, src_crs="EPSG:3857", dst_transform=T,
                      dst_crs="EPSG:4326", resampling=Resampling.bilinear)
        return out

    def window(self, lat, lon, half_m=60.0):
        """Path of a temporary GeoTIFF of the second view around (lat, lon) at 0.3 m, or None."""
        from rasterio.transform import from_origin
        res_m = 0.3
        n = int(2 * half_m / res_m)
        dlat = res_m / 110700.0; dlon = res_m / (111320.0 * math.cos(math.radians(lat)))
        T = from_origin(lon - half_m / (111320.0 * math.cos(math.radians(lat))), lat + half_m / 110700.0, dlon, dlat)
        out = self.fetch_grid(T, n, n)
        if out.max() <= 0:
            return None
        p = os.path.join(self.dir, f"w{threading.get_ident()}_{time.time_ns()}.tif")    # unique also when fetched in parallel
        with rasterio.open(p, "w", driver="GTiff", width=n, height=n, count=3, dtype="uint8", crs="EPSG:4326", transform=T) as d:
            d.write(np.clip(out, 0, 255).astype(np.uint8))
        return p

    def close(self):
        import shutil
        shutil.rmtree(self.dir, ignore_errors=True)


# compressed tiles kept for the whole session (all steps and re-runs, e.g. after TRAIN): a re-run of the same area reads
# from memory instead of the internet. Kept as the JPEG/PNG bytes the service sent (~10-30 KB each), at most ~300 MB.
_TILE_BYTES = {"d": None, "size": 0, "lock": threading.Lock(), "max": 300 * 1024 * 1024}


def tile_cache_get(url):
    with _TILE_BYTES["lock"]:
        d = _TILE_BYTES["d"]
        if d is None or url not in d:
            return None
        d.move_to_end(url)
        return d[url]


def tile_cache_put(url, data):
    from collections import OrderedDict
    if not data:
        return
    with _TILE_BYTES["lock"]:
        if _TILE_BYTES["d"] is None:
            _TILE_BYTES["d"] = OrderedDict()
        d = _TILE_BYTES["d"]
        if url in d:
            return
        d[url] = data; _TILE_BYTES["size"] += len(data)
        while _TILE_BYTES["size"] > _TILE_BYTES["max"] and d:
            _, old = d.popitem(last=False); _TILE_BYTES["size"] -= len(old)


class _ServiceDS:
    """Looks like a rasterio dataset over an imagery service (EPSG:4326 grid, ~0.3 m) but nothing is downloaded up front:
    256 x 256 px blocks are fetched when first read (in parallel, ahead of use) and kept in memory only - no disk use."""
    B = 256

    def __init__(self, src, T, W, H, max_blocks=600):
        from collections import OrderedDict
        from concurrent.futures import ThreadPoolExecutor
        self.src, self.transform, self.width, self.height = src, T, W, H
        self.crs = rasterio.crs.CRS.from_epsg(4326); self.res = (T.a, -T.e); self.count = 3; self.dtypes = ("uint8",) * 3
        self.bounds = rasterio.coords.BoundingBox(T.c, T.f + H * T.e, T.c + W * T.a, T.f)
        self._blocks = OrderedDict(); self._lock = threading.Lock(); self.max_blocks = max_blocks
        self._pool = ThreadPoolExecutor(max_workers=6)
        self.n_fetched = 0

    def index(self, x, y):
        return int(math.floor((y - self.transform.f) / self.transform.e)), int(math.floor((x - self.transform.c) / self.transform.a))

    def xy(self, row, col):
        return self.transform.c + (col + 0.5) * self.transform.a, self.transform.f + (row + 0.5) * self.transform.e

    def _fetch(self, bi, bj):
        T = self.transform; B = self.B
        Tb = rasterio.Affine(T.a, 0, T.c + bj * B * T.a, 0, T.e, T.f + bi * B * T.e)
        a = self.src.fetch_grid(Tb, B, B)
        self.n_fetched += 1
        return np.clip(a, 0, 255).astype(np.uint8)

    def _future(self, bi, bj):
        key = (bi, bj)
        with self._lock:
            f = self._blocks.get(key)
            if f is None:
                f = self._pool.submit(self._fetch, bi, bj); self._blocks[key] = f
            else:
                self._blocks.move_to_end(key)
            while len(self._blocks) > self.max_blocks:
                k0 = next(iter(self._blocks))
                if not self._blocks[k0].done():
                    break
                self._blocks.pop(k0)
        return f

    def _range(self, c0, r0, c1, r1):
        B = self.B
        return [(bi, bj) for bi in range(max(0, r0) // B, (min(self.height, r1) - 1) // B + 1)
                for bj in range(max(0, c0) // B, (min(self.width, c1) - 1) // B + 1)]

    def prefetch(self, c0, r0, c1, r1):
        """Start fetching the blocks of this pixel box in the background."""
        for bi, bj in self._range(int(c0), int(r0), int(c1), int(r1)):
            self._future(bi, bj)

    def read(self, bands=(1, 2, 3), window=None, out_shape=None, **kw):
        if window is None:
            window = Window(0, 0, self.width, self.height)
        c0, r0 = int(window.col_off), int(window.row_off); w, h = int(window.width), int(window.height)
        out = np.zeros((3, h, w), np.uint8)
        B = self.B
        for bi, bj in self._range(c0, r0, c0 + w, r0 + h):
            blk = self._future(bi, bj).result()
            br0, bc0 = bi * B, bj * B
            y0, y1 = max(r0, br0), min(r0 + h, br0 + B); x0, x1 = max(c0, bc0), min(c0 + w, bc0 + B)
            if y1 > y0 and x1 > x0:
                out[:, y0 - r0:y1 - r0, x0 - c0:x1 - c0] = blk[:, y0 - br0:y1 - br0, x0 - bc0:x1 - bc0]
        bl = [bands] if isinstance(bands, int) else list(bands)
        out = out[[b - 1 for b in bl]]
        if out_shape is not None:
            out = np.stack([cv2.resize(o, (out_shape[-1], out_shape[-2]), interpolation=cv2.INTER_AREA) for o in out])
        return out[0] if isinstance(bands, int) else out

    def close(self):
        self._pool.shutdown(wait=False, cancel_futures=True)
        self._blocks.clear()


class ServiceImg(Img):
    """Img over an imagery service, read on demand (see _ServiceDS)."""

    def __init__(self, src, la0, lo0, la1, lo1, res_m=0.3, spec=""):
        k = 111320.0 * math.cos(math.radians((la0 + la1) / 2))
        W, H = int((lo1 - lo0) * k / res_m) + 1, int((la1 - la0) * 110700.0 / res_m) + 1
        from rasterio.transform import from_origin
        T = from_origin(lo0, la1, (lo1 - lo0) / W, (la1 - la0) / H)
        self.ds = _ServiceDS(src, T, W, H)
        self.crs = self.ds.crs; self.geographic = True
        latc = (la0 + la1) / 2
        self.mx = abs(T.a) * 111320 * math.cos(latc * D2R); self.my = abs(T.e) * 110574
        self.pm = (self.mx + self.my) / 2; self.bands = (1, 2, 3)
        self.spec = spec; self.src = src

    def prefetch_point(self, col, row, half):
        self.ds.prefetch(col - half, row - half, col + half, row + half)

    def close(self):
        self.ds.close()
        try:
            self.src.close()
        except Exception:
            pass


def open_image(x):
    """Img for a file path, or the on-demand service image itself."""
    return x if isinstance(x, Img) else Img(x)


def is_service(x):
    return isinstance(x, str) and normalize_service_url(x).lower().startswith("http")


def extent_for_service(opt):
    """Lat/lon box to download from a service: the 'Limit to area' file, else the points file (+250 m)."""
    src = opt.get("area") or opt.get("points") or opt.get("mosques")
    if not src:
        raise ValueError("With an imagery service as the image, choose 'Limit to area' (a KML/KMZ/SHP/CSV of the area to process, "
                         "or an image file covering it) or a points file - the program downloads only that area.")
    lls = area_latlons(src) if src == opt.get("area") else [(p["lat"], p["lon"]) for p in read_points(src)]
    dn, de = opt.get("offset_n", 0.0) or 0.0, opt.get("offset_e", 0.0) or 0.0
    la = [a - dn / 110700.0 for a, b in lls]; lo = [b - de / (111320.0 * math.cos(math.radians(a))) for a, b in lls]
    buf = 0.0 if opt.get("area") else 250.0
    la0, la1 = min(la) - buf / 110700.0, max(la) + buf / 110700.0
    k = 111320.0 * math.cos(math.radians((la0 + la1) / 2))
    lo0, lo1 = min(lo) - buf / k, max(lo) + buf / k
    w_m, h_m = (lo1 - lo0) * k, (la1 - la0) * 110700.0
    if w_m < 100 or h_m < 100:
        # a point (or a line) was given as the area: use a square of at least 600 m around it
        cla, clo = (la0 + la1) / 2, (lo0 + lo1) / 2
        hw, hh = max(300.0, w_m / 2), max(300.0, h_m / 2)
        la0, la1, lo0, lo1 = cla - hh / 110700.0, cla + hh / 110700.0, clo - hw / k, clo + hw / k
        opt.get("_log", print)(f"The area file {os.path.basename(src)} holds a point / very small shape ({len(lls)} coordinate(s)) - "
                               f"using a {2 * hw:.0f} x {2 * hh:.0f} m square around it. Use a polygon or 2 corner points for a larger area.")
    return la0, lo0, la1, lo1


def open_service_image(opt, log=print):
    """The processing area of a WMS / WMTS / ArcGIS MapServer as an on-demand image: only the places the chosen mode looks at
    are fetched (around each mosque / structure / point; the whole area only in scan mode), kept in memory, never saved."""
    spec = opt["image"].strip()
    la0, lo0, la1, lo1 = extent_for_service(dict(opt, _log=log))
    k = 111320.0 * math.cos(math.radians((la0 + la1) / 2))
    km2 = (lo1 - lo0) * k * (la1 - la0) * 110700.0 / 1e6
    log(f"Area: lat {la0:.5f} to {la1:.5f}, lon {lo0:.5f} to {lo1:.5f} ({km2:.1f} km2) - imagery is read from the service only where "
        "needed, in memory (nothing is saved to disk)")
    src = SecondImage(spec, opt["out_dir"], zoom=opt.get("service_zoom", 19), token=opt.get("service_token") or opt.get("second_token"), log=log)
    pts_ = [(la1 - fy * (la1 - la0), lo0 + fx * (lo1 - lo0)) for fy in (0.1, 0.3, 0.5, 0.7, 0.9) for fx in (0.1, 0.3, 0.5, 0.7, 0.9)]
    from concurrent.futures import ThreadPoolExecutor
    try:
        with ThreadPoolExecutor(max_workers=8) as ex_:
            ds_ = list(ex_.map(lambda p: src.date(*p), pts_))
    except Exception:
        ds_ = []
    dates = sorted(set(d for d in ds_ if d))
    date_url = spec
    if not dates and src.kind == "wms":
        try:
            src._wms_getmap()
            if getattr(src, "wms_date", None):
                dates = [src.wms_date + " (from the WMS layer)"]
                log(f"Acquisition date published with the WMS layer: {src.wms_date}")
        except Exception:
            pass
    if not dates and src.kind != "arcgis":
        # many company services re-serve Maxar / Esri imagery: if this image is the same picture as Esri World Imagery here,
        # World Imagery's metadata gives its acquisition date
        try:
            wd, wurl = _dates_if_same_as_world_imagery(src, pts_, log)
            if wd:
                dates, date_url = wd, wurl
        except Exception as ex:
            log(f"  (comparison with World Imagery failed: {ex})")
    if not dates:
        log("No acquisition date from the service (" + (getattr(src, "date_error", None) or "no answer") + "). "
            "Enter the image date (or the sun elevation) in 'Sun elevation'.")
    if _HTTP.get("urllib_reason"):
        log(f"(network: using the plain Windows connection - {_HTTP['urllib_reason'][:120]})")
    if dates:
        log("Acquisition(s) in this area: " + ", ".join(dates))
        if len(dates) > 1:
            log("The area mixes several acquisitions with different sun angles - the automatic modes give every place the sun "
                "of its own acquisition (leave sun elevation and shadow direction blank for this).")
    simg = ServiceImg(src, la0, lo0, la1, lo1, opt.get("service_res_m", 0.3), spec)
    simg.date_url = date_url
    return simg, dates


WORLD_IMAGERY = "https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer"


def _dates_if_same_as_world_imagery(src, pts, log):
    """Compare 4 patches of this service with Esri World Imagery (normalised cross-correlation, small shifts allowed).
    Same picture at 3 of 4 places -> World Imagery's acquisition dates apply. Returns (dates, url) or ([], None)."""
    from rasterio.transform import from_origin
    wi = SecondImage(WORLD_IMAGERY, None, log=lambda *a: None)
    try:
        sample = [pts[12], pts[6], pts[8], pts[16], pts[18]]
        scores = []; tried = 0
        for la, lo in sample:
            if len(scores) >= 4 or tried >= 5:
                break
            tried += 1
            res = 0.6; n = 260
            dlo = res / (111320.0 * math.cos(math.radians(la))); dla = res / 110700.0
            T = from_origin(lo - n / 2 * dlo, la + n / 2 * dla, dlo, dla)
            a = src.fetch_grid(T, n, n).mean(0); b = wi.fetch_grid(T, n, n).mean(0)
            if a.std() < 8 or b.std() < 8:
                continue                                      # blank / outside one of the services
            m = 30
            tpl = a[m:n - m, m:n - m].astype(np.float32)
            r_ = cv2.matchTemplate(b.astype(np.float32), tpl, cv2.TM_CCOEFF_NORMED)
            scores.append(float(r_.max()))
        if not scores:
            return [], None
        same = sum(1 for v in scores if v >= 0.85)         # same picture (another acquisition of the place scores lower)
        log(f"Compared with Esri World Imagery at {len(scores)} places: match " + ", ".join(f"{v:.2f}" for v in scores))
        if same >= max(2, int(0.75 * len(scores) + 0.5)):
            ds_ = sorted(set(d for d in (wi.date(la, lo) for la, lo in pts) if d))
            if ds_:
                log("Same picture as World Imagery - using its acquisition date(s): " + ", ".join(ds_))
                return ds_, WORLD_IMAGERY
        else:
            log("Not the same picture as World Imagery - its dates cannot be used.")
        return [], None
    finally:
        wi.close()


def download_service_image(opt, log=print, progress=lambda f: None, stop=lambda: False):
    """Download the processing area from a WMS / WMTS / ArcGIS MapServer into a GeoTIFF (EPSG:4326, ~0.3 m) in the output folder."""
    spec = opt["image"].strip()
    la0, lo0, la1, lo1 = extent_for_service(dict(opt, _log=log))
    log(f"Area: lat {la0:.5f} to {la1:.5f}, lon {lo0:.5f} to {lo1:.5f}")
    k = 111320.0 * math.cos(math.radians((la0 + la1) / 2))
    wm, hm = (lo1 - lo0) * k, (la1 - la0) * 110700.0
    km2 = wm * hm / 1e6
    lim = opt.get("max_service_km2") or 1e9
    if km2 > 50:
        log(f"Large area ({km2:.0f} km2): about {int(km2 * 210)} tiles to download at level 19 - this can take a while.")
    if km2 > lim:
        raise ValueError(f"The area is {km2:.1f} km2 - larger than {lim:.0f} km2 per run. Split it into smaller areas "
                         "(several 'Limit to area' files) or use an exported image.")
    res_m = opt.get("service_res_m", 0.3)
    W, H = int(wm / res_m) + 1, int(hm / res_m) + 1
    from rasterio.transform import from_origin
    T = from_origin(lo0, la1, (lo1 - lo0) / W, (la1 - la0) / H)
    os.makedirs(opt["out_dir"], exist_ok=True)
    out = os.path.join(opt["out_dir"], "service_image.tif")
    src = SecondImage(spec, opt["out_dir"], zoom=opt.get("service_zoom", 19), token=opt.get("service_token") or opt.get("second_token"), log=log)
    log(f"STEP Downloading imagery ({km2:.1f} km2)")
    log(f"Downloading {km2:.2f} km2 from the service ({src.kind}) at {res_m} m: {W} x {H} px ...")
    dates = set()
    try:
        for fy in (0.2, 0.5, 0.8):
            for fx in (0.2, 0.5, 0.8):
                d_ = src.date(la1 - fy * (la1 - la0), lo0 + fx * (lo1 - lo0))
                if d_:
                    dates.add(d_)
        B = 1024
        prof = dict(driver="GTiff", width=W, height=H, count=3, dtype="uint8", crs="EPSG:4326", transform=T, tiled=True,
                    blockxsize=256, blockysize=256, compress="deflate", BIGTIFF="IF_SAFER")
        blocks = [(r, c) for r in range(0, H, B) for c in range(0, W, B)]
        filled = 0
        t0 = time.time(); t_log = t0
        with rasterio.open(out, "w", **prof) as dst:
            for i, (r, c) in enumerate(blocks):
                if stop():
                    raise ValueError("Stopped by user.")
                progress(i / len(blocks))
                if i and (time.time() - t_log > 30 or i == len(blocks) - 1):
                    t_log = time.time(); el_ = t_log - t0
                    nf = getattr(src, "n_failed", 0)
                    log(f"  {100 * i / len(blocks):.0f}% downloaded ({i} of {len(blocks)} blocks, {getattr(src, 'n_tiles', 0)} tiles"
                        + (f", {nf} failed" if nf else "") + f") - about {int(el_ / i * (len(blocks) - i) / 60) + 1} min left")
                    if i >= 4 and nf > 0.5 * max(1, getattr(src, "n_tiles", 0)):
                        raise ValueError("Most tiles fail to download - check the internet connection / proxy, or the service URL and token.")
                h_, w_ = min(B, H - r), min(B, W - c)
                Tb = rasterio.transform.Affine(T.a, 0, T.c + c * T.a, 0, T.e, T.f + r * T.e)
                a = src.fetch_grid(Tb, w_, h_)
                filled += int((a.max(0) > 0).sum())
                dst.write(np.clip(a, 0, 255).astype(np.uint8), window=Window(c, r, w_, h_))
        progress(1.0)
    finally:
        src.close()
    if filled < 0.05 * W * H:
        raise ValueError("The service returned (almost) no imagery for this area - check the URL, layer name, token and zoom level.")
    log(f"Saved {os.path.basename(out)} ({100.0 * filled / (W * H):.0f}% covered).")
    if dates:
        log("Acquisition(s) in this area: " + ", ".join(sorted(dates)))
        if len(dates) > 1:
            log("The area mixes several acquisitions with different sun angles - the automatic modes give every place the sun "
                "of its own acquisition (leave sun elevation and shadow direction blank for this).")
    return out, sorted(dates)


# ----------------------------------------------------------------------- ECW / MrSID through ArcGIS Pro
ARCPY_CONVERT = r"""
import sys, arcpy
src, dst = sys.argv[1], sys.argv[2]
ext = sys.argv[3] if len(sys.argv) > 3 else ""
arcpy.env.overwriteOutput = True
arcpy.env.compression = "LZ77"
if ext:
    w, s, e, n = [float(v) for v in ext.split(",")]
    sr = arcpy.Describe(src).spatialReference
    ex = arcpy.Extent(w, s, e, n, None, None, None, None, arcpy.SpatialReference(4326)).projectAs(sr)
    arcpy.management.Clip(src, "%f %f %f %f" % (ex.XMin, ex.YMin, ex.XMax, ex.YMax), dst, "#", "#", "NONE", "NO_MAINTAIN_EXTENT")
else:
    arcpy.management.CopyRaster(src, dst, format="TIFF")
print("ARCPY_OK")
"""


def find_arcgis_python():
    """propy.bat of an installed ArcGIS Pro (registry, then the default folders)."""
    cands = []
    try:
        import winreg
        for hive in (winreg.HKEY_LOCAL_MACHINE, winreg.HKEY_CURRENT_USER):
            try:
                k = winreg.OpenKey(hive, r"SOFTWARE\ESRI\ArcGISPro")
                cands.append(winreg.QueryValueEx(k, "InstallDir")[0])
            except Exception:
                pass
    except Exception:
        pass
    for env in ("ProgramFiles", "ProgramW6432", "LOCALAPPDATA"):
        if os.environ.get(env):
            cands += [os.path.join(os.environ[env], "ArcGIS", "Pro"), os.path.join(os.environ[env], "Programs", "ArcGIS", "Pro")]
    for d in cands:
        f = os.path.join(d, "bin", "Python", "Scripts", "propy.bat")
        if os.path.exists(f):
            return f
    return None


def convert_with_arcgis(path, out_dir, bbox=None, log=print):
    """ECW / MrSID -> GeoTIFF with ArcGIS Pro's own Python (arcpy has the licensed decoders). bbox = (lat0, lon0, lat1, lon1) clips."""
    import subprocess, tempfile
    os.makedirs(out_dir, exist_ok=True)
    tag = "" if not bbox else "_%.4f_%.4f_%.4f_%.4f" % bbox
    dst = os.path.join(out_dir, os.path.splitext(os.path.basename(path))[0] + tag.replace(".", "p") + "_converted.tif")
    if os.path.exists(dst) and os.path.getsize(dst) > 0:
        log(f"Using the earlier conversion {os.path.basename(dst)}"); return dst
    propy = find_arcgis_python()
    if not propy:
        raise ValueError("This image is ECW / MrSID. Its decoder is licensed and only ArcGIS Pro (or ERDAS/Global Mapper) has it - "
                         "ArcGIS Pro was not found on this computer. Export the image to GeoTIFF/JP2 (ArcGIS Pro: Export Raster) and select that.")
    scr = os.path.join(tempfile.gettempdir(), "shb_arcpy_convert.py")
    open(scr, "w").write(ARCPY_CONVERT)
    args = [propy, scr, path, dst] + (["%f,%f,%f,%f" % (bbox[1], bbox[0], bbox[3], bbox[2])] if bbox else [])
    log(f"Converting {os.path.basename(path)} with ArcGIS Pro ({'clip to the area' if bbox else 'whole image - can take a while'}) ...")
    flags = 0x08000000 if os.name == "nt" else 0          # CREATE_NO_WINDOW
    r = subprocess.run(args, capture_output=True, text=True, timeout=6 * 3600, creationflags=flags)
    if "ARCPY_OK" not in (r.stdout or "") or not os.path.exists(dst):
        raise ValueError("ArcGIS Pro could not convert the image:\n" + ((r.stdout or "") + (r.stderr or ""))[-1500:])
    log(f"Converted to {os.path.basename(dst)}")
    return dst


# ----------------------------------------------------------------------- Google Earth: screenshot + view KML, GroundOverlay
def _kml_text(path):
    if path.lower().endswith(".kmz"):
        with zipfile.ZipFile(path) as z:
            return z.read(next(n for n in z.namelist() if n.lower().endswith(".kml"))).decode("utf-8", "replace")
    return open(path, encoding="utf-8", errors="replace").read()


def _tag(block, name, default=None):
    m_ = re.search(r"<(?:\w+:)?%s>\s*([^<]*?)\s*</(?:\w+:)?%s>" % (name, name), block)
    return m_.group(1) if m_ else default


def read_ge_view(path):
    """Camera of a Google Earth Pro view (PhotoOverlay / Placemark / Document with <Camera> or <LookAt>) saved as KML/KMZ."""
    t = _kml_text(path)
    cam = re.search(r"<Camera>([\s\S]*?)</Camera>", t)
    if cam:
        c = cam.group(1)
        v = dict(lat=float(_tag(c, "latitude")), lon=float(_tag(c, "longitude")), alt=float(_tag(c, "altitude", 0)),
                 heading=float(_tag(c, "heading", 0)), tilt=float(_tag(c, "tilt", 0)), roll=float(_tag(c, "roll", 0)),
                 mode=_tag(c, "altitudeMode", "relativeToGround"))
    else:
        la = re.search(r"<LookAt>([\s\S]*?)</LookAt>", t)
        if not la:
            raise ValueError(f"{os.path.basename(path)} has no <Camera> or <LookAt>. In Google Earth Pro save the view with "
                             "Add > Photo (Photo Overlay) or a placemark 'Snapshot current view', then File > Save Place As.")
        c = la.group(1)
        v = dict(lat=float(_tag(c, "latitude")), lon=float(_tag(c, "longitude")), alt=float(_tag(c, "range", 0)) + float(_tag(c, "altitude", 0)),
                 heading=float(_tag(c, "heading", 0)), tilt=float(_tag(c, "tilt", 0)), roll=0.0, mode="relativeToGround")
    return v


def find_ge_view_for(img_path):
    """A KML/KMZ with a camera next to the screenshot (same name first, then any)."""
    d = os.path.dirname(os.path.abspath(img_path)); stem = os.path.splitext(os.path.basename(img_path))[0].lower()
    files = [f for f in os.listdir(d) if f.lower().endswith((".kml", ".kmz"))]
    files.sort(key=lambda f: 0 if os.path.splitext(f)[0].lower() == stem else 1)
    for f in files:
        try:
            read_ge_view(os.path.join(d, f)); return os.path.join(d, f)
        except Exception:
            continue
    return None


def georef_ge_screenshot(img_path, view_path, out_dir, fov_deg=60.0, gsd=None, log=print):
    """Google Earth Pro straight-down screenshot ('File > Save > Save Image') + its view KML -> north-up GeoTIFF (EPSG:4326).
    Ground pixel size = 2 x camera height x tan(FOV/2) / image width (Google Earth: 60 deg horizontal field of view)."""
    v = read_ge_view(view_path)
    if abs(v["tilt"]) > 1.0:
        raise ValueError(f"The Google Earth view is tilted {v['tilt']:.1f} deg. Press U (look straight down) and R (reset), "
                         "save the image and the view again.")
    if (v["mode"] or "").lower() == "absolute":
        log("Note: the view altitude is 'absolute' (above sea level) - Riyadh ground (~600 m) is not subtracted; "
            "use 'relative to ground' views or give the pixel size.")
    im = np.array(Image.open(img_path).convert("RGB"))
    H, W = im.shape[:2]
    g = gsd or 2.0 * v["alt"] * math.tan(math.radians(fov_deg) / 2.0) / W
    log(f"Google Earth view: camera {v['alt']:.0f} m above ground, heading {v['heading']:.1f} deg, {W} x {H} px -> {g:.3f} m per pixel")
    if g > 0.6:
        log(f"WARNING: {g:.2f} m per pixel is coarse for thin objects - zoom in closer (camera below ~{0.35 * W / (2 * math.tan(math.radians(fov_deg) / 2)):.0f} m "
            "for this image width) and use 'Save Image' with the largest resolution.")
    ps = math.radians(v["heading"]); Rm = 6371008.8
    kx = Rm * math.cos(math.radians(v["lat"])) * math.pi / 180.0; ky = Rm * math.pi / 180.0
    half = math.hypot(W, H) / 2 * g
    n = int(2 * half / g)
    dlon, dlat = 2 * half / kx / n, 2 * half / ky / n
    from rasterio.transform import from_origin
    T = from_origin(v["lon"] - half / kx, v["lat"] + half / ky, dlon, dlat)
    jj, ii = np.meshgrid(np.arange(n), np.arange(n))
    lon = T.c + (jj + 0.5) * dlon; lat = T.f - (ii + 0.5) * dlat
    e = (lon - v["lon"]) * kx; nn = (lat - v["lat"]) * ky
    u = e * math.cos(ps) - nn * math.sin(ps); w_ = e * math.sin(ps) + nn * math.cos(ps)
    mapx = (W / 2 + u / g).astype(np.float32); mapy = (H / 2 - w_ / g).astype(np.float32)
    out = cv2.remap(im, mapx, mapy, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=(0, 0, 0))
    os.makedirs(out_dir, exist_ok=True)
    dst = os.path.join(out_dir, os.path.splitext(os.path.basename(img_path))[0] + "_georef.tif")
    with rasterio.open(dst, "w", driver="GTiff", width=n, height=n, count=3, dtype="uint8", crs="EPSG:4326", transform=T,
                       compress="deflate", nodata=0) as d:
        d.write(np.moveaxis(out, -1, 0))
    return dst


def georef_ground_overlay(kml_path, out_dir, log=print):
    """KML/KMZ GroundOverlay (LatLonBox with rotation, or gx:LatLonQuad) + its image -> north-up GeoTIFF (EPSG:4326)."""
    t = _kml_text(kml_path)
    go = re.search(r"<GroundOverlay>([\s\S]*?)</GroundOverlay>", t)
    if not go:
        if "<PhotoOverlay" in t or "<Camera>" in t:
            raise ValueError("This KML is a Google Earth view without an image. Select the saved screenshot (JPG) as the Image "
                             "and this KML in the 'Google Earth view' box.")
        raise ValueError(f"{os.path.basename(kml_path)} has no GroundOverlay image.")
    b = go.group(1)
    href = _tag(b, "href")
    if not href:
        raise ValueError("The GroundOverlay has no image (Icon href).")
    href = href.replace("&amp;", "&")
    if kml_path.lower().endswith(".kmz"):
        with zipfile.ZipFile(kml_path) as z:
            nm = next((x for x in z.namelist() if x.replace("\\", "/").endswith(href.replace("\\", "/"))), None)
            if not nm:
                raise ValueError("Image " + href + " not found inside the KMZ.")
            im = Image.open(__import__("io").BytesIO(z.read(nm))).convert("RGB")
    else:
        f = href if os.path.isabs(href) else os.path.join(os.path.dirname(os.path.abspath(kml_path)), href)
        if not os.path.exists(f):
            raise ValueError("GroundOverlay image not found: " + f)
        im = Image.open(f).convert("RGB")
    a = np.array(im); H, W = a.shape[:2]
    quad = re.search(r"<gx:LatLonQuad>[\s\S]*?<coordinates>([\s\S]*?)</coordinates>", b)
    if quad:
        pts = [tuple(map(float, c.split(",")[:2])) for c in quad.group(1).split()]       # lon,lat: LL, LR, UR, UL
    else:
        N, S_, E, Wd = (float(_tag(b, k)) for k in ("north", "south", "east", "west"))
        rot = math.radians(float(_tag(b, "rotation", 0) or 0))
        cx, cy = (E + Wd) / 2, (N + S_) / 2; k = math.cos(math.radians(cy))
        def rp(x, y):
            dx, dy = (x - cx) * k, y - cy
            return cx + (dx * math.cos(rot) - dy * math.sin(rot)) / k, cy + dx * math.sin(rot) + dy * math.cos(rot)
        pts = [rp(Wd, S_), rp(E, S_), rp(E, N), rp(Wd, N)]
    lons = [p[0] for p in pts]; lats = [p[1] for p in pts]
    lon0, lon1, lat0, lat1 = min(lons), max(lons), min(lats), max(lats)
    mx = (lon1 - lon0) * 111320 * math.cos(math.radians((lat0 + lat1) / 2)) / W
    my = (lat1 - lat0) * 110700 / H
    res = min(mx, my) if min(mx, my) > 0 else 0.3
    nw, nh = int((lon1 - lon0) * 111320 * math.cos(math.radians((lat0 + lat1) / 2)) / res), int((lat1 - lat0) * 110700 / res)
    from rasterio.transform import from_bounds
    T = from_bounds(lon0, lat0, lon1, lat1, nw, nh)
    src = np.float32([[0, H], [W, H], [W, 0], [0, 0]])
    dstp = np.float32([[(p[0] - lon0) / (lon1 - lon0) * nw, (lat1 - p[1]) / (lat1 - lat0) * nh] for p in pts])
    M = cv2.getPerspectiveTransform(src, dstp)
    out = cv2.warpPerspective(a, M, (nw, nh), flags=cv2.INTER_LINEAR, borderValue=(0, 0, 0))
    dst = os.path.join(out_dir, os.path.splitext(os.path.basename(kml_path))[0] + "_overlay.tif")
    os.makedirs(out_dir, exist_ok=True)
    with rasterio.open(dst, "w", driver="GTiff", width=nw, height=nh, count=3, dtype="uint8", crs="EPSG:4326", transform=T,
                       compress="deflate", nodata=0) as d:
        d.write(np.moveaxis(out, -1, 0))
    log(f"GroundOverlay georeferenced: {nw} x {nh} px, {res:.2f} m per pixel")
    return dst


def _bbox_for(opt, buf_m=250.0):
    try:
        la0, lo0, la1, lo1 = extent_for_service(dict(opt, _log=lambda *a: None))
        return la0, lo0, la1, lo1
    except Exception:
        return None


def prepare_image(opt, log=print, progress=lambda f: None, stop=lambda: False):
    """If the image is a service URL, download the area and fill the date from the service metadata when the sun is to come from the date."""
    if isinstance(opt.get("image"), Img):
        return opt                                    # already prepared (on-demand service image)
    img_ = (opt.get("image") or "").strip().strip('"')
    if img_ and not is_service(img_):
        ext = os.path.splitext(img_)[1].lower()
        out_dir = opt.get("out_dir") or os.path.join(os.path.dirname(os.path.abspath(img_)), "shadow_height_output")
        if ext in (".kml", ".kmz"):
            return dict(opt, image=georef_ground_overlay(img_, out_dir, log))
        if ext in (".ecw", ".sid"):
            try:
                with rasterio.open(img_):
                    return opt                                   # this GDAL can read it
            except Exception:
                pass
            bb = _bbox_for(opt) if (opt.get("area") or opt.get("points")) else None
            return dict(opt, image=convert_with_arcgis(img_, out_dir, bb, log))
        if ext in (".jpg", ".jpeg", ".png", ".bmp"):
            georef = False
            try:
                with rasterio.open(img_) as d_:
                    georef = d_.crs is not None or d_.transform != rasterio.Affine.identity()
            except Exception:
                pass
            if opt.get("ge_view") or not georef:
                view = opt.get("ge_view") or find_ge_view_for(img_)
                if not view:
                    raise ValueError("This picture has no georeference. If it is a Google Earth screenshot, also give the view KML "
                                     "(Google Earth Pro: Add > Photo or 'Snapshot current view', File > Save Place As) in the 'Google Earth view' box.")
                return dict(opt, image=georef_ge_screenshot(img_, view, out_dir, opt.get("ge_fov", 60.0), opt.get("ge_gsd"), log))
        return opt
    if not is_service(img_):
        return opt
    opt = dict(opt)
    if opt.get("keep_image"):
        path, dates = download_service_image(opt, log, progress, stop)
    else:
        path, dates = open_service_image(opt, log)
    opt["image"] = path
    opt["_service_url"] = getattr(path, "date_url", None) or img_; opt["_dates"] = dates
    opt["area"] = None                      # the downloaded image is exactly the area
    if opt.get("sun_elev") is None and opt.get("date") is None and not opt.get("known_ok") and dates:
        m_ = re.match(r"(\d{4})(\d{2})(\d{2})", dates[0])
        if m_:
            opt["date"] = dt.date(int(m_.group(1)), int(m_.group(2)), int(m_.group(3)))
            log(f"Sun from the service's acquisition date {opt['date']} (time solved from the shadow direction).")
    return opt


def _register(img, w_path, lat, lon, half_m=60.0):
    """Shift (metres east, north) that moves the second view onto the primary image, by phase correlation of edges."""
    w = Img(w_path)
    res_m = 0.5; n = int(2 * half_m / res_m)
    def grab(I):
        c, r = I.to_pixel(lat, lon); half = int(half_m / I.pm)
        a, x0, y0 = I.read(c, r, half)
        if a is None:
            return None
        g = cv2.resize(a.mean(0), (n, n), interpolation=cv2.INTER_AREA)
        g = cv2.GaussianBlur(g, (0, 0), 1.0)
        return np.hypot(cv2.Sobel(g, cv2.CV_32F, 1, 0), cv2.Sobel(g, cv2.CV_32F, 0, 1)).astype(np.float32)
    g1, g2 = grab(img), grab(w)
    if g1 is None or g2 is None:
        return 0.0, 0.0, 0.0
    (dx, dy), resp = cv2.phaseCorrelate(g1, g2, cv2.createHanningWindow((n, n), cv2.CV_32F))
    if math.hypot(dx, dy) * res_m > 15:                    # implausible jump: do not shift
        return 0.0, 0.0, float(resp)
    return dx * res_m, -dy * res_m, float(resp)


def rank_key(rp):
    """Order of automatic results: model class first; inside a class, candidates the second image agrees with come first.
    (Riyadh test: 'likely + 2nd image agrees' ~7 in 10 real, 'possible + agrees' ~1-3 in 10, 'unlikely + agrees' ~0.)"""
    r, p = rp
    st = r.get("status", "")
    cls = {"likely": 0, "possible": 1, "unlikely": 2}.get(st.split()[0], 1) if st else 1
    agree = 0 if "2nd image agrees" in st else 1
    return (cls, agree, -(p.get("streak") or {}).get("mscore", 0.0), -(r.get("height_m") or 0))


def second_view_check(rows, img, opt, el1, log=print, progress=lambda f: None, stop=lambda: False):
    """Measure every candidate again in the second image. A real tall object casts a shadow from the same base in both
    images; its height from the second image must agree. Adds h2_m / second_check columns and adjusts the status."""
    src = SecondImage(opt["second"], opt.get("out_dir"), zoom=opt.get("second_zoom", 19), token=opt.get("second_token"), log=log)
    log("STEP Second image check")
    log(f"Second image: {opt['second']} ({src.kind})")
    meas = []
    try:
        todo = [(r, p) for r, p in rows if p.get("streak") and not str(r.get("status", "")).startswith("unlikely (rule)")]
        for i, (r, p) in enumerate(todo):
            if stop():
                raise ValueError("Stopped by user.")
            progress(i / max(1, len(todo)))
            s = p["streak"]
            lat, lon = img.to_latlon(*s["start"])
            try:
                wp = src.window(lat, lon)
            except Exception as ex:
                wp = None
                if i == 0:
                    log("  second image fetch failed: " + str(ex))
            if not wp:
                meas.append(None)
                if i == 4 and not any(meas):
                    log("  the second image gave nothing for the first 5 candidates - second image check skipped "
                        "(check the URL / that the service is running / that it covers this area)")
                    meas += [None] * (len(todo) - len(meas))
                    break
                continue
            de_, dn_, resp = _register(img, wp, lat, lon)
            w = Img(wp)
            la2 = lat - dn_ / 110700.0; lo2 = lon - de_ / (111320.0 * math.cos(math.radians(lat)))
            c2, r2 = w.to_pixel(la2, lo2)
            cs = find_streak(w, c2, r2, s["az"], 7.0, opt["max_shadow_m"], spread=45, step=3, collect=True, min_len=3.0)
            cs = [x for x in cs if 0.8 <= x["width_m"] <= 4.0]
            meas.append(dict(date=src.date(lat, lon), cands=[(x["length_m"], x["az"], x["start_dist_m"]) for x in cs], shift=(de_, dn_)))
            if (i + 1) % 50 == 0:
                log(f"  {i + 1} of {len(todo)} candidates checked in the second image")
        progress(1.0)
    finally:
        src.close()
    # calibrate the second image's sun (direction + elevation) per acquisition from the best-ranked candidates
    todo = [(r, p) for r, p in rows if p.get("streak") and not str(r.get("status", "")).startswith("unlikely (rule)")]
    groups = {}
    for (r, p), m in zip(todo, meas):
        if m:
            groups.setdefault(m["date"], []).append((r, p, m))
    t1 = math.tan(el1 * D2R)
    for g, items in groups.items():
        az2, tan2 = opt.get("second_az"), (math.tan(opt["second_elev"] * D2R) if opt.get("second_elev") else None)
        good = sorted(items, key=lambda it: -(it[1]["streak"].get("mscore", 0.0)))[:max(8, len(items) // 3)]
        mm = re.match(r"(\d{4})(\d{2})(\d{2})", g or "")
        if mm and az2 is None and tan2 is None:
            # acquisition date known: the sun moves along a known path that day - find the time of day at which the most
            # candidates have a matching shadow (direction within 10 deg, height within 25 %)
            day = dt.datetime(int(mm.group(1)), int(mm.group(2)), int(mm.group(3))) - dt.timedelta(hours=opt.get("tz", 3.0))
            la_ = float(np.mean([img.to_latlon(*it[1]["streak"]["start"])[0] for it in items]))
            lo_ = float(np.mean([img.to_latlon(*it[1]["streak"]["start"])[1] for it in items]))
            bestt = None
            for minute in range(6 * 60 + 30, 15 * 60 + 31, 4):
                e_, a_ = sun_position(day + dt.timedelta(minutes=minute), la_, lo_)[:2]
                if e_ < 15:
                    continue
                sa, tn = (a_ + 180) % 360, math.tan(e_ * D2R)
                sc_ = sum(1 for r, p, m in items
                          if any(abs(wrap180(c[1] - sa)) <= 10 and abs(c[0] * tn - r["height_m"]) <= 0.25 * max(r["height_m"], 1) for c in m["cands"]))
                if bestt is None or sc_ > bestt[0]:
                    bestt = (sc_, sa, tn, minute, e_)
            if bestt and bestt[0] >= 3:
                az2, tan2 = bestt[1], bestt[2]
                log(f"  second image {g}: acquired about {bestt[3] // 60 + int(opt.get('tz', 3.0)) - int(opt.get('tz', 3.0)):02d}:{bestt[3] % 60:02d} local "
                    f"(sun {bestt[4]:.1f} deg) - fits {bestt[0]} candidates")
        if az2 is None:
            a_all = [c[1] for it in good for c in it[2]["cands"][:2] if c[0] >= 4]
            if len(a_all) < 6:
                a_all = [c[1] for it in items for c in it[2]["cands"][:2] if c[0] >= 4]
            if len(a_all) >= 3:
                az2 = max(np.arange(0, 360, 1.0), key=lambda a0: sum(abs(wrap180(a - a0)) <= 8 for a in a_all))
        if tan2 is None and az2 is not None:
            rat = []
            for r, p, m in good:
                c = [c for c in m["cands"] if abs(wrap180(c[1] - az2)) <= 12 and c[0] >= 4]
                if c:
                    rat.append(p["streak"]["length_m"] * t1 / max(c, key=lambda c: c[0])[0])
            tan2 = float(np.median(rat)) if len(rat) >= 4 else None
        if tan2 is None and az2 is not None:                  # fall back to the sun position for the acquisition date
            mm = re.match(r"(\d{4})(\d{2})(\d{2})", g or "")
            if mm:
                la_ = float(np.mean([img.to_latlon(*it[1]["streak"]["start"])[0] for it in items]))
                lo_ = float(np.mean([img.to_latlon(*it[1]["streak"]["start"])[1] for it in items]))
                e2, _ = elevation_from_date(dt.date(int(mm.group(1)), int(mm.group(2)), int(mm.group(3))), opt.get("tz", 3.0), la_, lo_, az2, None)
                if e2:
                    tan2 = math.tan(e2 * D2R)
        if az2 is None or tan2 is None:
            log(f"  second image {g or ''}: could not calibrate its sun - enter 2nd-image sun elevation/azimuth"); continue
        log(f"  second image {g or '(one acquisition)'}: {len(items)} candidates, its shadow direction {az2 % 360:.0f} deg, sun elevation {math.degrees(math.atan(tan2)):.1f} deg")
        for r, p, m in items:
            p["_m2"] = dict(m, az2=az2, tan2=tan2)
            h1 = r["height_m"]
            c = [c for c in m["cands"] if abs(wrap180(c[1] - az2)) <= 15]
            if not c:
                r["second_check"] = "no matching shadow"; r["h2_m"] = ""
            else:
                best = min(c, key=lambda c: abs(c[0] * tan2 - h1))
                h2 = best[0] * tan2
                r["h2_m"] = round(h2, 1)
                r["second_check"] = "agrees" if abs(h2 - h1) <= 0.35 * max(h1, 1.0) else "different height"
            r["second_date"] = g
    n_ag = 0
    for r, p in rows:
        chk = r.get("second_check")
        if not chk:
            continue
        if chk == "agrees":
            n_ag += 1
            r["status"] = r["status"] + " - 2nd image agrees"
        else:
            r["status"] = r["status"] + f" - 2nd image: {chk}"
    log(f"Second image check: {n_ag} of {len(todo)} candidates confirmed (same base, matching shadow and height).")
    return n_ag


# ======================================================================= automatic scan (no points needed)
RASTER_EXT = (".tif", ".tiff", ".jp2", ".img", ".ecw", ".sid", ".png", ".jpg")


def area_latlons(path):
    """Coordinates (lat, lon) of an area file: KML/KMZ, SHP (WGS84), CSV/TXT points, or an image file (its four corners)."""
    lls = []
    ext = os.path.splitext(path)[1].lower()
    if ext in RASTER_EXT:
        from rasterio.warp import transform as _tr
        with rasterio.open(path) as d:
            b = d.bounds
            xs, ys = [b.left, b.right, b.right, b.left], [b.top, b.top, b.bottom, b.bottom]
            if d.crs and not d.crs.is_geographic:
                xs, ys = _tr(d.crs, "EPSG:4326", xs, ys)
        return [(y, x) for x, y in zip(xs, ys)]
    if ext in (".kml", ".kmz"):
        if ext == ".kmz":
            with zipfile.ZipFile(path) as z:
                text = z.read(next(n for n in z.namelist() if n.lower().endswith(".kml"))).decode("utf-8", "replace")
        else:
            text = open(path, encoding="utf-8", errors="replace").read()
        for block in re.findall(r"<coordinates>([\s\S]*?)</coordinates>", text):
            for tok in block.split():
                v = tok.split(",")
                if len(v) >= 2:
                    lls.append((float(v[1]), float(v[0])))
    elif ext == ".shp":
        prj = os.path.splitext(path)[0] + ".prj"
        if os.path.exists(prj) and "PROJCS" in open(prj).read().upper():
            raise ValueError("The area shapefile is projected. Export it in WGS 1984 (geographic) first.")
        for sh in shapefile.Reader(path).shapes():
            lls += [(y, x) for x, y in sh.points]
    else:
        try:
            lls = [(p["lat"], p["lon"]) for p in read_points(path)]
        except Exception:
            lls = []
    if not lls:
        raise ValueError(f"'Limit to area' file {os.path.basename(path)} has no coordinates I can read. Use a KML/KMZ, a WGS84 shapefile, "
                         "a CSV with lat/lon columns (corner points are enough), or an image file whose extent is the area.")
    return lls


def read_aoi(path, img, buffer_m=0, dn=0.0, de=0.0):
    """Bounding box (col0,row0,col1,row1) in image pixels of the features in an area file."""
    lls = area_latlons(path)
    if not lls:
        raise ValueError("No coordinates found in the area file.")
    px = [img.to_pixel(la - dn / 110700.0, lo - de / (111320.0 * math.cos(la * D2R))) for la, lo in lls]
    b = buffer_m / img.pm
    c0 = max(0, int(min(c for c, r in px) - b)); c1 = min(img.ds.width, int(max(c for c, r in px) + b) + 1)
    r0 = max(0, int(min(r for c, r in px) - b)); r1 = min(img.ds.height, int(max(r for c, r in px) + b) + 1)
    if c1 <= c0 or r1 <= r0:
        raise ValueError("The area does not overlap the image.")
    return c0, r0, c1, r1


def _image_scale(img):
    """One brightness scale for the whole image (16-bit / 11-bit imagery -> 0..255)."""
    if img.ds.dtypes[0] == "uint8":
        return 1.0
    f = max(1, int(max(img.ds.width, img.ds.height) / 2000))
    a = img.ds.read(img.bands, out_shape=(len(img.bands), max(1, img.ds.height // f), max(1, img.ds.width // f))).astype(np.float32)
    return 255.0 / max(1.0, float(np.percentile(a[a > 0], 99.5)) if (a > 0).any() else 1.0)


def scan_tile(L, img, shaz, spread, step, min_len_m, max_m, core):
    """All thin dark streaks in one tile. L = brightness array; core = (x0,y0,x1,y1) tile-pixel box where a streak
    must start (so that overlapping tiles do not report the same object twice). Returns list of dicts in tile pixels."""
    H, W = L.shape
    out = []
    k = max(2, int(round(3.0 / img.pm)))
    min_px = min_len_m / img.pm
    diag = int(math.ceil(math.hypot(W, H)))
    for az in np.arange(shaz - spread, shaz + spread + 0.1, step):
        ang = math.degrees(math.atan2(-math.cos(az * D2R) / img.my, math.sin(az * D2R) / img.mx))
        M = cv2.getRotationMatrix2D((W / 2, H / 2), ang, 1.0)
        M[0, 2] += (diag - W) / 2; M[1, 2] += (diag - H) / 2      # keep the whole tile inside the rotated canvas
        Lr = cv2.warpAffine(L, M, (diag, diag), flags=cv2.INTER_LINEAR, borderValue=255)
        contrast = np.minimum(np.roll(Lr, k, 0), np.roll(Lr, -k, 0)) - Lr
        dark = ((Lr < 95) & (contrast > 18)).astype(np.uint8)
        n, lab, st, _ = cv2.connectedComponentsWithStats(dark, connectivity=8)
        inv = cv2.invertAffineTransform(M)
        for i in range(1, n):
            x, y, w, h, area = st[i]
            if w < min_px or w * img.pm > max_m or area < 6:
                continue
            length = (w - 1) * img.pm
            if h * img.pm > max(3.5, 0.15 * length) + img.pm:
                continue
            width = area / w * img.pm
            if width > 3.5 or width < AUTO_MIN_WIDTH:
                continue
            sub = lab[y:y + h, x:x + w] == i
            ys, xs = np.nonzero(sub)
            xs = xs + x; ys = ys + y
            x0 = xs.min(); y0 = float(np.median(ys[xs <= x0 + 2]))
            x1 = xs.max(); y1 = float(np.median(ys[xs >= x1 - 2]))
            # gaps: a real shadow is continuous; a dashed lane marking is not
            fill = len(np.unique(xs)) / float(w)
            if fill < 0.8:
                continue
            # the sun side (just before the start) must not continue as a dark line (kerbs, lane markings, fences)
            yy = int(round(y0)); a0 = int(max(0, x0 - 6.0 / img.pm)); a1 = int(max(0, x0 - 1.0 / img.pm))
            if a1 > a0:
                before = dark[max(0, yy - 1):yy + 2, a0:a1].any(0).mean()
                if before > 0.35:
                    continue
            p0 = inv @ np.array([x0, y0, 1.0]); p1 = inv @ np.array([x1, y1, 1.0])
            if not (core[0] <= p0[0] < core[2] and core[1] <= p0[1] < core[3]):
                continue
            out.append(dict(length_m=length, width_m=width, az=float(az), start=(p0[0], p0[1]), end=(p1[0], p1[1]),
                            contrast=float(contrast[ys, xs].mean()), start_dist_m=0.0))
    return out


def wall_contact(img, s, skip_m=4.0):
    """Share of the shadow's length (after the first skip_m) that runs right beside a bright roof edge, 1-3.5 m to either side.
    A minaret / pole shadow lies over ground with no roof alongside; the narrow shadow strip along a building wall has a roof
    beside it all the way. 0 = free-standing shadow, 1 = runs along a roof edge for its whole length."""
    (x0, y0), (x1, y1) = s["start"], s["end"]
    L = math.hypot(x1 - x0, y1 - y0)
    if L * img.pm < skip_m + 2:
        return 0.0
    ux, uy = (x1 - x0) / L, (y1 - y0) / L; px_, py_ = -uy, ux
    half = int(L / 2 + 40 / img.pm)
    a, c0, r0 = img.read((x0 + x1) / 2, (y0 + y1) / 2, half)
    if a is None:
        return 0.0
    g = a[:3].mean(0).astype(np.float32)
    thr = float(np.percentile(g, 70))
    hw = s.get("width_m", 2.0) / 2 / img.pm
    ts = np.arange(skip_m / img.pm, L, max(1.0, 0.5 / img.pm))
    offs = np.arange(1.0 / img.pm, 3.6 / img.pm, max(1.0, 0.5 / img.pm)) + hw
    res = []
    for sign in (1, -1):
        xs = (x0 - c0) + ux * ts[:, None] + sign * px_ * offs[None, :]
        ys = (y0 - r0) + uy * ts[:, None] + sign * py_ * offs[None, :]
        v = cv2.remap(g, xs.astype(np.float32), ys.astype(np.float32), cv2.INTER_LINEAR, borderValue=0)
        res.append(float((v.mean(1) > thr).mean()))
    return max(res)


def dedupe_streaks(cands, pm, shaz=None):
    """Same object seen at several angles / in overlapping tiles -> keep the longest (with shaz: of nearly equal lengths,
    the one closest to the sun's shadow direction - a short wide shadow reads equally long over a wide fan of angles)."""
    if shaz is None:
        cands.sort(key=lambda s: -s["length_m"])
    else:
        cands.sort(key=lambda s: -(s["length_m"] - 0.05 * abs(wrap180(s["az"] - shaz))))
    keep = []
    for s in cands:
        sx, sy = s["start"]
        dup = False
        for k in keep:
            kx, ky = k["start"]; ex, ey = k["end"]
            if math.hypot(sx - kx, sy - ky) * pm < 5:
                dup = True; break
            # start lies on an already kept (longer) streak -> part of the same shadow
            vx, vy = ex - kx, ey - ky; ll = vx * vx + vy * vy
            if ll > 0:
                t = max(0.0, min(1.0, ((sx - kx) * vx + (sy - ky) * vy) / ll))
                if math.hypot(sx - (kx + t * vx), sy - (ky + t * vy)) * pm < 3:
                    dup = True; break
        if not dup:
            keep.append(s)
    return keep


def sun_for_scan(opt, img, shaz, dn, de, la_c, lo_c, log):
    """Sun elevation for the scan modes: known-height points -> metadata value -> date."""
    # sun elevation
    el, el_src = None, ""
    if opt.get("points") and opt.get("use_known", True):
        kp = [p for p in read_points(opt["points"]) if p.get("known_height")]
        ratios = []
        for p in kp:
            c, r = img.to_pixel(p["lat"] - dn / 110700.0, p["lon"] - de / (111320.0 * math.cos(p["lat"] * D2R)))
            if 0 <= c < img.ds.width and 0 <= r < img.ds.height:
                s = find_streak(img, c, r, shaz, opt.get("search_m", 25), opt["max_shadow_m"])
                if s:
                    ratios.append(p["known_height"] / s["length_m"])
        if len(ratios) >= 2:
            el = math.degrees(math.atan(float(np.median(ratios))))
            el_src = f"calibrated from {len(ratios)} known heights"
        elif kp:
            log(f"Only {len(ratios)} of {len(kp)} known-height points gave a shadow; not enough to calibrate.")
    if el is None and opt.get("sun_elev") is not None:
        el = float(opt["sun_elev"]); el_src = opt.get("_meta_src") or "entered by user (metadata)"
    if el is None and opt.get("date") is not None:
        el, tloc = elevation_from_date(opt["date"], opt.get("tz", 3.0), la_c, lo_c, shaz, opt.get("time"))
        if el is None:
            raise ValueError("On that date the sun never stands opposite the measured shadow direction. Check the date.")
        el_src = f"from date {opt['date']} and shadow direction (sun at {tloc} local)"
    if el is None:
        raise ValueError("Give the sun elevation, the image date, or a points file with 2+ known heights.")
    return el, el_src


def run_scan(opt, log=print, progress=lambda f: None, stop=lambda: False):
    """Scan the whole image (or an area) for thin shadows of minarets, towers, masts, poles."""
    img = open_image(opt["image"])
    log(f"Image {img.ds.width} x {img.ds.height} px, {img.mx:.2f} x {img.my:.2f} m per pixel")
    dn, de = opt.get("offset_n", 0.0) or 0.0, opt.get("offset_e", 0.0) or 0.0
    if opt.get("area"):
        C0, R0, C1, R1 = read_aoi(opt["area"], img, 0, dn, de)
        log(f"Scanning only the area in {os.path.basename(opt['area'])}: {C1 - C0} x {R1 - R0} px")
    else:
        C0, R0, C1, R1 = 0, 0, img.ds.width, img.ds.height
    scale = _image_scale(img)
    _meta_defaults(opt, *img.to_latlon((C0 + C1) / 2, (R0 + R1) / 2), log)
    # shadow direction from a grid of windows inside the scan area
    shaz = opt.get("shadow_az")
    if shaz is None:
        grid = [(C0 + (C1 - C0) * (i + 0.5) / 5, R0 + (R1 - R0) * (j + 0.5) / 5) for i in range(5) for j in range(5)]
        shaz = detect_shadow_azimuth(img, [(int(c), int(r)) for c, r in grid], log)
        if shaz is None:
            raise ValueError("Could not detect the shadow direction (area too small?). Enter it manually.")
    la_c, lo_c = img.to_latlon((C0 + C1) / 2, (R0 + R1) / 2)
    el, el_src = sun_for_scan(opt, img, shaz, dn, de, la_c, lo_c, log)
    log(f"Sun elevation used: {el:.2f} deg  ({el_src})")
    tan = math.tan(el * D2R)
    min_h = opt.get("min_height") or 0.0
    min_len = max(5.0, 0.9 * min_h / tan)                  # 10 % slack: measured length is checked again below
    log(f"Looking for thin shadows {min_len:.1f}-{opt['max_shadow_m']:.0f} m long (objects above about {min_h:.0f} m)")
    # tiles
    T = 1024
    pad = int((opt["max_shadow_m"] + 15) / img.pm)
    tiles = [(c, r) for r in range(R0, R1, T) for c in range(C0, C1, T)]
    cands = []
    acq = AcquisitionSun(opt, img, (el, shaz, el_src), log)
    tile_ll = [img.to_latlon(min(C1, c + T // 2), min(R1, r + T // 2)) for c, r in tiles]
    if acq.active:
        log("Image metadata footprints - each part gets the sun of its own strip:" if acq.meta is not None else "Several acquisitions in this area - each part gets the sun of its own acquisition:")
        acq.prepare([(la_, lo_, min(C1, c + T // 2), min(R1, r + T // 2)) for (la_, lo_), (c, r) in zip(tile_ll, tiles)])
    opt["_calib"] = known_object_calibration(img, opt, lambda la_, lo_: acq.at(la_, lo_)[1], log, stop=stop)
    log(f"STEP Scanning for thin shadows ({len(tiles)} tiles)")
    t0 = time.time(); t_log = t0
    for ti, (c, r) in enumerate(tiles):
        if ti and time.time() - t_log > 30:
            t_log = time.time()
            log(f"  {100 * ti / len(tiles):.0f}% scanned ({ti} of {len(tiles)} tiles, {len(cands)} raw streaks) - about {int((t_log - t0) / ti * (len(tiles) - ti) / 60) + 1} min left")
        if stop():
            raise ValueError("Stopped by user.")
        progress(ti / max(1, len(tiles)))
        if hasattr(img.ds, "prefetch"):               # the next tiles' imagery downloads while this one is scanned
            for c2, r2 in tiles[ti:ti + 4]:
                img.ds.prefetch(c2 - pad, r2 - pad, min(C1, c2 + T) + pad, min(R1, r2 + T) + pad)
        cc0, rr0 = max(0, c - pad), max(0, r - pad)
        cc1, rr1 = min(img.ds.width, min(C1, c + T) + pad), min(img.ds.height, min(R1, r + T) + pad)
        a = img.ds.read(img.bands, window=Window(cc0, rr0, cc1 - cc0, rr1 - rr0)).astype(np.float32)
        if scale != 1.0:
            a *= scale
        if a.shape[0] == 1:
            a = np.repeat(a, 3, 0)
        L = a.mean(0)
        if (L > 0).mean() < 0.05:
            continue                                        # empty / no-data tile
        L[L <= 0] = 255                                     # no-data never looks like shadow
        core = (c - cc0, r - rr0, min(C1, c + T) - cc0, min(R1, r + T) - rr0)
        el_t, shaz_t, src_t = acq.at(*tile_ll[ti])
        ml_t = max(5.0, 0.9 * min_h / math.tan(el_t * D2R))
        for s in scan_tile(L, img, shaz_t, opt.get("spread", 20), opt.get("step", 4), ml_t, opt["max_shadow_m"], core):
            s["start"] = (s["start"][0] + cc0, s["start"][1] + rr0); s["end"] = (s["end"][0] + cc0, s["end"][1] + rr0)
            s["el"], s["el_src"], s["shaz"] = el_t, src_t, shaz_t
            cands.append(s)
    progress(1.0)
    found = dedupe_streaks(cands, img.pm)
    log(f"{len(found)} separate thin shadows found")
    model = load_model(opt.get("model")) if opt.get("use_model", True) else None
    if model is not None:
        log(f"Ranking with the learned model ({int(model['n_pos'])} confirmed / {int(model['n_neg'])} rejected examples)")
    # build result rows (same outputs as point mode)
    rows = []
    azs = [s["az"] for s in found]
    med_az = float(np.median(azs)) if azs else shaz
    acq.close()
    for s in found:
        el_s = s.get("el", el)
        if acq.active:
            med_az = s.get("shaz", med_az)               # each acquisition has its own shadow direction
        h = s["length_m"] * math.tan(el_s * D2R)
        if h < min_h:
            continue
        bl, bo = img.to_latlon(*s["start"]); tl, to = img.to_latlon(*s["end"])
        bl += dn / 110700; bo += de / (111320 * math.cos(bl * D2R)); tl += dn / 110700; to += de / (111320 * math.cos(tl * D2R))
        lo_ = max(0.0, (s["length_m"] - 1) * math.tan((el_s - 2) * D2R)); hi_ = (s["length_m"] + 1) * math.tan((el_s + 2) * D2R)
        st = "ok"
        if h > 60:
            st = "check: very tall - verify on review sheet"
        elif s["width_m"] < AUTO_OK_WIDTH:
            st = "check: thin shadow - may be a gap between buildings"
        elif abs(wrap180(s["az"] - med_az)) > 10:
            st = "check: direction differs from other shadows"
        elif s["contrast"] < 30:
            st = "check: faint shadow"
        ch = make_chip(img, s["start"], s["end"], s["width_m"])
        vec = chip_vector(ch, s["length_m"], s["width_m"], s["contrast"], 0.0) if ch is not None else None
        ms = model_score(model, vec) if (model is not None and vec is not None) else None
        if ms is not None:
            s["mscore"] = ms
            st = model_class(model, ms) + " (model)" + ("" if st == "ok" else " / " + st.replace("check: ", ""))
        # a vertical object's shadow points along the sun: other directions are kerbs, walls, car rows; very thin dark
        # lines are gaps between buildings - these are never results, whatever the model says
        if abs(wrap180(s["az"] - med_az)) > 10 or s["width_m"] < AUTO_OK_WIDTH:
            st = "unlikely (rule) / " + ("direction differs from the sun's shadow direction" if abs(wrap180(s["az"] - med_az)) > 10
                                         else "thin dark line - gap between buildings")
        elif wall_contact(img, s) >= 0.8:
            st = ("possible (model) / runs along a building wall" if st.startswith("likely")
                  else "unlikely (rule) / runs along a building wall")
        r = dict(status=st, height_m=round(h, 1), height_low_m=round(lo_, 1), height_high_m=round(hi_, 1), height_ft=round(h * FT, 1),
                 shadow_m=round(s["length_m"], 2), shadow_az=round(s["az"], 1), sun_elev=round(el_s, 2), lat=round(bl, 7), lon=round(bo, 7),
                 dms=f"{dms(bo, 'E', 'W')} {dms(bl, 'N', 'S')}", tip_lat=round(tl, 7), tip_lon=round(to, 7), sun_source=s.get("el_src", el_src),
                 input_lat="", input_lon="", known_height_m="", width_m=round(s["width_m"], 2),
                 model_score=round(ms, 2) if ms is not None else "")
        p = dict(inside=True, col=s["start"][0], row=s["start"][1], streak=s, chip=ch, vec=vec)
        rows.append((r, p))
    if opt.get("second"):
        second_view_check(rows, img, opt, el, log=log, progress=progress, stop=stop)
    rows.sort(key=rank_key)
    cap = int(opt.get("max_results", 1000))
    if len(rows) > cap:
        log(f"Keeping the best {cap} of {len(rows)} candidates (ranked) - in dense city blocks most of the rest are walls and gaps.")
        rows = rows[:cap]
    for i, (r, p) in enumerate(rows, 1):
        r["name"] = f"AUTO-{i:04d}"
    from collections import Counter as _C
    _c = _C(r["status"].split()[0] for r, _ in rows)
    log(f"{len(rows)} objects at or above {min_h:.0f} m (" + ", ".join(f"{v} {k}" for k, v in _c.most_common()) + ")")
    opt = dict(opt); opt.setdefault("out_name", "auto_scan_heights")
    write_outputs(rows, img, opt, shaz, el, el_src, log)
    return [r for r, _ in rows]


def read_sites(path):
    """Mosques / sites as list of (lat, lon, radius_m). Polygons (KML/SHP) -> centroid + half-size; points -> radius 30 m."""
    ext = os.path.splitext(path)[1].lower()
    feats = []
    if ext == ".gz":
        import gzip
        with gzip.open(path, "rt") as f:
            for r in csv.DictReader(f):
                feats.append((float(r["lat"]), float(r["lon"]), max(15.0, float(r["radius_m"]))))
        return feats
    groups = []
    if ext in (".kml", ".kmz"):
        if ext == ".kmz":
            with zipfile.ZipFile(path) as z:
                text = z.read(next(n for n in z.namelist() if n.lower().endswith(".kml"))).decode("utf-8", "replace")
        else:
            text = open(path, encoding="utf-8", errors="replace").read()
        for pm in re.findall(r"<Placemark[\s\S]*?</Placemark>", text):
            cs = []
            for block in re.findall(r"<coordinates>([\s\S]*?)</coordinates>", pm):
                cs += [(float(t.split(",")[1]), float(t.split(",")[0])) for t in block.split() if len(t.split(",")) >= 2]
            if cs:
                groups.append(cs)
    elif ext == ".shp":
        prj = os.path.splitext(path)[0] + ".prj"
        if os.path.exists(prj) and "PROJCS" in open(prj).read().upper():
            raise ValueError("The mosques shapefile is projected. Export it in WGS 1984 (geographic) first.")
        groups = [[(y, x) for x, y in sh.points] for sh in shapefile.Reader(path).shapes() if sh.points]
    else:
        groups = [[(p["lat"], p["lon"])] for p in read_points(path)]
    for cs in groups:
        la = sum(c[0] for c in cs) / len(cs); lo = sum(c[1] for c in cs) / len(cs)
        r = max([math.hypot((c[0] - la) * 110700, (c[1] - lo) * 111320 * math.cos(la * D2R)) for c in cs] + [0])
        feats.append((la, lo, max(30.0, min(150.0, r))))
    return feats


def builtin_mosques():
    for d in (os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.abspath(sys.argv[0]))):
        f = os.path.join(d, "mosques_ksa.csv.gz")
        if os.path.exists(f):
            return f
    raise ValueError("Built-in mosque list not found. Choose a mosques file (points or outlines).")


# ----------------------------------------------------------------------- known tall structures (OpenStreetMap)
OSM_TO_TYPE = {"water tank": "tank", "chimney": "smokestack", "flagpole": "pole", "lighting tower": "lighting structure",
               "lighthouse": "tower"}
STRUCTURE_GROUPS = {"pylon": ("pylon",), "tower": ("tower", "communication tower", "mast", "lighthouse", "lighting tower"),
                    "water": ("water tower", "water tank"), "minaret": ("minaret",), "other": ("chimney", "crane", "flagpole")}


def builtin_structures():
    for d in (os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.abspath(sys.argv[0]))):
        f = os.path.join(d, "structures_gcc.csv.gz")
        if os.path.exists(f):
            return f
    raise ValueError("Built-in structures list (structures_gcc.csv.gz) not found next to the program.")


def read_structures(path=None, kinds=None):
    """Tall structures: list of dict(lat, lon, radius, type, osm_h). Built-in OSM list, or your CSV/SHP/KML points with a type column."""
    import gzip
    out = []
    if path is None or path.lower().endswith(".gz"):
        with gzip.open(path or builtin_structures(), "rt") as f:
            for r in csv.DictReader(f):
                out.append(dict(lat=float(r["lat"]), lon=float(r["lon"]), radius=float(r["radius_m"] or 0), type=r["type"],
                                osm_h=float(r["osm_height_m"]) if r.get("osm_height_m") else None))
    else:
        for p in read_points(path):
            out.append(dict(lat=p["lat"], lon=p["lon"], radius=0.0, type=p.get("otype") or "tower", osm_h=p.get("known_height")))
    if kinds:
        allow = set(t for k in kinds for t in STRUCTURE_GROUPS.get(k, (k,)))
        out = [x for x in out if x["type"] in allow]
    return out


class AcquisitionSun:
    """Sun per acquisition for an image downloaded from a service that mixes acquisitions (e.g. WV02 September + GE01
    December): elevation can differ by 20+ deg, so one sun for the whole area makes heights wrong by 2x. The date at each
    place comes from the service; the shadow direction of each acquisition is measured from windows inside it."""

    def __init__(self, opt, img, default, log=print):
        self.opt, self.img, self.default, self.log = opt, img, default, log
        self.src = None; self.by_date = {}
        self.meta = opt.get("_meta")
        self.cache = getattr(img, "_acq_dates", None)
        if self.cache is None:
            self.cache = {}
            try:
                img._acq_dates = self.cache                   # dates looked up once per image, shared by the steps
            except Exception:
                pass
        if self.meta is None and opt.get("_service_url") and len(opt.get("_dates") or []) > 1 and opt.get("sun_elev") is None and opt.get("shadow_az") is None:
            try:
                self.src = SecondImage(opt["_service_url"], opt.get("out_dir"), log=lambda *a: None)
            except Exception:
                self.src = None

    @property
    def active(self):
        return self.src is not None or self.meta is not None

    def date_at(self, la, lo):
        key = (round(la, 3), round(lo, 3))           # ~100 m: acquisition seams run through towns
        if key not in self.cache:
            try:
                self.cache[key] = self.src.date(la, lo) or ""
            except Exception:
                self.cache[key] = ""
        return self.cache[key]

    def prepare(self, sites):
        """sites: list of (lat, lon, col, row). Detects the shadow direction of every acquisition."""
        if self.meta is not None:                     # metadata footprints: every site gets the sun of its strip
            groups = {}
            for la, lo, c, r in sites:
                m = self.meta.at(la, lo)
                groups.setdefault(m["label"] if m else None, []).append((la, lo, c, r))
            for lab, g in groups.items():
                if lab is None:
                    self.log(f"  {len(g)} sites outside every footprint: sun {self.default[0]:.1f} deg")
                    continue
                m = self.meta.at(g[0][0], g[0][1])
                meta_verify_directions(self.meta, self.img, g, self.log)
                if m["sun_az"] is None:
                    m["sun_az"], m["az_src"] = (self.default[1] + 180.0) % 360.0, "provisional"
                self.log(f"  {lab}: {len(g)} sites, sun elevation {m['el']:.2f} deg, shadow direction "
                         f"{(m['meas_shaz'] if m.get('meas_shaz') is not None else (m['sun_az'] + 180) % 360):.0f} deg ({m.get('az_src')})"
                         + (f", satellite az {m['sat_az']:.0f} elev {m['sat_el']:.0f}" if m.get("sat_az") is not None and m.get("sat_el") is not None else ""))
            if self.meta.overlaps:
                self.log(f"  {self.meta.overlaps} places lie where footprints overlap - the newest strip is used")
            return
        if not self.active:
            return
        from concurrent.futures import ThreadPoolExecutor
        todo = list({(round(la, 3), round(lo, 3)) for la, lo, c, r in sites} - set(self.cache))
        with ThreadPoolExecutor(max_workers=8) as ex_:                 # acquisition dates in parallel
            for key, d_ in zip(todo, ex_.map(lambda k: self.src.date(*k), todo)):
                self.cache[key] = d_ or ""
        groups = {}
        for la, lo, c, r in sites:
            groups.setdefault(self.date_at(la, lo), []).append((la, lo, c, r))
        shared = getattr(self.img, "_acq_sun", None)
        if shared is None:
            try:
                self.img._acq_sun = shared = {}
            except Exception:
                shared = {}
        for d_, g in groups.items():
            if d_ in shared:                          # measured in an earlier step on the same image
                self.by_date[d_] = shared[d_]
                self.log(f"  acquisition {d_}: {len(g)} sites, sun elevation {shared[d_][0]:.1f} deg, shadow direction {shared[d_][1]:.0f} deg")
                continue
            m_ = re.match(r"(\d{4})(\d{2})(\d{2})", d_ or "")
            if not m_:
                continue
            pick = g[:: max(1, len(g) // 25)][:25]
            az_ = detect_shadow_azimuth(self.img, [(int(c), int(r)) for _, _, c, r in pick], lambda *a: None)
            la_ = float(np.mean([x[0] for x in g])); lo_ = float(np.mean([x[1] for x in g]))
            day = dt.date(int(m_.group(1)), int(m_.group(2)), int(m_.group(3)))
            e_, sa, tl, _ = sun_for_acquisition(day, round(lo_ / 15.0), la_, lo_, az_ if az_ is not None else self.default[1])
            self.by_date[d_] = shared[d_] = (e_, sa, f"acquisition {d_} ~{tl}, sun {e_:.1f} deg, shadow dir {sa:.0f}")
            self.log(f"  acquisition {d_}: {len(g)} sites, sun elevation {e_:.1f} deg, shadow direction {sa:.0f} deg (satellite pass ~{tl})")

    def at(self, la, lo):
        if self.meta is not None:
            s_ = self.meta.summary_at(la, lo)
            if s_ is None:
                return self.default
            return s_[0], (s_[1] if s_[1] is not None else self.default[1]), s_[2]
        if not self.active:
            return self.default
        return self.by_date.get(self.date_at(la, lo), self.default)

    def close(self):
        if self.src is not None:
            self.src.close()


def run_structures(opt, log=print, progress=lambda f: None, stop=lambda: False):
    """Heights of known tall structures - power pylons, masts / towers, water towers and tanks, minarets, chimneys - taken from
    OpenStreetMap (built-in list) or your own file; each one measured from its shadow with the method for its type.
    Nothing else (buildings, trees, walls, cars) is reported."""
    img = open_image(opt["image"])
    log(f"Image {img.ds.width} x {img.ds.height} px, {img.mx:.2f} x {img.my:.2f} m per pixel")
    dn, de = opt.get("offset_n", 0.0) or 0.0, opt.get("offset_e", 0.0) or 0.0
    if opt.get("area"):
        C0, R0, C1, R1 = read_aoi(opt["area"], img, 0, dn, de)
    else:
        C0, R0, C1, R1 = 0, 0, img.ds.width, img.ds.height
    sites = read_structures(opt.get("structures") or opt.get("_builtin"), opt.get("structure_kinds"))
    sdn, sde = (dn, de) if opt.get("structures") else (0.0, 0.0)
    inside = []
    for x in sites:
        c, r = img.to_pixel(x["lat"] - sdn / 110700.0, x["lon"] - sde / (111320.0 * math.cos(x["lat"] * D2R)))
        if C0 <= c < C1 and R0 <= r < R1:
            inside.append((x, c, r))
    from collections import Counter
    log(f"{len(inside)} known structures inside the {'area' if opt.get('area') else 'image'} "
        f"({'OpenStreetMap' if not opt.get('structures') else os.path.basename(opt['structures'])}): "
        + ", ".join(f"{v} {k}" for k, v in Counter(x["type"] for x, _, _ in inside).most_common()))
    if not inside:
        log("No pylons / towers / masts / water towers are mapped in OpenStreetMap here.")
        os.makedirs(opt["out_dir"], exist_ok=True)
        with open(os.path.join(opt["out_dir"], opt.get("out_name", "structure_heights") + ".csv"), "w", newline="", encoding="utf-8-sig") as f:
            f.write("name,type,status,height_m\n")
        return []
    la_c = float(np.mean([x["lat"] for x, _, _ in inside])); lo_c = float(np.mean([x["lon"] for x, _, _ in inside]))
    _meta_defaults(opt, la_c, lo_c, log)
    shaz = opt.get("shadow_az")
    if shaz is None:
        pick = inside[:: max(1, len(inside) // 25)][:25]
        shaz = detect_shadow_azimuth(img, [(int(c), int(r)) for _, c, r in pick], log)
        if shaz is None:
            grid = [(C0 + (C1 - C0) * (i + 0.5) / 5, R0 + (R1 - R0) * (j + 0.5) / 5) for i in range(5) for j in range(5)]
            shaz = detect_shadow_azimuth(img, [(int(c), int(r)) for c, r in grid], log)
        if shaz is None:
            raise ValueError("Could not detect the shadow direction; enter it manually.")
    el, el_src = sun_for_scan(opt, img, shaz, dn, de, la_c, lo_c, log)
    # several acquisitions in a service image: every structure gets the sun of its own acquisition
    acq = AcquisitionSun(opt, img, (el, shaz, el_src), log)
    if acq.active:
        log("Image metadata footprints - each structure gets the sun of its own strip:" if acq.meta is not None else "Several acquisitions in this area - each structure gets the sun of its own acquisition:")
        acq.prepare([(x["lat"], x["lon"], c, r) for x, c, r in inside])
    opt["_calib"] = known_object_calibration(img, opt, lambda la_, lo_: acq.at(la_, lo_)[1], log, stop=stop)
    sun_at = acq.at
    log(f"Sun elevation used: {el:.2f} deg  ({el_src})")
    min_h = opt.get("min_height") or 0.0
    rows = []; below = 0; none_ = 0
    log(f"STEP Measuring {len(inside)} structures")
    t0 = time.time(); t_log = t0
    for i, (x, c, r) in enumerate(inside):
        if stop():
            raise ValueError("Stopped by user.")
        progress(i / len(inside))
        if hasattr(img, "prefetch_point"):
            for x2, c2, r2 in inside[i:i + 6]:
                img.prefetch_point(c2, r2, int((max(10.0, min(30.0, x2["radius"] + 8.0)) + 130) / img.pm))
        if i and time.time() - t_log > 30:
            t_log = time.time()
            log(f"  {i} of {len(inside)} structures measured - about {int((t_log - t0) / i * (len(inside) - i) / 60) + 1} min left")
        el_, shaz_, src_ = sun_at(x["lat"], x["lon"])
        tan_ = math.tan(el_ * D2R)
        t_ = OSM_TO_TYPE.get(x["type"], x["type"])
        o_ = dict(opt, search_m=max(10.0, min(30.0, x["radius"] + 8.0)))
        ml = max(3.0, 0.5 * min_h / tan_) if min_h else 3.0
        try:
            if x["type"] == "water tower":              # stalk + tank: the longer of thin and wide shadow
                a_ = find_streak(img, c, r, shaz_, o_["search_m"], o_.get("max_shadow_m", 80), min_len=ml)
                b_ = wide_shadow(img, c, r, shaz_, max_m=max(o_.get("max_shadow_m", 80), 120))
                cand = [z for z in (a_, b_) if z is not None]
                st = max(cand, key=lambda z: z["length_m"]) if cand else None
                method = "water tower (stalk + tank shadow)"
            else:
                st, method = measure_object(img, c, r, t_, shaz_, o_, min_len=ml, claim=x["osm_h"], tan_el=tan_)
        except Exception as ex:
            st, method = None, "error: " + str(ex)[:60]
        if st is None or st["length_m"] < 2:
            none_ += 1
            continue
        h = st["length_m"] * tan_
        if h < min_h:
            below += 1
            continue
        status = "ok"
        if x["osm_h"]:
            status = ("ok - agrees with OSM height" if abs(h - x["osm_h"]) <= max(3.0, 0.2 * x["osm_h"])
                      else f"check: OpenStreetMap says {x['osm_h']:.0f} m")
        elif "lattice" in method or "wide" in method or "water" in method or "alternative" in method:
            status = "ok - verify (" + method.split(" (")[0] + ")"
        row = streak_row(st, img, el_, src_, dn, de, status)
        row.update(type=x["type"], osm_height_m=x["osm_h"] or "", method=method, input_lat=round(x["lat"], 7), input_lon=round(x["lon"], 7))
        rows.append((row, dict(inside=True, col=c, row=r, streak=st)))
    progress(1.0)
    acq.close()
    order = {k: i for i, k in enumerate(("pylon", "communication tower", "tower", "mast", "water tower", "water tank", "minaret"))}
    rows.sort(key=lambda t_: (order.get(t_[0]["type"], 9), -t_[0]["height_m"]))
    cnt = Counter()
    for r_, _ in rows:
        cnt[r_["type"]] += 1
        r_["name"] = f"{r_['type'][:3].upper().replace(' ', '')}-{cnt[r_['type']]:04d}"
    log(f"{len(rows)} structures measured at or above {min_h:.0f} m (" + ", ".join(f"{v} {k}" for k, v in cnt.most_common()) + ")"
        + (f"; {below} below {min_h:.0f} m" if below else "") + (f"; no shadow found for {none_}" if none_ else ""))
    opt = dict(opt); opt.setdefault("out_name", "structure_heights")
    write_outputs(rows, img, opt, shaz, el, el_src, log)
    base = os.path.join(opt["out_dir"], opt["out_name"])
    with open(base + ".csv", "w", newline="", encoding="utf-8-sig") as f:   # with type / OSM height / method columns
        cols = ["name", "type", "status", "height_m", "height_low_m", "height_high_m", "height_ft", "osm_height_m", "shadow_m", "shadow_az",
                "sun_elev", "method", "dms", "lat", "lon", "tip_lat", "tip_lon", "input_lat", "input_lon", "sun_source"]
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader()
        for r_, _ in rows:
            w.writerow(r_)
    return [r_ for r_, _ in rows]


def streak_row(s, img, el, el_src, dn, de, status):
    tan = math.tan(el * D2R)
    h = s["length_m"] * tan
    bl, bo = img.to_latlon(*s["start"]); tl, to = img.to_latlon(*s["end"])
    bl += dn / 110700; bo += de / (111320 * math.cos(bl * D2R)); tl += dn / 110700; to += de / (111320 * math.cos(tl * D2R))
    lo_ = max(0.0, (s["length_m"] - 1) * math.tan((el - 2) * D2R)); hi_ = (s["length_m"] + 1) * math.tan((el + 2) * D2R)
    return dict(status=status, height_m=round(h, 1), height_low_m=round(lo_, 1), height_high_m=round(hi_, 1), height_ft=round(h * FT, 1),
                shadow_m=round(s["length_m"], 2), shadow_az=round(s["az"], 1), sun_elev=round(el, 2), lat=round(bl, 7), lon=round(bo, 7),
                dms=f"{dms(bo, 'E', 'W')} {dms(bl, 'N', 'S')}", tip_lat=round(tl, 7), tip_lon=round(to, 7), sun_source=el_src,
                input_lat="", input_lon="", known_height_m="")


def _labels_in_sites_box(opt, log):
    """A review-page labels CSV put in the 'Mosques file' box: learn from it, then search the built-in mosque list."""
    f = opt.get("mosques")
    if f and f.lower().endswith(".csv") and is_labels_file(f):
        log(f"{os.path.basename(f)} is a labels file from the review page, not a mosque list - learning from it first "
            "(next time use TRAIN with it), then searching the built-in mosque list.")
        try:
            run_train([f], log=log, model_out=opt.get("model"))
        except Exception as ex:
            log(f"  could not learn from it: {ex}")
        opt["mosques"] = None


def run_mosques(opt, log=print, progress=lambda f: None, stop=lambda: False):
    """Automatic minaret search: look for tall thin shadows around every mosque in the image (built-in list or your own)."""
    _labels_in_sites_box(opt, log)
    img = open_image(opt["image"])
    log(f"Image {img.ds.width} x {img.ds.height} px, {img.mx:.2f} x {img.my:.2f} m per pixel")
    dn, de = opt.get("offset_n", 0.0) or 0.0, opt.get("offset_e", 0.0) or 0.0
    src = opt.get("mosques") or builtin_mosques()
    sites = read_sites(src)
    if opt.get("area"):
        C0, R0, C1, R1 = read_aoi(opt["area"], img, 0, dn, de)
    else:
        C0, R0, C1, R1 = 0, 0, img.ds.width, img.ds.height
    inside = []
    # the built-in list is OpenStreetMap (true WGS84, like the image); a file of yours is in your reference frame
    sdn, sde = (dn, de) if opt.get("mosques") else (0.0, 0.0)
    for la, lo, rad in sites:
        c, r = img.to_pixel(la - sdn / 110700.0, lo - sde / (111320.0 * math.cos(la * D2R)))
        if C0 <= c < C1 and R0 <= r < R1:
            inside.append((la, lo, rad, c, r))
    log(f"{len(inside)} mosques inside the {'area' if opt.get('area') else 'image'} "
        f"({'built-in OpenStreetMap list' if not opt.get('mosques') else os.path.basename(src)})")
    if not inside:
        raise ValueError("No mosques fall inside the image / area.")
    la_c = float(np.mean([x[0] for x in inside])); lo_c = float(np.mean([x[1] for x in inside]))
    _meta_defaults(opt, la_c, lo_c, log)
    shaz = opt.get("shadow_az")
    spread = opt.get("spread", 20)
    if shaz is None:
        shaz = detect_shadow_azimuth(img, [(int(c), int(r)) for *_, c, r in inside], log)
        if shaz is None:
            raise ValueError("Could not detect the shadow direction; enter it manually.")
        # the image-based estimate can be 20 deg off in dense blocks: search a wide fan around it
        spread = opt.get("spread", 35)
        log("Tip: enter the shadow direction (sun azimuth from the metadata + 180) for faster, cleaner results.")
    el, el_src = sun_for_scan(opt, img, shaz, dn, de, la_c, lo_c, log)
    log(f"Sun elevation used: {el:.2f} deg  ({el_src})")
    acq = AcquisitionSun(opt, img, (el, shaz, el_src), log)
    if acq.active:
        log("Image metadata footprints - each mosque gets the sun of its own strip:" if acq.meta is not None else "Several acquisitions in this area - each mosque gets the sun of its own acquisition:")
        acq.prepare([(la, lo, c, r) for la, lo, rad, c, r in inside])
        spread = opt.get("spread", 20)               # direction measured per acquisition: a narrower fan
    opt["_calib"] = known_object_calibration(img, opt, lambda la_, lo_: acq.at(la_, lo_)[1], log, stop=stop)
    tan = math.tan(el * D2R)
    min_h = opt.get("min_height") or 0.0
    min_len = max(4.0, 0.9 * min_h / tan)
    model = load_model(opt.get("model")) if opt.get("use_model", True) else None
    if model is not None:
        log(f"Using learned model ({int(model['n_pos'])} confirmed / {int(model['n_neg'])} rejected examples, AUC {float(model['cv_auc']):.2f})")
    else:
        log("No learned model - candidates are ranked by shadow length. Label the review page and use 'Train' to create one.")
    per = opt.get("per_mosque", 4 if model is not None else 2)
    max_h = opt.get("max_height", 60.0)
    cands = []
    log(f"STEP Searching around {len(inside)} mosques")
    t0 = time.time(); t_log = t0
    for i, (la, lo, rad, c, r) in enumerate(inside):
        if stop():
            raise ValueError("Stopped by user.")
        progress(i / len(inside))
        if hasattr(img, "prefetch_point"):            # fetch the next mosques' imagery while this one is measured
            for la2, lo2, rad2, c2, r2 in inside[i:i + 6]:
                img.prefetch_point(c2, r2, int((min(90.0, rad2 + 12.0) + opt["max_shadow_m"] + 10) / img.pm))
        if i and time.time() - t_log > 30:
            t_log = time.time()
            log(f"  {i} of {len(inside)} mosques searched - about {int((t_log - t0) / i * (len(inside) - i) / 60) + 1} min left")
        search = min(90.0, rad + 12.0)
        el_m, shaz_m, src_m = acq.at(la, lo)
        tan_m = math.tan(el_m * D2R)
        cs = find_streak(img, c, r, shaz_m, search, opt["max_shadow_m"] / max(0.3, tan_m / tan) if acq.active else opt["max_shadow_m"],
                         spread=spread, step=opt.get("az_step", 2), collect=True, min_len=max(4.0, 0.75 * min_h / tan_m), bridge_m=opt.get("bridge_m", 0.0),
                         detach=opt.get("detach", True))
        # thin streaks (< 1.3 m) are mostly gaps between buildings, kerbs or fences, not minarets
        cs = [x for x in cs if x["width_m"] >= AUTO_MIN_WIDTH]
        for x in cs:
            x["score"] = x["length_m"] - 0.3 * x["start_dist_m"]
            x["mosque"] = i; x["site"] = (la, lo); x["el"] = el_m; x["el_src"] = src_m
        cs = dedupe_streaks(cs, img.pm, shaz_m)
        cs.sort(key=lambda x: -x["score"])
        if model is not None:                       # learned ranking: look at the 6 longest, keep the best by model score
            cs = cs[:6]
            for x in cs:
                x["chip"] = make_chip(img, x["start"], x["end"], x["width_m"])
                if x["chip"] is not None:
                    x["vec"] = chip_vector(x["chip"], x["length_m"], x["width_m"], x["contrast"], x["start_dist_m"])
                    x["mscore"] = model_score(model, x["vec"])
                else:
                    x["mscore"] = -99.0
            cs.sort(key=lambda x: -x["mscore"])
        for rank, x in enumerate(cs[:per], 1):
            x["rank"] = rank
        cands += cs[:per]
        if (i + 1) % 50 == 0:
            log(f"  {i + 1} of {len(inside)} mosques searched, {len(cands)} candidate shadows")
    progress(1.0)
    if model is None:                                # no model: chips are still saved so the results can be labelled
        for s in cands:
            s["chip"] = make_chip(img, s["start"], s["end"], s["width_m"])
            if s["chip"] is not None:
                s["vec"] = chip_vector(s["chip"], s["length_m"], s["width_m"], s["contrast"], s["start_dist_m"])
    found = dedupe_streaks(cands, img.pm)
    acq.close()
    rows = []
    for s in found:
        h = s["length_m"] * math.tan(s.get("el", el) * D2R)
        if h < 0.8 * min_h:                         # the thin top of a minaret often fades: shadows read a little short
            continue
        if model is not None:
            st = model_class(model, s.get("mscore", -99.0)) + " (model)"
            wc = wall_contact(img, s)
            s["wall"] = wc
            if wc >= 0.8:                            # shadow strip along a roof edge: what most false alarms look like
                st = {"likely (model)": "possible (model) - runs along a building wall",
                      "possible (model)": "unlikely - runs along a building wall"}.get(st, st)
        else:
            st = "likely - verify" if s.get("rank", 1) == 1 else "possible - 2nd shadow at this mosque"
            if s["width_m"] < AUTO_OK_WIDTH:
                st = "possible - thin, may be a gap between buildings"
        if h > max_h:
            st = "unlikely - longer than a minaret: wall or kerb shadow?"
        rr = streak_row(s, img, s.get("el", el), s.get("el_src", el_src), dn, de, st)
        rr.update(width_m=round(s["width_m"], 2), mosque_lat=round(s["site"][0], 6), mosque_lon=round(s["site"][1], 6),
                  mosque=s.get("mosque"), dist=round(s["start_dist_m"], 1),
                  model_score=round(s["mscore"], 2) if "mscore" in s else "")
        rows.append((rr, dict(inside=True, col=s["start"][0], row=s["start"][1], streak=s, chip=s.get("chip"), vec=s.get("vec"))))
    if model is not None and not opt.get("show_all_per_mosque"):
        # one result per mosque; a second one only when it is 'likely' too (most mosques show one minaret shadow)
        by_m = {}
        for r, p in rows:
            by_m.setdefault(r.get("mosque"), []).append((r, p))
        for lst in by_m.values():
            lst.sort(key=lambda t: -(t[1]["streak"].get("mscore", -99.0)))
            shown = 0
            for r, p in lst:
                if r["status"].startswith("unlikely"):
                    continue
                if shown >= 2 or (shown == 1 and not r["status"].startswith("likely")):
                    r["status"] = "unlikely - weaker extra candidate at the same mosque"
                else:
                    shown += 1
    if opt.get("second"):
        second_view_check(rows, img, opt, el, log=log, progress=progress, stop=stop)
    rows.sort(key=rank_key)
    for i, (r, p) in enumerate(rows, 1):
        r["name"] = f"MNR-{i:04d}"
    finalize_heights(rows, dict(opt, out_name=opt.get("out_name", "minaret_scan_heights")), log)
    try:
        os.makedirs(opt["out_dir"], exist_ok=True)
        pk = write_pick_html(rows, img, os.path.join(opt["out_dir"], opt.get("out_name", "minaret_scan_heights")), "Minarets")
        if pk:
            log(f"Pick page: {os.path.basename(pk)} - one card per mosque with its best shadows numbered 1-4: press the number of the "
                "real minaret (0 = none), Save picks, then TRAIN with the saved file. The picks become the confirmed results.")
    except Exception as ex:
        log(f"  (pick page not written: {ex})")
    n_l = sum(1 for r, _ in rows if r["status"].startswith("likely"))
    log(f"{len(rows)} candidate minaret shadows at or above {min_h:.0f} m around {len(inside)} mosques ({n_l} likely). "
        "Open the review page, mark Yes/No and train: the model learns your imagery.")
    opt = dict(opt); opt.setdefault("out_name", "minaret_scan_heights")
    write_outputs(rows, img, opt, shaz, el, el_src, log)
    return [r for r, _ in rows]


# ======================================================================= self test
def selftest(folder):
    """Synthetic 0.5 m image with 6 towers and known shadows; checks the full pipeline."""
    from rasterio.transform import from_origin
    os.makedirs(folder, exist_ok=True)
    W = H = 1200
    img = np.full((3, H, W), 175, np.uint8)
    rng = np.random.default_rng(1)
    img = np.clip(img + rng.normal(0, 6, img.shape), 0, 255).astype(np.uint8)
    el, shaz = 50.0, 300.0
    towers = [(300, 300, 20), (700, 300, 28), (300, 800, 35), (800, 800, 18), (550, 550, 45), (950, 450, 24)]
    # buildings (bright roofs) with their own shadows, towers with thin shadows
    for (c, r, h) in towers:
        L = h / math.tan(el * D2R) / 0.5
        dx, dy = math.sin(shaz * D2R), -math.cos(shaz * D2R)
        for b in range(3):
            cv2.rectangle(img[b], (c - 3, r - 3), (c + 3, r + 3), 235, -1)
            # 5 px line: OpenCV adds 2.5 px round caps at both ends, so trim them to keep the visible length = L
            cv2.line(img[b], (int(round(c + dx * 6.5)), int(round(r + dy * 6.5))), (int(round(c + dx * (1.5 + L))), int(round(r + dy * (1.5 + L)))), 45, 5)
    x0, y0 = 680000.0, 2722000.0                      # UTM 38N, 0.5 m square pixels
    tr = from_origin(x0, y0, 0.5, 0.5)
    tif = os.path.join(folder, "selftest_image.tif")
    with rasterio.open(tif, "w", driver="GTiff", width=W, height=H, count=3, dtype="uint8", crs="EPSG:32638", transform=tr) as d:
        d.write(img)
    pcsv = os.path.join(folder, "selftest_points.csv")
    xs = [x0 + (c + 0.5) * 0.5 for c, r, h in towers]; ys = [y0 - (r + 0.5) * 0.5 for c, r, h in towers]
    lons, lats = warp_transform("EPSG:32638", "EPSG:4326", xs, ys)
    with open(pcsv, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["name", "lat", "lon", "true_height"])
        for i, ((c, r, h), la, lo) in enumerate(zip(towers, lats, lons), 1):
            w.writerow([f"T{i}", la, lo, h])
    rows = run_batch(dict(image=tif, points=pcsv, out_dir=os.path.join(folder, "selftest_output"), search_m=8, max_shadow_m=80,
                          sun_elev=el, shadow_az=None, min_height=None), log=print)
    errs = []
    for (c, r, h), row in zip(towers, rows):
        got = row.get("height_m")
        print(f"  tower true {h} m -> measured {got} m")
        errs.append(abs((got or 0) - h))
    ok = max(errs) <= 3.0
    # same image as JPEG 2000: proves the JP2 driver is present in this build
    jp2 = os.path.join(folder, "selftest_image.jp2")
    try:
        with rasterio.open(tif) as src:
            prof = src.profile.copy(); prof.update(driver="JP2OpenJPEG"); prof.pop("tiled", None); prof.pop("interleave", None)
            prof.pop("blockxsize", None); prof.pop("blockysize", None); prof.pop("compress", None)
            with rasterio.open(jp2, "w", **prof) as dst:
                dst.write(src.read())
        rows2 = run_batch(dict(image=jp2, points=pcsv, out_dir=os.path.join(folder, "selftest_output_jp2"), search_m=8, max_shadow_m=80,
                               sun_elev=el, shadow_az=None, min_height=None), log=print)
        e2 = max(abs((r.get("height_m") or 0) - h) for (c, r_, h), r in zip(towers, rows2))
        print("JP2 read test: max error %.1f m" % e2)
        ok = ok and e2 <= 3.0
    except Exception as ex:
        print("JP2 read test FAILED:", ex); ok = False
    # reference heights: a wrong sun (55 instead of 50 deg -> heights x1.22) is corrected from 4 known heights; then the
    # same correction on a finished result (ACTUAL_H typed into its points shapefile, shadows 3 m too long)
    try:
        rcsv = os.path.join(folder, "selftest_refs.csv")
        with open(rcsv, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["obst_id", "lat", "lon", "height_agl"])
            for i, ((c, r, h), la, lo) in enumerate(zip(towers, lats, lons), 1):
                if i <= 4:
                    w.writerow([f"E{i}", la + 3 / 110700.0, lo, h])           # survey point a few metres off
        rows3 = run_batch(dict(image=tif, points=pcsv, out_dir=os.path.join(folder, "selftest_refcal"), search_m=8, max_shadow_m=80,
                               sun_elev=55.0, shadow_az=None, min_height=None, ref_heights=rcsv, _ref_state={}), log=print)
        e3 = max(abs((r.get("height_m") or 0) - h) for (c, r_, h), r in zip(towers, rows3))
        rp_ = os.path.join(folder, "selftest_refcal", "shadow_heights_points.shp")
        rd_ = shapefile.Reader(rp_); fl_ = [f_[0] for f_ in rd_.fields[1:]]
        recs_ = [(sr.shape.points[0], dict(zip(fl_, sr.record))) for sr in rd_.iterShapeRecords()]; rd_.close()
        wr_ = shapefile.Writer(os.path.join(folder, "selftest_refcal", "edited_points"), shapeType=shapefile.POINT)
        for fd_ in (("NAME", "C", 40, 0), ("STATUS", "C", 60, 0), ("HEIGHT_M", "F", 8, 1), ("SHADOW_M", "F", 8, 2), ("SHADOW_AZ", "F", 6, 1),
                    ("SUN_ELEV", "F", 6, 2), ("ACTUAL_H", "F", 8, 1)):
            wr_.field(*fd_)
        truth_ = {}
        for i, ((x_, y_), d_) in enumerate(recs_):
            s_ = float(d_["SHADOW_M"]) + 3.0; t_ = math.tan(float(d_["SUN_ELEV"]) * D2R)
            truth_[d_["NAME"]] = (s_ - 3.0) * t_
            wr_.point(x_, y_); wr_.record(d_["NAME"], "ok", round(s_ * t_, 1), s_, d_["SHADOW_AZ"], d_["SUN_ELEV"], round(truth_[d_["NAME"]], 1) if i < 4 else None)
        wr_.close(); open(os.path.join(folder, "selftest_refcal", "edited_points.prj"), "w").write(PRJ)
        out4, fit4 = correct_result_file(os.path.join(folder, "selftest_refcal", "edited_points.shp"), None, log=print)
        e4 = max(abs(float(r_["height_m"]) - truth_[r_["name"]]) for r_ in csv.DictReader(open(out4, encoding="utf-8-sig")))
        ok_ref = e3 <= 3.0 and e4 <= 0.3 and abs(fit4["b"] - 3.0) < 0.2
        print(f"Reference heights: wrong sun corrected, max error {e3:.1f} m; finished result corrected (ACTUAL_H), max error {e4:.2f} m",
              "OK" if ok_ref else "FAILED")
        ok = ok and ok_ref
    except Exception as ex:
        print("Reference heights test FAILED:", ex); traceback.print_exc(); ok = False
    # image metadata footprints (projected shapefile): left strip sun 50 / satellite opposite the sun (no hidden shadow),
    # right strip sun 52 / satellite on the sun side (heights raised for the hidden part); then a mosque search with only
    # the footprints (no sun elevation, no shadow direction entered)
    try:
        def _foot(path_, strips_):
            wf = shapefile.Writer(path_, shapeType=shapefile.POLYGON)
            for fd_ in (("CAT_ID", "C", 20, 0), ("ACQ_DATE", "C", 20, 0), ("SUN_ELEV", "F", 8, 2), ("SUN_AZIM", "F", 8, 2),
                        ("SAT_AZ", "F", 8, 2), ("SAT_ELEV", "F", 8, 2)):
                wf.field(*fd_)
            for (c0_, c1_), rec_ in strips_:
                x0_, y0_ = tr * (c0_, 0); x1_, y1_ = tr * (c1_, H)
                wf.poly([[(x0_, y0_), (x1_, y0_), (x1_, y1_), (x0_, y1_), (x0_, y0_)]]); wf.record(*rec_)
            wf.close()
            open(os.path.splitext(path_)[0] + ".prj", "w").write(rasterio.crs.CRS.from_epsg(32638).to_wkt())
        fp1 = os.path.join(folder, "selftest_footprints.shp")
        _foot(fp1, [((0, 650), ("A1", "2025-03-01", 50.0, 120.0, 300.0, 70.0)), ((650, W), ("B2", "2025-03-02", 52.0, 120.0, 120.0, 70.0))])
        o = use_metadata(dict(image=tif, points=pcsv, out_dir=os.path.join(folder, "selftest_meta"), search_m=8, max_shadow_m=80,
                              shadow_az=None, min_height=None), fp1)
        rows5 = run_batch(o, log=print)
        ok5 = True
        for (c, r_, h), r in zip(towers, rows5):
            if c < 650:
                ok5 &= abs(r["sun_elev"] - 50.0) < 0.01 and abs(r["height_m"] - h) <= 1.0 and not r.get("view_corr_m")
            else:
                k_ = 1 / math.tan(52 * D2R) - 1 / math.tan(70 * D2R)
                ok5 &= abs(r["sun_elev"] - 52.0) < 0.01 and abs(r["height_m"] - r["shadow_m"] / k_) <= 0.15 and (r.get("view_corr_m") or 0) > 3
        fp2 = os.path.join(folder, "selftest_footprint1.shp")
        _foot(fp2, [((0, W), ("C3", "2025-03-03", 50.0, 120.0, 300.0, 70.0))])
        o = use_metadata(dict(image=tif, out_dir=os.path.join(folder, "selftest_meta_mosques"), max_shadow_m=80, shadow_az=None, min_height=10,
                              mosques=os.path.join(folder, "selftest_mosques.csv")), fp2)
        if not os.path.exists(o["mosques"]):
            with open(o["mosques"], "w", newline="") as f:
                w = csv.writer(f); w.writerow(["name", "lat", "lon"])
                for i, ((c, r_, h), la, lo) in enumerate(zip(towers, lats, lons), 1):
                    w.writerow([f"M{i}", la + 4 / 110700.0, lo])
        got6 = run_mosques(o, log=print)
        hs6 = sorted(float(r["height_m"]) for r in got6)
        ok6 = len(hs6) == len(towers) and max(abs(a_ - b_) for a_, b_ in zip(hs6, sorted(h for c, r_, h in towers))) <= 3.0
        print(f"Metadata footprints: sun per strip + hidden-shadow correction {'OK' if ok5 else 'FAILED'}; "
              f"mosque search with footprints only: {len(hs6)} of {len(towers)} towers {hs6}", "OK" if ok5 and ok6 else "FAILED")
        ok = ok and ok5 and ok6
    except Exception as ex:
        print("Metadata footprint test FAILED:", ex); traceback.print_exc(); ok = False
    # light files: nDSM (float32 -> 16-bit decimetres + slender-object peaks) and footprints (shapefile -> GeoJSON); the
    # light versions must give the same nDSM heights and the same strip sun as the originals
    try:
        nd_p = os.path.join(folder, "selftest_ndsm.tif")
        na = np.random.default_rng(3).normal(0, 0.1, (H, W)).astype(np.float32)
        na[100:180, 900:1000] = 18.0                                            # a building: not a peak
        for (c, r, h) in towers:
            na[r - 3:r + 3, c - 3:c + 3] = h                                    # 3 x 3 m towers
        with rasterio.open(nd_p, "w", driver="GTiff", width=W, height=H, count=1, dtype="float32", crs="EPSG:32638", transform=tr, nodata=-9999) as d_:
            d_.write(na, 1)
        res_l = make_light_files(nd_p, [os.path.join(folder, "selftest_footprints.shp"), os.path.join(folder, "selftest_footprint1.shp")],
                                 os.path.join(folder, "selftest_light"), 8.0, log=print)
        pts_l = [dict(lat=la, lon=lo) for la, lo in zip(lats, lons)]
        e_l = max(abs(v["h"] - h) for v, (c, r, h) in zip(ndsm_heights(res_l["ndsm"], pts_l, 6.0), towers))
        e_p = max(abs(v["h"] - h) for v, (c, r, h) in zip(ndsm_heights(res_l["peaks"], pts_l, 6.0), towers))
        n_pk = len(__import__("json").load(open(res_l["peaks"]))["features"])
        m_a, m_b = MetadataStrips(os.path.join(folder, "selftest_footprints.shp"), log=lambda *a: None), MetadataStrips(res_l["meta"][0], log=lambda *a: None)
        same = all(abs(m_a.at(la, lo)["el"] - m_b.at(la, lo)["el"]) < 1e-6 for la, lo in zip(lats, lons))
        ok_l = e_l <= 0.06 and e_p <= 0.06 and n_pk == len(towers) and same and os.path.getsize(res_l["ndsm"]) < os.path.getsize(nd_p)
        # nDSM as VO points (UTM shapefile, field NDSM_H) and as polygons (field MAX): same heights, light GeoJSON
        vp = os.path.join(folder, "selftest_vo_ndsm"); vg = os.path.join(folder, "selftest_vo_ndsm_poly")
        wp_ = shapefile.Writer(vp, shapeType=shapefile.POINT); wp_.field("VO_ID", "C", 10, 0); wp_.field("NDSM_H", "F", 8, 2)
        wg_ = shapefile.Writer(vg, shapeType=shapefile.POLYGON)          # like ArcGIS Raster to Polygon of the nDSM
        for fd_ in (("Id", "N", 10, 0), ("gridcode", "N", 10, 0), ("DEM_Name", "C", 50, 0), ("Shape_Leng", "F", 19, 11), ("Shape_Area", "F", 19, 11)):
            wg_.field(*fd_)
        for i, (c, r, h) in enumerate(towers, 1):
            x_, y_ = tr * (c + 1, r + 1)
            wp_.point(x_, y_); wp_.record(f"V{i}", h)
            wg_.poly([[(x_ - 4, y_ + 4), (x_ + 4, y_ + 4), (x_ + 4, y_ - 4), (x_ - 4, y_ - 4), (x_ - 4, y_ + 4)]]); wg_.record(i, int(round(h)), "ndsm", 32.0, 64.0)
        wp_.close(); wg_.close()
        for b_ in (vp, vg):
            open(b_ + ".prj", "w").write(rasterio.crs.CRS.from_epsg(32638).to_wkt())
        e_vp = max(abs(v["h"] - h) for v, (c, r, h) in zip(ndsm_heights(vp + ".shp", pts_l, 6.0), towers))
        e_vg = max(abs(v["h"] - h) for v, (c, r, h) in zip(ndsm_heights(vg + ".shp", pts_l, 6.0), towers))
        lvg = make_light_ndsm(vg + ".shp", os.path.join(folder, "selftest_light"), 8.0, log=print)[0]
        e_lvg = max(abs(v["h"] - h) for v, (c, r, h) in zip(ndsm_heights(lvg, pts_l, 6.0), towers))
        foot_ = ndsm_heights(lvg, pts_l, 6.0)[0]["foot_m2"]
        ok_v = e_vp < 0.01 and e_vg < 0.01 and e_lvg < 0.01 and 60 < foot_ < 68
        print(f"nDSM as VO points / polygons: errors {e_vp:.2f} / {e_vg:.2f} m, light GeoJSON {e_lvg:.2f} m (footprint {foot_:.0f} m2)", "OK" if ok_v else "FAILED")
        ok_l = ok_l and ok_v
        try:
            resolve_ndsm(os.path.join(folder, "missing.gdb", "ndsm"), log=lambda *a: None)
        except ValueError as ex_:
            ok_l = ok_l and "not found" in str(ex_)
        print(f"Light files: nDSM {os.path.getsize(nd_p) / 1e6:.1f} -> {os.path.getsize(res_l['ndsm']) / 1e6:.1f} MB, error {e_l:.2f} m; "
              f"{n_pk} peaks for {len(towers)} towers (error {e_p:.2f} m); footprints GeoJSON same sun: {same}", "OK" if ok_l else "FAILED")
        ok = ok and ok_l
    except Exception as ex:
        print("Light files test FAILED:", ex); traceback.print_exc(); ok = False
    # sun calibration from objects of known height: 4 towers with their nDSM height, wrong provisional sun (58 instead of 50);
    # the shadows of the 4 give the sun, the other 2 towers must come out right
    try:
        kc = os.path.join(folder, "selftest_known_ndsm.csv")
        with open(kc, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["obj", "lat", "lon", "height_m"])
            for i, ((c, r_, h), la, lo) in enumerate(zip(towers, lats, lons), 1):
                if i <= 4:
                    w.writerow([f"K{i}", la, lo, h])
        o7 = dict(image=tif, points=pcsv, out_dir=os.path.join(folder, "selftest_suncal"), search_m=8, max_shadow_m=80, sun_elev=58.0,
                  shadow_az=None, min_height=None, ndsm=kc, use_known=False, _ref_state={})
        rows7 = run_batch(o7, log=print)
        cal7 = o7.get("_calib")
        e7 = max(abs(r["height_m"] - h) for (c, r_, h), r in list(zip(towers, rows7))[4:])
        el7 = math.degrees(math.atan(cal7["median_tan"])) if cal7 else 0
        # (the test image draws each shadow 2 m away from the tower centre, so the sun from the foot is ~47; the calibration
        #  absorbs that, which is what matters: the other towers come out right)
        ok7 = bool(cal7) and abs(el7 - 50) < 4 and e7 <= 2.0 and os.path.exists(os.path.join(folder, "selftest_suncal", "shadow_heights_sun_calibration.csv"))
        print(f"Sun calibration from known heights: sun {el7:.1f} deg (true 50, entered 58); other towers max error {e7:.1f} m", "OK" if ok7 else "FAILED")
        ok = ok and ok7
    except Exception as ex:
        print("Sun calibration test FAILED:", ex); traceback.print_exc(); ok = False
    # metadata without sun azimuth (fields like catalog_id, acq_date, sensor, off_nadir, sun_elev): the direction comes from
    # date + elevation; a footprint that does not belong to the image (newest on top, July sun 72) is recognised from the
    # known objects' shadows and the strip whose sun matches them (sun 50 on a date when the shadows point 300) is used
    try:
        la0, lo0 = float(np.mean(lats)), float(np.mean(lons))
        day_ok = None
        for dd in range(0, 365):
            d0 = (dt.date(2025, 1, 1) + dt.timedelta(days=dd)).isoformat()
            az_ = sun_azimuth_from_elevation(d0, 50.0, la0, lo0)
            if az_ is not None and abs(az_ - 120.0) < 1.0:
                day_ok = d0; break
        fp3 = os.path.join(folder, "selftest_footprints_noaz")
        wf = shapefile.Writer(fp3, shapeType=shapefile.POLYGON)
        for fd_ in (("catalog_id", "C", 40, 0), ("acq_date", "C", 10, 0), ("sensor", "C", 4, 0), ("off_nadir", "F", 13, 11), ("sun_elev", "F", 13, 11)):
            wf.field(*fd_)
        x0_, y0_ = tr * (0, 0); x1_, y1_ = tr * (W, H)
        ring = [(x0_, y0_), (x1_, y0_), (x1_, y1_), (x0_, y1_), (x0_, y0_)]
        wf.poly([ring]); wf.record("RIGHTSTRIP", day_ok, "WV03", 12.0, 50.0)
        wf.poly([ring]); wf.record("WRONGSTRIP", "2025-07-05", "WV02", 20.0, 72.0)
        wf.close(); open(fp3 + ".prj", "w").write(rasterio.crs.CRS.from_epsg(32638).to_wkt())
        o8 = use_metadata(dict(image=tif, points=pcsv, out_dir=os.path.join(folder, "selftest_meta_match"), search_m=8, max_shadow_m=80,
                               shadow_az=None, min_height=None, ndsm=os.path.join(folder, "selftest_known_ndsm.csv"), use_known=False,
                               _ref_state={}), fp3 + ".shp")
        rows8 = run_batch(o8, log=print)
        used8 = {str(r.get("meta_used", "")) for r in rows8}
        e8 = max(abs(r["height_m"] - h) for (c, r_, h), r in zip(towers, rows8))
        # (exact sun 50 is used; the test image draws shadows 2 m past the tower centre = +2.4 m, hence 3 m)
        ok8 = day_ok is not None and any("RIGHTSTRIP" in u for u in used8) and e8 <= 3.0
        print(f"Metadata without azimuth: date {day_ok} -> shadows 300 deg; wrong footprint recognised, matching strip used: "
              f"{sorted(used8)}; max error {e8:.1f} m", "OK" if ok8 else "FAILED")
        ok = ok and ok8
    except Exception as ex:
        print("Metadata matching test FAILED:", ex); traceback.print_exc(); ok = False
    # eTOD gap finder (Atlas buildings + ICAO areas + eTOD shapefile / AIXM + building shadows), all offline
    try:
        import etod_gaps
        ok_g = etod_gaps.selftest(folder, sys.modules[__name__], log=lambda m: print(m) if "gap finder (" in m else None)
        ok = ok and ok_g
    except Exception as ex:
        print("eTOD gap finder test FAILED:", ex); traceback.print_exc(); ok = False
    # automatic modes on the same image: must find exactly the 6 towers
    try:
        mcsv = os.path.join(folder, "selftest_mosques.csv")
        with open(mcsv, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["name", "lat", "lon"])
            for i, ((c, r, h), la, lo) in enumerate(zip(towers, lats, lons), 1):
                w.writerow([f"M{i}", la + 4 / 110700.0, lo])        # site point a few metres off the tower
        for name, fn, extra in (("mosque search", run_mosques, dict(mosques=mcsv)), ("whole-image scan", run_scan, dict())):
            o = dict(image=tif, out_dir=os.path.join(folder, "selftest_" + name.split()[0]), max_shadow_m=80, sun_elev=el,
                     shadow_az=None, min_height=10)
            o.update(extra)
            got = fn(o, log=print)
            hs = sorted(float(r["height_m"]) for r in got)
            errs_a = [abs(a_ - b_) for a_, b_ in zip(hs, sorted(h for c, r, h in towers))]
            good = len(hs) == len(towers) and max(errs_a) <= 3.0
            print(f"{name}: found {len(hs)} of {len(towers)} towers, heights {hs}", "OK" if good else "FAILED")
            ok = ok and good
    except Exception as ex:
        print("Automatic mode test FAILED:", ex); traceback.print_exc(); ok = False
    # second-image check (here the same image again, so every tower must be confirmed)
    try:
        o = dict(image=tif, out_dir=os.path.join(folder, "selftest_second"), max_shadow_m=80, sun_elev=el, shadow_az=None, min_height=10,
                 mosques=mcsv, second=tif)
        got = run_mosques(o, log=print)
        n_c = sum(1 for r in got if "2nd image agrees" in r["status"])
        print(f"Second image check: {n_c} of {len(got)} confirmed", "OK" if n_c == len(towers) else "FAILED")
        ok = ok and n_c == len(towers)
    except Exception as ex:
        print("Second image test FAILED:", ex); traceback.print_exc(); ok = False
    # training: label the 6 towers found by the mosque search as confirmed, learn together with the starter examples
    try:
        fo = os.path.join(folder, "selftest_mosque")
        names = [r["name"] for fn_ in ("minaret_scan_heights.csv", "minaret_scan_heights_unlikely.csv") if os.path.exists(os.path.join(fo, fn_))
                 for r in csv.DictReader(open(os.path.join(fo, fn_), encoding="utf-8-sig"))]
        with open(os.path.join(fo, "minaret_scan_heights_labels.csv"), "w", newline="") as f:
            f.write("name,label\n" + "".join(f"{n},Y\n" for n in names))
        mp = run_train([fo], log=print, model_out=os.path.join(folder, "selftest_model.npz"))
        mm = load_model(mp)
        n0_ = int(np.sum(np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "shadow_training_data.npz"))["y"])) \
            if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), "shadow_training_data.npz")) else 0
        good = mm is not None and int(mm["n_pos"]) >= n0_ + 5 and os.path.exists(os.path.join(folder, "selftest_mosque", "minaret_scan_heights_review.html"))
        print("Training + review page:", "OK" if good else "FAILED")
        ok = ok and good
    except Exception as ex:
        print("Training test FAILED:", ex); traceback.print_exc(); ok = False
    # labels saved anywhere: old export (name,label only; semicolons / BOM / CRLF as Excel writes it), new export with vectors,
    # and a labels file put into the mosques box by mistake
    try:
        import base64, tempfile
        fo = os.path.join(folder, "selftest_mosque")
        z = np.load(os.path.join(fo, "minaret_scan_heights_chips.npz"))
        names = [str(n) for n in z["names"]]
        d_old = os.path.join(folder, "selftest_labels", "reviewed"); os.makedirs(d_old, exist_ok=True)
        f_old = os.path.join(d_old, "minaret_scan_heights_labels.csv")
        with open(f_old, "w", newline="", encoding="utf-8-sig") as f:
            f.write("name;label\r\n" + "".join(f"{n};{'Y' if i % 2 == 0 else 'N'}\r\n" for i, n in enumerate(names)))
        m1 = load_model(run_train([f_old], log=print, model_out=os.path.join(folder, "selftest_model_old.npz")))
        d_new = tempfile.mkdtemp(prefix="shb_labels_")
        f_new = os.path.join(d_new, "my_labels.csv")
        with open(f_new, "w", newline="") as f:
            f.write("name,label,height_m,lat,lon,vec\n" + "".join(
                f"{n},{'Y' if i % 2 else 'N'},20,24.7,46.8,{base64.b64encode(np.asarray(v, np.float16).tobytes()).decode()}\n"
                for i, (n, v) in enumerate(zip(names, z["vecs"]))))
        m2 = load_model(run_train([f_new], log=print, model_out=os.path.join(folder, "selftest_model_new.npz")))
        msg = ""
        try:
            run_mosques(dict(image=tif, out_dir=os.path.join(folder, "selftest_labels", "out"), max_shadow_m=80, sun_elev=el, min_height=10,
                             mosques=f_new, model=os.path.join(folder, "selftest_model_box.npz")), log=print)
        except ValueError as ex:
            msg = str(ex)
        good = m1 is not None and m2 is not None and int(m1["n_pos"]) >= n0_ + 3 and int(m2["n_pos"]) >= n0_ + 3 \
            and "No points could be read" not in msg and os.path.exists(os.path.join(folder, "selftest_model_box.npz"))
        html_ok = '"v": "' in open(os.path.join(fo, "minaret_scan_heights_review.html"), encoding="utf-8").read()
        print("Labels from anywhere (old / new export, labels in mosques box):", "OK" if good and html_ok else f"FAILED {msg} html_vec={html_ok}")
        ok = ok and good and html_ok
    except Exception as ex:
        print("Labels test FAILED:", ex); traceback.print_exc(); ok = False
    # Google Earth: screenshot + view KML, GroundOverlay KML, and shadow lines (paths) without any image
    try:
        with rasterio.open(tif) as src_:
            arr = np.moveaxis(src_.read(), 0, -1)
        img0 = Img(tif)
        la_c, lo_c = img0.to_latlon(img0.ds.width / 2, img0.ds.height / 2)
        Wg, Hg, gsd_, head = 1400, 900, 0.40, 25.0
        alt = gsd_ * Wg / (2 * math.tan(math.radians(30)))
        ps = math.radians(head); Rm = 6371008.8
        kx = Rm * math.cos(math.radians(la_c)) * math.pi / 180; ky = Rm * math.pi / 180
        yy, xx = np.mgrid[0:Hg, 0:Wg]
        u = (xx + 0.5 - Wg / 2) * gsd_; w_ = (Hg / 2 - (yy + 0.5)) * gsd_
        e = u * math.cos(ps) + w_ * math.sin(ps); nn = -u * math.sin(ps) + w_ * math.cos(ps)
        lat_ = la_c + nn / ky; lon_ = lo_c + e / kx
        xs_, ys_ = warp_transform("EPSG:4326", img0.crs, lon_.ravel().tolist(), lat_.ravel().tolist())
        inv = ~img0.ds.transform
        cc = np.array([inv * (x_, y_) for x_, y_ in zip(xs_, ys_)], np.float32)
        shot = cv2.remap(arr, cc[:, 0].reshape(Hg, Wg), cc[:, 1].reshape(Hg, Wg), cv2.INTER_LINEAR, borderValue=(200, 200, 200))
        gdir = os.path.join(folder, "selftest_google_earth"); os.makedirs(gdir, exist_ok=True)
        Image.fromarray(shot).save(os.path.join(gdir, "screenshot.jpg"), quality=95)
        open(os.path.join(gdir, "screenshot.kml"), "w").write(
            f'<kml><PhotoOverlay><Camera><longitude>{lo_c}</longitude><latitude>{la_c}</latitude><altitude>{alt}</altitude>'
            f'<heading>{head}</heading><tilt>0</tilt><roll>0</roll><gx:altitudeMode>relativeToSeaFloor</gx:altitudeMode></Camera></PhotoOverlay></kml>')
        o = prepare_image(dict(image=os.path.join(gdir, "screenshot.jpg"), out_dir=gdir), log=print)
        rows_g = run_batch(dict(image=o["image"], points=pcsv, out_dir=os.path.join(gdir, "out"), search_m=8, max_shadow_m=80,
                                sun_elev=el, shadow_az=None, min_height=None), log=print)
        eg = [abs((r.get("height_m") or 0) - h) for (c, r_, h), r in zip(towers, rows_g)]
        good = max(eg) <= 3.0
        print(f"Google Earth screenshot: heights {[float(r.get('height_m') or 0) for r in rows_g]}", "OK" if good else "FAILED")
        ok = ok and good
        # GroundOverlay: north-up JPG + LatLonBox
        b_ = img0.ds.bounds
        lo_w, la_s = warp_transform(img0.crs, "EPSG:4326", [b_.left], [b_.bottom]); lo_e, la_n = warp_transform(img0.crs, "EPSG:4326", [b_.right], [b_.top])
        geo_n = os.path.join(gdir, "overlay.tif")
        from rasterio.warp import reproject as _rp, Resampling as _RS
        from rasterio.transform import from_bounds as _fb
        nw_, nh_ = 1000, 1000
        T_ = _fb(lo_w[0], la_s[0], lo_e[0], la_n[0], nw_, nh_)
        o3 = np.zeros((3, nh_, nw_), np.uint8)
        with rasterio.open(tif) as src_:
            for bi in range(3):
                _rp(rasterio.band(src_, bi + 1), o3[bi], dst_transform=T_, dst_crs="EPSG:4326", resampling=_RS.bilinear)
        Image.fromarray(np.moveaxis(o3, 0, -1)).save(os.path.join(gdir, "overlay.jpg"), quality=95)
        open(os.path.join(gdir, "overlay.kml"), "w").write(
            f'<kml><GroundOverlay><Icon><href>overlay.jpg</href></Icon><LatLonBox><north>{la_n[0]}</north><south>{la_s[0]}</south>'
            f'<east>{lo_e[0]}</east><west>{lo_w[0]}</west><rotation>0</rotation></LatLonBox></GroundOverlay></kml>')
        o = prepare_image(dict(image=os.path.join(gdir, "overlay.kml"), out_dir=gdir), log=print)
        rows_o = run_batch(dict(image=o["image"], points=pcsv, out_dir=os.path.join(gdir, "out_overlay"), search_m=8, max_shadow_m=80,
                                sun_elev=el, shadow_az=None, min_height=None), log=print)
        eo = [abs((r.get("height_m") or 0) - h) for (c, r_, h), r in zip(towers, rows_o)]
        good = max(eo) <= 3.0
        print(f"Google Earth GroundOverlay: heights {[float(r.get('height_m') or 0) for r in rows_o]}", "OK" if good else "FAILED")
        ok = ok and good
        # shadow lines drawn as paths: height = length x tan(sun)
        L_ = [h / math.tan(math.radians(el)) for c, r_, h in towers]
        pm_ = ""
        for (c, r_, h), la, lo, Lm in zip(towers, lats, lons, L_):
            la2 = la + Lm * math.cos(math.radians(shaz)) / 110700.0; lo2 = lo + Lm * math.sin(math.radians(shaz)) / (111320.0 * math.cos(math.radians(la)))
            pm_ += f"<Placemark><name>T{h}</name><LineString><coordinates>{lo},{la},0 {lo2},{la2},0</coordinates></LineString></Placemark>"
        open(os.path.join(gdir, "paths.kml"), "w").write(f"<kml><Document>{pm_}</Document></kml>")
        rows_l = run_lines(dict(points=os.path.join(gdir, "paths.kml"), out_dir=os.path.join(gdir, "out_lines"), sun_elev=el), log=print)
        el_ = [abs((r.get("height_m") or 0) - h) for (c, r_, h), r in zip(towers, rows_l)]
        rows_d = run_lines(dict(points=os.path.join(gdir, "paths.kml"), out_dir=os.path.join(gdir, "out_lines_date"), date=dt.date(2025, 3, 30), tz=3.0), log=print)
        good = max(el_) <= 0.5 and all(r.get("height_m") for r in rows_d)
        print(f"Shadow lines (paths): heights {[r.get('height_m') for r in rows_l]}, from date only {[r.get('height_m') for r in rows_d]}",
              "OK" if good else "FAILED")
        ok = ok and good
    except Exception as ex:
        print("Google Earth test FAILED:", ex); traceback.print_exc(); ok = False
    # imagery service read on demand (no download of the whole area, nothing saved): a fake tile service made from the test image
    try:
        from rasterio.warp import reproject as _rp, Resampling as _Rs
        _ds = rasterio.open(tif); _O = math.pi * 6378137.0
        def _tile(z, x, y):
            ts = 2 * _O / 2 ** z; Tt = from_origin(x * ts - _O, _O - y * ts, ts / 256, ts / 256)
            o_ = np.zeros((3, 256, 256), np.uint8)
            for b_ in range(3):
                _rp(rasterio.band(_ds, b_ + 1), o_[b_], dst_transform=Tt, dst_crs="EPSG:3857", resampling=_Rs.bilinear)
            if o_.max() == 0:
                o_[:] = 200
            bb = io.BytesIO(); Image.fromarray(np.moveaxis(o_, 0, -1)).save(bb, "JPEG", quality=92); return bb.getvalue()
        _orig_get = SecondImage._get
        def _fake_get(self_, u):
            if "identify" in u:
                return b'{"results":[{"attributes":{"SRC_DATE2":"20250923","NICE_DESC":"WV02"}}]}'
            if "/xyz/" in u:                              # the same imagery re-served as XYZ tiles (no dates of its own)
                z_, x_, y_ = [int(v) for v in re.findall(r"/xyz/(\d+)/(\d+)/(\d+)", u)[0]]
                return _tile(z_, x_, y_)
            z_, y_, x_ = [int(v) for v in u.split("/tile/")[1].split("/")[:3]]
            return _tile(z_, x_, y_)
        SecondImage._get = _fake_get
        try:
            sdir2 = os.path.join(folder, "selftest_service"); os.makedirs(sdir2, exist_ok=True)
            b_ = _ds.bounds
            alo, ala = warp_transform("EPSG:32638", "EPSG:4326", [b_.left, b_.right], [b_.bottom, b_.top])
            acsv = os.path.join(sdir2, "area.csv"); open(acsv, "w").write(f"name,lat,lon\nA,{ala[0]},{alo[0]}\nB,{ala[1]},{alo[1]}\n")
            o_ = prepare_image(dict(image="https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer", area=acsv,
                                    out_dir=sdir2, mosques=os.path.join(folder, "selftest_mosques.csv"), max_shadow_m=80, min_height=10,
                                    sun_elev=el, shadow_az=shaz, use_model=False), log=lambda *a: None)
            rws = run_mosques(o_, log=lambda *a: None)
            o_["image"].close()
            o2_ = prepare_image(dict(image="https://example.local/xyz/{z}/{x}/{y}.jpg", area=acsv, out_dir=sdir2, max_shadow_m=80),
                                log=lambda *a: None)
            o2_["image"].close()
            date_ok = o2_.get("date") == dt.date(2025, 9, 23)
            print("Service without dates, same picture as World Imagery -> its date:", o2_.get("date"), "OK" if date_ok else "FAILED")
            ok = ok and date_ok
            hs_ = sorted(round(float(r["height_m"]), 1) for r in rws)
            good = isinstance(o_["image"], ServiceImg) and len(rws) >= 5 and not os.path.exists(os.path.join(sdir2, "service_image.tif")) \
                and not [f for f in os.listdir(sdir2) if f.startswith(("shb", ".shb"))]
            print(f"Imagery service read on demand (no download, no temporary files): {len(rws)} of 6 found, heights {hs_}", "OK" if good else "FAILED")
            ok = ok and good
        finally:
            SecondImage._get = _orig_get
    except Exception as ex:
        print("On-demand service test FAILED:", ex); traceback.print_exc(); ok = False
    # protected services: HTTP Basic sign-in and ArcGIS Server token from user + password, WMSServer URL recognition
    try:
        import http.server, base64 as _b64, json as _json
        _cap = (b'<?xml version="1.0"?><WMT_MS_Capabilities version="1.1.1"><Capability><Request><GetMap><Format>image/png</Format>'
                b'</GetMap></Request><Layer><Title>r</Title><SRS>EPSG:4326</SRS><Layer><Name>0</Name></Layer></Layer></Capability></WMT_MS_Capabilities>')
        class _H(http.server.BaseHTTPRequestHandler):
            def log_message(self, *a):
                pass
            def _send(self, code, body, ct="text/xml", hdr=None):
                self.send_response(code); self.send_header("Content-Type", ct)
                for k_, v_ in (hdr or {}).items():
                    self.send_header(k_, v_)
                self.send_header("Content-Length", str(len(body))); self.end_headers(); self.wfile.write(body)
            def _wms(self, q):
                if "getcapabilities" in self.path.lower():
                    return self._send(200, _cap)
                bb = io.BytesIO(); Image.new("RGB", (int(q.get("WIDTH", ["8"])[0]), int(q.get("HEIGHT", ["8"])[0])), (120, 130, 140)).save(bb, "PNG")
                return self._send(200, bb.getvalue(), "image/png")
            def do_GET(self):
                import urllib.parse as up
                u_ = up.urlsplit(self.path); q = {k.upper(): v for k, v in up.parse_qs(u_.query).items()}
                if u_.path == "/basic/wms":
                    if self.headers.get("Authorization") != "Basic " + _b64.b64encode(b"tester:pw1").decode():
                        return self._send(401, b"no", hdr={"WWW-Authenticate": 'Basic realm="x"'})
                    return self._wms(q)
                if u_.path == "/arcgis/rest/info":
                    return self._send(200, _json.dumps({"authInfo": {"tokenServicesUrl": f"http://127.0.0.1:{_port}/arcgis/tokens/generateToken"}}).encode(), "application/json")
                if u_.path.endswith("/WMSServer"):
                    if q.get("TOKEN", [""])[0] != "TK1":
                        return self._send(200, b'{"error":{"code":499,"message":"Token Required"}}', "application/json")
                    return self._wms(q)
                self._send(404, b"nf")
            def do_POST(self):
                import urllib.parse as up
                d_ = up.parse_qs(self.rfile.read(int(self.headers.get("Content-Length", 0))).decode())
                ok_ = d_.get("username") == ["tester"] and d_.get("password") == ["pw1"]
                self._send(200, b'{"token":"TK1"}' if ok_ else b'{"error":{"code":400}}', "application/json")
        _srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _H); _port = _srv.server_address[1]
        threading.Thread(target=_srv.serve_forever, daemon=True).start()
        from rasterio.transform import from_origin as _fo
        res_ = []
        for url_, auth_ in ((f"http://127.0.0.1:{_port}/basic/wms?SERVICE=WMS&REQUEST=GetCapabilities", dict(user="tester", password="pw1")),
                            (f"http://127.0.0.1:{_port}/arcgis/services/Img/MapServer/WMSServer?request=GetCapabilities&service=WMS", dict(user="tester", password="pw1")),
                            (f"http://127.0.0.1:{_port}/basic/wms?SERVICE=WMS", {})):
            set_service_auth(**auth_)
            x_ = SecondImage(url_, folder, log=lambda *a: None)
            try:
                a_ = x_.fetch_grid(_fo(46.84, 24.73, 3e-6, 3e-6), 32, 32); res_.append(f"{x_.kind}:ok" if a_.mean() > 100 else f"{x_.kind}:blank")
            except PermissionError:
                res_.append(f"{x_.kind}:sign-in needed")
            finally:
                x_.close()
        set_service_auth()
        _srv.shutdown()
        good = res_ == ["wms:ok", "wms:ok", "wms:sign-in needed"]
        wa = ""
        if os.name == "nt":
            wa = "; Windows login sign-in: " + ("available" if _windows_auth() is not None else "NOT available")
            good = good and _windows_auth() is not None
        print(f"Protected services (Basic sign-in, ArcGIS token, ArcGIS WMSServer URL): {res_}{wa}", "OK" if good else "FAILED")
        ok = ok and good
    except Exception as ex:
        print("Protected service test FAILED:", ex); traceback.print_exc(); ok = False
    # minaret whose shadow starts inside the mosque's own shadow (one dark blob with it): found and measured from the base
    try:
        W2 = 600
        im2 = np.clip(np.full((3, W2, W2), 175, np.uint8) + np.random.default_rng(2).normal(0, 6, (3, W2, W2)), 0, 255).astype(np.uint8)
        sh2, el2, h2 = 330.0, 40.0, 22.0
        dx, dy = math.sin(sh2 * D2R), -math.cos(sh2 * D2R)
        c2, r2 = 300, 330
        poly = np.array([[c2 - 40, r2 + 10], [c2 + 30, r2 + 10], [c2 + 30 + dx * 20, r2 + 10 + dy * 20], [c2 - 40 + dx * 20, r2 + 10 + dy * 20]], np.int32)
        L2 = h2 / math.tan(el2 * D2R) / 0.5
        for b_ in range(3):
            cv2.fillPoly(im2[b_], [poly], 40)                                   # the mosque's wide shadow
            cv2.rectangle(im2[b_], (c2 - 40, r2 + 11), (c2 + 30, r2 + 60), 235, -1)   # the mosque roof; minaret at its edge
            cv2.line(im2[b_], (c2, r2 + 10), (int(round(c2 + dx * (L2 - 3))), int(round(r2 + 10 + dy * (L2 - 3)))), 40, 6)
        t2 = os.path.join(folder, "selftest_attached.tif")
        with rasterio.open(t2, "w", driver="GTiff", width=W2, height=W2, count=3, dtype="uint8", crs="EPSG:32638",
                           transform=from_origin(x0, y0, 0.5, 0.5)) as d:
            d.write(im2)
        mlo, mla = warp_transform("EPSG:32638", "EPSG:4326", [x0 + (c2 - 5) * 0.5], [y0 - (r2 + 35) * 0.5])
        mcsv = os.path.join(folder, "selftest_attached_mosque.csv")
        open(mcsv, "w").write(f"name,lat,lon\nM,{mla[0]},{mlo[0]}\n")
        rws = run_mosques(dict(image=t2, mosques=mcsv, out_dir=os.path.join(folder, "selftest_attached"), max_shadow_m=80, sun_elev=el2,
                               shadow_az=sh2, min_height=10, use_model=False), log=lambda *a: None)
        hh = max([r["height_m"] for r in rws] or [0])
        good = abs(hh - h2) <= 3.0
        print(f"Minaret shadow starting inside the mosque's shadow: {hh} m (true {h2} m)", "OK" if good else "FAILED")
        ok = ok and good
    except Exception as ex:
        print("Attached-shadow test FAILED:", ex); traceback.print_exc(); ok = False
    # known structures (OpenStreetMap-style list): only the listed objects are measured
    try:
        import gzip
        sdir = os.path.join(folder, "selftest_structures"); os.makedirs(sdir, exist_ok=True)
        sgz = os.path.join(sdir, "structures.csv.gz")
        kinds_ = ["mast", "tower", "minaret", "mast", "tower", "communication tower"]
        with gzip.open(sgz, "wt") as f:
            f.write("lat,lon,radius_m,type,osm_height_m\n")
            for (c, r_, h), la, lo, k in zip(towers, lats, lons, kinds_):
                f.write(f"{la + 2.0 / 110700},{lo},0,{k},{h if k == 'minaret' else ''}\n")   # pins 2 m off, like OSM
            f.write(f"{lats[0] + 0.0004},{lons[0] + 0.0004},0,water tower,\n")                  # empty ground: no shadow
        rows_s = run_structures(dict(image=tif, out_dir=os.path.join(sdir, "out"), structures=None, max_shadow_m=80, sun_elev=el,
                                     shadow_az=None, min_height=10, structure_kinds=["tower", "minaret", "water"], _builtin=sgz),
                                log=print)
        hs_ = {round(r["input_lat"] - 2.0 / 110700, 6): r["height_m"] for r in rows_s}
        es_ = [abs(hs_.get(round(la, 6), 0) - h) for (c, r_, h), la in zip(towers, lats)]
        good = len(rows_s) == 6 and max(es_) <= 3.0
        print(f"Structures mode: {len(rows_s)} measured, heights {[r['height_m'] for r in rows_s]}", "OK" if good else "FAILED")
        ok = ok and good
    except Exception as ex:
        print("Structures test FAILED:", ex); traceback.print_exc(); ok = False
    # nDSM (DSM - DTM) heights for typed obstacle points (issue-log style: Easting/Northing + remarks), with and without imagery
    try:
        ndir = os.path.join(folder, "selftest_ndsm"); os.makedirs(ndir, exist_ok=True)
        nd = np.zeros((600, 600), np.float32)                      # 1 m cells over the same ground, highest cell 3 m from each point
        for (c, r_, h) in towers:
            cc, rr = int(c * 0.5) + 3, int(r_ * 0.5)
            nd[rr - 1:rr + 2, cc - 1:cc + 2] = h - 2; nd[rr, cc] = h
        nd[100:140, 400:440] = 30.0                                # a building far from every point
        ntif = os.path.join(ndir, "ndsm.tif")
        with rasterio.open(ntif, "w", driver="GTiff", width=600, height=600, count=1, dtype="float32", crs="EPSG:32638",
                           transform=from_origin(x0, y0, 1.0, 1.0), nodata=-9999) as d:
            d.write(nd, 1)
        ncsv = os.path.join(ndir, "issue_log.csv")
        with open(ncsv, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["ID", "Category", "Remarks", "Easting", "Northing"])
            for i, ((c, r_, h), la, lo) in enumerate(zip(towers, lats, lons), 1):
                w.writerow([f"OBS-{i}", "Obstacle", f"Communication tower above {h - 5} m not captured", lo, la])
            w.writerow(["OBS-out", "Obstacle", "pylon above 20 m", 47.9, 25.9])
        rows_n = run_points_service(dict(points=ncsv, out_dir=os.path.join(ndir, "out_ndsm_only"), ndsm=ntif, ndsm_radius=10), log=print)
        en = [abs((r.get("height_m") or 0) - h) for (c, r_, h), r in zip(towers, rows_n)]
        good = max(en) <= 0.01 and rows_n[-1]["status"] == "outside the nDSM" and all("tower" in str(r.get("type")) for r in rows_n[:6])
        rows_b = run_points_service(dict(points=ncsv, image=tif, out_dir=os.path.join(ndir, "out_ndsm_image"), ndsm=ntif, ndsm_radius=10,
                                         search_m=8, max_shadow_m=80, sun_elev=el, use_known=False), log=print)
        agree = sum(1 for r in rows_b if str(r.get("status", "")).startswith("ok - shadow and nDSM agree"))
        good = good and agree >= 5
        print(f"nDSM heights {[r.get('height_m') for r in rows_n[:6]]}, with imagery: shadow agrees with nDSM at {agree} of 6", "OK" if good else "FAILED")
        ok = ok and good
    except Exception as ex:
        print("nDSM test FAILED:", ex); traceback.print_exc(); ok = False
    print("PROJ data:", os.environ.get("PROJ_DATA"))
    try:
        n_m = len(read_sites(builtin_mosques()))
        print(f"Built-in mosque list: {n_m} mosques", "OK" if n_m > 10000 else "FAILED")
        ok = ok and n_m > 10000
    except Exception as ex:
        print("Built-in mosque list FAILED:", ex); ok = False
    print("SELFTEST", "PASSED" if ok else "FAILED", "max error %.1f m" % max(errs))
    return ok


# ======================================================================= GUI
def gui():
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
    root = tk.Tk(); root.title(f"{APP} {VERSION}"); root.geometry(f"880x{max(560, min(980, root.winfo_screenheight() - 90))}+20+10")
    v = {k: tk.StringVar() for k in ("image", "points", "mosques", "area", "out", "elev", "date", "time", "tz", "az", "search", "maxsh", "minh", "dn", "de", "train",
                                     "second", "token", "elev2", "az2", "geview", "gegsd", "ndsm", "ndsmr", "suser", "spass", "ref", "meta")}
    show_unl = tk.BooleanVar(value=False)
    keep_img = tk.BooleanVar(value=False)
    v["tz"].set("3"); v["search"].set("25"); v["maxsh"].set("80"); v["minh"].set("15"); v["dn"].set("0"); v["de"].set("0"); v["ndsmr"].set("15")
    mode = tk.StringVar(value="known")
    job = tk.StringVar(value="points")
    stop_flag = {"stop": False}
    # bottom pane (progress, Run / Stop, status, log) always visible; the settings above scroll on small screens
    bot = ttk.Frame(root, padding=(12, 0, 12, 8)); bot.pack(side="bottom", fill="x")
    outer = ttk.Frame(root); outer.pack(side="top", fill="both", expand=True)
    cv = tk.Canvas(outer, highlightthickness=0, background=ttk.Style().lookup("TFrame", "background") or None)
    sbar = ttk.Scrollbar(outer, orient="vertical", command=cv.yview); cv.configure(yscrollcommand=sbar.set)
    sbar.pack(side="right", fill="y"); cv.pack(side="left", fill="both", expand=True)
    frm = ttk.Frame(cv, padding=12); _win = cv.create_window((0, 0), window=frm, anchor="nw")
    frm.bind("<Configure>", lambda e: cv.configure(scrollregion=cv.bbox("all")))
    cv.bind("<Configure>", lambda e: cv.itemconfigure(_win, width=e.width))
    cv.bind_all("<MouseWheel>", lambda e: cv.yview_scroll(int(-e.delta / 120), "units") if str(e.widget).startswith(str(outer)) else None)

    # ---------------------------------------------------------------- simple layout: Run / More settings / Tools
    nb = ttk.Notebook(frm); nb.grid(row=0, column=0, sticky="nsew"); frm.columnconfigure(0, weight=1)
    tab_run, tab_more, tab_tools = (ttk.Frame(nb, padding=10) for _ in range(3))
    nb.add(tab_run, text="  Run  "); nb.add(tab_more, text="  More settings  "); nb.add(tab_tools, text="  Tools  ")
    vec = [("Points / areas", "*.csv *.txt *.shp *.kml *.kmz"), ("All", "*.*")]
    grey = "#555"

    def entry_row(parent, r, label, var, browse=None, hint=None, width=62, col0=0):
        ttk.Label(parent, text=label).grid(row=r, column=col0, sticky="w", pady=2, padx=(0, 6))
        ttk.Entry(parent, textvariable=var, width=width).grid(row=r, column=col0 + 1, sticky="we", pady=2)
        if browse:
            ttk.Button(parent, text="Browse...", command=browse).grid(row=r, column=col0 + 2, padx=4)
        if hint:
            ttk.Label(parent, text=hint, foreground=grey).grid(row=r + 1, column=col0 + 1, columnspan=2, sticky="w")

    # 1 - what
    simple_job = tk.StringVar(value="points")
    s1 = ttk.LabelFrame(tab_run, text="1   What to measure", padding=8); s1.grid(row=0, column=0, sticky="we", pady=(0, 8))
    ttk.Radiobutton(s1, text="Heights of my objects (points file)", variable=simple_job, value="points").grid(row=0, column=0, columnspan=3, sticky="w")
    entry_row(s1, 1, "      Points file", v["points"], lambda: v["points"].set(filedialog.askopenfilename(filetypes=vec) or v["points"].get()),
              "CSV (name, lat, lon), shapefile or KML - e.g. your VO / obstacle points")
    ttk.Radiobutton(s1, text="Find objects automatically:", variable=simple_job, value="auto").grid(row=3, column=0, sticky="w", pady=(8, 0))
    kf = ttk.Frame(s1); kf.grid(row=3, column=1, columnspan=2, sticky="w", pady=(8, 0))
    kinds_v = {k: tk.BooleanVar(value=True) for k in ("minaret", "pylon", "tower", "water")}
    for k, lab in (("minaret", "minarets"), ("pylon", "power pylons"), ("tower", "towers / masts"), ("water", "water towers")):
        ttk.Checkbutton(kf, text=lab, variable=kinds_v[k]).pack(side="left", padx=4)
    s1.columnconfigure(1, weight=1)

    # 2 - image
    s2 = ttk.LabelFrame(tab_run, text="2   Image", padding=8); s2.grid(row=1, column=0, sticky="we", pady=(0, 8))
    ttk.Entry(s2, textvariable=v["image"], width=70).grid(row=0, column=0, sticky="we")
    ttk.Button(s2, text="File...", command=lambda: v["image"].set(filedialog.askopenfilename(filetypes=[(
        "Images", "*.tif *.tiff *.jp2 *.img *.ecw *.sid *.jpg *.jpeg *.png *.kml *.kmz"), ("All", "*.*")]) or v["image"].get())).grid(row=0, column=1, padx=4)
    ttk.Button(s2, text="Sign in...", command=lambda: signin_dialog()).grid(row=0, column=2)
    ttk.Label(s2, foreground=grey, text="GeoTIFF / JP2 file, or a service URL (WMS, WMTS, ArcGIS, Esri basemap)").grid(row=1, column=0, columnspan=3, sticky="w")
    af2 = ttk.Frame(s2); af2.grid(row=2, column=0, columnspan=3, sticky="we", pady=(6, 0))
    ttk.Label(af2, text="Limit to area").pack(side="left")
    ttk.Entry(af2, textvariable=v["area"], width=52).pack(side="left", padx=6, fill="x", expand=True)
    ttk.Button(af2, text="Browse...", command=lambda: v["area"].set(filedialog.askopenfilename(filetypes=vec) or v["area"].get())).pack(side="left")
    ttk.Label(s2, foreground=grey, text="KML / shapefile / CSV - only its extent is used. Needed with a service URL (except for a points file).").grid(
        row=3, column=0, columnspan=3, sticky="w")
    s2.columnconfigure(0, weight=1)

    # 3 - height data
    s3 = ttk.LabelFrame(tab_run, text="3   Height data (optional - makes the heights correct)", padding=8); s3.grid(row=2, column=0, sticky="we", pady=(0, 8))
    entry_row(s3, 0, "nDSM", v["ndsm"], lambda: v["ndsm"].set(filedialog.askopenfilename(filetypes=[(
        "nDSM objects or raster", "*.shp *.csv *.geojson *.tif *.tiff *.img"), ("All", "*.*")]) or v["ndsm"].get()),
        "e.g. Vo_All_Ndsm.shp (objects with their height) or an nDSM raster")
    entry_row(s3, 2, "Image metadata", v["meta"], lambda: v["meta"].set(";".join(filedialog.askopenfilenames(filetypes=[(
        "Footprints", "*.shp *.geojson"), ("All", "*.*")])) or v["meta"].get()),
        "Strip shapefile(s) with sun_elev, acq_date, off_nadir, sensor")
    sf3 = ttk.Frame(s3); sf3.grid(row=4, column=1, columnspan=2, sticky="w", pady=(4, 0))
    ttk.Label(s3, text="Sun elevation").grid(row=4, column=0, sticky="w", pady=(4, 0))
    ttk.Entry(sf3, textvariable=v["elev"], width=8).pack(side="left")
    ttk.Label(sf3, text="deg      or image date").pack(side="left", padx=(4, 4))
    ttk.Entry(sf3, textvariable=v["date"], width=12).pack(side="left")
    ttk.Label(sf3, text="(YYYY-MM-DD)  only without metadata / nDSM", foreground=grey).pack(side="left", padx=6)
    s3.columnconfigure(1, weight=1)
    sun_info = tk.StringVar()
    ttk.Label(s3, textvariable=sun_info, foreground="#1a5fb4", wraplength=760, justify="left").grid(row=5, column=0, columnspan=3, sticky="w", pady=(6, 0))

    # 4 - output
    s4 = ttk.LabelFrame(tab_run, text="4   Output folder", padding=8); s4.grid(row=3, column=0, sticky="we")
    ttk.Entry(s4, textvariable=v["out"], width=70).grid(row=0, column=0, sticky="we")
    ttk.Button(s4, text="Browse...", command=lambda: v["out"].set(filedialog.askdirectory() or v["out"].get())).grid(row=0, column=1, padx=4)
    ttk.Label(s4, foreground=grey, text="Blank = a folder 'shadow_height_output' next to the image").grid(row=1, column=0, sticky="w")
    s4.columnconfigure(0, weight=1)
    tab_run.columnconfigure(0, weight=1)

    def explain_sun(*_):
        has_meta, has_nd, svc = bool(v["meta"].get().strip()), bool(v["ndsm"].get().strip()), is_service(v["image"].get().strip())
        nd_vec = has_nd and is_ndsm_vector(v["ndsm"].get().strip())
        if has_meta and nd_vec:
            t = "Sun: from the metadata strip of each object, checked against the shadows of your nDSM objects (wrong strips are replaced)."
        elif has_meta:
            t = "Sun: from the metadata strip of each object."
        elif nd_vec:
            t = "Sun: measured from the shadows of your nDSM objects, area by area."
        elif v["elev"].get().strip():
            t = f"Sun: {v['elev'].get().strip()} deg for the whole image."
        elif v["date"].get().strip():
            t = f"Sun: worked out from the date {v['date'].get().strip()} and the shadow direction."
        elif svc:
            t = "Sun: from the service's acquisition dates (Esri World Imagery and ArcGIS services) - add nDSM objects for correct heights."
        else:
            t = "Sun: not given yet - add image metadata, nDSM objects, or type the sun elevation / image date."
        sun_info.set(t)
    for k_ in ("meta", "ndsm", "elev", "date", "image"):
        v[k_].trace_add("write", explain_sun)
    explain_sun()

    # ---------------------------------------------------------------- More settings
    mf = tab_more
    r_ = 0
    ttk.Label(mf, text="Normally nothing here needs changing.", foreground=grey).grid(row=r_, column=0, columnspan=3, sticky="w"); r_ += 1
    of = ttk.LabelFrame(mf, text="Measuring", padding=8); of.grid(row=r_, column=0, columnspan=3, sticky="we", pady=4); r_ += 1
    opts = (("Report heights above (m)", "minh"), ("Longest shadow (m)", "maxsh"), ("Search radius around each point (m)", "search"),
            ("Shadow direction deg (blank = detect)", "az"), ("Image time HH:MM (with the date)", "time"), ("Time zone (h from UTC)", "tz"),
            ("Your data minus image, north (m)", "dn"), ("Your data minus image, east (m)", "de"))
    for i, (lab, k) in enumerate(opts):
        ttk.Label(of, text=lab).grid(row=i // 2, column=(i % 2) * 2, sticky="w", padx=4, pady=2)
        ttk.Entry(of, textvariable=v[k], width=10).grid(row=i // 2, column=(i % 2) * 2 + 1, sticky="w", pady=2)
    cal_known = tk.BooleanVar(value=True); view_corr = tk.BooleanVar(value=True); scan_any = tk.BooleanVar(value=False)
    cf = ttk.LabelFrame(mf, text="Corrections", padding=8); cf.grid(row=r_, column=0, columnspan=3, sticky="we", pady=4); r_ += 1
    ttk.Checkbutton(cf, variable=cal_known, text="Calibrate the sun from the nDSM objects' shadows").grid(row=0, column=0, columnspan=3, sticky="w")
    ttk.Checkbutton(cf, variable=view_corr, text="Correct for the shadow part hidden by the leaning object (needs satellite angles in the metadata)").grid(row=1, column=0, columnspan=3, sticky="w")
    entry_row(cf, 2, "Reference heights", v["ref"], lambda: v["ref"].set(filedialog.askopenfilename(filetypes=[("Points with heights", "*.shp *.csv *.txt"), ("All", "*.*")]) or v["ref"].get()),
              "eTOD / survey heights, or a result with ACTUAL_H typed in - results are corrected to them", width=50)
    xf = ttk.LabelFrame(mf, text="Automatic search", padding=8); xf.grid(row=r_, column=0, columnspan=3, sticky="we", pady=4); r_ += 1
    entry_row(xf, 0, "Mosques file", v["mosques"], lambda: v["mosques"].set(filedialog.askopenfilename(filetypes=vec) or v["mosques"].get()),
              "Blank = the built-in Saudi / Gulf mosque list", width=50)
    ttk.Checkbutton(xf, text="Also list candidates rated 'unlikely' (normally walls, kerbs, car rows)", variable=show_unl).grid(row=2, column=0, columnspan=3, sticky="w")
    ttk.Checkbutton(xf, text="Instead: scan for ANY thin shadow (open ground only - in towns it finds walls and car rows)", variable=scan_any).grid(row=3, column=0, columnspan=3, sticky="w")
    pf = ttk.LabelFrame(mf, text="Points mode with an nDSM raster", padding=8); pf.grid(row=r_, column=0, columnspan=3, sticky="we", pady=4); r_ += 1
    nf = ttk.Frame(pf); nf.grid(row=0, column=0, sticky="w")
    ttk.Label(nf, text="Height = highest nDSM cell within").pack(side="left")
    ttk.Entry(nf, textvariable=v["ndsmr"], width=5).pack(side="left", padx=4)
    ttk.Label(nf, text="m of each point (the image may be blank; the shadow is then a cross-check)").pack(side="left")
    gef = ttk.LabelFrame(mf, text="Google Earth screenshot", padding=8); gef.grid(row=r_, column=0, columnspan=3, sticky="we", pady=4); r_ += 1
    entry_row(gef, 0, "View (KML)", v["geview"], lambda: v["geview"].set(filedialog.askopenfilename(filetypes=[("Google Earth", "*.kml *.kmz"), ("All", "*.*")]) or v["geview"].get()), width=50)
    gf = ttk.Frame(gef); gf.grid(row=1, column=1, sticky="w")
    ttk.Label(gf, text="Pixel size m (optional, from the scale bar):").pack(side="left")
    ttk.Entry(gf, textvariable=v["gegsd"], width=8).pack(side="left", padx=4)
    sf = ttk.LabelFrame(mf, text="Second image check (another date: file or service URL)", padding=8); sf.grid(row=r_, column=0, columnspan=3, sticky="we", pady=4); r_ += 1
    ttk.Entry(sf, textvariable=v["second"], width=60).grid(row=0, column=0, columnspan=4, sticky="we")
    ttk.Button(sf, text="File...", command=lambda: v["second"].set(filedialog.askopenfilename(filetypes=[("Images", "*.tif *.tiff *.jp2"), ("All", "*.*")]) or v["second"].get())).grid(row=0, column=4, padx=4)
    ttk.Label(sf, text="its sun elevation / shadow direction (blank = calibrate)").grid(row=1, column=0, sticky="w")
    ttk.Entry(sf, textvariable=v["elev2"], width=6).grid(row=1, column=1, sticky="w"); ttk.Entry(sf, textvariable=v["az2"], width=6).grid(row=1, column=2, sticky="w")
    ttk.Checkbutton(mf, text="Imagery service: also save the imagery as a GeoTIFF (slower, uses disk)", variable=keep_img).grid(row=r_, column=0, columnspan=3, sticky="w", pady=4); r_ += 1
    mf.columnconfigure(0, weight=1)

    # ---------------------------------------------------------------- sign-in (protected services)
    win_auth = tk.BooleanVar(value=False)

    def test_conn():
        set_service_auth(v["suser"].get().strip(), v["spass"].get(), win_auth.get(), v["token"].get().strip())
        urls = [u for u in (v["image"].get().strip(), v["second"].get().strip()) if is_service(u)]
        if not urls:
            messagebox.showinfo(APP, "Put a service URL in 'Image' first."); return
        txt.delete("1.0", "end")
        def go():
            for u in urls:
                log(f"--- testing {u}")
                test_service(u, log=log)
        threading.Thread(target=go, daemon=True).start()

    def signin_dialog():
        w = tk.Toplevel(root); w.title(APP + " - sign in"); w.transient(root)
        fr = ttk.Frame(w, padding=12); fr.pack(fill="both", expand=True)
        ttk.Label(fr, text="Only for protected services - the account you use in ArcGIS Pro.", foreground=grey).grid(row=0, column=0, columnspan=2, sticky="w")
        for i, (lab, k, sh) in enumerate((("User", "suser", ""), ("Password", "spass", "*"), ("Token (if the service gives one)", "token", ""))):
            ttk.Label(fr, text=lab).grid(row=i + 1, column=0, sticky="w", pady=2)
            ttk.Entry(fr, textvariable=v[k], width=32, show=sh).grid(row=i + 1, column=1, sticky="w", pady=2)
        ttk.Checkbutton(fr, text="Use my Windows login instead", variable=win_auth).grid(row=4, column=0, columnspan=2, sticky="w", pady=4)
        bb = ttk.Frame(fr); bb.grid(row=5, column=0, columnspan=2, sticky="w", pady=(6, 0))
        ttk.Button(bb, text="Test connection", command=test_conn).pack(side="left")
        ttk.Button(bb, text="Done", command=w.destroy).pack(side="left", padx=6)

    # ---------------------------------------------------------------- Tools
    tl = tab_tools
    t1 = ttk.LabelFrame(tl, text="Teach the program (from your reviewed results)", padding=8); t1.grid(row=0, column=0, sticky="we", pady=(0, 8))
    ttk.Entry(t1, textvariable=v["train"], width=60).grid(row=0, column=0, sticky="we")
    def add_train():
        d = filedialog.askdirectory()
        if d:
            v["train"].set((v["train"].get() + ";" if v["train"].get().strip() else "") + d)
    def add_train_file():
        for f_ in filedialog.askopenfilenames(filetypes=[("Labels CSV (review page)", "*.csv"), ("All", "*.*")]):
            v["train"].set((v["train"].get() + ";" if v["train"].get().strip() else "") + f_)
    ttk.Button(t1, text="Add file...", command=add_train_file).grid(row=0, column=1, padx=4)
    ttk.Button(t1, text="Add folder...", command=add_train).grid(row=0, column=2)
    ttk.Label(t1, foreground=grey, text="The labels CSV saved from the review / pick page, or a results folder that contains it.").grid(row=1, column=0, columnspan=3, sticky="w")
    ttk.Button(t1, text="Train now", command=lambda: (job_override.update(job="train"), start())).grid(row=2, column=0, sticky="w", pady=(6, 0))
    t1.columnconfigure(0, weight=1)
    t2 = ttk.LabelFrame(tl, text="Other tools", padding=8); t2.grid(row=1, column=0, sticky="we")
    tools_bar = ttk.Frame(t2); tools_bar.grid(row=0, column=0, sticky="w")
    ttk.Label(t2, foreground=grey, wraplength=760, justify="left", text=(
        "Correct heights of a result: type the right height (field ACTUAL_H) for 3+ objects of a finished result - all heights are corrected.\n"
        "Make light files: small, fast copies of a large nDSM (also inside a .gdb) and of the metadata footprints.")).grid(row=1, column=0, sticky="w", pady=(6, 0))
    tl.columnconfigure(0, weight=1)
    job_override = {}
    pb = ttk.Progressbar(bot, mode="determinate", maximum=100); pb.pack(side="top", fill="x", pady=(6, 0))
    bf = ttk.Frame(bot); bf.pack(side="top", fill="x", pady=4)
    txt = tk.Text(bot, height=9, wrap="word"); txt.pack(side="top", fill="both", expand=True)

    def log(m):
        m = str(m)
        if m.startswith("STEP "):                     # stage name for the status line
            pstate["stage"] = m[5:].strip(); m = ">> " + m[5:].strip()
        if pstate.get("out"):                         # full log next to the results (send it when reporting a problem)
            try:
                os.makedirs(pstate["out"], exist_ok=True)
                with open(os.path.join(pstate["out"], "ShadowHeightBatch_log.txt"), "a", encoding="utf-8") as lf:
                    lf.write(m + "\n")
            except Exception:
                pass
        root.after(0, lambda: (txt.insert("end", m + "\n"), txt.see("end")))

    def num(k, default=None):
        s = v[k].get().strip()
        return float(s) if s else default

    def work():
        try:
            if job_override.pop("job", None) == "train":
                j = "train"
            elif simple_job.get() == "points":
                j = "points"
            elif scan_any.get():
                j = "scan"
            else:
                kinds_ = [k for k, b in kinds_v.items() if b.get()]
                if not kinds_:
                    raise ValueError("Tick at least one object type (minarets, pylons, towers, water towers).")
                j = "mosques" if kinds_ == ["minaret"] else "structures"
            mode.set("elev" if v["elev"].get().strip() else "date" if v["date"].get().strip() else "known")
            if j == "train":
                folders = [x.strip() for x in v["train"].get().split(";") if x.strip()]
                if not folders:
                    raise ValueError("Add the labels CSV saved from the review page (Add file...), or a results folder that contains it.")
                outm = run_train(folders, log=log)
                rp_ = os.path.join(os.path.dirname(outm), "training_report.html")
                if os.path.exists(rp_):
                    try:
                        os.startfile(rp_)                 # Windows: open the report in the browser
                    except Exception:
                        pass
                root.after(0, lambda: messagebox.showinfo(APP, "Model trained and saved:\n" + outm + "\n\nTraining report (what the model still "
                                                          "gets wrong among your reviews):\n" + rp_))
                return
            pts_ = v["points"].get().strip()
            lines_mode = j == "points" and has_lines(pts_)
            out = v["out"].get() or os.path.join(os.path.dirname(v["image"].get().strip() or pts_ or os.getcwd()), "shadow_height_output")
            pstate["out"] = out
            log(f"--- {APP} {VERSION}  {dt.datetime.now():%Y-%m-%d %H:%M}  mode: {j}")
            o = dict(image=v["image"].get(), points=v["points"].get().strip() or None, out_dir=out,
                     search_m=num("search", 25), max_shadow_m=num("maxsh", 80), min_height=num("minh"), shadow_az=num("az"),
                     offset_n=num("dn", 0), offset_e=num("de", 0), tz=num("tz", 3), use_known=mode.get() == "known",
                     mosques=v["mosques"].get().strip() or None, area=v["area"].get().strip() or None,
                     second=v["second"].get().strip() or None, second_token=v["token"].get().strip() or None,
                     second_elev=num("elev2"), second_az=num("az2"), ge_view=v["geview"].get().strip() or None, ge_gsd=num("gegsd"),
                     show_unlikely=show_unl.get(), ndsm=v["ndsm"].get().strip() or None, ndsm_radius=num("ndsmr", 15), calibrate_known=cal_known.get(),
                     keep_image=keep_img.get(), ref_heights=v["ref"].get().strip() or None, _ref_state={})
            if v["meta"].get().strip():
                use_metadata(o, v["meta"].get().strip(), log, view_correction=view_corr.get())
            set_service_auth(v["suser"].get().strip(), v["spass"].get(), win_auth.get(), v["token"].get().strip())
            if j == "points" and o["ndsm"] and not lines_mode and (not o["image"] or is_service(o["image"])):
                if not o["points"]:
                    raise ValueError("Choose the points file.")
                if o["image"] and not v["out"].get().strip():
                    raise ValueError("With an imagery service as the image, choose an output folder.")
                if o.get("_meta"):
                    pass
                elif mode.get() == "elev" and v["elev"].get().strip():
                    o["sun_elev"] = num("elev")
                elif mode.get() == "date" and v["date"].get().strip():
                    o["date"] = dt.date.fromisoformat(v["date"].get().strip())
                o["use_known"] = False
                run_points_service(o, log=log, progress=set_progress, stop=lambda: stop_flag["stop"])
                root.after(0, lambda: messagebox.showinfo(APP, "Finished. Results in:\n" + out))
                return
            if lines_mode:
                o["use_known"] = False
                if o.get("_meta"):
                    pass
                elif v["elev"].get().strip() and mode.get() != "date":
                    o["sun_elev"] = num("elev")
                elif v["date"].get().strip():
                    o["date"] = dt.date.fromisoformat(v["date"].get().strip())
                    if v["time"].get().strip():
                        hh, mm = v["time"].get().strip().split(":")[:2]; o["time"] = dt.time(int(hh), int(mm))
                else:
                    raise ValueError("Shadow lines: type the sun elevation, or the Google Earth imagery date (shown at the bottom of Google Earth).")
                run_lines(o, log=log, progress=set_progress)
                root.after(0, lambda: messagebox.showinfo(APP, "Finished. Results in:\n" + out))
                return
            if not o["image"]:
                raise ValueError("Choose the image: a GeoTIFF / JP2 file, or paste an imagery service URL (WMS / WMTS / ArcGIS MapServer) "
                                 "into the Image box together with a 'Limit to area' file.")
            if is_service(o["image"]) and not v["out"].get().strip():
                raise ValueError("With an imagery service as the image, choose an output folder.")
            if j == "points" and not o["points"]:
                raise ValueError("Choose the points file (or pick an automatic mode).")
            elev_txt, date_txt = v["elev"].get().strip(), v["date"].get().strip()
            sun = "metadata" if o.get("_meta") else mode.get()
            if sun == "known":
                n_known = 0
                if o["points"]:
                    try:
                        n_known = sum(1 for q in read_points(o["points"]) if q.get("known_height"))
                    except Exception:
                        n_known = 0
                if n_known < 2:
                    if elev_txt:
                        sun = "elev"; log(f"No points with 2+ known heights - using the sun elevation you entered ({elev_txt} deg).")
                    elif date_txt:
                        sun = "date"; log(f"No points with 2+ known heights - using the image date you entered ({date_txt}).")
                    elif is_service(o["image"]):
                        sun = "service"; o["use_known"] = False
                    elif o.get("ndsm") and is_ndsm_vector(o["ndsm"]) and o.get("calibrate_known", True):
                        sun = "provisional"; o["use_known"] = False
                        o["sun_elev"] = 60.0; o["_sun_provisional"] = True
                        o["_meta_src"] = "provisional - replaced by the sun measured from the nDSM objects"
                        log("Sun: will be measured from the shadows of the nDSM objects.")
                    else:
                        raise ValueError("The sun is not given: add the image metadata footprints or your nDSM objects (step 3), "
                                         "or type the sun elevation or the image date.")
            if sun == "elev":
                o["sun_elev"] = num("elev"); o["use_known"] = False
                if o["sun_elev"] is None:
                    raise ValueError("Enter the sun elevation.")
            if sun == "date":
                o["use_known"] = False
                try:
                    o["date"] = dt.date.fromisoformat(date_txt)
                except Exception:
                    raise ValueError("Image date must look like 2025-03-30.")
                if v["time"].get().strip():
                    hh, mm = v["time"].get().strip().split(":")[:2]; o["time"] = dt.time(int(hh), int(mm))
            prog = set_progress
            stop = lambda: stop_flag["stop"]
            if j == "points" and is_service(o["image"]):
                o.setdefault("use_known", False)
                run_points_service(o, log=log, progress=prog, stop=stop)
                root.after(0, lambda: messagebox.showinfo(APP, "Finished. Results in:\n" + out))
                return
            o = prepare_image(o, log=log, progress=prog, stop=stop)
            if o.get("sun_elev") is None and o.get("date") is None and not o.get("use_known", True):
                # ask for the image date now instead of stopping (the answer is kept in the 'Image date' box)
                ev_, ans_ = threading.Event(), {}
                def _ask():
                    from tkinter import simpledialog
                    ans_["v"] = simpledialog.askstring(APP, "This imagery service does not give the image date.\n\n"
                                                       "Image date (YYYY-MM-DD), optionally with the time (HH:MM), e.g.\n2025-12-08 10:35",
                                                       parent=root)
                    ev_.set()
                root.after(0, _ask); ev_.wait()
                m_ = re.match(r"\s*(\d{4}-\d{2}-\d{2})(?:[ T]+(\d{1,2}):(\d{2}))?", ans_.get("v") or "")
                if m_:
                    o["date"] = dt.date.fromisoformat(m_.group(1))
                    if m_.group(2):
                        o["time"] = dt.time(int(m_.group(2)), int(m_.group(3)))
                    root.after(0, lambda: (mode.set("date"), v["date"].set(m_.group(1)), v["time"].set(f"{m_.group(2)}:{m_.group(3)}" if m_.group(2) else "")))
                    log(f"Image date entered: {o['date']}" + (f" {o['time']}" if o.get("time") else " (time solved from the shadow direction)"))
            if o.get("sun_elev") is None and o.get("date") is None and not o.get("use_known", True):
                raise ValueError("The service gave no acquisition date here (the reason is in the log above). Choose 'Image date' "
                                 "and enter the date of the imagery (YYYY-MM-DD; time optional), or 'Sun elevation from metadata', and run again.")
            if j == "points":
                run_batch(o, log=log, progress=prog)
            elif j == "structures":
                kinds = [k for k, b in kinds_v.items() if b.get()]
                if not kinds:
                    raise ValueError("Tick at least one object type.")
                o["structure_kinds"] = kinds
                run_structures(o, log=log, progress=prog, stop=stop)
                if "minaret" in kinds:
                    log("STEP Minarets around mosques")
                    try:
                        run_mosques(o, log=log, progress=prog, stop=stop)
                    except ValueError as ex:
                        if "No mosques" not in str(ex):
                            raise
                        log(str(ex))
            elif j == "mosques":
                run_mosques(o, log=log, progress=prog, stop=stop)
            else:
                run_scan(o, log=log, progress=prog, stop=stop)
            made = _outputs_made()
            root.after(0, lambda: messagebox.showinfo(APP, "Finished. Results in:\n" + out + "\n\n" + made))
        except Exception as e:
            log("ERROR: " + str(e)); log(traceback.format_exc())
            made = _outputs_made()
            log("Results written before the error: " + (made.replace("\n", ", ") if made else "none"))
            msg_ = str(e)                              # (the exception name is cleared after 'except': keep the text)
            root.after(0, lambda: messagebox.showerror(APP, msg_ + ("\n\nResults written before the error:\n" + made if made else "")
                                                       + f"\n\nFull log: {os.path.join(pstate['out'], 'ShadowHeightBatch_log.txt') if pstate.get('out') else ''}"))
        finally:
            try:                                      # free the in-memory service imagery
                if isinstance(o.get("image"), ServiceImg):
                    o["image"].close()
            except Exception:
                pass
            root.after(0, lambda: (run_btn.configure(state="normal"), stop_btn.configure(state="disabled"),
                               status.set(f"finished in {_fmt(time.time() - pstate['run0'])}")))

    pstate = {"t0": 0.0, "f": 0.0, "stage": "", "run0": 0.0, "out": None}

    def _outputs_made():
        d = pstate.get("out")
        if not d or not os.path.isdir(d):
            return ""
        fs = sorted(f for f in os.listdir(d) if f.endswith((".csv", ".shp", ".kml", ".html")) and os.path.getmtime(os.path.join(d, f)) >= pstate["run0"] - 2)
        return "\n".join(fs)

    def _fmt(sec):
        sec = int(max(0, sec))
        return f"{sec // 3600}:{sec % 3600 // 60:02d}:{sec % 60:02d}" if sec >= 3600 else f"{sec // 60}:{sec % 60:02d}"

    def set_progress(f):
        """Progress bar + status line: stage, percent, elapsed and estimated time left (stages restart the bar)."""
        now = time.time()
        f = max(0.0, min(1.0, float(f)))
        if f < pstate["f"] - 0.05 or not pstate["t0"]:
            pstate["t0"] = now
        pstate["f"] = f
        el_ = now - pstate["t0"]
        left = (el_ / f * (1 - f)) if f > 0.01 and el_ > 5 else None
        msg = f"{pstate['stage']}  {f * 100:.0f}%   running {_fmt(now - pstate['run0'])}" + (f"   about {_fmt(left)} left in this step" if left is not None and f < 1 else "")
        root.after(0, lambda: (pb.configure(value=f * 100), status.set(msg)))

    def start():
        txt.delete("1.0", "end"); run_btn.configure(state="disabled"); stop_btn.configure(state="normal"); stop_flag["stop"] = False
        pstate.update(t0=0.0, f=0.0, stage="", run0=time.time(), out=None); status.set("starting ...")
        threading.Thread(target=work, daemon=True).start()
    run_btn = ttk.Button(bf, text="Run", command=start); run_btn.pack(side="left", padx=6)
    stop_btn = ttk.Button(bf, text="Stop", state="disabled", command=lambda: (stop_flag.update(stop=True), status.set("stopping after the current step ..."))); stop_btn.pack(side="left", padx=6)
    def correct_existing():
        rp = filedialog.askopenfilename(title="Result to correct (the CSV or the _points shapefile of a run)",
                                        filetypes=[("Results", "*.shp *.csv"), ("All", "*.*")])
        if not rp:
            return
        try:
            has_col = _ref_column(read_table_any(rp)[1], True)
        except Exception as ex:
            messagebox.showerror(APP, str(ex)); return
        ref = v["ref"].get().strip() or None
        if not has_col and not ref:
            ref = filedialog.askopenfilename(title="Reference heights (no ACTUAL_H field in the result): eTOD / survey obstacles with a height column",
                                             filetypes=[("Points with heights", "*.shp *.csv *.txt"), ("All", "*.*")]) or None
            if not ref:
                return
        if has_col and not v["ref"].get().strip():
            ref = None
        txt.delete("1.0", "end"); pstate.update(out=os.path.dirname(os.path.abspath(rp)), run0=time.time())
        def go():
            try:
                out_, fit_ = correct_result_file(rp, ref, log=log)
                root.after(0, lambda: messagebox.showinfo(APP, f"Corrected results:\n{out_}\n(+ _points.shp, _shadow_lines.shp, .kml, _reference_check.csv)\n\n"
                                                          f"Error against the references: {fit_['before']:.1f} m before -> {fit_['fit']:.1f} m after"))
            except Exception as ex:
                msg_ = str(ex); log("ERROR: " + msg_); root.after(0, lambda: messagebox.showerror(APP, msg_))
        threading.Thread(target=go, daemon=True).start()
    ttk.Button(tools_bar, text="Correct heights of a result...", command=correct_existing).pack(side="left", padx=(0, 6))

    def light_dialog():
        w = tk.Toplevel(root); w.title(APP + " - make light files"); w.transient(root)
        nd_, me_, od_, mh_ = tk.StringVar(value=v["ndsm"].get()), tk.StringVar(value=v["meta"].get()), tk.StringVar(), tk.StringVar(value="8")
        fr = ttk.Frame(w, padding=10); fr.pack(fill="both", expand=True)

        def pick_gdb():
            from tkinter import simpledialog
            g_ = filedialog.askdirectory(title="Choose the file geodatabase (.gdb folder)")
            if g_:
                nm = simpledialog.askstring(APP, "Name of the nDSM raster inside " + os.path.basename(g_) + ":", parent=w)
                if nm:
                    nd_.set(os.path.join(g_, nm.strip()))
        ttk.Label(fr, text="nDSM: raster, or points / polygons with an nDSM height (.shp), or either inside a .gdb (paste e.g. F:\\data\\x.gdb\\ndsm)").grid(row=0, column=0, columnspan=3, sticky="w")
        ttk.Entry(fr, textvariable=nd_, width=80).grid(row=1, column=0, sticky="we")
        ttk.Button(fr, text="File...", command=lambda: nd_.set(filedialog.askopenfilename(filetypes=[("nDSM raster or objects with nDSM height", "*.tif *.tiff *.img *.vrt *.shp *.csv"), ("All", "*.*")]) or nd_.get())).grid(row=1, column=1, padx=3)
        ttk.Button(fr, text="Geodatabase...", command=pick_gdb).grid(row=1, column=2)
        ttk.Label(fr, text="Metadata footprint shapefiles (one or more, separated by ;)").grid(row=2, column=0, columnspan=3, sticky="w", pady=(8, 0))
        ttk.Entry(fr, textvariable=me_, width=80).grid(row=3, column=0, sticky="we")
        ttk.Button(fr, text="Add...", command=lambda: me_.set(";".join([x for x in split_paths(me_.get())] + list(filedialog.askopenfilenames(filetypes=[("Footprints", "*.shp *.geojson"), ("All", "*.*")]))))).grid(row=3, column=1, padx=3)
        ttk.Label(fr, text="Output folder (blank = next to each input)").grid(row=4, column=0, columnspan=3, sticky="w", pady=(8, 0))
        ttk.Entry(fr, textvariable=od_, width=80).grid(row=5, column=0, sticky="we")
        ttk.Button(fr, text="Browse...", command=lambda: od_.set(filedialog.askdirectory() or od_.get())).grid(row=5, column=1, padx=3)
        hf = ttk.Frame(fr); hf.grid(row=6, column=0, sticky="w", pady=(8, 0))
        ttk.Label(hf, text="Slender objects (peaks) from").pack(side="left"); ttk.Entry(hf, textvariable=mh_, width=5).pack(side="left", padx=3)
        ttk.Label(hf, text="m height").pack(side="left")
        ttk.Label(fr, foreground="#555", wraplength=640, justify="left", text=(
            "Makes: <nDSM>_light.tif (16-bit, 0.1 m steps, compressed, with overviews), <nDSM>_peaks.geojson (minarets, pylons, towers, "
            "tanks found in the nDSM), <metadata>_light.geojson for each footprint file and metadata_strips_all_light.geojson. "
            "A raster inside a .gdb is read with ArcGIS Pro (installed on this computer). The boxes of the main window are filled "
            "with the new files.")).grid(row=7, column=0, columnspan=3, sticky="w", pady=6)

        def go():
            nd_v, me_v = nd_.get().strip().strip('"') or None, split_paths(me_.get())
            if not nd_v and not me_v:
                messagebox.showerror(APP, "Give the nDSM and/or the metadata footprints.", parent=w); return
            try:
                mh = float(mh_.get() or 8)
            except ValueError:
                mh = 8.0
            w.destroy(); txt.delete("1.0", "end"); stop_flag["stop"] = False
            pstate.update(out=od_.get().strip() or os.path.dirname(gdb_raster_parts(nd_v)[0] if nd_v and gdb_raster_parts(nd_v) else (nd_v or me_v[0])), run0=time.time())

            def run_():
                try:
                    res = make_light_files(nd_v, me_v, od_.get().strip() or None, mh, log=log, progress=set_progress, stop=lambda: stop_flag["stop"])
                    def done_():
                        if res.get("ndsm"):
                            v["ndsm"].set(res["ndsm"])
                        if res.get("meta"):
                            v["meta"].set(res["meta"][-1])
                        messagebox.showinfo(APP, "Light files made:\n" + "\n".join([res.get("ndsm") or "", res.get("peaks") or ""] + list(res.get("meta") or [])).strip())
                    root.after(0, done_)
                except Exception as ex:
                    msg_ = str(ex); log("ERROR: " + msg_); root.after(0, lambda: messagebox.showerror(APP, msg_))
            threading.Thread(target=run_, daemon=True).start()
        ttk.Button(fr, text="Make light files", command=go).grid(row=8, column=0, sticky="w")
    ttk.Button(tools_bar, text="Make light files...", command=light_dialog).pack(side="left", padx=6)
    status = tk.StringVar(value="")
    ttk.Label(bf, textvariable=status, foreground="#1a5fb4").pack(side="left", padx=10)
    log("Fill steps 1-4 on the Run tab and press Run. The blue line under step 3 says where the sun angle will come from.\n"
        "For correct heights give your nDSM objects (e.g. Vo_All_Ndsm.shp) and / or the image metadata footprints.")
    if os.environ.get("SHB_GUI_SMOKE"):                     # build check: open the window, then close it
        def _close():
            open(os.environ["SHB_GUI_SMOKE"], "w").write("GUI OK"); root.destroy()
        if os.environ.get("SHB_GUI_SHOT"):                  # build check: progress bar + status line visible during a run
            def _demo():
                pstate.update(run0=time.time() - 754, t0=time.time() - 420, f=0.0)
                run_btn.configure(state="disabled"); stop_btn.configure(state="normal")
                log("STEP Downloading imagery (58.1 km2)"); log("  45% downloaded (287 of 638 blocks, 5480 tiles) - about 9 min left")
                set_progress(0.62)
            def _shot():
                try:
                    from PIL import ImageGrab
                    root.update(); x, y = root.winfo_rootx(), root.winfo_rooty()
                    ImageGrab.grab(bbox=(x, y, x + root.winfo_width(), y + root.winfo_height())).save(os.environ["SHB_GUI_SHOT"])
                except Exception as ex:
                    open(os.environ["SHB_GUI_SMOKE"] + ".err", "w").write(str(ex))
            root.after(800, _demo); root.after(1800, _shot); root.after(2600, _close)
        else:
            root.after(2000, _close)
    root.mainloop()


# ======================================================================= CLI
def main():
    import argparse
    if len(sys.argv) == 1:
        return gui()
    ap = argparse.ArgumentParser(description=APP)
    ap.add_argument("--selftest", metavar="FOLDER")
    ap.add_argument("--image"); ap.add_argument("--points"); ap.add_argument("--out", default="shadow_height_output")
    ap.add_argument("--sun-elev", type=float); ap.add_argument("--date"); ap.add_argument("--time"); ap.add_argument("--tz", type=float, default=3)
    ap.add_argument("--shadow-az", type=float); ap.add_argument("--search", type=float, default=25); ap.add_argument("--max-shadow", type=float, default=80)
    ap.add_argument("--min-height", type=float, default=15); ap.add_argument("--offset-n", type=float, default=0); ap.add_argument("--offset-e", type=float, default=0)
    ap.add_argument("--no-known", action="store_true", help="ignore known_height_m column")
    ap.add_argument("--structures-auto", action="store_true", help="pylons, towers, masts, water towers from the built-in OpenStreetMap list (+ minarets)")
    ap.add_argument("--structures", help="your own structures file (points with a type / remarks column) instead of the built-in list")
    ap.add_argument("--kinds", default="pylon,tower,water,minaret", help="structures mode: pylon,tower,water,minaret,other")
    ap.add_argument("--scan", action="store_true", help="scan the whole image (or --area) for tall thin objects; no points needed")
    ap.add_argument("--area", help="KML/KMZ/SHP/CSV whose extent limits the scan")
    ap.add_argument("--ge-view", help="Google Earth view KML/KMZ (Camera/LookAt) for a screenshot given as --image")
    ap.add_argument("--ge-fov", type=float, default=60.0, help="Google Earth horizontal field of view (default 60)")
    ap.add_argument("--ge-gsd", type=float, help="screenshot metres per pixel (overrides the camera calculation)")
    ap.add_argument("--ndsm", help="points mode: nDSM raster (DSM - DTM); height = highest cell near each point, shadow = cross-check (image optional)")
    ap.add_argument("--ndsm-radius", type=float, default=15.0, help="nDSM search radius around each point, m (default 15)")
    ap.add_argument("--show-unlikely", action="store_true", help="automatic modes: keep 'unlikely' candidates in the results")
    ap.add_argument("--user", help="sign-in for protected imagery services (the account you use in ArcGIS Pro)")
    ap.add_argument("--password", help="password for --user")
    ap.add_argument("--windows-auth", action="store_true", help="sign in to company services with your Windows login (NTLM / Kerberos)")
    ap.add_argument("--test-service", help="check a service URL (sign-in, certificate, proxy, layers) and exit")
    ap.add_argument("--keep-image", action="store_true", help="imagery service: also save the area as a GeoTIFF (default: read on demand, in memory)")
    ap.add_argument("--second", help="second view: image file, ArcGIS .../MapServer URL, XYZ/WMTS URL with {z}/{x}/{y}, or WMS URL")
    ap.add_argument("--second-token"); ap.add_argument("--second-zoom", type=int, default=19)
    ap.add_argument("--second-elev", type=float); ap.add_argument("--second-az", type=float)
    ap.add_argument("--test-second", metavar="URL", help="check that a second-image service can be read (fetches one window in Riyadh)")
    ap.add_argument("--train", nargs="+", metavar="FOLDER", help="learn from reviewed result folders (labels from the review page)")
    ap.add_argument("--model", help="model file to use / write (default: shadow_model.npz next to the program)")
    ap.add_argument("--no-model", action="store_true", help="rank automatic results by length only")
    ap.add_argument("--mosques-auto", action="store_true", help="find minarets around mosques of the built-in OpenStreetMap list")
    ap.add_argument("--mosques", help="your own mosques file (points or outlines: CSV/SHP/KML) for the minaret search")
    ap.add_argument("--metadata", help="image footprints (shapefile / GeoJSON; several separated by ;) with sun elevation, sun azimuth, satellite angles")
    ap.add_argument("--no-sun-calibration", action="store_true", help="do not calibrate the sun from the nDSM objects / known heights")
    ap.add_argument("--peak-min", type=float, default=8.0, help="with --make-light: lowest slender object kept in the _peaks.geojson (m)")
    ap.add_argument("--etod-gaps", action="store_true", help="find buildings that are ICAO Area 1/2 obstacles but missing from the eTOD data "
                    "(GlobalBuildingAtlas heights, corrected by the eTOD heights, checked by the image shadows)")
    ap.add_argument("--etod", help="with --etod-gaps: eTOD obstacles - shapefile / CSV / GeoJSON with a height field, or AIXM 5.1 XML")
    ap.add_argument("--runways", help="with --etod-gaps: runways CSV (airport, runway, lat1, lon1, elev1, lat2, lon2, elev2 [m]; or OurAirports columns)")
    ap.add_argument("--airports", help="with --etod-gaps: ICAO codes, e.g. OERK,OERY - runways from OurAirports")
    ap.add_argument("--dtm", help="with --etod-gaps: ground elevation raster (else Copernicus GLO-30 is downloaded)")
    ap.add_argument("--data-dir", help="with --etod-gaps: folder for downloaded data (Atlas tiles, DEM, runways); default ~/ShadowHeightBatch_data")
    ap.add_argument("--gba-dir", help="with --etod-gaps: folder that already holds GlobalBuildingAtlas tiles (LoD1/..., Polygon/...)")
    ap.add_argument("--no-download", action="store_true", help="with --etod-gaps: use only data already on disk")
    ap.add_argument("--strip-half", type=float, help="with --etod-gaps: Area 2a half-width (m, default 150)")
    ap.add_argument("--strip-ext", type=float, help="with --etod-gaps: Area 2a beyond the runway ends (m, default 60)")
    ap.add_argument("--progress-lines", action="store_true", help="print PROGRESS n lines (for the ArcGIS Pro add-in)")
    ap.add_argument("--make-light", action="store_true", help="make light files of --ndsm (raster or raster inside a .gdb) and --metadata, and exit")
    ap.add_argument("--no-view-correction", action="store_true", help="with --metadata: do not correct for the shadow part hidden by the leaning object")
    ap.add_argument("--ref-heights", help="objects with correct heights (eTOD / survey obstacles, CSV or SHP): all heights are corrected to match them")
    ap.add_argument("--correct", metavar="RESULT", help="correct an existing result (CSV or _points.shp) with --ref-heights or its ACTUAL_H field, and exit")
    ap.add_argument("--spread", type=float, default=20); ap.add_argument("--step", type=float, default=4)
    a = ap.parse_args()
    set_service_auth(a.user, a.password, a.windows_auth, a.second_token)
    if a.test_service:
        sys.exit(0 if test_service(a.test_service) else 1)
    if a.selftest:
        sys.exit(0 if selftest(a.selftest) else 1)
    if a.train:
        run_train(a.train, model_out=a.model)
        return
    if a.correct:
        correct_result_file(a.correct, a.ref_heights)
        return
    if a.etod_gaps:
        import etod_gaps
        bbox = None
        if a.area:
            lls = area_latlons(a.area)
            bbox = (min(b for _, b in lls), min(x for x, _ in lls), max(b for _, b in lls), max(x for x, _ in lls))
        prog = (lambda f: print(f"PROGRESS {int(f * 100)}", flush=True)) if a.progress_lines else (lambda f: None)
        if a.user or a.password or a.windows_auth:
            set_service_auth(a.user, a.password, a.windows_auth, getattr(a, "token", None))
        def lg(m):
            print(m, flush=True)
        try:
            etod_gaps.run(dict(etod=a.etod, runways=a.runways, airports=[x for x in (a.airports or "").replace(";", ",").split(",") if x.strip()],
                               dtm=a.dtm, image=a.image, out_dir=a.out, cache=a.data_dir, gba_dir=a.gba_dir, no_download=a.no_download,
                               bbox=bbox, sun_elev=a.sun_elev, shadow_az=a.shadow_az,
                               params=dict(strip_half=a.strip_half, strip_ext=a.strip_ext)), sys.modules[__name__], log=lg, progress=prog)
        except (ValueError, OSError) as ex:
            print(f"ERROR: {ex}", flush=True)
            sys.exit(1)
        return
    if a.make_light:
        make_light_files(a.ndsm, split_paths(a.metadata) if a.metadata else None, a.out if "--out" in sys.argv else None, a.peak_min)
        return
    if a.test_second:
        src = SecondImage(a.test_second, None, zoom=a.second_zoom, token=a.second_token)
        try:
            pth = src.window(24.7248, 46.8440, 40)
            ok_ = bool(pth) and Img(pth).ds.read(1).max() > 0
            print("second image window:", "OK" if ok_ else "EMPTY", "| acquisition:", src.date(24.7248, 46.8440) or "(no metadata)")
        finally:
            src.close()
        sys.exit(0 if ok_ else 1)
    o = dict(image=a.image, points=a.points, out_dir=a.out, search_m=a.search, max_shadow_m=a.max_shadow, min_height=a.min_height,
             shadow_az=a.shadow_az, offset_n=a.offset_n, offset_e=a.offset_e, tz=a.tz, use_known=not a.no_known, sun_elev=a.sun_elev,
             model=a.model, use_model=not a.no_model, second=a.second, second_token=a.second_token, second_zoom=a.second_zoom,
             second_elev=a.second_elev, second_az=a.second_az, ref_heights=a.ref_heights, _ref_state={})
    if a.date:
        o["date"] = dt.date.fromisoformat(a.date)
        if a.time:
            hh, mm = a.time.split(":")[:2]; o["time"] = dt.time(int(hh), int(mm))
    o.update(ge_view=a.ge_view, ge_fov=a.ge_fov, ge_gsd=a.ge_gsd, show_unlikely=a.show_unlikely, ndsm=a.ndsm, ndsm_radius=a.ndsm_radius, keep_image=a.keep_image, calibrate_known=not a.no_sun_calibration)
    if a.metadata:
        use_metadata(o, a.metadata, view_correction=not a.no_view_correction)
    if a.points and a.ndsm and not a.image:
        run_points_service(o)
        return
    if a.points and has_lines(a.points) and not (a.mosques_auto or a.mosques or a.scan or a.structures_auto or a.structures):
        o["use_known"] = False
        run_lines(o)
        return
    if a.points and is_service(o.get("image")) and not (a.mosques_auto or a.mosques or a.scan or a.structures_auto or a.structures):
        run_points_service(o)
        return
    if o.get("image") and not is_service(o["image"]):
        o["area"] = a.area
        o = prepare_image(o)
    if is_service(o.get("image")):
        o["area"] = a.area; o["mosques"] = a.mosques
        if not o.get("out_dir"):
            raise SystemExit("--out is required with an imagery service")
        o = prepare_image(o)
    if a.structures_auto or a.structures:
        o.setdefault("area", a.area); o["structures"] = a.structures
        o["structure_kinds"] = [k.strip() for k in a.kinds.split(",") if k.strip()]
        run_structures(o)
        if "minaret" in o["structure_kinds"] and not a.structures:
            try:
                run_mosques(o)
            except ValueError as ex:
                print(ex)
    elif a.mosques_auto or a.mosques:
        o.setdefault("area", a.area); o["mosques"] = a.mosques
        run_mosques(o)
    elif a.scan:
        o.setdefault("area", a.area); o["spread"] = a.spread; o["step"] = a.step
        run_scan(o)
    else:
        run_batch(o)


if __name__ == "__main__":
    main()
