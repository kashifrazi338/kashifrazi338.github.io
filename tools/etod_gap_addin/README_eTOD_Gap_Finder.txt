eTOD GAP FINDER 1.0.1  -  ArcGIS Pro add-in (Pro 3.0 to 3.x)
=========================================================

Finds the buildings that are ICAO Annex 15 Area 1 / Area 2 obstacles but are NOT in your eTOD obstacle data,
with a height for each one, from:
  - GlobalBuildingAtlas building outlines and heights (worldwide, downloaded once per 5 x 5 deg tile),
  - your eTOD heights (they correct the Atlas heights locally),
  - the image shadows (they check the height of every missing building).

INSTALL (once)
1. Close ArcGIS Pro.
2. Unzip this package anywhere and double-click Install.bat.
   - copies the engine to %LOCALAPPDATA%\Programs\ShadowHeightBatch (no admin rights needed)
   - opens EtodGapFinder.esriAddinX -> click "Install Add-In".
3. Start ArcGIS Pro: ribbon tab "eTOD Gaps" -> "eTOD Gap Finder". The pane opens next to Contents.

USE
1 eTOD obstacles  - pick the point/polygon layer from the map, or browse to an AIXM 5.1 XML / shapefile / CSV.
                    Height field: blank = found by name (HEIGHT, HEIGHT_AGL, AGL, VERTEXTENT ...). Tick "feet" if it is in feet.
2 Runways         - airport ICAO codes (e.g. OERK, OEJN) - runway ends from OurAirports,
                    or a CSV straight from Excel: one row per runway (airport, runway, lat1, lon1, elev1, lat2, lon2, elev2)
                    or one row per threshold (airport, RWY 01 / 19, lat, lon, elev). Decimal, DMS or AIP coordinates
                    (244218.40N); elevations in m, or feet when the column name has "ft". Blank elevation = ground model.
3 Image           - optional: an image layer, a file, or "Esri" for World Imagery. Used to check the heights by the shadows.
4 Ground          - optional: your DTM layer/file. Blank = Copernicus GLO-30 with the buildings taken off it.
5 Area            - the current map extent (start with this), or everything within 45 km of the runways.
6 Folders         - results folder; folder for the downloaded data (the Atlas tile for Riyadh is about 850 MB).
Run. Progress and log show in the pane; the results are added to the map:
  Missing from eTOD (buildings / points)  - red      eTOD height QC - orange      eTOD collection areas - blue dashed

RESULTS (in the results folder)
  etod_missing_buildings.csv / _points.shp / _polygons.shp / .kml
     AREA      1, 2a, 2b, 2c, 2d            RUNWAY    the runway whose surface it penetrates
     GBA_H     Atlas height                 FACTOR    eTOD / Atlas ratio nearby      CORR_H  corrected Atlas height
     SHADOW_H  height from the image shadow FINAL_H / FINAL_FT                       TOP_EL_M / TOP_EL_FT  top elevation AMSL
     SURF_M    collection surface there     PENETR_M  how far it goes through the surface
     STATUS    missing - confirmed by shadow   (shadow and corrected Atlas agree: highest confidence)
               missing - check (...)            (they disagree: look at it)
               missing - Atlas height           (no clear shadow, e.g. shadow falls on a roof)
               check on the image - no shadow seen (building may be gone or hidden)
  etod_height_qc.csv / .shp      every eTOD obstacle with the Atlas height of its building and a flag
  etod_collection_areas.shp      Areas 2a, 2b, 2c, 2d used
  etod_gap_summary.txt           counts and settings

GOOD TO KNOW
- Buildings only. Minarets, masts, pylons and towers: use Shadow Height Batch (same engine, its own window).
- The Atlas height is a model; the shadow check and the eTOD correction are there to catch its errors.
  Confirm a missing obstacle on the image before it goes into a delivery.
- Atlas licence: CC BY-NC 4.0 (non-commercial). Fine for internal QC; check with your data manager before
  Atlas-derived heights go into a delivered product.
- Internet is needed for the first run in an area (Atlas tiles, Copernicus, OurAirports); then everything is cached.
  Behind a company proxy the engine uses the Windows proxy and your Windows login.
