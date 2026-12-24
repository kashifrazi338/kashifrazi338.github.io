SHADOW HEIGHT BATCH 3.14.1  -  heights of minarets, towers, poles and pylons from satellite shadows
================================================================================================

WHAT IT DOES
Finds the thin dark shadow of a tall object, measures its length and converts it to height:
height = shadow length x tan(sun elevation).
Outputs: CSV, shapefiles (points + shadow lines), KML, a review sheet (JPG) and a clickable REVIEW PAGE (HTML).
NEW in 3.0: a learning model. You mark results Yes/No on the review page, press Train, and the program learns
what real minarets / towers / pylons look like in YOUR imagery. It gets better every time you train.

START
Double-click ShadowHeightBatch.exe (no installation, no Python needed).
Windows may show "Windows protected your PC" the first time: click More info -> Run anyway.

FOUR MODES ("What to do")
1. Measure heights at my points             - most accurate. You give a point list (on/next to each object).
2. AUTOMATIC: find minarets around mosques  - no points needed. Built-in list of ~21,000 mosques (Saudi Arabia + Gulf,
                                              OpenStreetMap) or your own mosques file (points or outlines: SHP/KML/CSV).
                                              Up to 3 candidate shadows per mosque, ranked by the learned model.
3. AUTOMATIC: scan whole image / area       - every thin tall-object shadow; best for pylons, masts, poles in open ground.
4. TRAIN                                    - learn from your Yes/No labels (see below).

THE LEARNING LOOP (do this for the first few images, then the automatic results improve)
 a) Run mode 2 or 3. In the output folder open  <name>_review.html  in Chrome/Edge.
 b) Click the first card, then press  Y  (real minaret / tower / pylon / pole)  or  N  (wall, gap between buildings,
    tree row, car, kerb). U = unsure. The page moves to the next card automatically.
    Left picture: north up, magenta tick = shadow start (object base), cyan tick = shadow tip.
    Right picture: the same shadow turned to point right, magenta brackets = the measured shadow.
 c) Press "Save labels". Put the downloaded  <name>_labels.csv  into the same output folder.
    (Alternative: type Y or N in the 'confirm' column of the CSV, or the CONFIRM field of the points shapefile.)
 d) Mode 4 TRAIN: add one or more such folders, Run. The model (shadow_model.npz) is saved next to the program
    and used automatically from then on. Every training adds to the earlier examples.
 e) Share the improvement: copy shadow_model.npz (and shadow_training_data.npz) next to colleagues' ShadowHeightBatch.exe.
The log after training shows the quality (AUC: 0.5 = guessing, 1.0 = perfect) and how much of the list you need to
look at to find half / 85% of the real objects.

SECOND IMAGE CHECK (NEW in 3.1/3.2) - the strongest filter
A real minaret / tower casts a shadow from the SAME base in a second image of another date, and the height measured there
must agree. Walls, gaps and kerbs fail this test. Give a second view in "Second image check":
   - ArcGIS MapServer (cached tiles), e.g.  https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer
     (acquisition dates are read from the service, each acquisition is calibrated separately)
   - XYZ / WMTS tile URL with {z}/{x}/{y}  (or {TileMatrix}/{TileCol}/{TileRow}), Google-Maps tiling
   - WMS URL (GetMap, EPSG:4326)
   - or an image file (GeoTIFF/JP2) of another date
Small windows (about 120 m) are fetched around each candidate only. The program lines the two images up, measures the shadow
again and works out the second image's sun: from its acquisition date (ArcGIS World Imagery tells the date of every patch)
by finding the time of day that fits the shadows, or from the candidates, or from the values you enter.
Status then ends with "2nd image agrees" (shadow and height agree) or "2nd image: no matching shadow / different height".
Results are ordered: likely + agrees, likely, possible + agrees, possible, unlikely.
Riyadh test (K763X53392 clip, 567 candidates, World Imagery WV03 5 Sep 2025 ~11:00 / GE01 8 Dec 2025 ~10:00 / WV02 23 Sep 2025):
   independent sample checked in World Imagery: "likely + agrees" about 7 in 10 are real minarets,
   "possible + agrees" about 1-3 in 10, "unlikely + agrees" none.
   Not agreeing does NOT mean wrong: in the second image the shadow may fall on a building, or a car may hide the base.
Use services under your organisation's licence (Esri World Imagery: ArcGIS account / terms of use); add a token if required.
Internet access is needed for URLs.

STARTER MODEL - WHAT TO EXPECT
The built-in model (3.5) learned from 35 confirmed minarets and 822 rejected shadows: your 40 checks (30 in the K763X53392
clip, 10 in Olaya) plus candidates checked in World Imagery. Cross-validated AUC 0.81 (0.5 = guessing): the top 12% of the
ranked list holds half of the real minarets, the top 49% holds 85%. Every Train run with your own Yes/No marks improves it.
In dense blocks, narrow gaps between buildings still look like minaret shadows, so ALWAYS check the review page.
About 200-300 labelled examples from your own imagery should improve it clearly.
Shadows that fall into a dark courtyard or onto another building's shadow cannot be seen - those minarets are missed.

NEW IN 3.14.1
- Runway CSV from Excel read in any form: ANSI (Arabic / Western) or UTF-8 / UTF-16, comma / semicolon / tab;
  one row per runway (lat1, lon1, lat2, lon2 ...) or one row per threshold (RWY 01 and 19 on separate rows, paired
  automatically); coordinates in decimal degrees, DMS (24°42'18.4"N) or AIP style (244218.40N / 0464327.20E);
  elevation columns in m or feet (any name with "elev" / "ft").
- A wrong input file now gives a plain message (what was found, what is expected) instead of a Python traceback.

NEW IN 3.14 - eTOD GAP FINDER (buildings missing from the eTOD obstacle data)
Used from ArcGIS Pro (add-in "eTOD Gap Finder") or from the command line:
  ShadowHeightBatch.exe --etod-gaps --airports OERK --etod obstacles.xml --image <image or Esri URL> --out results
What it does:
  1. Buildings and heights for the area from the GlobalBuildingAtlas (worldwide, 5 deg tiles, downloaded once into
     --data-dir; a Riyadh tile is about 850 MB). Outlines come from both Atlas repositories (Google/CLSM and Microsoft/OSM).
  2. Your eTOD obstacles (AIXM 5.1 XML, shapefile, feature class or CSV with a height field) are matched to the buildings.
     The Atlas heights are corrected with your eTOD heights (local ratio of the 12 nearest, 0.7-2.0).
  3. ICAO Annex 15 collection areas: Area 1 (100 m everywhere), 2a (runway strip, 3 m), 2b (10 km, 15% splay, 1.2%),
     2c (10 km around, 1.2%, 15 m), 2d (to 45 km, 100 m). Ground from your DTM (--dtm) or Copernicus GLO-30.
     Runways from --runways CSV (airport,runway,lat1,lon1,elev1,lat2,lon2,elev2) or --airports ICAO codes (OurAirports).
  4. Buildings that penetrate a surface and are NOT in your eTOD = MISSING. Their height is checked on the image shadow
     (the sun is calibrated on your eTOD buildings' shadows). Shadow and corrected Atlas agree -> "confirmed by shadow".
Outputs: etod_missing_buildings (CSV, points + polygons shapefile, KML), etod_height_qc (your eTOD heights vs Atlas),
etod_collection_areas.shp, etod_gap_summary.txt.
Notes: buildings only (minarets, masts, pylons: use the shadow tool). Atlas licence CC BY-NC 4.0 - internal QC use;
check with your data manager before using Atlas heights in a delivered product.

NEW IN 3.13.1
- 'Limit to area' is back as its own line under the image (step 2), for every mode.
- Esri World Imagery: the acquisition date is now read for every form of the URL - the MapServer URL, the tile URL
  (server.arcgisonline.com/.../tile/{z}/{y}/{x}), the WMTS URL, Clarity / ibasemaps tile hosts and the arcgis.com item page
  (before, some forms got no date and the program asked for it).
- Error messages show again in a box (in 3.13 and earlier a Python detail could hide the box; the log still had the error).

NEW IN 3.13 - SIMPLER WINDOW
The window now has three tabs. Normally only the Run tab is needed:
  1  What to measure   - heights of my objects (points file), or find objects automatically (minarets, pylons, towers,
                          water towers; optional area)
  2  Image              - file or service URL; 'Sign in...' only for protected services
  3  Height data        - nDSM (e.g. Vo_All_Ndsm.shp) and / or image metadata footprints; the sun elevation or image date
                          only if you have neither. A blue line says where the sun angle will come from.
  4  Output folder
'More settings' holds everything else (search radius, longest shadow, reference heights, Google Earth, second image ...).
'Tools' holds training, 'Correct heights of a result' and 'Make light files'.
With only the nDSM objects (no metadata, no sun), the sun is measured from their shadows; if that is not possible the run
stops with a message instead of giving wrong heights.

NEW IN 3.12.2 - nDSM POLYGONS FROM RASTER TO POLYGON (gridcode)
- The nDSM height field is also found when it is called gridcode / grid_code / value (ArcGIS Raster to Polygon output,
  e.g. fields Id, gridcode, DEM_Name, Shape_Leng, Shape_Area).
- Any other field can be named after the file: F:\VO\Vo_All_Ndsm.shp|MY_FIELD (nDSM box, Make light files, --ndsm).
- One object made of several polygons (height classes) counts once (its top polygon); only objects on the image are read;
  with very many, 400 spread over the image calibrate the sun. Large nDSM files are indexed - fast lookups.

NEW IN 3.12.1 - METADATA FOOTPRINTS WITHOUT SUN AZIMUTH, CHECKED AGAINST THE IMAGE
- Footprint files with catalog_id, acq_date, sensor, off_nadir, sun_elev (no sun azimuth) are read fully; the log lists
  every field used. The shadow direction of each footprint is worked out from acq_date + sun_elev (the morning moment the
  sun stood at that elevation).
- Each result now carries the footprint's values: META_SUN, META_DATE, SENSOR, OFF_NADIR (+ meta_id, meta_used in the CSV).
- With nDSM objects of known height, the program checks every footprint against their shadows (direction and sun) and
  logs 'confirmed' or 'does NOT match this image here'. Where the footprint is wrong, the strip nearby whose sun and
  direction match the shadows is found and its exact metadata sun is used (meta_used, and a NOTE in sun_source); where no
  strip matches, the calibrated sun is used.
- Without nDSM objects, a footprint whose direction is far from the image's shadows is logged as CHECK.

NEW IN 3.12 - SUN CALIBRATION FROM OBJECTS OF KNOWN HEIGHT (nDSM)
- Give the nDSM objects (shapefile / CSV / GeoJSON of points or polygons with their nDSM height, e.g. DSM - DTM per
  object) in the nDSM box. Before measuring, the program finds every slender known object in the image (>= 12 m,
  footprint <= 150 m2), measures its own shadow from its foot, and gets the sun of that place: tan(sun) = height / shadow.
- Only clean shadows count: a narrow dark band starting at the object with lit ground on both sides (not a wall, street
  or building shadow); values far off the others are dropped. The direction is taken from the clean shadows nearby.
- Every other object gets the median sun of the 4 nearest calibration objects with the same shadow direction - a mosaic
  of strips is handled without knowing the seamlines. Each calibration object is also predicted from the others: that
  check (typical and RMS error in metres) is logged and is the accuracy to expect.
- Points mode: each point's shadow is measured from the point (the object's foot) in the calibrated direction; points
  without a clean shadow are marked 'check'.
- Output <name>_sun_calibration.csv: every known object with its shadow, its sun, used / why not, the height predicted
  from the other objects and the difference - a shadow-based check of the nDSM. NDSM_M is now also in the CSV.
- Switch off: untick 'nDSM objects ... calibrate the sun' (command line --no-sun-calibration).
- Riyadh east tile test (0.5 m image, 90 slender nDSM objects): 11 clean calibration shadows, sun 56 deg; predicted from
  the others 2.2 m typical / 2.6 m RMS; 12 'ok' objects vs nDSM: 9 within 3 m.

NEW IN 3.11.1 - nDSM AS VO POINTS / POLYGONS
- The nDSM box and 'Make light files' also take objects that carry an nDSM height: points or polygons in a shapefile
  (any CRS), CSV, GeoJSON, or a feature class inside a .gdb (exported through ArcGIS Pro). The height field is found
  automatically (NDSM, NDSM_H, NDSM_MAX, Z_MAX, MAX, HEIGHT ...; the log names it).
- Each result takes the highest such object within 6 m of its shadow base (for polygons: of the polygon edge).
- Light version: <name>_light.geojson - one point per object with HEIGHT_M and FOOTPRINT_M2 (polygon area).
- Polygons with a footprint >= 25 m2 can correct the shadow heights automatically (as in 3.11); points cannot (no size).

NEW IN 3.11 - LIGHT FILES, nDSM IN EVERY MODE
- 'Make light files...' button (command line: --make-light --ndsm ... --metadata "a.shp;b.shp" [--out folder]):
    nDSM (raster file, or a raster inside a file geodatabase, e.g. F:\data\x.gdb\ndsm_all) ->
      <name>_light.tif       16-bit decimetres (0.1 m steps), compressed, tiled, with overviews - about 5-8x smaller
      <name>_peaks.geojson   slender objects found in the nDSM (minarets, pylons, towers, masts, tall tanks): one point per
                             object with HEIGHT_M and FOOTPRINT_M2 - a few hundred KB for a city
    A geodatabase raster is read with ArcGIS Pro's Python (Copy Raster), found automatically on this computer.
    Metadata footprint shapefiles -> <name>_light.geojson each (WGS 84, only SUN_ELEV, SUN_AZ, SAT_AZ, SAT_ELEV, OFF_NADIR,
      INCIDENCE, ACQ_DATE, CAT_ID, SENSOR, outlines simplified to 1 m) + metadata_strips_all_light.geojson (all in one).
  The main boxes are filled with the new files.
- The metadata box takes shapefiles or GeoJSON, several separated by ';' (Browse allows several).
- The nDSM box takes a raster, the _light.tif, the _peaks.geojson, or a raster path inside a .gdb (its light copy is
  made next to the geodatabase once and reused).
- nDSM in every mode (points, mosques, structures, scan): NDSM_M = highest nDSM cell within 6 m of each shadow base.
  When no reference file is given, solid objects with a reliable nDSM height (footprint >= 25 m2: tanks, solid towers,
  wide minarets; 4 or more) correct all shadow heights the same way as reference heights. Thin minarets and lattice
  pylons are not used as references - the nDSM usually reads them too low.

NEW IN 3.10 - IMAGE METADATA FOOTPRINTS (STRIPS)
- 'Image metadata footprints (SHP)': the strip / scene footprint shapefile delivered with the imagery (any CRS). Fields are
  found automatically: sun elevation (SUN_ELEV, MEANSUNEL, sunElevati ...), sun azimuth (SUN_AZ, MEANSUNAZ ...), satellite
  azimuth / elevation (SAT_AZ, SAT_ELEV, MEANSATAZ, MEANSATEL) or off-nadir / incidence angle, acquisition date, catalog id.
- Every object gets the sun of the strip it lies in - exact sun elevation and shadow direction, no date guessing and no
  shadow-direction detection. Works in every mode (points, mosques, structures, scan, imagery services). Where strips
  overlap the newest is used; just outside every strip, the nearest within 1 km. The Sun elevation box is not used.
- Satellite view: when the satellite looked from the sun's side, the leaning object covers the first part of its own
  shadow, so the visible shadow is shorter. The program adds the hidden part
  (visible = h / tan(sun) - h x cos(sat az - sun az) / tan(sat elev)); the amount is in VIEW_CORR_M / the log. Objects whose
  shadow is mostly hidden are marked 'check'. Untick the box to switch it off.
- Reference heights (3.9.9) still apply after this, if given.
- Command line: --metadata footprints.shp [--no-view-correction]

NEW IN 3.9.9 - CORRECT THE HEIGHTS WITH REFERENCE HEIGHTS
Shadow heights carry two systematic errors that a few objects of known height reveal and remove:
  - sun elevation not exact (image date / time approximate, re-served mosaic): every height off by the same factor;
  - shadow measured too long (base merges with a wall / roof shadow, soft edge): every height off by about the same
    metres - at a 68 deg sun 1 m of shadow is 2.5 m of height, so 2-4 m of shadow = 5-10 m of height.
Two ways to use it (detection is unchanged):
  A. Correct a finished result, no new run: in ArcGIS Pro open <name>_points.shp, Add Field ACTUAL_H (Double), type the
     correct height for 3 or more objects (spread from short to tall), save. In the program press
     'Correct heights of a result...' and choose that shapefile (or the CSV with an ACTUAL_H column).
     Output: <name>_corrected.csv / _points.shp / _shadow_lines.shp / .kml and <name>_corrected_reference_check.csv.
  B. During a run: 'Reference heights (optional)' = a CSV / shapefile of objects with correct heights (eTOD / survey
     obstacles; height column HEIGHT_AGL, AGL, HEIGHT_M, ACTUAL_H ...). Each reference is matched to the result within
     25 m; all results are corrected.
The program fits a sun factor, a shadow-length offset, or both - whichever predicts the references best when each one
is left out in turn - and logs the error before and after. References far off the others (another object's shadow)
are not used. Points shapefile has a new field REF_H_M (the reference height where one was matched).

NEW IN 3.9.8 - SERVICES WITHOUT IMAGE DATES (WMS, company tile services)
- The date is now found automatically where possible:
  1. a date published with the WMS layer (time dimension, or a date in its title / abstract);
  2. if the service shows the same picture as Esri World Imagery (company services often re-serve Maxar imagery), the
     program compares 4 patches with World Imagery and, when they match (correlation >= 0.85 at 3 of 4 places), uses
     World Imagery's acquisition dates - per place, so mixed acquisitions still get their own sun. The log shows the
     match values.
- If no date can be found, the program asks for it (date, optional time) instead of stopping, and keeps it in the
  'Image date' box for the next run.

NEW IN 3.9.7 - "THE SERVICE GIVES NO ACQUISITION DATE" FIXED
- 3.9.6 changed the network layer (for signed-in services); on PCs whose Windows proxy is written as https://proxy:port
  or whose TLS inspection differs, every request failed, so no acquisition date (and no imagery) came back. Now the
  proxy is used as Windows/ArcGIS Pro use it, and if the new layer fails the program falls back to the plain Windows
  connection that 3.9.5 used (the log says so).
- When no date comes back, the log now says why (no date field, sign-in, network error ...), and the message tells you to
  choose 'Image date' and type the date. ArcGIS Server WMS (.../MapServer/WMSServer) also gets dates from the same
  server's REST identify when it has them.
- Faster re-runs: the imagery fetched in a session is kept in memory (compressed, up to ~300 MB), so running the same
  area again (e.g. after TRAIN, or another mode) reads it from memory: in a test 1,417 requests became 29 and the run
  took half the time. Memory for decoded imagery is also lower.

NEW IN 3.9.6 - PICK PAGE, PROTECTED SERVICES, NO EMPTY SHAPEFILES, FOLDER BUILD
- Minarets: a new "pick page" (<name>_pick_review.html). One card per mosque shows its best shadows numbered 1-4 in
  colour; press the number of the real minaret shadow (0 = none). 'Save picks', then TRAIN with the saved
  <name>_picks.csv: the picked shadows are written as the confirmed results (<name>_picks_confirmed.csv / _points.shp /
  _shadow_lines.shp / .kml) and the model learns from every pick. About one key press per mosque.
- Shapefiles are never empty without a reason: when no candidate reaches 'possible', the best candidate of each site is
  kept as 'low confidence'. Every candidate with its rating is also in <name>_all_candidates_points.shp.
- Protected WMS / WMTS / ArcGIS services (the ones that open in ArcGIS Pro after you sign in): enter the same user and
  password, or tick "use my Windows login" (company servers with Windows / Kerberos sign-in - used automatically when the
  server asks for it), or paste a token. "Test connection" checks the URL and says exactly what is wrong (sign-in,
  certificate, proxy, layer). Windows proxy settings and the Windows certificate store are used, as in ArcGIS Pro.
  ArcGIS Server WMS URLs (.../MapServer/WMSServer?...) are now recognised as WMS.
  Command line: --user NAME --password PW | --windows-auth ; --test-service URL
- Antivirus: the program now comes as a folder (ShadowHeightBatch\ShadowHeightBatch.exe plus its DLLs) instead of one
  self-extracting exe - self-extracting packers are what antivirus heuristics flag. Unzip the whole folder and run the
  exe inside. If your antivirus still complains, ask IT to allow it by its SHA-256 (in ..._exe_sha256.txt).

NEW IN 3.9.5 - NO MORE DOWNLOADING THE WHOLE AREA, 2.5x FASTER
- With an imagery service (World Imagery etc.) nothing is downloaded up front and nothing is saved: the program reads
  only the places the mode looks at (around each mosque / structure / point; the whole area only in scan mode), keeps
  them in memory while it works and frees them at the end. No service_image.tif, no point_windows folder.
  Tick "also save the imagery as a GeoTIFF" only if you want the picture.
- Faster: imagery for the next sites is fetched while the current one is measured; the streak search is about 5x
  faster; shadow direction and acquisition dates are measured once and shared between steps.
  LimitArea4 (58 km2, 41 structures + 119 mosques): 10 min 19 s -> 4 min 10 s, same results.
- Points mode with a service: windows fetched 4 at a time into a temporary folder that is deleted at the end.

NEW IN 3.9.4 - MINARET SHADOWS THAT START INSIDE THE MOSQUE'S SHADOW
- From your MNR-0006 mark: the minaret's shadow begins inside the mosque's own shadow, so shadow and mosque shadow were
  one dark blob and the blob was thrown away as "too wide". Now the straight minaret band is cut out of such a blob,
  and its start is followed back through the dark part to the base. Your marked minaret is now found (16 m).
- Of several readings of one shadow at slightly different angles, the one nearest the sun's direction is kept.
- Note: in the December (GE01) part of LimitArea4 the sun was low (38 deg); minarets there measure about 10-16 m.
  With "Report heights above" = 20 they are all left out - use 10 to see them.

NEW IN 3.9.3 - AREAS WITH TWO ACQUISITIONS (wrong heights, "many small shadows")
- Found with your LimitArea4 review: World Imagery there is two acquisitions - WV02 of 23 Sep 2025 (sun ~63 deg) and
  GE01 of 8 Dec 2025 (sun ~40 deg). 16 of the 20 minaret results lie in the December part, but all were measured with
  the September sun: their heights were about 2.4x too high, and short shadows (walls, kerbs, small objects 6-7 m long)
  passed as 15 m+ objects - the "many small shadows" you saw (MNR-0006, MNR-0011 ...).
- Now every mosque / structure / scan tile gets the sun of its own acquisition date (from the service), and the
  shadow direction is measured separately for each acquisition. The log lists each acquisition with its sun.
- Minimum height uses 80% slack (the thin top of a minaret often fades, so shadows read a little short).
- Heights from earlier runs in mixed areas are wrong for the second acquisition - please re-run them.

NEW IN 3.9.2 - WHY TRAINING DID NOT REMOVE THE ERRORS, AND WHAT CHANGED
Findings (measured on all reviewed examples so far):
- The model had only 32 confirmed examples; 771 of its 824 'rejected' examples had never been reviewed by anyone.
- 'likely' / 'possible' were set from the confirmed examples only, so about the top third of ALL candidates was shown -
  that is why most results were wrong even after training.
- Your own reviews were outnumbered about 1:20 by the built-in examples, so a training run changed little.
- Most false alarms are narrow shadow strips along a building wall or gaps between buildings: in the 51 reviewed Riyadh
  candidates such a strip had a bright roof beside it for its whole length in 11 of 27 false ones, but only 3 of 24 real ones.
- Pretrained deep-learning image features (ResNet18 / MobileNetV3 / ConvNeXt) were tested on the same examples and were
  only marginally better (AUC 0.70-0.73 vs 0.67) - not worth a much bigger program yet.
Changes:
- Your newest reviews count 3x, never-reviewed built-in examples 0.3x.
- 'likely' = top 10% of candidate scores, 'possible' = next 10%, the rest hidden (before: top ~33% shown).
- Shadows that run along a building wall are demoted (likely -> possible, possible -> hidden).
- Minaret mode: one result per mosque; a second only when it is also 'likely' (before: up to 3).
- TRAIN writes training_report.html and opens it: how many of your confirmed / rejected candidates each class keeps,
  and pictures of the reviewed candidates the model still gets wrong (missed objects, false alarms).
- Fewer errors means some real objects are hidden too: tick "also show candidates rated 'unlikely'" to see everything.
  The real cure is more reviews: 100+ Yes and 100+ No from your own imagery.

NEW IN 3.9.1 - REVIEW LABELS AND TRAINING MADE SIMPLE
- After reviewing: press 'Save labels' on the review page, choose TRAIN, press "Add file..." and pick the saved CSV
  (it can stay in Downloads - it now carries the shadow pictures' data itself). Run. Then run the automatic mode again.
- Older label files (name,label only) still work: the program finds the run's <name>_chips.npz in the same folder or
  nearby folders and says which one it used. Label files opened and saved in Excel (semicolons) are read too.
- If a labels CSV is put into the "Mosques file" box by mistake, the program learns from it and then uses the built-in
  mosque list (before, the run stopped with "No points could be read").
- If one step fails, the results of the steps already finished are kept and listed in the error message.
- Every run writes ShadowHeightBatch_log.txt into the output folder - send it when reporting a problem.
- WMS: the layer can be written LAYERS=name or LAYER=name, also in a link like ...GetCapabilities&VERSION=1.3.0/LAYER=name.
  The program reads the capabilities and uses the layer's coordinate system (EPSG:4326 or Web Mercator).

NEW IN 3.9 - ONLY THE OBJECTS YOU WANT: PYLONS, TOWERS, MASTS, WATER TOWERS, MINARETS
- New mode "AUTOMATIC: pylons, towers, masts, water towers (built-in OpenStreetMap list) + minarets". It does not hunt
  for every dark line any more: it takes the known locations of these objects from a built-in OpenStreetMap list for
  Saudi Arabia and the Gulf (281,000 objects: 244,000 power pylons, 20,000 water towers/tanks, 7,000 telecom towers,
  4,000 towers, 2,300 masts, 2,700 chimneys, 1,800 minarets ...) and measures each one from its shadow with the method
  for its type. Tick the types you want. Minarets also come from the mosque list (minaret search around each mosque).
  Buildings, trees, walls, cars, kerbs are never reported.
  Results: structure_heights.csv/.shp/.kml/review (column type, OSM height where mapped) + minaret_scan_heights.* .
  Objects not mapped in OpenStreetMap are not found - add your own list with --structures yourfile.csv (lat/lon or
  Easting/Northing + a type / remarks column), e.g. your obstacle issue log.
- Areas with several acquisitions (e.g. WV02 September + GE01 December): every structure gets the sun of its own
  acquisition date.
- Scan mode: shadows that do not point along the sun's direction (kerbs, walls, car rows) and very thin dark lines
  (gaps between buildings) are never results any more, whatever the model says. Scan mode is still for open ground; in
  towns use the new mode.
- WMS second image: works with a GetCapabilities link; Web-Mercator-only servers are handled.

NEW IN 3.8.1
- Progress bar no longer hidden behind the Run / Stop buttons. Progress, Run / Stop, status and log stay at the bottom of
  the window; the settings above scroll (mouse wheel) when the screen is small. A status line next to Stop shows the current step
  (downloading imagery / scanning / measuring / second image check), percent, time running and time left.
- The log reports progress about every 30 s with minutes left, for downloads, scans, mosque search and point measuring.
- Tiles download 8 at a time (several times faster for large areas). If most tiles fail (no internet / proxy), the
  run stops with a message instead of waiting.
- WMS: a GetCapabilities link works - the layer is read from the capabilities (first image layer; the log lists all).
  Add LAYERS=<name> to the URL to pick another. If the second image gives nothing for the first 5 candidates, the
  second image check is skipped with a message.
- Large areas: 58 km2 at 0.3 m is ~12,000 tiles and a 29,000 x 22,000 px scan - expect a long run (the status line
  gives the estimate). Splitting into 5-10 km2 areas gives results sooner.

NEW IN 3.8 - OBSTACLE LISTS (issue logs, QC lists) AND nDSM HEIGHTS
- Points file can be your obstacle issue log as it is: CSV or shapefile with Easting/Northing (or lat/lon) and a
  Remarks column. From the remark the program takes the object type (building, pylon, minaret, communication tower,
  tower, tank, crane, ...) and the height it states ("above 30 m"). Rows with 0,0 coordinates are skipped.
- Each type is measured its own way: thin shadow for minarets / poles / masts, lattice triangle for pylons and
  towers, wide shadow edge for buildings and tanks. Unknown type on a large roof = building.
- With an imagery service (World Imagery URL) every point gets its own image window, its own acquisition date and
  its own sun (satellite pass time), so points spread over the whole Kingdom can go in one run. Where the service has
  no detail at full zoom, the best available zoom is used; the pixel size of each point is in column pixel_m.
- nDSM raster (DSM - DTM, any coordinate system): put it in "nDSM raster (optional)". Height = highest nDSM cell
  within the radius (default 15 m) of each point - the reference height. The shadow (if an image/service is given)
  is the cross-check: status "ok - shadow and nDSM agree" or "check: shadow X m, nDSM Y m". The Image box may be
  blank: then the heights come from the nDSM only (fast, no internet).
- Status column: ok / ok - verify (wide or lattice shadow, or another method that agrees with the remark) /
  check: measured X m, remark says above Y m / no shadow found.
- HOW GOOD IS IT: shadows need a sharp image. At 0.3-0.5 m pixels heights are typically within 2-4 m. World Imagery
  in most rural / desert areas is only ~1.1 m (zoom 17) - heights from it are rough (several metres off) and short
  objects are missed. For correct heights use the nDSM, or your own 0.3-0.5 m imagery as the Image.
  Command line: ShadowHeightBatch.exe --points Issue_Log.csv --ndsm ndsm.tif --out result
                ShadowHeightBatch.exe --points Issue_Log.csv --ndsm ndsm.tif --image <service URL or image> --out result

NEW IN 3.7
- Automatic modes show only 'likely' and 'possible' results. Candidates the model rates 'unlikely' (walls, kerbs, car rows,
  building edges) are no longer put in the CSV / shapefiles / KML / review sheet; they are listed in <name>_unlikely.csv and
  stay on the review page for labelling. Tick "also show candidates rated 'unlikely'" to get everything (old behaviour).
- The review sheet shows each result's status in colour: green = likely, yellow = possible, red = unlikely.
- Model updated with your corrections (MIN-11 and MIN-17 not minarets).
- Where it works best: minarets-around-mosques mode in residential areas. In high-rise / commercial districts (Olaya,
  Kingdom Centre) and villa areas with long compound walls, streets, walls and car rows run in the shadow direction and are
  rejected - few or no results there is the correct answer; use 'Measure heights at my points' or Google Earth paths.

NEW IN 3.6
- No more PROJ / SQLite / "geodetic CRS" errors: the program always uses its own PROJ and GDAL data, even when ArcGIS, QGIS,
  PostGIS or OSGeo4W have set PROJ_LIB / GDAL_DATA on the computer (that older proj.db caused the errors).
- ECW and MrSID: select them directly. Their decoders are licensed (Hexagon / LizardTech) and cannot be shipped in this
  program, so it converts them through your installed ArcGIS Pro automatically (only the area / around the points if given,
  otherwise the whole image) and keeps the GeoTIFF in the output folder for the next run.
- No area limit for service downloads (large areas just take longer).
- GOOGLE EARTH (see below).

GOOGLE EARTH PRO
A) Shadow lines - no image needed (most direct):
   In Google Earth Pro draw each shadow with Add > Path (or the Ruler > Path, Save): click the object's BASE first, then the
   shadow TIP. Put the paths in a folder, right-click > Save Place As > KML/KMZ. In the program: "Measure heights at my points",
   Points = that KML, and type either the sun elevation, or the imagery date shown at the bottom of Google Earth
   (historical imagery slider). With the date only, the time of day is worked out from each line's direction.
   Output: CSV / shapefile / KML with the height of every line.
B) Screenshot + view KML (automatic shadow finding):
   1. Look straight down: press U, then R (north up is not required, the heading is read from the KML).
   2. Zoom in so thin shadows are at least 15-20 pixels long (camera below ~800 m for a 2500 px wide image).
   3. File > Save > Save Image (largest resolution) -> screenshot.jpg
   4. Add > Photo (Photo Overlay) at the same view, or a placemark with 'Snapshot current view', then
      right-click > Save Place As -> screenshot.kml  (same name as the JPG: found automatically)
   In the program: Image = screenshot.jpg, Google Earth view = screenshot.kml (or leave empty when it has the same name),
   Points (or an automatic mode), Sun = imagery date. Pixel size = 2 x camera height x tan(30 deg) / image width;
   if Google Earth shows a scale bar you can type the exact metres per pixel instead.
C) Ground Overlay KML/KMZ (image with LatLonBox or LatLonQuad): select the KML/KMZ itself as the Image.

WORK FROM A SERVICE URL ONLY - NO IMAGE FILE (NEW in 3.3)
Paste the imagery service into the Image box instead of a file:
   ArcGIS MapServer   https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer
   WMS                https://yourserver/geoserver/wms?LAYERS=riyadh_2025   (put LAYERS= in the URL)
   ArcGIS WMS         https://yourserver/arcgis/services/Imagery/Riyadh/MapServer/WMSServer?LAYERS=0
   WMTS / XYZ         https://yourserver/.../{TileMatrix}/{TileRow}/{TileCol}.jpg   or   .../{z}/{x}/{y}.jpg
   (a Map Viewer link "...mapviewer/index.html?url=<service>" also works - the service URL is taken out of it)
and choose "Limit to area" (KML/KMZ/SHP/CSV, or an image file whose extent is the area) and an Output folder.
The program downloads only that area at 0.3 m into service_image.tif in the output folder and
extracts from it. Sun: World Imagery tells the acquisition date of the area - leave the sun options as they are
(or choose "Image date" and leave it empty) and the program uses that date and the shadow direction it measures
(about +-10% on heights). If the service gives no date (plain WMS), enter the sun elevation or the date.
If the area mixes several acquisitions the log warns you: use smaller areas, one acquisition each.
Use services under your organisation's licence; add a token in the second-image token box if required.

COORDINATES
Results are in the coordinates of the image itself: pins sit on the shadows when you overlay the shapefile/KML on the
same image. Leave "Your data minus image" at 0 unless your reference layer is known to be shifted from the image.

INPUTS
Image   GeoTIFF (.tif) or JPEG 2000 (.jp2), georeferenced, 0.3-0.6 m pixels work best.
        ECW is not supported - export it first (ArcGIS Pro: Export Raster -> TIFF).
Points  CSV/TXT, shapefile (WGS84) or KML/KMZ. CSV columns: name, lat, lon (decimal or DMS like 24°34'55"N),
        optional known_height_m. See points_template.csv.
Mosques file (optional, mode 2)  your own mosque points or outlines. Blank = built-in list.
Limit to area (optional, modes 2-3)  any KML/SHP/CSV; only its extent (rectangle) is processed.

SUN ELEVATION (choose one, in this order of accuracy)
a) Known heights: 2 or more points with known_height_m -> calibrated from the image.
b) Sun elevation in degrees from the image metadata (SUN_ELEVATION / sunElevation).
c) Image date (+ time if known; time zone 3 for Saudi Arabia).
SHADOW DIRECTION: enter it if you can (= sun azimuth from the metadata + 180). Finds more, fewer false hits.
MOSAICS: each acquisition strip has its own sun angle - run each strip separately with "Limit to area".

STATUS VALUES
  ok                         measured (mode 1)
  likely / possible / unlikely (model)   learned-model ranking (automatic modes) - confirm on the review page
  unlikely - longer than a minaret       very long streak (> 60 m height): usually a wall or kerb shadow
  check: ...                 measured but unusual - look at the review sheet
  below minimum height / no thin shadow found / outside image

OUTPUT (output folder)
  shadow_heights.* (mode 1), minaret_scan_heights.* (mode 2), auto_scan_heights.* (mode 3):
  .csv (with model_score and an empty 'confirm' column), _points.shp, _shadow_lines.shp, .kml, _review.jpg,
  _review.html (labelling page), _chips.npz (image chips the training uses - keep them with the labels)

COMMAND LINE (optional)
  ShadowHeightBatch.exe --image clip.tif --points pts.csv --out results --sun-elev 61.9 --search 15
  ShadowHeightBatch.exe --mosques-auto --image clip.tif --out results --sun-elev 61.9 --shadow-az 312 [--area strip.kml]
  ShadowHeightBatch.exe --scan --image clip.tif --out results --sun-elev 61.9 [--area area.kml]
  ShadowHeightBatch.exe --mosques-auto --image clip.tif --out results --sun-elev 61.9 --second https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer
  ShadowHeightBatch.exe --train results1 results2            (learn from labelled folders)
  ShadowHeightBatch.exe --selftest test_folder               (installation check: must end with SELFTEST PASSED)

SPEED: mode 1 ~1 s per point; mode 2 ~3-6 s per mosque; mode 3 ~3 s per 0.25 km2; training a few seconds.
ACCURACY of heights: typically +/- 2-3 m for clear, unobstructed shadows.
