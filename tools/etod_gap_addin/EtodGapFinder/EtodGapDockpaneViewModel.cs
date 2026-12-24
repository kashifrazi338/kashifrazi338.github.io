using System;
using System.Collections.Generic;
using System.Collections.ObjectModel;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.Json;
using System.Threading.Tasks;
using System.Windows.Input;
using ArcGIS.Core.CIM;
using ArcGIS.Core.Geometry;
using ArcGIS.Desktop.Catalog;
using ArcGIS.Desktop.Core.Geoprocessing;
using ArcGIS.Desktop.Framework;
using ArcGIS.Desktop.Framework.Contracts;
using ArcGIS.Desktop.Framework.Dialogs;
using ArcGIS.Desktop.Framework.Threading.Tasks;
using ArcGIS.Desktop.Mapping;

namespace EtodGapFinder
{
    /// <summary>
    /// eTOD Gap Finder dock pane. The heavy work (GlobalBuildingAtlas download, ICAO collection surfaces, shadow measurement) is done
    /// by the ShadowHeightBatch engine (ShadowHeightBatch.exe --etod-gaps); this pane collects the inputs from the map, runs it and
    /// adds the results to the map.
    /// </summary>
    internal class EtodGapDockpaneViewModel : DockPane
    {
        private const string DockPaneId = "EtodGapFinder_Dockpane";
        private Process _proc;
        private string _lastError;

        public ObservableCollection<string> FeatureLayers { get; } = new ObservableCollection<string>();
        public ObservableCollection<string> RasterLayers { get; } = new ObservableCollection<string>();

        private string _etodLayer, _aixmPath = "", _airports = "", _runwaysCsv = "", _imageLayer, _imagePath = "", _dtmLayer, _dtmPath = "";
        private string _outFolder = "", _dataFolder = "", _enginePath = "", _log = "", _status = "";
        private bool _useExtent = true, _useRunwayArea, _running, _heightFeet;
        private string _heightField = "";
        private int _progress;

        public string EtodLayer { get => _etodLayer; set { SetProperty(ref _etodLayer, value, () => EtodLayer); } }
        public string AixmPath { get => _aixmPath; set { SetProperty(ref _aixmPath, value, () => AixmPath); } }
        public string HeightField { get => _heightField; set { SetProperty(ref _heightField, value, () => HeightField); } }
        public bool HeightFeet { get => _heightFeet; set { SetProperty(ref _heightFeet, value, () => HeightFeet); } }
        public string Airports { get => _airports; set { SetProperty(ref _airports, value, () => Airports); } }
        public string RunwaysCsv { get => _runwaysCsv; set { SetProperty(ref _runwaysCsv, value, () => RunwaysCsv); } }
        public string ImageLayer { get => _imageLayer; set { SetProperty(ref _imageLayer, value, () => ImageLayer); _ = FillPathFromLayer(value, p => ImagePath = p); } }
        public string ImagePath { get => _imagePath; set { SetProperty(ref _imagePath, value, () => ImagePath); } }
        public string DtmLayer { get => _dtmLayer; set { SetProperty(ref _dtmLayer, value, () => DtmLayer); _ = FillPathFromLayer(value, p => DtmPath = p); } }
        public string DtmPath { get => _dtmPath; set { SetProperty(ref _dtmPath, value, () => DtmPath); } }
        public string OutFolder { get => _outFolder; set { SetProperty(ref _outFolder, value, () => OutFolder); } }
        public string DataFolder { get => _dataFolder; set { SetProperty(ref _dataFolder, value, () => DataFolder); } }
        public string EnginePath { get => _enginePath; set { SetProperty(ref _enginePath, value, () => EnginePath); } }
        public bool UseExtent { get => _useExtent; set { SetProperty(ref _useExtent, value, () => UseExtent); } }
        public bool UseRunwayArea { get => _useRunwayArea; set { SetProperty(ref _useRunwayArea, value, () => UseRunwayArea); } }
        public string LogText { get => _log; set { SetProperty(ref _log, value, () => LogText); } }
        public string Status { get => _status; set { SetProperty(ref _status, value, () => Status); } }
        public int Progress { get => _progress; set { SetProperty(ref _progress, value, () => Progress); } }
        public bool IsRunning { get => _running; set { SetProperty(ref _running, value, () => IsRunning); NotifyPropertyChanged(() => IsIdle); } }
        public bool IsIdle => !_running;

        public ICommand RefreshCommand { get; }
        public ICommand BrowseAixmCommand { get; }
        public ICommand BrowseRunwaysCommand { get; }
        public ICommand BrowseImageCommand { get; }
        public ICommand BrowseDtmCommand { get; }
        public ICommand BrowseOutCommand { get; }
        public ICommand BrowseDataCommand { get; }
        public ICommand BrowseEngineCommand { get; }
        public ICommand WorldImageryCommand { get; }
        public ICommand RunCommand { get; }
        public ICommand StopCommand { get; }
        public ICommand OpenFolderCommand { get; }

        protected EtodGapDockpaneViewModel()
        {
            RefreshCommand = new RelayCommand(() => _ = RefreshLayers(), () => true);
            BrowseAixmCommand = new RelayCommand(() => { var p = PickFile("eTOD obstacles (AIXM XML, shapefile, CSV)|*.xml;*.aixm;*.shp;*.csv|All files|*.*"); if (p != null) AixmPath = p; }, () => true);
            BrowseRunwaysCommand = new RelayCommand(() => { var p = PickFile("Runways CSV|*.csv|All files|*.*"); if (p != null) RunwaysCsv = p; }, () => true);
            BrowseImageCommand = new RelayCommand(() => { var p = PickFile("Images|*.tif;*.tiff;*.jp2;*.img|All files|*.*"); if (p != null) ImagePath = p; }, () => true);
            BrowseDtmCommand = new RelayCommand(() => { var p = PickFile("Ground elevation|*.tif;*.tiff;*.img;*.dt2|All files|*.*"); if (p != null) DtmPath = p; }, () => true);
            BrowseOutCommand = new RelayCommand(() => { var p = PickFolder("Output folder"); if (p != null) OutFolder = p; }, () => true);
            BrowseDataCommand = new RelayCommand(() => { var p = PickFolder("Folder for downloaded data (Atlas tiles, ground elevation)"); if (p != null) DataFolder = p; }, () => true);
            BrowseEngineCommand = new RelayCommand(() => { var p = PickFile("ShadowHeightBatch.exe|ShadowHeightBatch.exe|Programs|*.exe"); if (p != null) EnginePath = p; }, () => true);
            WorldImageryCommand = new RelayCommand(() => ImagePath = "https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer", () => true);
            RunCommand = new RelayCommand(() => _ = RunAsync(), () => !IsRunning);
            StopCommand = new RelayCommand(Stop, () => IsRunning);
            OpenFolderCommand = new RelayCommand(() => { if (Directory.Exists(OutFolder)) Process.Start("explorer.exe", OutFolder); }, () => true);
            LoadSettings();
            if (string.IsNullOrWhiteSpace(EnginePath))
                EnginePath = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "Programs", "ShadowHeightBatch", "ShadowHeightBatch.exe");
            if (string.IsNullOrWhiteSpace(OutFolder))
                OutFolder = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.MyDocuments), "eTOD_gaps");
            ArcGIS.Desktop.Mapping.Events.ActiveMapViewChangedEvent.Subscribe(e => _ = RefreshLayers());
            ArcGIS.Desktop.Mapping.Events.LayersAddedEvent.Subscribe(e => _ = RefreshLayers());
            _ = RefreshLayers();
        }

        internal static void Show()
        {
            var pane = FrameworkApplication.DockPaneManager.Find(DockPaneId);
            pane?.Activate();
        }

        // ------------------------------------------------------------------ layers of the active map
        private async Task RefreshLayers()
        {
            var map = MapView.Active?.Map;
            if (map == null) return;
            var (fl, rl) = await QueuedTask.Run(() =>
            {
                var all = map.GetLayersAsFlattenedList();
                var f = all.OfType<FeatureLayer>().Select(l => l.Name).ToList();
                var r = all.Where(l => l is RasterLayer || l is ImageServiceLayer || l is TiledServiceLayer || l is ServiceLayer).Select(l => l.Name).ToList();
                return (f, r);
            });
            RunOnUi(() =>
            {
                var keepF = EtodLayer; var keepI = _imageLayer; var keepD = _dtmLayer;
                FeatureLayers.Clear(); FeatureLayers.Add("");
                foreach (var n in fl) FeatureLayers.Add(n);
                RasterLayers.Clear(); RasterLayers.Add("");
                foreach (var n in rl) RasterLayers.Add(n);
                if (keepF != null && FeatureLayers.Contains(keepF)) EtodLayer = keepF;
                if (keepI != null && RasterLayers.Contains(keepI)) _imageLayer = keepI;
                if (keepD != null && RasterLayers.Contains(keepD)) _dtmLayer = keepD;
            });
        }

        private async Task FillPathFromLayer(string layerName, Action<string> set)
        {
            if (string.IsNullOrEmpty(layerName)) return;
            var map = MapView.Active?.Map;
            if (map == null) return;
            var p = await QueuedTask.Run(() =>
            {
                var lyr = map.GetLayersAsFlattenedList().FirstOrDefault(l => l.Name == layerName);
                return lyr == null ? null : DataSourceOf(lyr);
            });
            if (!string.IsNullOrEmpty(p)) RunOnUi(() => set(p));
        }

        /// <summary>File path or service URL behind a layer (called on the MCT).</summary>
        private static string DataSourceOf(Layer lyr)
        {
            CIMDataConnection dc = null;
            try { dc = lyr.GetDataConnection(); } catch { }
            switch (dc)
            {
                case CIMAGSServiceConnection ags:
                    return ags.URL;
                case CIMWMSServiceConnection wms:
                    return (wms.ServerConnection as CIMInternetServerConnection)?.URL;
                case CIMWMTSServiceConnection wmts:
                    return (wmts.ServerConnection as CIMInternetServerConnection)?.URL;
                case CIMStandardDataConnection sdc:
                    var ws = sdc.WorkspaceConnectionString ?? "";
                    var i = ws.IndexOf("DATABASE=", StringComparison.OrdinalIgnoreCase);
                    var folder = i >= 0 ? ws.Substring(i + 9).Split(';')[0] : ws;
                    return Path.Combine(folder, sdc.Dataset ?? "");
            }
            return null;
        }

        // ------------------------------------------------------------------ run
        private async Task RunAsync()
        {
            try
            {
                if (!File.Exists(EnginePath))
                {
                    MessageBox.Show($"The engine was not found:\n{EnginePath}\n\nRun Install.bat from the eTOD Gap Finder package, or point 'Engine' to ShadowHeightBatch.exe.", "eTOD Gap Finder");
                    return;
                }
                if (string.IsNullOrWhiteSpace(Airports) && string.IsNullOrWhiteSpace(RunwaysCsv) && string.IsNullOrWhiteSpace(EtodLayer) && string.IsNullOrWhiteSpace(AixmPath))
                {
                    MessageBox.Show("Give the airports (ICAO codes) or a runways CSV, and the eTOD obstacles (layer or file).", "eTOD Gap Finder");
                    return;
                }
                SaveSettings();
                IsRunning = true; Progress = 0; LogText = ""; _lastError = null; _sb.Clear(); Status = "Preparing the inputs...";
                Directory.CreateDirectory(OutFolder);
                var work = Path.Combine(OutFolder, "_inputs");
                Directory.CreateDirectory(work);
                var args = new List<string> { "--etod-gaps", "--progress-lines", "--out", OutFolder };
                Envelope mapExt = null;
                if (UseExtent && MapView.Active != null)
                    mapExt = await QueuedTask.Run(() => MapView.Active.Extent);

                // eTOD obstacles: a file, or the chosen layer copied to a shapefile
                string etodArg = null;
                if (!string.IsNullOrWhiteSpace(AixmPath))
                    etodArg = AixmPath.Trim();
                else if (!string.IsNullOrWhiteSpace(EtodLayer))
                {
                    var shp = Path.Combine(work, "etod_obstacles.shp");
                    DeleteShapefile(shp);
                    AppendLog($"Copying the layer '{EtodLayer}' for the engine...");
                    var ok = await RunGp("management.CopyFeatures", await LayerByName(EtodLayer), shp);
                    if (!ok) { Finish("Could not copy the eTOD layer."); return; }
                    etodArg = shp;
                }
                if (etodArg != null)
                {
                    if (!string.IsNullOrWhiteSpace(HeightField)) etodArg += "|" + HeightField.Trim() + (HeightFeet ? "|ft" : "");
                    args.AddRange(new[] { "--etod", etodArg });
                }
                if (!string.IsNullOrWhiteSpace(RunwaysCsv)) args.AddRange(new[] { "--runways", RunwaysCsv });
                else if (!string.IsNullOrWhiteSpace(Airports)) args.AddRange(new[] { "--airports", Airports.Replace(" ", "") });

                // ground elevation: a raster inside a geodatabase is copied to GeoTIFF first
                var dtm = DtmPath?.Trim() ?? "";
                if (dtm.Length > 0)
                {
                    if (dtm.IndexOf(".gdb", StringComparison.OrdinalIgnoreCase) >= 0 || dtm.IndexOf(".sde", StringComparison.OrdinalIgnoreCase) >= 0)
                    {
                        var tif = Path.Combine(work, "ground.tif");
                        AppendLog("Copying the ground elevation raster to GeoTIFF...");
                        if (!await RunGp("management.CopyRaster", dtm, tif)) { Finish("Could not copy the ground elevation raster."); return; }
                        dtm = tif;
                    }
                    args.AddRange(new[] { "--dtm", dtm });
                }
                var img = ImagePath?.Trim() ?? "";
                if (img.Length > 0)
                {
                    if (img.IndexOf(".gdb", StringComparison.OrdinalIgnoreCase) >= 0)
                    {
                        var tif = Path.Combine(work, "image.tif");
                        AppendLog("Copying the image to GeoTIFF...");
                        if (!await RunGp("management.CopyRaster", img, tif, mapExt)) { Finish("Could not copy the image."); return; }
                        img = tif;
                    }
                    args.AddRange(new[] { "--image", img });
                }
                if (!string.IsNullOrWhiteSpace(DataFolder)) args.AddRange(new[] { "--data-dir", DataFolder });

                // area: the current map extent, or (blank) 45 km around the runways
                if (mapExt != null)
                {
                    var env = await QueuedTask.Run(() => GeometryEngine.Instance.Project(mapExt, SpatialReferences.WGS84) as Envelope);
                    if (env != null)
                    {
                        var csv = Path.Combine(work, "area.csv");
                        File.WriteAllText(csv, string.Format(CultureInfo.InvariantCulture, "name,lat,lon\na,{0},{1}\nb,{2},{3}\n", env.YMin, env.XMin, env.YMax, env.XMax));
                        args.AddRange(new[] { "--area", csv });
                    }
                }
                Status = "Running...";
                var code = await RunEngine(args);
                if (code != 0)
                {
                    var why = string.IsNullOrEmpty(_lastError) ? $"The engine stopped with an error (code {code}) - see the log." : _lastError;
                    Finish(why);
                    RunOnUi(() => MessageBox.Show(why, "eTOD Gap Finder"));
                    return;
                }
                Status = "Adding the results to the map...";
                await AddResults();
                Finish("Done - results added to the map.");
            }
            catch (Exception ex)
            {
                Finish("Error: " + ex.Message);
            }
        }

        private void Finish(string msg)
        {
            AppendLog(msg);
            RunOnUi(() => { Status = msg; IsRunning = false; });
        }

        private Task<int> RunEngine(List<string> args)
        {
            var tcs = new TaskCompletionSource<int>();
            var psi = new ProcessStartInfo(EnginePath)
            {
                UseShellExecute = false, CreateNoWindow = true, RedirectStandardOutput = true, RedirectStandardError = true,
                StandardOutputEncoding = Encoding.UTF8, StandardErrorEncoding = Encoding.UTF8,
                WorkingDirectory = Path.GetDirectoryName(EnginePath)
            };
            foreach (var a in args) psi.ArgumentList.Add(a);
            psi.Environment["PYTHONIOENCODING"] = "utf-8";
            AppendLog("> ShadowHeightBatch.exe " + string.Join(" ", args.Select(a => a.Contains(' ') ? "\"" + a + "\"" : a)));
            _proc = new Process { StartInfo = psi, EnableRaisingEvents = true };
            _proc.OutputDataReceived += (s, e) => OnLine(e.Data);
            _proc.ErrorDataReceived += (s, e) => OnLine(e.Data);
            _proc.Exited += (s, e) => { try { _proc.WaitForExit(); tcs.TrySetResult(_proc.ExitCode); } catch { tcs.TrySetResult(-1); } };
            _proc.Start();
            _proc.BeginOutputReadLine(); _proc.BeginErrorReadLine();
            return tcs.Task;
        }

        private void OnLine(string line)
        {
            if (line == null) return;
            if (line.StartsWith("PROGRESS "))
            {
                if (int.TryParse(line.Substring(9).Trim(), out var p)) RunOnUi(() => Progress = Math.Max(0, Math.Min(100, p)));
                return;
            }
            if (line.StartsWith("STEP ")) RunOnUi(() => Status = line.Substring(5));
            if (line.StartsWith("ERROR: ")) _lastError = line.Substring(7);
            else if (line.Contains("Error: ") && string.IsNullOrEmpty(_lastError)) _lastError = line.Trim();
            AppendLog(line);
        }

        private void Stop()
        {
            try { if (_proc != null && !_proc.HasExited) _proc.Kill(true); } catch { }
            Finish("Stopped.");
        }

        private async Task AddResults()
        {
            var map = MapView.Active?.Map;
            if (map == null) return;
            await QueuedTask.Run(() =>
            {
                Add(map, "etod_collection_areas.shp", "eTOD collection areas", SymbolFactory.Instance.ConstructPolygonSymbol(
                    ColorFactory.Instance.CreateRGBColor(0, 0, 0, 0), SimpleFillStyle.Null,
                    SymbolFactory.Instance.ConstructStroke(ColorFactory.Instance.CreateRGBColor(0, 112, 255), 1.5, SimpleLineStyle.Dash)));
                Add(map, "etod_height_qc.shp", "eTOD height QC", SymbolFactory.Instance.ConstructPointSymbol(
                    ColorFactory.Instance.CreateRGBColor(255, 170, 0), 7, SimpleMarkerStyle.Circle));
                Add(map, "etod_missing_buildings_polygons.shp", "Missing from eTOD (buildings)", SymbolFactory.Instance.ConstructPolygonSymbol(
                    ColorFactory.Instance.CreateRGBColor(255, 0, 0, 45), SimpleFillStyle.Solid,
                    SymbolFactory.Instance.ConstructStroke(ColorFactory.Instance.CreateRGBColor(255, 0, 0), 2, SimpleLineStyle.Solid)));
                Add(map, "etod_missing_buildings_points.shp", "Missing from eTOD (points)", SymbolFactory.Instance.ConstructPointSymbol(
                    ColorFactory.Instance.CreateRGBColor(255, 0, 0), 9, SimpleMarkerStyle.Triangle));
            });
        }

        private void Add(Map map, string file, string name, CIMSymbol sym)
        {
            var p = Path.Combine(OutFolder, file);
            if (!File.Exists(p)) return;
            if (LayerFactory.Instance.CreateLayer(new Uri(p), map, 0, name) is FeatureLayer fl)
                fl.SetRenderer(new CIMSimpleRenderer { Symbol = sym.MakeSymbolReference() });
        }

        /// <summary>Runs a copy tool; with an extent only that part is copied (a mosaic dataset can be a whole country).</summary>
        private async Task<bool> RunGp(string tool, object input, string output, Envelope extent = null)
        {
            var vals = Geoprocessing.MakeValueArray(input, output);
            var env = extent != null ? Geoprocessing.MakeEnvironmentArray(extent: extent, overwriteoutput: true)
                                     : Geoprocessing.MakeEnvironmentArray(overwriteoutput: true);
            var r = await Geoprocessing.ExecuteToolAsync(tool, vals, env, null, null, GPExecuteToolFlags.None);
            if (r.IsFailed)
                foreach (var m in r.Messages) AppendLog("  " + m.Text);
            return !r.IsFailed;
        }

        private static async Task<Layer> LayerByName(string name)
        {
            var map = MapView.Active?.Map;
            return map == null ? null : await QueuedTask.Run(() => map.GetLayersAsFlattenedList().FirstOrDefault(l => l.Name == name));
        }

        private static void DeleteShapefile(string shp)
        {
            foreach (var ext in new[] { ".shp", ".shx", ".dbf", ".prj", ".cpg", ".sbn", ".sbx", ".shp.xml" })
            {
                var f = Path.ChangeExtension(shp, null) + ext;
                try { if (File.Exists(f)) File.Delete(f); } catch { }
            }
        }

        // ------------------------------------------------------------------ helpers
        private readonly StringBuilder _sb = new StringBuilder();

        private void AppendLog(string s)
        {
            RunOnUi(() =>
            {
                _sb.AppendLine(s);
                if (_sb.Length > 400000) _sb.Remove(0, _sb.Length - 300000);
                LogText = _sb.ToString();
            });
        }

        private static void RunOnUi(Action a)
        {
            var d = System.Windows.Application.Current?.Dispatcher;
            if (d == null || d.CheckAccess()) a(); else d.BeginInvoke(a);
        }

        private static string PickFile(string filter)
        {
            var dlg = new Microsoft.Win32.OpenFileDialog { Filter = filter };
            return dlg.ShowDialog() == true ? dlg.FileName : null;
        }

        private static string PickFolder(string title)
        {
            var dlg = new OpenItemDialog { Title = title, Filter = ItemFilters.Folders, MultiSelect = false };
            return dlg.ShowDialog() == true ? dlg.Items.FirstOrDefault()?.Path : null;
        }

        private static string SettingsFile => Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.ApplicationData), "EtodGapFinder", "settings.json");

        private void SaveSettings()
        {
            try
            {
                Directory.CreateDirectory(Path.GetDirectoryName(SettingsFile));
                var d = new Dictionary<string, string>
                {
                    ["airports"] = Airports, ["hfield"] = HeightField, ["hfeet"] = HeightFeet ? "1" : "", ["runways"] = RunwaysCsv, ["aixm"] = AixmPath, ["image"] = ImagePath, ["dtm"] = DtmPath,
                    ["out"] = OutFolder, ["data"] = DataFolder, ["engine"] = EnginePath
                };
                File.WriteAllText(SettingsFile, JsonSerializer.Serialize(d));
            }
            catch { }
        }

        private void LoadSettings()
        {
            try
            {
                if (!File.Exists(SettingsFile)) return;
                var d = JsonSerializer.Deserialize<Dictionary<string, string>>(File.ReadAllText(SettingsFile));
                string g(string k) => d != null && d.TryGetValue(k, out var v) ? v ?? "" : "";
                _airports = g("airports"); _heightField = g("hfield"); _heightFeet = g("hfeet") == "1"; _runwaysCsv = g("runways"); _aixmPath = g("aixm"); _imagePath = g("image"); _dtmPath = g("dtm");
                _outFolder = g("out"); _dataFolder = g("data"); _enginePath = g("engine");
            }
            catch { }
        }
    }
}
