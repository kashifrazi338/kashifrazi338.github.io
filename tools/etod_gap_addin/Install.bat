@echo off
setlocal
rem eTOD Gap Finder - installs the engine for this user and opens the ArcGIS Pro add-in installer.
set "SRC=%~dp0"
set "DEST=%LOCALAPPDATA%\Programs\ShadowHeightBatch"
echo Installing the engine to %DEST% ...
if not exist "%DEST%" mkdir "%DEST%"
robocopy "%SRC%ShadowHeightBatch" "%DEST%" /E /NFL /NDL /NJH /NJS /NP >nul
if errorlevel 8 (
  echo Copy failed. Close ShadowHeightBatch if it is running and try again.
  pause
  exit /b 1
)
echo Engine installed.
echo.
echo Installing the ArcGIS Pro add-in (close ArcGIS Pro first)...
start "" "%SRC%EtodGapFinder.esriAddinX"
echo.
echo When the Esri installer says "installed", start ArcGIS Pro: tab "eTOD Gaps" ^> "eTOD Gap Finder".
pause
