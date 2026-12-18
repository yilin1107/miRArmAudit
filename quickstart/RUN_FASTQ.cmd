@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0"
if errorlevel 1 goto nofolder
set "PYTHONUTF8=1"
set "PYTHONNOUSERSITE=1"
set "PYTHONPATH="
set "TOOL=..\armcheck\mirarmaudit.py"
echo miRArmAudit 0.5.0 - single-end small RNA FASTQ
if not exist "%TOOL%" goto nosource
if not exist "fastq\" mkdir "fastq"
if not exist "fastq\" goto badfolder
if not exist "samples.tsv" goto nosheet
set "PY=py -3"
%PY% -B -c "import sys;sys.exit(sys.version_info[:2] < (3,11))" >nul 2>&1
if not errorlevel 1 goto pythonok
set "PY=python"
%PY% -B -c "import sys;sys.exit(sys.version_info[:2] < (3,11))" >nul 2>&1
if errorlevel 1 goto nopython

:pythonok
set "REF="
if exist "refs\" set "REF=--refs refs"
if not exist "panel.tsv" goto refok
if defined REF goto both
set "REF=--panel panel.tsv"

:refok
if defined REF echo Offline inputs: %REF%
if not defined REF echo Downloading pinned human miRBase references. All sample processing stays local.
set "STAMP="
for /f "delims=" %%T in ('%PY% -B -c "from datetime import datetime;print(datetime.now().isoformat('T','seconds').replace('T','').replace('-','').replace(':',''))"') do set "STAMP=%%T"
if not defined STAMP goto nopython
set "OUT=results_%STAMP%"
:choose
if not exist "%OUT%" goto launch
set "OUT=results_%STAMP%_%RANDOM%"
goto choose

:launch
mkdir "%OUT%"
if errorlevel 1 goto badfolder
echo Output: %OUT%
%PY% -B "%TOOL%" run --input fastq --samples samples.tsv --species human --adapter auto %REF% --out "%OUT%"
if errorlevel 1 goto failed
if not exist "%OUT%\run.json" goto failed
if not exist "%OUT%\report.html" goto failed
echo.
echo Completed. Open %OUT%\report.html and check qc.tsv before interpreting results.
echo Keep outputs private. Counts and identifiers are included.
popd
if not defined MIRARMAUDIT_BATCH pause
exit /b 0

:nosheet
echo Copy samples_template.tsv to samples.tsv and add one row per library.
echo Place the corresponding single-end reads in fastq. See README_zh.md.
goto bad
:both
echo Found panel.tsv and refs. Keep only one offline reference option.
goto bad
:badfolder
echo Cannot create a folder. Extract the package into a writable folder and try again.
goto bad
:nopython
echo Install Python 3.11 or newer with the Python launcher or PATH enabled.
goto bad
:nosource
echo Cannot find ..\armcheck\mirarmaudit.py. Extract the complete package first.
goto bad
:failed
echo.
echo Analysis failed. Read the error above. Do not interpret partial output in %OUT%.
:bad
popd
if not defined MIRARMAUDIT_BATCH pause
exit /b 1

:nofolder
echo Cannot open the quickstart directory.
if not defined MIRARMAUDIT_BATCH pause
exit /b 1
