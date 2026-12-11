@if not defined PM_ECHO echo off
rem Intel oneAPI + Visual Studio environment for ifx, icx, link and Ninja.
rem Order: ONEAPI_ROOT; setvars.bat, oneapi-vars.bat or env\vars.bat above ifx on PATH; the
rem default install folder;
rem vcvars64.bat via vswhere.  Any drive or mounted VHD: the walk is by path text and stops at
rem the drive root.  "oneapi.bat check" reports OK or what is missing.
rem Other batch files are called outside ( ) blocks: PATH holds "(x86)".
set "PM_SV="
set "PM_IFXD="
if defined ONEAPI_ROOT call :try "%ONEAPI_ROOT%\setvars.bat"
for /f "delims=" %%i in ('where ifx 2^>nul') do if not defined PM_IFXD set "PM_IFXD=%%~dpi."
if not defined PM_SV if defined PM_IFXD call :walk "%PM_IFXD%"
call :try "%ProgramFiles(x86)%\Intel\oneAPI\setvars.bat"
call :try "%ProgramFiles%\Intel\oneAPI\setvars.bat"
where link >nul 2>&1 || call :vs
if not defined PM_SV goto nosv
if /i "%PM_SV:~-11%"=="setvars.bat" goto setvars
call "%PM_SV%" intel64 >nul
goto check
:setvars
call "%PM_SV%" intel64 --force >nul
goto check
:nosv
if not defined PM_IFXD echo oneapi.bat: Intel oneAPI not found (no ONEAPI_ROOT, no ifx on PATH, not in Program Files) 1>&2
if defined PM_IFXD echo oneapi.bat: no setvars.bat, oneapi-vars.bat or env\vars.bat above ifx; set ONEAPI_ROOT 1>&2
:check
set "PM_MISS="
for %%t in (ifx icx link ninja) do where %%t >nul 2>&1 || call set "PM_MISS=%%PM_MISS%% %%t"
if not defined PM_MISS goto ok
echo oneapi.bat: missing:%PM_MISS% 1>&2
if not "%PM_MISS: ifx=%%PM_MISS: icx=%"=="%PM_MISS%%PM_MISS%" echo oneapi.bat: ifx, icx: install Intel oneAPI HPC Toolkit (Fortran and C++ compilers) 1>&2
if not "%PM_MISS: link=%"=="%PM_MISS%" echo oneapi.bat: link: winget install Microsoft.VisualStudio.2022.BuildTools --override "--add Microsoft.VisualStudio.Workload.VCTools --includeRecommended --passive" 1>&2
if not "%PM_MISS: ninja=%"=="%PM_MISS%" echo oneapi.bat: ninja: winget install Ninja-build.Ninja 1>&2
exit /b 1
:ok
if /i "%~1"=="check" echo oneapi.bat: OK, ifx icx link ninja found
exit /b 0

:try
if not defined PM_SV if exist "%~f1" set "PM_SV=%~f1"
exit /b 0

:walk
set "PM_D=%~f1"
for /l %%n in (1,1,8) do call :dir
exit /b 0

:dir
call :try "%PM_D%\setvars.bat"
call :try "%PM_D%\oneapi-vars.bat"
call :try "%PM_D%\env\vars.bat"
for %%p in ("%PM_D%\..") do set "PM_D=%%~fp"
exit /b 0

:vs
set "PM_VS="
set "PM_VSW=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%PM_VSW%" for /f "delims=" %%w in ('where vswhere 2^>nul') do set "PM_VSW=%%w"
if not exist "%PM_VSW%" exit /b 0
for /f "usebackq delims=" %%v in (`"%PM_VSW%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "PM_VS=%%v"
if not defined PM_VS exit /b 0
if not exist "%PM_VS%\VC\Auxiliary\Build\vcvars64.bat" exit /b 0
call "%PM_VS%\VC\Auxiliary\Build\vcvars64.bat" >nul
exit /b 0
