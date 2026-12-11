@echo off
rem oneAPI environment for the VS Code kit: setvars.bat from ONEAPI_ROOT, from ifx on PATH,
rem or from the default install folder.
set "PM_SV="
if defined ONEAPI_ROOT call :try "%ONEAPI_ROOT%\setvars.bat"
for /f "delims=" %%i in ('where ifx 2^>nul') do (
  call :try "%%~dpi..\..\setvars.bat"
  call :try "%%~dpi..\..\..\setvars.bat"
  call :try "%%~dpi..\oneapi-vars.bat"
)
call :try "%ProgramFiles(x86)%\Intel\oneAPI\setvars.bat"
call :try "%ProgramFiles%\Intel\oneAPI\setvars.bat"
if not defined PM_SV (
  echo oneapi.bat: setvars.bat not found; set ONEAPI_ROOT to the oneAPI folder
  exit /b 1
)
call "%PM_SV%" intel64 --force
exit /b %errorlevel%
:try
if not defined PM_SV if exist "%~f1" set "PM_SV=%~f1"
exit /b 0
