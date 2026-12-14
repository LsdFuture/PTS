@echo off
for %%I in ("%~dp0..") do set "PTS_ROOT=%%~fI"
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not defined VS_ROOT if exist "%VSWHERE%" (
    for /f "usebackq tokens=*" %%I in (`"%VSWHERE%" -latest -products * -version 17 -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VS_ROOT=%%I"
)
if not exist "%VS_ROOT%\VC\Auxiliary\Build\vcvars64.bat" (
    echo ERROR: Install Visual Studio 2022 C++ x64 tools or set VS_ROOT.
    exit /b 1
)
call "%VS_ROOT%\VC\Auxiliary\Build\vcvars64.bat"
if errorlevel 1 exit /b 1
set "PATH=%VS_ROOT%\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin;%VS_ROOT%\Common7\IDE\CommonExtensions\Microsoft\CMake\Ninja;%PATH%"
cd /d "%PTS_ROOT%"
if exist "%PTS_ROOT%\.venv\Scripts\activate.bat" call "%PTS_ROOT%\.venv\Scripts\activate.bat"
if not defined CONAN_HOME set "CONAN_HOME=%PTS_ROOT%\.conan2"
exit /b 0
