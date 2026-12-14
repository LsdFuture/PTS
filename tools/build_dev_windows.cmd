@echo off
setlocal

call "%~dp0activate_dev_env.cmd"
if errorlevel 1 exit /b %errorlevel%

if "%~1"=="" (
    echo Building all targets with the dev-windows-msvc preset...
    cmake --build --preset dev-windows-msvc
) else (
    echo Building selected targets with the dev-windows-msvc preset: %*
    cmake --build --preset dev-windows-msvc --target %*
)

exit /b %errorlevel%
