@echo off
setlocal
call "%~dp0activate_dev_env.cmd"
if errorlevel 1 exit /b 1
ctest --preset dev-windows-msvc --output-on-failure
exit /b %errorlevel%
