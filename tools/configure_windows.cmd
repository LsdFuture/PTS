@echo off
setlocal
call "%~dp0activate_dev_env.cmd"
if errorlevel 1 exit /b 1
if not exist "%CONAN_HOME%\profiles\default" (
    conan profile detect
    if errorlevel 1 exit /b 1
)
conan install . --lockfile=conan.lock --output-folder=build\dev-windows-msvc --build=missing -s build_type=RelWithDebInfo -s compiler.cppstd=20 %*
if errorlevel 1 exit /b 1
cmake --preset dev-windows-msvc
exit /b %errorlevel%
