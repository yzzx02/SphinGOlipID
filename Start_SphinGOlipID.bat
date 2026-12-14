@echo off
setlocal EnableExtensions DisableDelayedExpansion
pushd "%~dp0" || exit /b 1
title SphinGOlipID
set "PY="
set "PYARGS="
set "APP_HOME=%LOCALAPPDATA%\SphinGOlipID"
set "RUNTIME=%APP_HOME%\python-3.13.18"
echo SphinGOlipID - Checking the desktop environment...
if exist ".venv\Scripts\python.exe" call :probe "%CD%\.venv\Scripts\python.exe"
if not defined PY if defined VIRTUAL_ENV call :probe "%VIRTUAL_ENV%\Scripts\python.exe"
if not defined PY if defined CONDA_PREFIX call :probe "%CONDA_PREFIX%\python.exe"
if not defined PY for /f "delims=" %%F in ('where.exe python.exe 2^>nul ^| findstr.exe /i /v /c:"\WindowsApps"') do if not defined PY call :probe "%%F"
if not defined PY for /f "delims=" %%F in ('where.exe py.exe 2^>nul') do if not defined PY call :probe "%%F" -3
if not defined PY call :probe "%RUNTIME%\python.exe"
if defined PY goto launch
echo No compatible Python with Tk was found. Downloading a private 64-bit Python runtime...
powershell.exe -NoLogo -NoProfile -NonInteractive -Command ^
 "$ErrorActionPreference='Stop'; $ProgressPreference='SilentlyContinue';" ^
 "$url='https://github.com/astral-sh/python-build-standalone/releases/download/20261211/cpython-3.13.18%%2B20261211-x86_64-pc-windows-msvc-install_only.tar.gz';" ^
 "$dest=Join-Path $env:APP_HOME ([Guid]::NewGuid().ToString()); [void][IO.Directory]::CreateDirectory($dest); $file=Join-Path $dest 'python.tar.gz';" ^
 "[Net.ServicePointManager]::SecurityProtocol=[Net.SecurityProtocolType]::Tls12; Invoke-WebRequest -UseBasicParsing -Uri $url -OutFile $file -TimeoutSec 240;" ^
 "$sha=[Security.Cryptography.SHA256]::Create(); $sum=[BitConverter]::ToString($sha.ComputeHash([IO.File]::ReadAllBytes($file))).Replace('-','');" ^
 "if ($sum -ne 'b2beeb6595d743546592a04c476f80b0f840073c04f281993b07499f7c80fa9e') {throw 'Python download checksum failed'};" ^
 "tar.exe -xzf $file -C $dest; if ($LASTEXITCODE) {throw 'Python extraction failed'};" ^
 "[IO.Directory]::Move((Join-Path $dest 'python'),$env:RUNTIME); Remove-Item -LiteralPath $file; [IO.Directory]::Delete($dest)"
if errorlevel 1 goto failed
call :probe "%RUNTIME%\python.exe"
if not defined PY goto failed

:launch
"%PY%" %PYARGS% -E -u "scripts\start_desktop.py" %*
if errorlevel 1 goto failed
popd
exit /b 0

:probe
if not exist "%~1" exit /b 0
"%~1" %2 -E -c "import sys,tkinter; sys.exit(0 if sys.version_info >= (3,10) and sys.maxsize > 2**32 else 1)" >nul 2>&1
if errorlevel 1 exit /b 0
set "PY=%~1"
set "PYARGS=%2"
exit /b 0

:failed
echo.
echo Could not finish startup. Check the messages above and docs\GUI_GUIDE.md.
if /i not "%~1"=="--check" pause
popd
exit /b 1
