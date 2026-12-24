@echo off
setlocal
cd /d "%~dp0"
if not defined OGS2GO_WSL_DISTRO set "OGS2GO_WSL_DISTRO=OGs2GO-Ubuntu"
wsl.exe -d %OGS2GO_WSL_DISTRO% --exec /bin/bash scripts/run_in_ogs2go.sh %*
