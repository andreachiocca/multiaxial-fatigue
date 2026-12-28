@echo off
rem Runs the notched-specimen jobs with ANSYS MAPDL in batch mode.
rem Usage: run_all.bat            (every job)
rem        run_all.bat JOB1 JOB2  (only those, e.g. GJS_C_SHARP_AX_L1)
setlocal enabledelayedexpansion
if not defined ANSYS_EXE set "ANSYS_EXE=C:\Program Files\ANSYS Inc\v252\ansys\bin\winx64\ANSYS252.exe"
rem accept ANSYS_EXE with or without quotes
set "EXE=%ANSYS_EXE:"=%"
if not defined NPROC set NPROC=4
set "ROOT=%~dp0"
if not exist "%ROOT%results" mkdir "%ROOT%results"
set JOBS=FAB051_V05_L1 FAB051_V05_L2 FAB052_V20_L1 FAB052_V20_L2 FAB055_V03_L1 FAB055_V03_L2 FAB055_V0375_L1 FAB055_V0375_L2 FAB056_V12_L1 FAB056_V12_L2 FAB050_H20_L1 FAB050_H20_L2 EN3B08_R020_L1 EN3B08_R020_L2 EN3B08_R125_L1 EN3B08_R125_L2 EN3B08_R400_L1 EN3B08_R400_L2 GJS_C_SHARP_AX_L1 GJS_C_SHARP_AX_L2 GJS_D_SHARP_TOR_L1 GJS_D_SHARP_TOR_L2 GJS_E_SHARP_COMB_L1 GJS_E_SHARP_COMB_L2 GJS_F_BLUNT_AX_L1 GJS_F_BLUNT_AX_L2 GJS_G_BLUNT_TOR_L1 GJS_G_BLUNT_TOR_L2 GJS_I_90_AX_L1 GJS_I_90_AX_L2 BRAUN_U_L1 BRAUN_U_L2 BRAUN_V_L1 BRAUN_V_L2 EN3B07_V_L1 EN3B07_V_L2 EN3B07_U_L1 EN3B07_U_L2 EN3B07_H80_L1 EN3B07_H80_L2 EN3B07_H35_L1 EN3B07_H35_L2 EN8_R150_L1 EN8_R150_L2 EN8_R300_L1 EN8_R300_L2 EN8_R600_L1 EN8_R600_L2 AM316L_R007_L1 AM316L_R007_L2 AM316L_R200_L1 AM316L_R200_L2 AM316L_R500_L1 AM316L_R500_L2 EN3B08_R020_AXI_L1 EN3B08_R020_AXI_L2 EN3B08_R125_AXI_L1 EN3B08_R125_AXI_L2 EN3B08_R400_AXI_L1 EN3B08_R400_AXI_L2 GJS_C_SHARP_AX_AXI_L1 GJS_C_SHARP_AX_AXI_L2 GJS_D_SHARP_TOR_AXI_L1 GJS_D_SHARP_TOR_AXI_L2 GJS_E_SHARP_COMB_AXI_L1 GJS_E_SHARP_COMB_AXI_L2 GJS_F_BLUNT_AX_AXI_L1 GJS_F_BLUNT_AX_AXI_L2 GJS_G_BLUNT_TOR_AXI_L1 GJS_G_BLUNT_TOR_AXI_L2 GJS_I_90_AX_AXI_L1 GJS_I_90_AX_AXI_L2 EN8_R150_AXI_L1 EN8_R150_AXI_L2 EN8_R300_AXI_L1 EN8_R300_AXI_L2 EN8_R600_AXI_L1 EN8_R600_AXI_L2 AM316L_R007_AXI_L1 AM316L_R007_AXI_L2 AM316L_R200_AXI_L1 AM316L_R200_AXI_L2 AM316L_R500_AXI_L1 AM316L_R500_AXI_L2
if not "%~1"=="" set JOBS=%*
set FAILED=
for %%J in (%JOBS%) do (
  set "JOBDIR=%ROOT%results\%%J"
  if not exist "!JOBDIR!" mkdir "!JOBDIR!"
  copy /Y "%ROOT%macros\*.mac" "!JOBDIR!" >nul
  copy /Y "%ROOT%cases\%%J.mac" "!JOBDIR!" >nul
  echo === %%J
  pushd "!JOBDIR!"
  if exist "%%J.lock" del "%%J.lock"
  rem -smp: shared-memory solver (the default distributed solver needs MPI)
  "!EXE!" -b -smp -np %NPROC% -j %%J -i %%J.mac -o %%J.out
  set RC=!errorlevel!
  popd
  rem keep only the files needed by multifat (set KEEP_ALL=1 to keep everything)
  if not defined KEEP_ALL call "%ROOT%clean_results.bat" "!JOBDIR!" %%J
  if not "!RC!"=="0" (
    echo     MAPDL exit code !RC! for %%J
    set FAILED=!FAILED! %%J
  )
  if not exist "!JOBDIR!\fe_result.txt" (
    echo     fe_result.txt missing for %%J
    set FAILED=!FAILED! %%J
  )
)
echo.
if defined FAILED (echo Jobs to check:!FAILED!) else (echo All jobs finished.)
echo Send back the folder results (fe_result.txt, path_result.txt, kt_result.txt, *.out).
endlocal
