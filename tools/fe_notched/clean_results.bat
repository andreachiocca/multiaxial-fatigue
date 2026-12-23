@echo off
rem Deletes the files multifat does not need from the job folders (.rst, .db, .esav,
rem .full, .emat, copies of the macros, ...). Kept: fe_result.txt elem_result.txt path_result.txt kt_result.txt,
rem <job>.out, <job>.err and the case macro <job>.mac.
rem Usage: clean_results.bat               (every folder in results)
rem        clean_results.bat FOLDER JOB    (one job folder; called by run_all.bat)
setlocal
if not "%~2"=="" (
  call :clean "%~1" "%~2"
  goto :eof
)
for /D %%D in ("%~dp0results\*") do call :clean "%%~fD" "%%~nxD"
goto :eof

:clean
pushd "%~1" || goto :eof
for %%F in (*) do (
  set KEEP=
  for %%K in (fe_result.txt elem_result.txt path_result.txt kt_result.txt %~2.out %~2.err %~2.mac) do if /I "%%F"=="%%K" set KEEP=1
  if not defined KEEP del /Q "%%F"
)
popd
goto :eof
