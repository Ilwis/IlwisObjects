@echo off
rem Windows counterpart of create_whl.sh, called by pythonapi.pro after a release link:
rem   create_whl_win.bat <python.exe> <python version, e.g. 3.6> <ilwis package folder> <wheel folder> <version.cpp>
rem Makes a wheel of the "ilwis" package folder (see pythonapi.pro) with setup.py.
setlocal
set PYTHONEXE=%~1
set PYVERSION=%~2
set PACKAGEDIR=%~3
set WHEELDIR=%~4
set VERSIONCPP=%~5

rem The wheel gets the tag of the python that builds it, so that must be the version
rem _ilwisobjects.pyd was linked against.
"%PYTHONEXE%" -c "import sys; v='%PYVERSION%'.split('.'); sys.exit(sys.version_info[:2] != (int(v[0]), int(v[1])))"
if errorlevel 1 (
    echo create_whl_win.bat: "%PYTHONEXE%" is not python %PYVERSION%; set PYTHONEXE when running qmake 1>&2
    exit /b 1
)
"%PYTHONEXE%" -c "import setuptools, wheel" 2>nul
if errorlevel 1 (
    echo create_whl_win.bat: "%PYTHONEXE%" needs setuptools and wheel: "%PYTHONEXE%" -m pip install setuptools wheel 1>&2
    exit /b 1
)

rem Empty the wheel folder rather than removing it: removing fails while a console or Explorer
rem window has it open.
if not exist "%WHEELDIR%" mkdir "%WHEELDIR%" || exit /b 1
for /d %%d in ("%WHEELDIR%\*") do rd /s /q "%%d"
del /q "%WHEELDIR%\*" 2>nul
copy /y "%~dp0setup.py" "%WHEELDIR%" >nul || exit /b 1
rem setup.py reads README.md (the package's long description)
copy /y "%~dp0README.md" "%WHEELDIR%" >nul || exit /b 1
rem setup.py reads the version number from version.cpp in the current folder on Windows
copy /y "%VERSIONCPP%" "%WHEELDIR%\version.cpp" >nul || exit /b 1
xcopy /s /q /y /i "%PACKAGEDIR%" "%WHEELDIR%\ilwis" >nul || exit /b 1

pushd "%WHEELDIR%"
"%PYTHONEXE%" setup.py bdist_wheel
set RESULT=%ERRORLEVEL%
if %RESULT%==0 move /y dist\*.whl . >nul
rd /s /q build ilwis ilwis.egg-info dist 2>nul
del /q setup.py README.md version.cpp
popd
exit /b %RESULT%
