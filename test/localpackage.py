# Lets the tests run against an ilwis package that is not installed, e.g. the one the build puts
# in output/<compiler>/release/ilwispy. Set ILWIS_PACKAGE_DIR to the folder that contains "ilwis":
#   set ILWIS_PACKAGE_DIR=D:\projects\io_qt_wrapper\output\msvcx64_\release\ilwispy
# Import this module before "import ilwis" (basetest does).
import glob
import os
import sys

_dir = os.environ.get('ILWIS_PACKAGE_DIR')
if _dir:
    sys.path.insert(0, _dir)
    # Python 3.8+ on Windows no longer uses PATH to find the dependencies of dlls that ILWIS
    # loads from its plugin folders (e.g. geos_c.dll -> geos.dll in extensions/gdalconnector).
    # TODO: this belongs in the package itself (pythonapi/paths.py); then this can go.
    if hasattr(os, 'add_dll_directory'):
        for plugin in glob.glob(os.path.join(_dir, 'ilwis', 'extensions', '*')):
            if os.path.isdir(plugin):
                os.add_dll_directory(os.path.abspath(plugin))

# ILWIS_API_COVERAGE=<file>: record which API functions and operations the tests call
if os.environ.get('ILWIS_API_COVERAGE'):
    import apicoverage
    apicoverage.start(os.environ['ILWIS_API_COVERAGE'])
