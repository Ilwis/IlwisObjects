# Used by pythonapi.pro (win32): prints "<include dir>|<libs dir>|<minor version>" of the Python
# installation that runs this script, so the extension is built against that Python.
import sys
import sysconfig

print(sysconfig.get_paths()['include'], sys.base_prefix + '/libs', sys.version_info[1], sep='|')
