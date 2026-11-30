# The bundled miniz 3.0.2 (https://github.com/richgel999/miniz, MIT, see LICENSE): deflate /
# inflate and ZIP archive reading and writing, without Qt. Not used by the wrapper itself; it is
# built into IlwisObjects' core for Ilwis::ZipArchive, which replaces QuaZip.
#
# MINIZ_NO_ZLIB_COMPATIBLE_NAMES: miniz would otherwise also define zlib's names (deflate,
# z_stream, ...), which clash with the zlib headers on IlwisObjects' include path.
DEFINES += MINIZ_NO_ZLIB_COMPATIBLE_NAMES
INCLUDEPATH += $$PWD/src
SOURCES += $$PWD/src/miniz.c
HEADERS += $$PWD/src/miniz.h
