# Builds the wrapper (with its bundled PCRE2, double-conversion and SQLite) into the project that
# includes this file, e.g. IlwisObjects' core.pro. That project must not use Qt itself
# ("CONFIG -= qt") and needs C++17 or later.
#
# HAVE_CONFIG_H (for PCRE2) and the pcre2/src include path (with PCRE2's config.h) then apply to
# the whole project.

include($$PWD/3rdparty/pcre2/pcre2.pri)
include($$PWD/3rdparty/pcre2/pcre2_sources.pri)
include($$PWD/3rdparty/double-conversion/double-conversion.pri)
include($$PWD/3rdparty/sqlite/sqlite.pri)
include($$PWD/3rdparty/sqlite/sqlite_sources.pri)
# miniz: not used by the wrapper, built in for IlwisObjects' Ilwis::ZipArchive (core/util).
include($$PWD/3rdparty/miniz/miniz.pri)
include($$PWD/src/sources.pri)

DEFINES += HAVE_CONFIG_H
# As Qt's qmake does for projects that use Qt: no QT_DEBUG (see qglobal.h) in release builds.
CONFIG(release, debug|release): DEFINES += QT_NO_DEBUG
win32:contains(QT_ARCH, "arm64"): DEFINES += PCRE2_DISABLE_JIT
