include(../common.pri)
include(../3rdparty/pcre2/pcre2.pri)
# double-conversion 3.1.5 as bundled with Qt 5.15; Qt uses it for its double <-> text conversions.
include(../3rdparty/double-conversion/double-conversion.pri)
# SQLite 3.43.2 as bundled with Qt 5.15; QSqlDatabase uses it directly (built in 3rdparty/sqlite).
include(../3rdparty/sqlite/sqlite.pri)
include(sources.pri)

TEMPLATE = lib
TARGET = qtwrapper
qtwrapper_dll {
    # A shared library exporting KERNELSHARED_EXPORT, as the wrapper is in IlwisObjects' core.
    CONFIG += shared
    DEFINES += CORE_LIBRARY
    LIBS += -L$$OUT_PWD/../3rdparty/pcre2 -lqtwrapper_pcre2 -L$$OUT_PWD/../3rdparty/sqlite -lqtwrapper_sqlite
    win32: LIBS += -lshell32 -lole32
    unix: LIBS += -lpthread -ldl
    # copied next to the test program, which loads it from there
    win32: DLLDESTDIR = $$OUT_PWD/../tests
} else {
    CONFIG += staticlib
}
