# Settings for building and using the bundled SQLite 3.43.2 (copied from Qt 5.15.16's
# qtbase/src/3rdparty/sqlite), with the compile options Qt's SQLite driver uses.
DEFINES += SQLITE_ENABLE_COLUMN_METADATA SQLITE_OMIT_COMPLETE SQLITE_ENABLE_FTS3 \
    SQLITE_ENABLE_FTS3_PARENTHESIS SQLITE_ENABLE_FTS5 SQLITE_ENABLE_RTREE SQLITE_ENABLE_JSON1
# Qt's driver never enables extension loading, so leaving it out changes nothing and saves
# linking libdl.
DEFINES += SQLITE_OMIT_LOAD_EXTENSION
!win32: DEFINES += HAVE_USLEEP=1
unix: LIBS += -lpthread
INCLUDEPATH += $$PWD/src
