# SQLite 3.43.2 as bundled with Qt 5.15 (qtbase/src/3rdparty/sqlite), built with Qt's settings.
include(sqlite.pri)

TEMPLATE = lib
CONFIG -= qt debug_and_release debug_and_release_target
CONFIG += staticlib warn_off
TARGET = qtwrapper_sqlite

CONFIG(release, debug|release): DEFINES *= NDEBUG

include(sqlite_sources.pri)
