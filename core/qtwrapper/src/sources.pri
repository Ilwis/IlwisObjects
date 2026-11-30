# The wrapper's own headers and sources; used by src.pro and by qtwrapper.pri (for building the
# wrapper into another project).
INCLUDEPATH += $$PWD/../include
# QStandardPaths: SHGetKnownFolderPath (shell32) and CoTaskMemFree (ole32).
win32: LIBS += -lshell32 -lole32

HEADERS += \
    $$PWD/../include/qbuffer.h \
    $$PWD/../include/qcache.h \
    $$PWD/../include/qchar.h \
    $$PWD/../include/qcolor.h \
    $$PWD/../include/qdatastream.h \
    $$PWD/../include/qdatetime.h \
    $$PWD/../include/qdebug.h \
    $$PWD/../include/qdir.h \
    $$PWD/../include/qfile.h \
    $$PWD/../include/qfileinfo.h \
    $$PWD/../include/qflags.h \
    $$PWD/../include/qglobal.h \
    $$PWD/../include/qhash.h \
    $$PWD/../include/qiodevice.h \
    $$PWD/../include/qjsonarray.h \
    $$PWD/../include/qjsondocument.h \
    $$PWD/../include/qjsonobject.h \
    $$PWD/../include/qjsonvalue.h \
    $$PWD/../include/qlibrary.h \
    $$PWD/../include/qlist.h \
    $$PWD/../include/qmap.h \
    $$PWD/../include/qmath.h \
    $$PWD/../include/qmutex.h \
    $$PWD/../include/qnamespace.h \
    $$PWD/../include/qpair.h \
    $$PWD/../include/qpluginloader.h \
    $$PWD/../include/qqueue.h \
    $$PWD/../include/qregexp.h \
    $$PWD/../include/qregularexpression.h \
    $$PWD/../include/qscopedpointer.h \
    $$PWD/../include/qsharedpointer.h \
    $$PWD/../include/qsize.h \
    $$PWD/../include/qsqldatabase.h \
    $$PWD/../include/qstandardpaths.h \
    $$PWD/../include/qsqlerror.h \
    $$PWD/../include/qsqlfield.h \
    $$PWD/../include/qsqlquery.h \
    $$PWD/../include/qsqlrecord.h \
    $$PWD/../include/qstring.h \
    $$PWD/../include/qstringlist.h \
    $$PWD/../include/qrandom.h \
    $$PWD/../include/qtextcodec.h \
    $$PWD/../include/qtextstream.h \
    $$PWD/../include/qthread.h \
    $$PWD/../include/qthreadstorage.h \
    $$PWD/../include/qtsqlglobal.h \
    $$PWD/../include/qtwrapperapplication.h \
    $$PWD/../include/qurl.h \
    $$PWD/../include/qurlquery.h \
    $$PWD/../include/quuid.h \
    $$PWD/../include/qvariant.h \
    $$PWD/ilwistypes_p.h \
    $$PWD/qdatastream_p.h \
    $$PWD/qdatetime_p.h \
    $$PWD/qfilesystem_p.h \
    $$PWD/qlibrary_p.h \
    $$PWD/qlocal8bit_p.h \
    $$PWD/qsqldatabase_p.h \
    $$PWD/qstring_p.h \
    $$PWD/qunicode_p.h

SOURCES += \
    $$PWD/qbuffer.cpp \
    $$PWD/qchar.cpp \
    $$PWD/qcolor.cpp \
    $$PWD/qdatastream.cpp \
    $$PWD/qdatetime.cpp \
    $$PWD/qdebug.cpp \
    $$PWD/qdir.cpp \
    $$PWD/qfile.cpp \
    $$PWD/qfileinfo.cpp \
    $$PWD/qfilesystem.cpp \
    $$PWD/qiodevice.cpp \
    $$PWD/qjsonarray.cpp \
    $$PWD/qjsondocument.cpp \
    $$PWD/qjsonobject.cpp \
    $$PWD/qjsonvalue.cpp \
    $$PWD/qlibrary.cpp \
    $$PWD/qmutex.cpp \
    $$PWD/qpluginloader.cpp \
    $$PWD/qlocal8bit.cpp \
    $$PWD/qrandom.cpp \
    $$PWD/qregexp.cpp \
    $$PWD/qregularexpression.cpp \
    $$PWD/qsize.cpp \
    $$PWD/qsqldatabase.cpp \
    $$PWD/qstandardpaths.cpp \
    $$PWD/qsqlerror.cpp \
    $$PWD/qsqlquery.cpp \
    $$PWD/qsqlrecord.cpp \
    $$PWD/qstring.cpp \
    $$PWD/qtextstream.cpp \
    $$PWD/qthread.cpp \
    $$PWD/qthreadstorage.cpp \
    $$PWD/qtwrapperapplication.cpp \
    $$PWD/quuid.cpp \
    $$PWD/qunicode_casefold.cpp \
    $$PWD/qunicode_casemap.cpp \
    $$PWD/qunicode_category.cpp \
    $$PWD/qurl.cpp \
    $$PWD/qvariant.cpp
