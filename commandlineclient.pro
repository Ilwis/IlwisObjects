#-------------------------------------------------
#
# Project created by QtCreator 2014-07-14T08:25:03
#
#-------------------------------------------------

include(global.pri)

# QtWrapper test: no Qt; the wrapper classes (built into ilwiscore) stand in for Qt's.
# global.pri adds Qt modules; without "qt" in CONFIG qmake ignores QT (and runs no moc).
CONFIG -= qt
CONFIG += c++17
INCLUDEPATH += ./core/qtwrapper/include

TARGET = ilwisconsole
CONFIG   += console
CONFIG   -= app_bundle

TEMPLATE = app


SOURCES += cl3/main.cpp

INEXEPATH=$$LIBPATH/$$TARGET
OUTEXEPATH=$$OUTPUTPATH/
#exists($$INEXEPATH){
#    OUTLIBPATH=$$replace(OUTLIBPATH,/,$$DIR_SEPARATOR)
#    QMAKE_POST_LINK += $$QMAKE_MKDIR $$OUTLIBPATH $$escape_expand(\n\t)
#    QMAKE_POST_LINK += $$QMAKE_COPY_DIR  $$INEXEPATH  $$OUTEXEPATH $$escape_expand(\n\t)
#}
DESTDIR=$$OUTPUTPATH
LIBS += -L$$OUTPUTPATH/ -lilwiscore



