CONFIG(debug, debug|release) {
CONF=debug
}

CONFIG(release, debug|release) {
CONF=release
QMAKE_CXXFLAGS_RELEASE -= -O1
QMAKE_CXXFLAGS_RELEASE -= -O2
QMAKE_CXXFLAGS_RELEASE *= -O3
DEFINES += QT_NO_DEBUG_OUTPUT
DEFINES += QT_NO_WARNING_OUTPUT
# QtWrapper: with CONFIG -= qt, qmake no longer adds QT_NO_DEBUG to release builds, so qglobal.h
# would define QT_DEBUG. Every module must agree on it (e.g. Ilwis::Locker's layout depends on it).
DEFINES += QT_NO_DEBUG
CONFIG += optimize_full
}



win32-msvc* {
    contains(QMAKE_TARGET.arch, x86_64) {
        QMAKE_CXXFLAGS_WARN_ON -= -w34267
        QMAKE_CXXFLAGS += -wd4267
        QMAKE_CXXFLAGS_WARN_ON -= wd4577
        COMPILER = msvc
        BOOST=../external/boost
        PREFIXSHARED=
        PREFIX_COMPILER=msvcx64_
        CORELIBPATH =msvcx64_ilwiscore
        LIB_EXTENSION =$$QMAKE_EXTENSION_SHLIB
        EXTERNAL=../external
    }
}

linux{
    BOOST=/usr/include
    PREFIXSHARED=lib
    LIBS += -L/usr/lib -lgsl \
            -L/usr/lib -lgslcblas
    QMAKE_CFLAGS_ISYSTEM=-I
    QMAKE_CXXFLAGS += -Wno-unused-parameter
    QMAKE_CXXFLAGS += -Wno-sign-compare
    QMAKE_CXXFLAGS += -Wno-unused-local-typedefs
    QMAKE_CXXFLAGS += -Wno-deprecated-declarations
    QMAKE_CXXFLAGS += -Wdeprecated-copy
    PREFIX_COMPILER=gccx64_
    CORELIBPATH =gccx64_ilwiscore
    LIB_EXTENSION = so.1.0.0
    DEFINES +=COMPILER_GCC
    EXTERNAL= . #dummy
}

linux-g++{
   !contains(QT_ARCH, x86_64){
       LINUXLIB=/usr/lib/i386-linux-gnu/
    } else {
       LINUXLIB=/usr/lib/x86_64-linux-gnu/
   }
}



QT += sql network concurrent

INCLUDEPATH +=  ./core/ \
                ./core/ilwisobjects \
                ./core/ilwisobjects/geometry \
                ./core/util \
                ./core/ilwisobjects/geometry/geodeticdatum \
                ./core/ilwisobjects/geometry/projection \
                ./core/ilwisobjects/geometry/coordinatesystem \
                ./core/ilwisobjects/geometry/georeference \
                ./core/ilwisobjects/coverage \
                ./core/ilwisobjects/table \
                ./core/ilwisobjects/operation/model \
                ./core/ilwisobjects/operation \
                ./core/ilwisobjects/operation/modeller \
                ./core/ilwisobjects/workflow \
                ./core/ilwisobjects/representation \
                ./core/catalog \
                ./core/ilwisobjects/domain \
                ./core/geos/include \
                $$BOOST \
                $$EXTERNAL

# GEOS (core/geos) is used through its C++ API; without this every GEOS header prints a
# "#pragma message" that the API is unstable.
DEFINES += USE_UNSTABLE_GEOS_CPP_API

OUTPUTPATH=$$clean_path($$PWD/../output/$$PREFIX_COMPILER/$$CONF/bin)
LIBPATH=$$clean_path($$PWD/../temp/generated/objectfiles/$$PREFIX_COMPILER$$TARGET/$$CONF)
LIBPATH=$$replace(LIBPATH,/,$$DIR_SEPARATOR)
SOURCEDIR=$$clean_path($$PWD/$$TARGET/source)
INLIBPATH=$$LIBPATH/*.$$LIB_EXTENSION
INLIBPATH = $$replace(INLIBPATH,/,$$DIR_SEPARATOR)
OBJECTS_DIR = $$LIBPATH
OUTLIBPATH=dummy $$TARGET
MOC_DIR=$$LIBPATH



equals(TARGET, ilwiscore){
    FOLDER=core
    OUTLIBPATH= $$OUTPUTPATH
}else {
    FOLDER=$$TARGET
    OUTLIBPATH= $$OUTPUTPATH/extensions/$$TARGET
}

# The project's resources folder is copied as a whole to a "resources" folder next to its dll
# (ilwiscore: <bin>/resources, a plugin: <bin>/extensions/<plugin>/resources), never loose into
# the dll's own folder.
exists($$PWD/$$FOLDER/resources){
    SOURCE_RESOURCE = $$clean_path($$PWD/$$FOLDER/resources)
    TARGET_RESOURCE_DIR = $$clean_path($$OUTLIBPATH/resources)
    win32 {
        SOURCE_RESOURCE = $$shell_path($$SOURCE_RESOURCE)
        TARGET_RESOURCE_DIR = $$shell_path($$TARGET_RESOURCE_DIR)
        # xcopy /i creates the target folder and copies the source folder's contents into it
        QMAKE_PRE_LINK += xcopy /s /q /y /i $$shell_quote($$SOURCE_RESOURCE) $$shell_quote($$TARGET_RESOURCE_DIR) >nul $$escape_expand(\n\t)
    } else {
        QMAKE_PRE_LINK += mkdir -p $$shell_quote($$TARGET_RESOURCE_DIR) $$escape_expand(\n\t)
        QMAKE_PRE_LINK += cp -R -f $$shell_quote($$SOURCE_RESOURCE/.) $$shell_quote($$TARGET_RESOURCE_DIR) $$escape_expand(\n\t)
    }
}
OUTLIBPATH=$$replace(OUTLIBPATH,/,$$DIR_SEPARATOR)
DESTDIR=$$OUTLIBPATH








