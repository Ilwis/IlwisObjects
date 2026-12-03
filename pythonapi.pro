#-------------------------------------------------
#
# Project created by QtCreator 2021-03-24T12:24:19
#
#-------------------------------------------------

TARGET = pythonapi
TEMPLATE = lib

DEFINES += PYTHONAPI_LIBRARY

include(global.pri)

# QtWrapper test: no Qt; the wrapper classes (built into ilwiscore) stand in for Qt's.
# global.pri adds Qt modules; without "qt" in CONFIG qmake ignores QT (and runs no moc).
CONFIG -= qt
CONFIG += c++17
INCLUDEPATH += ./core/qtwrapper/include

INCLUDEPATH += ./pythonapi/
PYMINORVERSION=13
win32{
    # The extension is built against the Python installation of PYTHONEXE (the same python makes the
    # wheel, see below): qmake pythonapi.pro PYTHONEXE=C:/path/to/python.exe (default: python on PATH).
    # Its headers, import library and version are asked from that python itself.
    isEmpty(PYTHONEXE): PYTHONEXE = python
    PYTHONINFO = $$system($$shell_quote($$PYTHONEXE) $$shell_quote($$shell_path($$PWD/pythonapi/python_build_info.py)), lines)
    PYTHONINFO = $$split(PYTHONINFO, |)  # the paths may contain spaces (C:/Program Files/...)
    count(PYTHONINFO, 3) {
        PYTHON_INCLUDE_FILES = $$clean_path($$member(PYTHONINFO, 0))
        PYTHONLIBDIR = $$clean_path($$member(PYTHONINFO, 1))
        PYMINORVERSION = $$member(PYTHONINFO, 2)
    } else {
        error("pythonapi: could not run $$PYTHONEXE to find the Python headers and libraries; pass PYTHONEXE=<python.exe> to qmake")
    }
    !exists($$PYTHON_INCLUDE_FILES/Python.h): error("pythonapi: no Python.h in $$PYTHON_INCLUDE_FILES")
    !exists($$PYTHONLIBDIR/python3$${PYMINORVERSION}.lib): error("pythonapi: no python3$${PYMINORVERSION}.lib in $$PYTHONLIBDIR")
    LIBS += $$shell_quote($$shell_path($$PYTHONLIBDIR/python3$${PYMINORVERSION}.lib))
    message("pythonapi: building against Python 3.$$PYMINORVERSION ($$PYTHONEXE)")
    # Python 3.6's pyerrors.h otherwise #defines snprintf as _snprintf (for pre-2015 MSVC), which
    # breaks std::snprintf in boost; MSVC 2015+ has snprintf.
    DEFINES += HAVE_SNPRINTF
}
linux {
    PYMINORVERSION=10
    PYTHON_INCLUDE_FILES =/usr/include/python3.$$PYMINORVERSION
    LIBS += -L$$/usr/libs -lpython3.$$PYMINORVERSION
    OUTPUTPATHPYTHON=$$clean_path($$PWD/../output/$$PREFIX_COMPILER/$$CONF/ilwispy/ilwis)
}

INCLUDEPATH += $$PYTHON_INCLUDE_FILES

# The following define makes your compiler emit warnings if you use
# any feature of Qt which has been marked as deprecated (the exact warnings
# depend on your compiler). Please consult the documentation of the
# deprecated API in order to know how to port your code away from it.
DEFINES += QT_DEPRECATED_WARNINGS
DEFINES += SWIG_PYTHON_INTERPRETER_NO_DEBUG

# You can also make your code fail to compile if you use deprecated APIs.
# In order to do so, uncomment the following line.
# You can also select to disable deprecated APIs only up to a certain version of Qt.
#DEFINES += QT_DISABLE_DEPRECATED_BEFORE=0x060000    # disables all the APIs deprecated before Qt 6.0.0

SOURCES += \
    pythonapi/ilwisobjects_wrap.cxx \
    pythonapi/pythonapi_booleanobject.cpp \
    pythonapi/pythonapi_catalog.cpp \
    pythonapi/pythonapi_collection.cpp \
    pythonapi/pythonapi_columndefinition.cpp\
    pythonapi/pythonapi_coordinatesystem.cpp \
    pythonapi/pythonapi_coverage.cpp \
    pythonapi/pythonapi_datadefinition.cpp \
    pythonapi/pythonapi_domain.cpp \
    pythonapi/pythonapi_domainitem.cpp \
    pythonapi/pythonapi_engine.cpp \
    pythonapi/pythonapi_error.cpp \
    pythonapi/pythonapi_extension.cpp \
    pythonapi/pythonapi_feature.cpp \
    pythonapi/pythonapi_featurecoverage.cpp \
    pythonapi/pythonapi_featureiterator.cpp \
    pythonapi/pythonapi_geometry.cpp \
    pythonapi/pythonapi_georeference.cpp \
    pythonapi/pythonapi_ilwisobject.cpp \
    pythonapi/pythonapi_locationobject.cpp \
    pythonapi/pythonapi_valueobject.cpp \
    pythonapi/pythonapi_pixeliterator.cpp \
    pythonapi/pythonapi_pyobject.cpp \
    pythonapi/pythonapi_qvariant.cpp \
    pythonapi/pythonapi_range.cpp \
    pythonapi/pythonapi_rangeiterator.cpp \
    pythonapi/pythonapi_rastercoverage.cpp \
    pythonapi/pythonapi_table.cpp \
    pythonapi/pythonapi_util.cpp \
    pythonapi/pythonapi_vertexiterator.cpp

HEADERS += \
    pythonapi/ilwisobjects.i \
    pythonapi/pythonapi_booleanobject.h \
    pythonapi/pythonapi_locationobject.h \
    pythonapi/pythonapi_valueobject.h \
    pythonapi/pythonapi_catalog.h \
    pythonapi/pythonapi_collection.h \
    pythonapi/pythonapi_columndefinition.h \
    pythonapi/pythonapi_coordinatesystem.h \
    pythonapi/pythonapi_coverage.h \
    pythonapi/pythonapi_datadefinition.h \
    pythonapi/pythonapi_domain.h \
    pythonapi/pythonapi_domainitem.h \
    pythonapi/pythonapi_engine.h \
    pythonapi/pythonapi_error.h \
    pythonapi/pythonapi_extension.h \
    pythonapi/pythonapi_feature.h \
    pythonapi/pythonapi_featurecoverage.h \
    pythonapi/pythonapi_featureiterator.h \
    pythonapi/pythonapi_geometry.h \
    pythonapi/pythonapi_georeference.h \
    pythonapi/pythonapi_global.h \
    pythonapi/pythonapi_ilwisobject.h \
    pythonapi/pythonapi_object.h \
    pythonapi/pythonapi_pixeliterator.h \
    pythonapi/pythonapi_pyobject.h \
    pythonapi/pythonapi_qtGNUTypedefs.h \
    pythonapi/pythonapi_qvariant.h \
    pythonapi/pythonapi_range.h \
    pythonapi/pythonapi_rangeiterator.h \
    pythonapi/pythonapi_rastercoverage.h \
    pythonapi/pythonapi_table.h \
    pythonapi/pythonapi_util.h \
    pythonapi/pythonapi_vertexiterator.h \

LIBS += -L$$OUTPUTPATH/ -lilwiscore

COPY_FILES = ilwisobjects.py paths.py

linux {
   swig.target = $$PWD/pythonapi/ilwisobjects.py
    # SWIG 4 ("swig" package; 4.0 on Ubuntu 20.04/22.04): SWIG 3's module needs the imp module,
    # which Python 3.12+ no longer has
    swig.commands = swig -python -c++ $$PWD/pythonapi/ilwisobjects.i
    swig.depends = $$PWD/pythonapi/ilwisobjects.i $$PWD/pythonapi/*.h $$PWD/pythonapi/*.cpp
    QMAKE_EXTRA_TARGETS += swig
    PRE_TARGETDEPS += $$PWD/pythonapi/ilwisobjects.py
    DEST_DIR = $$clean_path($$DESTDIR)
    #QMAKE_RPATHDIR = $${OUTPUTPATHPYTHON}ilwis
    QMAKE_RPATHDIR += '.'
    QMAKE_POST_LINK += $$quote(test -d $$OUTPUTPATHPYTHON || mkdir -p $$OUTPUTPATHPYTHON$$escape_expand(\n\t))
    QMAKE_POST_LINK += $$quote(cat $$PWD/pythonapi/paths.py $$PWD/pythonapi/ilwisobjects.py > $$DEST_DIR/temp.py$$escape_expand(\n\t))
    QMAKE_POST_LINK += $$QMAKE_MKDIR $${OUTPUTPATHPYTHON} $$escape_expand(\n\t)
    QMAKE_POST_LINK += mv -f $$DEST_DIR/temp.py $${OUTPUTPATHPYTHON}/__init__.py$$escape_expand(\n\t)
    QMAKE_POST_LINK += cp -R -f  $$OUTPUTPATH/extensions/pythonapi/libpythonapi.so.1.0.0 $${OUTPUTPATHPYTHON}/_ilwisobjects.so$$escape_expand(\n\t)
    QMAKE_POST_LINK += cp -R -f  $$OUTPUTPATH/* $${OUTPUTPATHPYTHON}$$escape_expand(\n\t)
    CONFIG(release, debug|release){
        QMAKE_POST_LINK += sh $$PWD/pythonapi/create_whl.sh$$escape_expand(\n\t)
    }

}
win32 {
    PYTHONSCRIPT_DIR=$$OUTPUTPATH/extensions/pythonscript/python/Lib/site-packages/ilwis
    PYTHONSCRIPT_DIR=$$replace(PYTHONSCRIPT_DIR,/,$$DIR_SEPARATOR)
    swig.target = $$LIBPATH/ilwisobjects.py
    # SWIG 4: SWIG 3's module needs the imp module, which Python 3.12+ no longer has
    # Backslashes (shell_path): nmake silently runs nothing for a command whose program path has
    # forward slashes (D:/.../swig.exe printed, exit code 0, no files), so the module wasn't regenerated.
    SWIGPATH = $$shell_path($$clean_path($$PWD/../external/programs/swigwin4/swig.exe))
    SWIGPATH =  $$SWIGPATH -python -c++ -outdir $$shell_path($$LIBPATH) -o $$shell_path($$clean_path($$PWD/pythonapi/ilwisobjects_wrap.cxx))  $$shell_path($$clean_path($$PWD/pythonapi/ilwisobjects.i))
    swig.commands = $$SWIGPATH
    # One path per dependency: clean_path() of the whole list (with wildcards) gave nmake a single
    # quoted, non-existent file, so the swig target and the link never ran.
    swig.depends = $$clean_path($$PWD/pythonapi/ilwisobjects.i) $$files($$PWD/pythonapi/pythonapi_*.h)
    QMAKE_EXTRA_TARGETS += swig
    PRE_TARGETDEPS += $$LIBPATH/ilwisobjects.py

    # As the linux section: output/<compiler>/<conf>/ilwispy/ilwis becomes the python package
    # "ilwis": __init__.py (paths.py + the swig module), _ilwisobjects.pyd (this dll) and a copy of
    # the whole bin folder (ilwiscore.dll, resources, extensions). Python 3.8+ finds ilwiscore.dll
    # because it looks for a .pyd's dependencies in the .pyd's own folder.
    # The release build then makes a wheel of it in output/<compiler>/release/python_whl with
    # PYTHONEXE (the python built against, see the top), which needs setuptools and wheel installed.
    OUTPUTPATHPYTHON = $$shell_path($$clean_path($$PWD/../output/$$PREFIX_COMPILER/$$CONF/ilwispy/ilwis))
    WHEELPATH = $$shell_path($$clean_path($$PWD/../output/$$PREFIX_COMPILER/$$CONF/python_whl))
    BINPATH = $$shell_path($$OUTPUTPATH)
    PYTHONAPIDLL = $$shell_path($$clean_path($$DESTDIR/$${TARGET}.$${QMAKE_EXTENSION_SHLIB}))
    QMAKE_POST_LINK += if not exist $$shell_quote($$OUTPUTPATHPYTHON) mkdir $$shell_quote($$OUTPUTPATHPYTHON) $$escape_expand(\n\t)
    QMAKE_POST_LINK += copy /y /b $$shell_quote($$shell_path($$PWD/pythonapi/paths.py))+$$shell_quote($$shell_path($$LIBPATH/ilwisobjects.py)) $$shell_quote($$OUTPUTPATHPYTHON\\__init__.py) >nul $$escape_expand(\n\t)
    QMAKE_POST_LINK += xcopy /s /q /y /i $$shell_quote($$BINPATH) $$shell_quote($$OUTPUTPATHPYTHON) >nul $$escape_expand(\n\t)
    # link-time files are of no use in the package
    QMAKE_POST_LINK += del /s /q $$shell_quote($$OUTPUTPATHPYTHON\\*.lib) $$shell_quote($$OUTPUTPATHPYTHON\\*.exp) $$shell_quote($$OUTPUTPATHPYTHON\\*.ilk) >nul 2>nul & ver >nul $$escape_expand(\n\t)
    QMAKE_POST_LINK += copy /y $$shell_quote($$PYTHONAPIDLL) $$shell_quote($$OUTPUTPATHPYTHON\\_ilwisobjects.pyd) >nul $$escape_expand(\n\t)
    CONFIG(release, debug|release){
        QMAKE_POST_LINK += $$shell_quote($$shell_path($$PWD/pythonapi/create_whl_win.bat)) $$shell_quote($$PYTHONEXE) 3.$$PYMINORVERSION $$shell_quote($$OUTPUTPATHPYTHON) $$shell_quote($$WHEELPATH) $$shell_quote($$shell_path($$PWD/core/version.cpp)) $$escape_expand(\n\t)
    }
}

DISTFILES += \
    pythonapi/create_whl.sh \
    pythonapi/create_whl_win.bat \
    pythonapi/python_build_info.py \
    pythonapi/paths.py \
    pythonapi/setup.py


