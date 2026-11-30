#-------------------------------------------------
#
# Project created by QtCreator 2023-03-07T10:00:24
#
#-------------------------------------------------

TARGET = hydroflow
TEMPLATE = lib

DEFINES += HYDROFLOW_LIBRARY

include(global.pri)

# QtWrapper test: no Qt; the wrapper classes (built into ilwiscore) stand in for Qt's.
# global.pri adds Qt modules; without "qt" in CONFIG qmake ignores QT (and runs no moc).
CONFIG -= qt
CONFIG += c++17
INCLUDEPATH += ./core/qtwrapper/include

INCLUDEPATH += ./Hydroflow
INCLDUEPATH += /usr/include

# The following define makes your compiler emit warnings if you use
# any feature of Qt which has been marked as deprecated (the exact warnings
# depend on your compiler). Please consult the documentation of the
# deprecated API in order to know how to port your code away from it.
DEFINES += QT_DEPRECATED_WARNINGS

# You can also make your code fail to compile if you use deprecated APIs.
# In order to do so, uncomment the following line.
# You can also select to disable deprecated APIs only up to a certain version of Qt.
#DEFINES += QT_DISABLE_DEPRECATED_BEFORE=0x060000    # disables all the APIs deprecated before Qt 6.0.0

SOURCES += \
    Hydroflow/hydroflow_module.cpp \
    Hydroflow/MapCatchmentExtraction.cpp \
    Hydroflow/MapCatchmentMerge.cpp \
    Hydroflow/MapDrainageNetworkExtraction.cpp \
    Hydroflow/MapDrainageNetworkOrdering.cpp \
    Hydroflow/MapFillSinks.cpp \
    Hydroflow/MapFlowAccumulation.cpp \
    Hydroflow/MapFlowDirection.cpp \
    Hydroflow/MapOverlandFlowLength.cpp \
    Hydroflow/MapVariableThresholdComputation.cpp \
    Hydroflow/normalizerelativedem.cpp \
    Hydroflow/relativedem.cpp



HEADERS += \
    Hydroflow/hydroflow_global.h \
    Hydroflow/hydroflow_module.h \
    Hydroflow/MapCatchmentExtraction.h \
    Hydroflow/MapCatchmentMerge.h \
    Hydroflow/MapDrainageNetworkExtraction.h \
    Hydroflow/MapDrainageNetworkOrdering.h \
    Hydroflow/MapFillSinks.h \
    Hydroflow/MapFlowAccumulation.h \
    Hydroflow/MapFlowDirection.h \
    Hydroflow/MapOverlandFlowLength.h \
    Hydroflow/MapVariableThresholdComputation.h \
    Hydroflow/normalizerelativedem.h \
    Hydroflow/relativedem.h

DISTFILES += \
    Hydroflow/hydroflow.json

# As the other plugins (was only set for linux, so the Windows build did not link).
LIBS += -L$$OUTPUTPATH/ -lilwiscore


