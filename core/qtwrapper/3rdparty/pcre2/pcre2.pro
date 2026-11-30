# PCRE2 10.42 as bundled with Qt 5.15 (qtbase/src/3rdparty/pcre2), built with Qt's settings.
include(pcre2.pri)

TEMPLATE = lib
CONFIG -= qt debug_and_release debug_and_release_target
CONFIG += staticlib warn_off
TARGET = qtwrapper_pcre2

DEFINES += HAVE_CONFIG_H

win32:contains(QT_ARCH, "arm64"): DEFINES += PCRE2_DISABLE_JIT

include(pcre2_sources.pri)
