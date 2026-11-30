#pragma once

#include "qglobal.h"
#include "qstring.h"

// Plain functions for the parts of Qt 5.12's QCoreApplication that IlwisObjects still needs once
// QCoreApplication itself is gone (they need no application object).
namespace qtwrapper {

// QCoreApplication::applicationDirPath(): the directory of the running executable, with '/'
// separators (for a library loaded by another program, that program's directory). Worked out
// once and then cached, as in Qt. On Linux the executable's real path (symbolic links resolved,
// from /proc/self/exe); empty if it cannot be found (Qt then falls back to argv[0], which is not
// available here).
KERNELSHARED_EXPORT QString applicationDirPath();
// QCoreApplication::applicationPid(): the id of the current process.
KERNELSHARED_EXPORT qint64 applicationPid();

} // namespace qtwrapper
