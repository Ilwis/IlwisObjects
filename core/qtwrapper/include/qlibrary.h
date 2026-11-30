#pragma once
// IWYU pragma: private, include <QLibrary>

#include "qglobal.h"
#include "qstring.h"

struct QLibraryPrivate;

// Drop-in replacement for the subset of Qt 5.12's QLibrary used by IlwisObjects: loading a
// shared library (LoadLibrary / dlopen) and resolving symbols. As in Qt:
// - The file name is looked up like Qt does: on Windows "name.dll" and "name" (an absolute
//   path first as given); elsewhere also with the "lib" prefix and ".so" suffix.
// - QLibrary objects with the same file name share one library: if one has loaded it, the others
//   report isLoaded() and share errorString().
// - A library stays loaded when its QLibrary is destroyed or given another file name; only
//   unload() unloads it, and only once every QLibrary that loaded it has called unload().
// Not provided: load hints, version numbers, the QObject parent.
class KERNELSHARED_EXPORT QLibrary
{
public:
    QLibrary();
    explicit QLibrary(const QString &fileName);
    ~QLibrary();
    QLibrary(const QLibrary &) = delete;
    QLibrary &operator=(const QLibrary &) = delete;

    // Loads the library; true if it is loaded (also if it was already).
    bool load();
    // Gives up this QLibrary's hold on the library; true if the library was then unloaded.
    bool unload();
    bool isLoaded() const;

    void setFileName(const QString &fileName);
    // After a successful load the name of the file that was loaded, otherwise as set.
    QString fileName() const;

    // The address of the exported symbol, loading the library first if needed; nullptr if it
    // cannot be found.
    QFunctionPointer resolve(const char *symbol);

    // Why the last load or unload failed (Qt's texts: "Cannot load library <file>: <reason>");
    // "Unknown error" when there is nothing to report.
    QString errorString() const;

private:
    QLibraryPrivate *d = nullptr;
    bool did_load = false;
};
