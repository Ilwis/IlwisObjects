#pragma once
// IWYU pragma: private, include <QPluginLoader>

#include "qglobal.h"
#include "qstring.h"

struct QLibraryPrivate;

// Replacement for the subset of Qt 5.12's QPluginLoader used by IlwisObjects, for plugins built
// without Qt. In Qt, moc generates an exported function qt_plugin_instance() that returns the
// plugin's root object as a QObject*. Here a plugin exports
//
//     extern "C" void *qtwrapper_plugin_instance();
//
// usually through QTWRAPPER_PLUGIN_INSTANCE below, and instance() returns what it returns.
// Differences from Qt:
// - instance() returns void* (not QObject*): the caller casts it to the interface the plugin
//   used in QTWRAPPER_PLUGIN_INSTANCE.
// - There is no plugin metadata. A library is recognised as a plugin by the exported function,
//   so it is loaded first; one without the function is unloaded again (on Windows it stays mapped,
//   as plugins are pinned) and errorString() says it is not a valid plugin.
// - A relative file name is looked for in the application's directory only (Qt searches
//   QCoreApplication::libraryPaths()). An absolute file name that exists is used as it is, made
//   clean (Qt also resolves symbolic links).
// - unload() does not delete the instance.
// As in Qt: plugins are loaded with QLibrary::PreventUnloadHint (never really unloaded), loaders
// of the same file share the library and the instance, and the plugin stays loaded when the
// QPluginLoader is destroyed.
class KERNELSHARED_EXPORT QPluginLoader
{
public:
    QPluginLoader();
    explicit QPluginLoader(const QString &fileName);
    ~QPluginLoader();
    QPluginLoader(const QPluginLoader &) = delete;
    QPluginLoader &operator=(const QPluginLoader &) = delete;

    // The plugin's instance (loading the plugin first if needed); nullptr if it cannot be loaded.
    void *instance();

    bool load();
    bool unload();
    bool isLoaded() const;

    // The file name is looked up as described above (with the platform's prefix and suffix if
    // needed); fileName() is the file found, or empty if there is none.
    void setFileName(const QString &fileName);
    QString fileName() const;

    // Why loading failed; "Unknown error" when there is nothing to report.
    QString errorString() const;

private:
    QLibraryPrivate *d = nullptr;
    bool did_load = false;
};

#ifdef _WIN32
#define QTWRAPPER_PLUGIN_EXPORT extern "C" __declspec(dllexport)
#else
#define QTWRAPPER_PLUGIN_EXPORT extern "C" __attribute__((visibility("default")))
#endif

// Put in one .cpp file of the plugin, instead of Qt's Q_PLUGIN_METADATA: exports
// qtwrapper_plugin_instance(), which creates one CLASSNAME on its first call and returns it as an
// INTERFACE* (as void*). The loading side casts the void* back to INTERFACE*, never to anything
// else.
#define QTWRAPPER_PLUGIN_INSTANCE(CLASSNAME, INTERFACE)                     \
    QTWRAPPER_PLUGIN_EXPORT void *qtwrapper_plugin_instance()               \
    {                                                                       \
        static INTERFACE *const instance = new CLASSNAME;                  \
        return static_cast<void *>(instance);                               \
    }
