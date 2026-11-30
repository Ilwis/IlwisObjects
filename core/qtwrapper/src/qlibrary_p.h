#pragma once

#include "qglobal.h"

#include <atomic>
#include <mutex>
#include <string>

// Qt's QLibraryPrivate and QLibraryStore: one shared object per file name, used by every
// QLibrary (and later QPluginLoader) with that name. The store's mutex guards the map; mutex
// guards the rest (recursive, as a library's initialization may load other libraries).
struct QLibraryPrivate
{
    enum PluginState { IsAPlugin, IsNotAPlugin, MightBeAPlugin };

    explicit QLibraryPrivate(const std::u16string &fileName);

    // QLibraryStore::findOrCreate: the shared object for fileName, with one more reference.
    static QLibraryPrivate *findOrCreate(const std::u16string &fileName);
    // QLibraryStore::releaseLibrary: drops a reference; deleted when none are left.
    void release();

    bool load();
    bool unload();
    bool isLoaded() const;
    QFunctionPointer resolve(const char *symbol);

    // QPluginLoader: the plugin's exported instance function (see qpluginloader.h).
    using InstanceFunction = void *(*)();
    // Loads the library and resolves the instance function; nullptr if it is not a plugin.
    InstanceFunction loadPlugin();
    bool isPluginLoaded() const;
    // The plugin's instance, created on the first call (shared by all loaders of this file).
    void *pluginInstance();
    // QLibrary::setLoadHints(PreventUnloadHint): ignored once the library is loaded.
    void setPreventUnload();

    std::u16string errorStringValue() const;
    // qualifiedFileName if set, otherwise fileName (QLibrary::fileName()).
    std::u16string displayFileName() const;

    const std::u16string fileName;
    PluginState pluginState = MightBeAPlugin;
    bool preventUnload = false; // QLibrary::PreventUnloadHint

    mutable std::recursive_mutex mutex;
    std::u16string errorString;
    std::u16string qualifiedFileName;

private:
    bool load_sys();
    bool unload_sys();

    void *handle = nullptr; // HMODULE or the dlopen handle
    InstanceFunction instanceFactory = nullptr;
    void *inst = nullptr;
    std::atomic<int> libraryRefCount{0};
    int libraryUnloadCount = 0;
};
