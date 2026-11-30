#include "qlibrary.h"
#include "qlibrary_p.h"
#include "qdir.h"
#include "qfilesystem_p.h"
#include "qlocal8bit_p.h"

#include <cstdio>
#include <map>
#include <vector>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace fs = qtwrapper::fs;

namespace {

// QLibraryStore
struct Store
{
    std::mutex mutex;
    std::map<std::u16string, QLibraryPrivate *> libraryMap;
};

Store &store()
{
    static Store *const instance = new Store; // never freed: libraries outlive static destruction
    return *instance;
}

std::u16string ascii(const char *s)
{
    return std::u16string(s, s + std::char_traits<char>::length(s));
}

// "Cannot load library %1: %2" and friends
std::u16string message(const char *text, const std::u16string &fileName, const std::u16string &reason)
{
    return ascii(text) + fileName + u": " + reason;
}

#ifdef _WIN32
std::wstring toWide(const std::u16string &s)
{
    return std::wstring(s.begin(), s.end());
}

std::u16string fromWide(const wchar_t *s)
{
    return std::u16string(s, s + std::char_traits<wchar_t>::length(s));
}

std::u16string toNativeSeparators(std::u16string s)
{
    for (char16_t &c : s) {
        if (c == u'/')
            c = u'\\';
    }
    return s;
}

// qsystemerror.cpp windowsErrorString
std::u16string windowsErrorString(DWORD errorCode)
{
    std::u16string ret;
    wchar_t *string = nullptr;
    FormatMessageW(FORMAT_MESSAGE_ALLOCATE_BUFFER | FORMAT_MESSAGE_FROM_SYSTEM, nullptr, errorCode,
                   MAKELANGID(LANG_NEUTRAL, SUBLANG_DEFAULT), reinterpret_cast<LPWSTR>(&string), 0, nullptr);
    if (string) {
        ret = fromWide(string);
        LocalFree(string);
    }
    if (ret.empty() && errorCode == ERROR_MOD_NOT_FOUND)
        ret = u"The specified module could not be found.";
    if (ret.size() >= 2 && ret.compare(ret.size() - 2, 2, u"\r\n") == 0)
        ret.resize(ret.size() - 2);
    if (ret.empty()) {
        char buffer[32];
        std::snprintf(buffer, sizeof buffer, "Unknown error 0x%08x.", static_cast<unsigned>(errorCode));
        ret = ascii(buffer);
    }
    return ret;
}
#else
// qlibrary_unix.cpp qdlerror: "(<dlerror text>)", or empty
std::u16string qdlerror()
{
    const char *err = dlerror();
    if (!err)
        return std::u16string();
    return u"(" + qtwrapper::local8BitToUtf16(err, std::char_traits<char>::length(err)) + u")";
}
#endif

bool startsWith(const std::u16string &s, const std::u16string &prefix)
{
    return s.compare(0, prefix.size(), prefix) == 0;
}

bool endsWith(const std::u16string &s, const std::u16string &suffix)
{
    return s.size() >= suffix.size() && s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

} // namespace

// ---------------------------------------------------------------------------------------------
// QLibraryPrivate

QLibraryPrivate::QLibraryPrivate(const std::u16string &name) : fileName(name)
{
    if (name.empty())
        errorString = u"The shared library was not found.";
}

QLibraryPrivate *QLibraryPrivate::findOrCreate(const std::u16string &fileName)
{
    Store &data = store();
    std::lock_guard<std::mutex> locker(data.mutex);
    QLibraryPrivate *lib = nullptr;
    const auto it = data.libraryMap.find(fileName);
    if (it != data.libraryMap.end())
        lib = it->second;
    if (!lib) {
        lib = new QLibraryPrivate(fileName);
        if (!fileName.empty())
            data.libraryMap[fileName] = lib;
    }
    ++lib->libraryRefCount;
    return lib;
}

void QLibraryPrivate::release()
{
    Store &data = store();
    std::lock_guard<std::mutex> locker(data.mutex);
    if (--libraryRefCount > 0)
        return; // still in use
    if (!fileName.empty())
        data.libraryMap.erase(fileName);
    delete this;
}

bool QLibraryPrivate::isLoaded() const
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    return handle != nullptr;
}

bool QLibraryPrivate::load()
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    if (handle) {
        ++libraryUnloadCount;
        return true;
    }
    if (fileName.empty())
        return false;
    const bool ret = load_sys();
    if (ret) {
        // a loaded library keeps this object alive until it is unloaded
        ++libraryUnloadCount;
        ++libraryRefCount;
    }
    return ret;
}

bool QLibraryPrivate::unload()
{
    {
        std::lock_guard<std::recursive_mutex> locker(mutex);
        if (!handle)
            return false;
        if (libraryUnloadCount <= 0 || --libraryUnloadCount > 0)
            return false; // only unload if every QLibrary that loaded it wants to
        // Difference from Qt: the plugin instance is not deleted (its type is unknown here).
        if (!unload_sys())
            return false;
        handle = nullptr;
        instanceFactory = nullptr;
        inst = nullptr;
    }
    release(); // the reference the loaded library held
    return true;
}

QFunctionPointer QLibraryPrivate::resolve(const char *symbol)
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    if (!handle)
        return nullptr;
#ifdef _WIN32
    return reinterpret_cast<QFunctionPointer>(GetProcAddress(static_cast<HMODULE>(handle), symbol));
#else
    return reinterpret_cast<QFunctionPointer>(dlsym(handle, symbol));
#endif
}

// QLibraryPrivate::loadPlugin
QLibraryPrivate::InstanceFunction QLibraryPrivate::loadPlugin()
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    if (instanceFactory) {
        ++libraryUnloadCount;
        return instanceFactory;
    }
    if (pluginState == IsNotAPlugin)
        return nullptr;
    if (!load())
        return nullptr;
    // Qt checks the plugin's metadata before loading; here the exported function decides.
    instanceFactory = reinterpret_cast<InstanceFunction>(resolve("qtwrapper_plugin_instance"));
    if (!instanceFactory) {
        pluginState = IsNotAPlugin;
        errorString = u"The file '" + fileName + u"' is not a valid plugin (it does not export qtwrapper_plugin_instance).";
        const std::u16string reason = errorString;
        unload();
        errorString = reason;
        return nullptr;
    }
    pluginState = IsAPlugin;
    return instanceFactory;
}

bool QLibraryPrivate::isPluginLoaded() const
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    return handle && instanceFactory;
}

// QLibraryPrivate::pluginInstance
void *QLibraryPrivate::pluginInstance()
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    if (!inst && instanceFactory)
        inst = instanceFactory();
    return inst;
}

void QLibraryPrivate::setPreventUnload()
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    if (!handle) // mergeLoadHints: no change once loaded
        preventUnload = true;
}

std::u16string QLibraryPrivate::errorStringValue() const
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    return errorString;
}

std::u16string QLibraryPrivate::displayFileName() const
{
    std::lock_guard<std::recursive_mutex> locker(mutex);
    return qualifiedFileName.empty() ? fileName : qualifiedFileName;
}

#ifdef _WIN32

// qlibrary_win.cpp load_sys
bool QLibraryPrivate::load_sys()
{
    // avoid the 'Bad Image' message box
    const UINT oldmode = SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOOPENFILEERRORBOX);

    // Windows: if absolute, fileName then fileName + ".dll", else the other way round. A plugin
    // never gets the ".dll" extension added.
    const std::u16string entry = fs::fromNativeSeparators(fileName);
    std::vector<std::u16string> attempts;
    if (pluginState != IsAPlugin)
        attempts.push_back(fileName + u".dll");
    if (fs::isAbsolute(entry))
        attempts.insert(attempts.begin(), fileName);
    else
        attempts.push_back(fileName);

    HMODULE hnd = nullptr;
    DWORD lastError = 0;
    for (const std::u16string &attempt : attempts) {
        hnd = LoadLibraryW(toWide(toNativeSeparators(attempt)).c_str());
        lastError = hnd ? 0 : GetLastError();
        // a handle, or an error other than "unable to find the module": stop
        if (hnd || lastError != ERROR_MOD_NOT_FOUND)
            break;
    }
    SetErrorMode(oldmode);

    if (!hnd) {
        errorString = message("Cannot load library ", toNativeSeparators(fileName), windowsErrorString(lastError));
    } else {
        errorString.clear();
        // the name of the library that was actually loaded
        wchar_t buffer[MAX_PATH] = {};
        ::GetModuleFileNameW(hnd, buffer, MAX_PATH);
        std::u16string moduleFileName = fromWide(buffer);
        moduleFileName.erase(0, moduleFileName.rfind(u'\\') + 1);
        QString dirPath;
        for (char16_t c : fs::path(entry))
            dirPath += c;
        const QDir dir(dirPath);
        QString moduleName;
        for (char16_t c : moduleFileName)
            moduleName += c;
        const QString qualified = dir.path() == QString(".") ? moduleName : dir.filePath(moduleName);
        qualifiedFileName.clear();
        for (int i = 0; i < qualified.size(); ++i)
            qualifiedFileName.push_back(qualified[i].unicode());

        if (preventUnload) {
            // pin the module so it is never unloaded
            HMODULE hmod = nullptr;
            GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_PIN | GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS,
                               reinterpret_cast<LPCWSTR>(hnd), &hmod);
        }
    }
    handle = hnd;
    return hnd != nullptr;
}

bool QLibraryPrivate::unload_sys()
{
    if (!FreeLibrary(static_cast<HMODULE>(handle))) {
        errorString = message("Cannot unload library ", toNativeSeparators(fileName), windowsErrorString(GetLastError()));
        return false;
    }
    errorString.clear();
    return true;
}

#else

// qlibrary_unix.cpp load_sys (Linux): the name as given and with the "lib" prefix and ".so"
// suffix (not for a plugin); an absolute name is tried as given first.
bool QLibraryPrivate::load_sys()
{
    const std::u16string entry = fileName;
    std::u16string path = fs::path(entry);
    const std::u16string name = fs::fileName(entry);
    if (path == u"." && !startsWith(fileName, path))
        path.clear();
    else
        path += u'/';

    std::vector<std::u16string> suffixes;
    std::vector<std::u16string> prefixes;
    if (pluginState != IsAPlugin) {
        prefixes.push_back(u"lib");
        suffixes.push_back(u".so");
    }
    const int dlFlags = RTLD_LAZY | RTLD_LOCAL | (preventUnload ? RTLD_NODELETE : 0);

    if (fs::isAbsolute(entry)) {
        suffixes.insert(suffixes.begin(), std::u16string());
        prefixes.insert(prefixes.begin(), std::u16string());
    } else {
        suffixes.push_back(std::u16string());
        prefixes.push_back(std::u16string());
    }

    bool retry = true;
    void *hnd = nullptr;
    std::u16string attempt;
    for (std::size_t prefix = 0; retry && !hnd && prefix < prefixes.size(); ++prefix) {
        for (std::size_t suffix = 0; retry && !hnd && suffix < suffixes.size(); ++suffix) {
            if (!prefixes[prefix].empty() && startsWith(name, prefixes[prefix]))
                continue;
            if (!suffixes[suffix].empty() && endsWith(name, suffixes[suffix]))
                continue;
            attempt = path + prefixes[prefix] + name + suffixes[suffix];
            hnd = dlopen(qtwrapper::utf16ToLocal8Bit(attempt).c_str(), dlFlags);
            if (!hnd && startsWith(fileName, u"/")) {
                // only go on if dlopen failed because the file does not exist (for absolute
                // names, which LD_LIBRARY_PATH etc. do not affect)
                if (fs::metaData(attempt).exists) // QFile::exists
                    retry = false;
            }
        }
    }

    if (!hnd) {
        errorString = message("Cannot load library ", fileName, qdlerror());
    } else {
        qualifiedFileName = attempt;
        errorString.clear();
    }
    handle = hnd;
    return hnd != nullptr;
}

bool QLibraryPrivate::unload_sys()
{
    if (dlclose(handle)) {
        errorString = message("Cannot unload library ", fileName, qdlerror());
        return false;
    }
    errorString.clear();
    return true;
}

#endif

// ---------------------------------------------------------------------------------------------
// QLibrary

QLibrary::QLibrary() = default;

QLibrary::QLibrary(const QString &fileName)
{
    setFileName(fileName);
}

QLibrary::~QLibrary()
{
    if (d)
        d->release();
}

bool QLibrary::load()
{
    if (!d)
        return false;
    if (did_load)
        return d->isLoaded();
    did_load = true;
    return d->load();
}

bool QLibrary::unload()
{
    if (did_load) {
        did_load = false;
        return d->unload();
    }
    return false;
}

bool QLibrary::isLoaded() const
{
    return d && d->isLoaded();
}

void QLibrary::setFileName(const QString &fileName)
{
    if (d) {
        d->release();
        d = nullptr;
        did_load = false;
    }
    d = QLibraryPrivate::findOrCreate(fileName.d);
}

QString QLibrary::fileName() const
{
    QString result;
    if (d)
        result.d = d->displayFileName();
    return result;
}

QFunctionPointer QLibrary::resolve(const char *symbol)
{
    if (!isLoaded() && !load())
        return nullptr;
    return d->resolve(symbol);
}

QString QLibrary::errorString() const
{
    QString str;
    if (d)
        str.d = d->errorStringValue();
    return str.isEmpty() ? QString("Unknown error") : str;
}
