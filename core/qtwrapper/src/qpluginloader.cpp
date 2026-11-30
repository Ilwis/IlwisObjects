#include "qpluginloader.h"
#include "qlibrary_p.h"
#include "qfileinfo.h"
#include "qfilesystem_p.h"
#include "qtwrapperapplication.h"

#include <vector>

namespace fs = qtwrapper::fs;

namespace {

bool isFile(const std::u16string &path)
{
    const fs::MetaData data = fs::metaData(path);
    return data.exists && data.isFile;
}

// qpluginloader.cpp locatePlugin, with the application's directory as the only library path.
std::u16string locatePlugin(const std::u16string &name)
{
    const std::u16string fileName = fs::fromNativeSeparators(name);
    const bool isAbsolute = fs::isAbsolute(fileName);
    if (isAbsolute && isFile(fileName))
        return fs::cleanPath(fileName); // Qt: canonicalFilePath()

    std::vector<std::u16string> prefixes{std::u16string()};
    std::vector<std::u16string> suffixes{std::u16string()};
#ifdef _WIN32
    suffixes.push_back(u".dll");
#else
    prefixes.push_back(u"lib");
    suffixes.push_back(u".so");
#endif

    // split up "subdir/filename"
    const std::size_t slash = fileName.rfind(u'/');
    const std::u16string baseName = slash == std::u16string::npos ? fileName : fileName.substr(slash + 1);
    const std::u16string basePath = isAbsolute || slash == std::u16string::npos ? std::u16string()
                                                                                : fileName.substr(0, slash + 1);

    std::vector<std::u16string> paths;
    if (isAbsolute) {
        paths.push_back(fileName.substr(0, slash));
    } else {
        const QString appDir = qtwrapper::applicationDirPath();
        std::u16string dir;
        for (int i = 0; i < appDir.size(); ++i)
            dir.push_back(appDir[i].unicode());
        if (!dir.empty())
            paths.push_back(dir);
    }

    for (const std::u16string &path : paths) {
        for (const std::u16string &prefix : prefixes) {
            for (const std::u16string &suffix : suffixes) {
                const std::u16string fn = path + u'/' + basePath + prefix + baseName + suffix;
                if (isFile(fn))
                    return fn;
            }
        }
    }
    return std::u16string();
}

} // namespace

QPluginLoader::QPluginLoader() = default;

QPluginLoader::QPluginLoader(const QString &fileName)
{
    setFileName(fileName);
}

QPluginLoader::~QPluginLoader()
{
    if (d)
        d->release();
}

void *QPluginLoader::instance()
{
    if (!isLoaded() && !load())
        return nullptr;
    return d->pluginInstance();
}

bool QPluginLoader::load()
{
    if (!d || d->fileName.empty())
        return false;
    if (did_load)
        return d->isPluginLoaded();
    if (d->pluginState == QLibraryPrivate::IsNotAPlugin)
        return false;
    did_load = true;
    return d->loadPlugin() != nullptr;
}

bool QPluginLoader::unload()
{
    if (did_load) {
        did_load = false;
        return d->unload();
    }
    if (d) {
        std::lock_guard<std::recursive_mutex> locker(d->mutex);
        d->errorString = u"The plugin was not loaded.";
    }
    return false;
}

bool QPluginLoader::isLoaded() const
{
    return d && d->isPluginLoaded();
}

void QPluginLoader::setFileName(const QString &fileName)
{
    if (d) {
        d->release();
        d = nullptr;
        did_load = false;
    }
    const std::u16string fn = locatePlugin(fileName.d);
    d = QLibraryPrivate::findOrCreate(fn);
    d->setPreventUnload();
}

QString QPluginLoader::fileName() const
{
    QString result;
    if (d)
        result.d = d->fileName;
    return result;
}

QString QPluginLoader::errorString() const
{
    QString str;
    if (d)
        str.d = d->errorStringValue();
    return str.isEmpty() ? QString("Unknown error") : str;
}
