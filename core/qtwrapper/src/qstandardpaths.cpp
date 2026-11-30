#include "qstandardpaths.h"

#include "qfileinfo.h"

#include <string>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <knownfolders.h>
#include <shlobj.h>
#include <vector>
#else
#include <cerrno>
#include <cstdlib>
#endif

namespace {

#ifdef _WIN32

QString fromWide(const wchar_t *s, std::size_t len)
{
    QString result;
    for (std::size_t i = 0; i < len; ++i)
        result += QChar(static_cast<char16_t>(s[i]));
    return result;
}

// QCoreApplicationPrivate::appName on Windows: QFileInfo(qAppFileName()).baseName().
QString applicationName()
{
    std::vector<wchar_t> buffer(MAX_PATH);
    for (;;) {
        const DWORD n = GetModuleFileNameW(nullptr, buffer.data(), static_cast<DWORD>(buffer.size()));
        if (n == 0)
            return QString();
        if (n < buffer.size()) {
            QString path = fromWide(buffer.data(), n);
            path.replace(QChar(u'\\'), QChar(u'/'));
            return QFileInfo(path).baseName();
        }
        buffer.resize(buffer.size() * 2);
    }
}

// sHGetKnownFolderPath, with '/' separators.
QString knownFolder(const GUID &id)
{
    PWSTR path = nullptr;
    QString result;
    if (SUCCEEDED(SHGetKnownFolderPath(id, KF_FLAG_DONT_VERIFY, nullptr, &path)) && path)
        result = fromWide(path, wcslen(path));
    CoTaskMemFree(path);
    result.replace(QChar(u'\\'), QChar(u'/'));
    return result;
}

#else

// QCoreApplicationPrivate::appName elsewhere: argv[0] after its last '/'.
QString applicationName()
{
#if defined(__GLIBC__)
    return QString::fromLocal8Bit(program_invocation_short_name);
#else
    return QString();
#endif
}

QString environment(const char *name)
{
    const char *value = std::getenv(name);
    return value ? QString::fromLocal8Bit(value) : QString();
}

// QFileSystemEngine::homePath: $HOME, else the root.
QString homePath()
{
    QString home = environment("HOME");
    if (home.isEmpty())
        home = QString("/");
    return home;
}

#endif

// appendOrganizationAndApp, without an organization name (IlwisObjects sets none).
void appendApp(QString &path)
{
    static const QString app = applicationName();
    if (!app.isEmpty())
        path += QChar(u'/') + app;
}

} // namespace

#ifdef _WIN32

// QStandardPaths::writableLocation of qstandardpaths_win.cpp.
QString QStandardPaths::writableLocation(StandardLocation type)
{
    QString result;
    switch (type) {
    case CacheLocation:
        result = knownFolder(FOLDERID_LocalAppData);
        if (!result.isEmpty()) {
            appendApp(result);
            result += QString("/cache");
        }
        break;
    case GenericCacheLocation:
        result = knownFolder(FOLDERID_LocalAppData);
        if (!result.isEmpty())
            result += QString("/cache");
        break;
    case DataLocation: // = AppLocalDataLocation
    case ConfigLocation:
    case AppConfigLocation:
        result = knownFolder(FOLDERID_LocalAppData);
        if (!result.isEmpty())
            appendApp(result);
        break;
    case AppDataLocation:
        result = knownFolder(FOLDERID_RoamingAppData);
        if (!result.isEmpty())
            appendApp(result);
        break;
    case GenericDataLocation:
    case GenericConfigLocation:
        result = knownFolder(FOLDERID_LocalAppData);
        break;
    default:
        break;
    }
    return result;
}

#else

// QStandardPaths::writableLocation of qstandardpaths_unix.cpp.
QString QStandardPaths::writableLocation(StandardLocation type)
{
    switch (type) {
    case CacheLocation:
    case GenericCacheLocation: {
        QString xdgCacheHome = environment("XDG_CACHE_HOME");
        if (xdgCacheHome.isEmpty())
            xdgCacheHome = homePath() + QString("/.cache");
        if (type == CacheLocation)
            appendApp(xdgCacheHome);
        return xdgCacheHome;
    }
    case AppDataLocation:
    case DataLocation: // = AppLocalDataLocation
    case GenericDataLocation: {
        QString xdgDataHome = environment("XDG_DATA_HOME");
        if (xdgDataHome.isEmpty())
            xdgDataHome = homePath() + QString("/.local/share");
        if (type != GenericDataLocation)
            appendApp(xdgDataHome);
        return xdgDataHome;
    }
    case ConfigLocation:
    case GenericConfigLocation:
    case AppConfigLocation: {
        QString xdgConfigHome = environment("XDG_CONFIG_HOME");
        if (xdgConfigHome.isEmpty())
            xdgConfigHome = homePath() + QString("/.config");
        if (type == AppConfigLocation)
            appendApp(xdgConfigHome);
        return xdgConfigHome;
    }
    default:
        return QString();
    }
}

#endif
