#include "qdir.h"
#include "qfilesystem_p.h"
#include "qlocal8bit_p.h"
#include "qregularexpression.h"
#include "qunicode_p.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <iostream>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace fs = qtwrapper::fs;

namespace {

#ifdef _WIN32
// qdir.cpp drivePrefixLength: the "C:" or "//server/share" part of a path.
std::size_t drivePrefixLength(const std::u16string &path)
{
    const std::size_t size = path.size();
    std::size_t drive = 2;
    if (size > 1 && path[1] == u':') {
        const char16_t c = path[0];
        if (!((c >= u'a' && c <= u'z') || (c >= u'A' && c <= u'Z')))
            return 0;
    } else if (path.compare(0, 2, u"//") == 0) {
        for (int i = 2; i-- > 0;) { // scan two path fragments
            while (drive < size && path[drive] == u'/')
                ++drive;
            if (drive >= size) {
                std::string native = qtwrapper::utf16ToUtf8(path);
                std::replace(native.begin(), native.end(), '/', '\\');
                std::cerr << "Base directory starts with neither a drive nor a UNC share: " << native << "\n";
                return 0;
            }
            while (drive < size && path[drive] != u'/')
                ++drive;
        }
    } else {
        return 0;
    }
    return drive;
}
#endif

// qdir.cpp treatAsAbsolute
bool treatAsAbsolute(const std::u16string &path)
{
    const std::u16string internal = fs::fromNativeSeparators(path);
    return (internal.find(u':') != std::u16string::npos && !fs::isRelative(internal)) || fs::isAbsolute(internal);
}

// QRegularExpression::wildcardToRegularExpression (Qt 5.15), already anchored.
std::u16string wildcardToRegularExpression(const std::u16string &wc)
{
#ifdef _WIN32
    const char16_t nativePathSeparator = u'\\';
    const char16_t *const starEscape = u"[^/\\\\]*";
    const char16_t *const questionMarkEscape = u"[^/\\\\]";
#else
    const char16_t nativePathSeparator = u'/';
    const char16_t *const starEscape = u"[^/]*";
    const char16_t *const questionMarkEscape = u"[^/]";
#endif
    const auto anchored = [](const std::u16string &rx) { return u"\\A(?:" + rx + u")\\z"; };

    std::u16string rx;
    std::size_t i = 0;
    const std::size_t wclen = wc.size();
    while (i < wclen) {
        const char16_t c = wc[i++];
        switch (c) {
        case u'*':
            rx += starEscape;
            break;
        case u'?':
            rx += questionMarkEscape;
            break;
#ifdef _WIN32
        case u'\\':
        case u'/':
            rx += u"[/\\\\]";
            break;
#else
        case u'\\':
#endif
        case u'$':
        case u'(':
        case u')':
        case u'+':
        case u'.':
        case u'^':
        case u'{':
        case u'|':
        case u'}':
            rx.push_back(u'\\');
            rx.push_back(c);
            break;
        case u'[':
            rx.push_back(c);
            // the [!abc] and [!a-c] syntax
            if (i < wclen) {
                if (wc[i] == u'!') {
                    rx.push_back(u'^');
                    ++i;
                }
                if (i < wclen && wc[i] == u']')
                    rx.push_back(wc[i++]);
                while (i < wclen && wc[i] != u']') {
                    // a path separator in a character class makes the expression invalid
                    if (wc[i] == u'/' || wc[i] == nativePathSeparator)
                        return anchored(rx);
                    if (wc[i] == u'\\')
                        rx.push_back(u'\\');
                    rx.push_back(wc[i++]);
                }
            }
            break;
        default:
            rx.push_back(c);
            break;
        }
    }
    return anchored(rx);
}

// Approximates QString::toLower with the simple (one-to-one) case mapping.
std::u16string toLower(const std::u16string &s)
{
    std::u16string result = s;
    for (char16_t &c : result)
        c = static_cast<char16_t>(qtwrapper::toLower(c));
    return result;
}

int compare(const std::u16string &a, const std::u16string &b)
{
    return a.compare(b);
}

// QString::localeAwareCompare: the user's locale on Windows, strcoll elsewhere.
int localeAwareCompare(const std::u16string &a, const std::u16string &b)
{
#ifdef _WIN32
    const std::wstring wa(a.begin(), a.end());
    const std::wstring wb(b.begin(), b.end());
    switch (CompareStringEx(LOCALE_NAME_USER_DEFAULT, 0, wa.c_str(), static_cast<int>(wa.size()), wb.c_str(),
                            static_cast<int>(wb.size()), nullptr, nullptr, 0)) {
    case CSTR_LESS_THAN:
        return -1;
    case CSTR_GREATER_THAN:
        return 1;
    default:
        return 0;
    }
#else
    return std::strcoll(qtwrapper::utf16ToUtf8(a).c_str(), qtwrapper::utf16ToUtf8(b).c_str());
#endif
}

std::u16string suffix(const std::u16string &fileName)
{
    const std::size_t dot = fileName.rfind(u'.');
    return dot == std::u16string::npos ? std::u16string() : fileName.substr(dot + 1);
}

bool containsStar(const QStringList &filters)
{
    return std::any_of(filters.begin(), filters.end(), [](const QString &f) { return f == "*"; });
}

bool equal(const QStringList &a, const QStringList &b)
{
    return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin());
}

const QDir::SortFlags defaultSort = QDir::SortFlags(QDir::Name | QDir::IgnoreCase);
const QStringList defaultNameFilters{QString("*")};

} // namespace

// QDirPrivate::setPath
QDir::QDir(const QString &path)
{
    std::u16string p = fs::fromNativeSeparators(path.d.empty() ? std::u16string(u".") : path.d);
    if (p.size() > 1 && p.back() == u'/'
#ifdef _WIN32
        && !(p.size() == 3 && p[1] == u':' && ((p[0] >= u'a' && p[0] <= u'z') || (p[0] >= u'A' && p[0] <= u'Z')))
#endif
    )
        p.pop_back();
    m_path = std::move(p);
}

QString QDir::path() const
{
    QString result;
    result.d = m_path;
    return result;
}

// QDirPrivate::resolveAbsoluteEntry
QString QDir::absolutePath() const
{
    if (m_cache->absolutePath.empty()) {
        if (!fs::isRelative(m_path) && fs::isClean(m_path))
            m_cache->absolutePath = m_path;
        else
            m_cache->absolutePath = fs::cleanPath(fs::absoluteName(m_path));
    }
    QString result;
    result.d = m_cache->absolutePath;
    return result;
}

QString QDir::dirName() const
{
    QString result;
    result.d = fs::fileName(m_path);
    return result;
}

QString QDir::filePath(const QString &fileName) const
{
    if (treatAsAbsolute(fileName.d))
        return fileName;
    if (fileName.d.empty())
        return path();

    QString result;
#ifdef _WIN32
    if (fileName.d[0] == u'/' || fileName.d[0] == u'\\') {
        // absolute except for the drive ("\blah", not "c:\blah")
        const std::size_t drive = drivePrefixLength(m_path);
        result.d = drive > 0 ? m_path.substr(0, drive) + fileName.d : fileName.d;
        return result;
    }
#endif
    if (m_path.empty() || m_path.back() == u'/')
        result.d = m_path + fileName.d;
    else
        result.d = m_path + u'/' + fileName.d;
    return result;
}

// QDirIterator (flat) with QDirIteratorPrivate::matchesFilters, then QDirPrivate::sortFileList.
QFileInfoList QDir::list(const QStringList &nameFilters, Filters filters, SortFlags sort) const
{
    if (filters == NoFilter) // a QDir whose filter was set to NoFilter
        filters = AllEntries;

    // name filters as case-(in)sensitive regular expressions; a "*" means no name filtering
    std::vector<QRegularExpression> nameRegExps;
    if (!containsStar(nameFilters)) {
        for (const QString &filter : nameFilters) {
            QString pattern;
            pattern.d = (filters & CaseSensitive) ? std::u16string() : std::u16string(u"(?i)");
            pattern.d += wildcardToRegularExpression(filter.d);
            nameRegExps.emplace_back(pattern);
        }
    }
    const bool hasNameFilters = !containsStar(nameFilters) && nameFilters.size() > 0;

    const std::u16string dirPath = m_path.empty() || m_path.back() == u'/' ? m_path : m_path + u'/';
    QFileInfoList entries;
    for (const std::u16string &name : fs::directoryEntries(m_path)) {
        if (name.empty())
            continue;
        QString entryPath;
        entryPath.d = dirPath + name;
        QFileInfo fi(entryPath);
        const QFileInfo::Attributes &a = fi.attributes();

        // . and ..
        const bool dotOrDotDot = name == u"." || name == u"..";
        if ((filters & NoDot) && name == u".")
            continue;
        if ((filters & NoDotDot) && name == u"..")
            continue;

        // name filters, which directories skip with AllDirs
        if (hasNameFilters && !((filters & AllDirs) && a.isDir)) {
            QString fileName;
            fileName.d = name;
            const bool matched = std::any_of(nameRegExps.begin(), nameRegExps.end(),
                                             [&](const QRegularExpression &re) { return fileName.contains(re); });
            if (!matched)
                continue;
        }

        // symbolic links: a broken one stays only when System files are requested
        const bool includeSystem = (filters & System) != 0;
        if ((filters & NoSymLinks) && a.isSymLink && (!includeSystem || a.exists))
            continue;

        if (!(filters & Hidden) && !dotOrDotDot && a.isHidden)
            continue;

        // system files: neither file, directory nor link, or a broken link
        if (!includeSystem && (!(a.isFile || a.isDir || a.isSymLink) || (!a.exists && a.isSymLink)))
            continue;

        if (!(filters & (Dirs | AllDirs)) && a.isDir)
            continue;
        if (!(filters & Files) && a.isFile)
            continue;

        // permissions, when some but not all are asked for
        const int permissions = filters & PermissionMask;
        if (permissions && permissions != PermissionMask
            && (((filters & Readable) && !a.isReadable) || ((filters & Writable) && !a.isWritable)
                || ((filters & Executable) && !a.isExecutable)))
            continue;

        entries.push_back(std::move(fi));
    }

    if (entries.size() > 1 && (sort & SortByMask) != Unsorted) {
        // QDirSortItemComparator
        const int flags = sort;
        const bool ignoreCase = (flags & IgnoreCase) != 0;
        const bool localeAware = (flags & LocaleAware) != 0;
        const int sortBy = (flags & SortByMask) | (flags & Type);
        std::sort(entries.begin(), entries.end(), [&](const QFileInfo &f1, const QFileInfo &f2) {
            const QFileInfo::Attributes &a1 = f1.attributes();
            const QFileInfo::Attributes &a2 = f2.attributes();
            if ((flags & DirsFirst) && a1.isDir != a2.isDir)
                return a1.isDir;
            if ((flags & DirsLast) && a1.isDir != a2.isDir)
                return !a1.isDir;

            long long r = 0;
            if (sortBy == Time) {
                r = a2.modificationTime - a1.modificationTime; // newest first
            } else if (sortBy == Size) {
                r = a2.size - a1.size; // largest first
            } else if (sortBy == Type) {
                std::u16string s1 = suffix(fs::fileName(f1.m_path));
                std::u16string s2 = suffix(fs::fileName(f2.m_path));
                if (ignoreCase) {
                    s1 = toLower(s1);
                    s2 = toLower(s2);
                }
                r = localeAware ? localeAwareCompare(s1, s2) : compare(s1, s2);
            }
            if (r == 0 && sortBy != Unsorted) {
                std::u16string n1 = fs::fileName(f1.m_path);
                std::u16string n2 = fs::fileName(f2.m_path);
                if (ignoreCase) {
                    n1 = toLower(n1);
                    n2 = toLower(n2);
                }
                r = localeAware ? localeAwareCompare(n1, n2) : compare(n1, n2);
            }
            return (flags & Reversed) ? r > 0 : r < 0;
        });
    }
    return entries;
}

// QDirPrivate::initFileLists: the list with the QDir's own settings, read once.
const QDir::Cache &QDir::defaultList() const
{
    if (!m_cache->listed) {
        m_cache->infos = list(defaultNameFilters, m_filters, defaultSort);
        for (const QFileInfo &fi : m_cache->infos)
            m_cache->names.append(fi.fileName());
        m_cache->listed = true;
    }
    return *m_cache;
}

QStringList QDir::entryList(const QStringList &nameFilters, Filters filters, SortFlags sort) const
{
    if (filters == NoFilter)
        filters = m_filters;
    if (sort == NoSort)
        sort = defaultSort;
    if (filters == m_filters && sort == defaultSort && equal(nameFilters, defaultNameFilters))
        return defaultList().names;

    QStringList names;
    for (const QFileInfo &fi : list(nameFilters, filters, sort))
        names.append(fi.fileName());
    return names;
}

QStringList QDir::entryList(Filters filters, SortFlags sort) const
{
    return entryList(defaultNameFilters, filters, sort);
}

QFileInfoList QDir::entryInfoList(const QStringList &nameFilters, Filters filters, SortFlags sort) const
{
    if (filters == NoFilter)
        filters = m_filters;
    if (sort == NoSort)
        sort = defaultSort;
    if (filters == m_filters && sort == defaultSort && equal(nameFilters, defaultNameFilters))
        return defaultList().infos;
    return list(nameFilters, filters, sort);
}

QFileInfoList QDir::entryInfoList(Filters filters, SortFlags sort) const
{
    return entryInfoList(defaultNameFilters, filters, sort);
}

uint QDir::count() const
{
    return static_cast<uint>(defaultList().names.size());
}

bool QDir::exists() const
{
    const fs::MetaData data = fs::metaData(m_path);
    return data.exists && data.isDir;
}

bool QDir::exists(const QString &name) const
{
    if (name.d.empty()) {
        std::cerr << "QDir::exists: Empty or null file name\n";
        return false;
    }
    return QFileInfo::exists(filePath(name));
}

bool QDir::mkdir(const QString &dirName) const
{
    if (dirName.d.empty()) {
        std::cerr << "QDir::mkdir: Empty or null file name\n";
        return false;
    }
    return fs::createDirectory(fs::fromNativeSeparators(filePath(dirName).d));
}

bool QDir::mkpath(const QString &dirPath) const
{
    if (dirPath.d.empty()) {
        std::cerr << "QDir::mkpath: Empty or null file name\n";
        return false;
    }
    return fs::createDirectory(fs::fromNativeSeparators(filePath(dirPath).d), true);
}

QDir::Filters QDir::filter() const
{
    return m_filters;
}

// QDirPrivate::clearFileLists, after detaching (copies keep their lists).
void QDir::setFilter(Filters filters)
{
    auto cache = std::make_shared<Cache>();
    cache->absolutePath = m_cache->absolutePath;
    m_cache = std::move(cache);
    m_filters = filters;
}

bool QDir::remove(const QString &fileName)
{
    if (fileName.d.empty()) {
        std::cerr << "QDir::remove: Empty or null file name\n";
        return false;
    }
    return QFile::remove(filePath(fileName));
}

QString QDir::cleanPath(const QString &path)
{
    QString result;
    result.d = fs::cleanPath(path.d);
    return result;
}

QString QDir::currentPath()
{
    QString result;
    result.d = fs::currentPath();
    return result;
}

// QFileSystemEngine::tempPath
QString QDir::tempPath()
{
    QString result;
#ifdef _WIN32
    wchar_t tempPath[MAX_PATH];
    const DWORD len = ::GetTempPathW(MAX_PATH, tempPath);
    std::u16string ret;
    if (len) { // GetTempPath() can return short names, expand
        wchar_t longTempPath[MAX_PATH];
        const DWORD longLen = ::GetLongPathNameW(tempPath, longTempPath, MAX_PATH);
        const wchar_t *src = longLen && longLen < MAX_PATH ? longTempPath : tempPath;
        ret.assign(src, src + (longLen && longLen < MAX_PATH ? longLen : len));
    }
    while (!ret.empty() && ret.back() == u'\\')
        ret.pop_back();
    ret = fs::fromNativeSeparators(std::move(ret));
    if (ret.empty())
        ret = u"C:/tmp";
    else if (ret.size() >= 2 && ret[1] == u':' && ret[0] >= u'a' && ret[0] <= u'z')
        ret[0] = static_cast<char16_t>(ret[0] - u'a' + u'A'); // force upper-case drive letters
    result.d = std::move(ret);
#else
    const char *tmpdir = std::getenv("TMPDIR");
    QString temp = tmpdir && *tmpdir ? QString::fromLocal8Bit(tmpdir) : QString("/tmp");
    result = cleanPath(temp);
#endif
    return result;
}

// QFSFileEngine::drives
QFileInfoList QDir::drives()
{
    QFileInfoList ret;
#ifdef _WIN32
    // no "insert a disk" dialogs for empty removable drives
    const UINT oldErrorMode = ::SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOOPENFILEERRORBOX);
    DWORD driveBits = ::GetLogicalDrives() & 0x3ffffff;
    wchar_t driveName[] = L"A:\\";
    while (driveBits) {
        if (driveBits & 1) {
            // isDriveReady: removable and CD drives only if they hold a volume
            const UINT driveType = ::GetDriveTypeW(driveName);
            DWORD fileSystemFlags = 0;
            const bool ready = (driveType != DRIVE_REMOVABLE && driveType != DRIVE_CDROM)
                               || ::GetVolumeInformationW(driveName, nullptr, 0, nullptr, nullptr,
                                                          &fileSystemFlags, nullptr, 0) == TRUE;
            if (ready) {
                QString root;
                root.d = {static_cast<char16_t>(driveName[0]), u':', u'/'};
                ret.push_back(QFileInfo(root));
            }
        }
        ++driveName[0];
        driveBits >>= 1;
    }
    ::SetErrorMode(oldErrorMode);
#else
    ret.push_back(QFileInfo(QString("/"))); // QFileSystemEngine::rootPath()
#endif
    return ret;
}
