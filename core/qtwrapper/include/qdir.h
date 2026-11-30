#pragma once
// IWYU pragma: private, include <QDir>

#include "qfileinfo.h"
#include "qflags.h"
#include "qglobal.h"
#include "qstring.h"
#include "qstringlist.h"

#include <memory>
#include <string>
#include <vector>

// Drop-in replacement for the subset of Qt 5.12's QDir used by IlwisObjects. A QDir has Qt's
// default name filter "*" and sorting Name | IgnoreCase (these cannot be changed here) and the
// filter AllEntries (see setFilter()). As in Qt, the entry list with the QDir's own settings (used
// by count()) is read once and then cached for this object (and its copies made afterwards).
class KERNELSHARED_EXPORT QDir
{
public:
    enum Filter {
        Dirs = 0x001,
        Files = 0x002,
        Drives = 0x004,
        NoSymLinks = 0x008,
        AllEntries = Dirs | Files | Drives,
        TypeMask = 0x00f,

        Readable = 0x010,
        Writable = 0x020,
        Executable = 0x040,
        PermissionMask = 0x070,

        Modified = 0x080,
        Hidden = 0x100,
        System = 0x200,

        AccessMask = 0x3F0,

        AllDirs = 0x400,
        CaseSensitive = 0x800,
        NoDot = 0x2000,
        NoDotDot = 0x4000,
        NoDotAndDotDot = NoDot | NoDotDot,

        NoFilter = -1
    };
    Q_DECLARE_FLAGS(Filters, Filter)

    enum SortFlag {
        Name = 0x00,
        Time = 0x01,
        Size = 0x02,
        Unsorted = 0x03,
        SortByMask = 0x03,

        DirsFirst = 0x04,
        Reversed = 0x08,
        IgnoreCase = 0x10,
        DirsLast = 0x20,
        LocaleAware = 0x40,
        Type = 0x80,
        NoSort = -1
    };
    Q_DECLARE_FLAGS(SortFlags, SortFlag)

    // As in Qt: native separators become '/', a trailing '/' is dropped (not from "/" or "C:/"),
    // and an empty path means ".".
    QDir(const QString &path = QString());
    QDir(const QDir &dir) = default;
    QDir &operator=(const QDir &dir) = default;

    QString path() const;
    // The path made absolute and cleaned (cached after the first call, as in Qt).
    QString absolutePath() const;
    // The last part of the path ("" for "/").
    QString dirName() const;
    // fileName in this directory, without checking or cleaning; an absolute fileName as it is.
    QString filePath(const QString &fileName) const;

    // The entries, filtered and sorted. NoFilter / NoSort mean the defaults (AllEntries, and
    // Name | IgnoreCase); "." and ".." are included unless NoDot / NoDotDot is given. Name
    // filters are wildcards ('*', '?', "[abc]", "[!abc]"), case-insensitive unless CaseSensitive.
    // Entry paths are path() + "/" + name. Empty if the directory cannot be read.
    QStringList entryList(const QStringList &nameFilters, Filters filters = NoFilter, SortFlags sort = NoSort) const;
    QStringList entryList(Filters filters = NoFilter, SortFlags sort = NoSort) const;
    QFileInfoList entryInfoList(const QStringList &nameFilters, Filters filters = NoFilter, SortFlags sort = NoSort) const;
    QFileInfoList entryInfoList(Filters filters = NoFilter, SortFlags sort = NoSort) const;
    // The number of entries in entryList() (so including "." and ".." unless the filter excludes
    // them).
    uint count() const;

    // The filter entryList() and entryInfoList() use when called with NoFilter (default
    // AllEntries). Setting it clears the cached entry list of this QDir (not of earlier copies).
    Filters filter() const;
    void setFilter(Filters filters);

    // Whether the directory exists (checked on every call).
    bool exists() const;
    // Whether the file or directory name (relative to this directory, or absolute) exists.
    bool exists(const QString &name) const;
    // Creates the subdirectory dirName (not its parents); false if it already exists.
    bool mkdir(const QString &dirName) const;
    // Creates dirPath (relative to this directory, or absolute) with all missing parents; also
    // true if it already exists as a directory.
    bool mkpath(const QString &dirPath) const;
    // Removes the file fileName.
    bool remove(const QString &fileName);

    // Separators normalized to '/', "." and ".." resolved as far as possible, duplicate and
    // trailing slashes removed (Qt's QDir::cleanPath).
    static QString cleanPath(const QString &path);
    // The process's current directory, with '/' separators (and an uppercase drive letter).
    static QString currentPath();
    // The system's temporary directory, with '/' separators and no trailing one: on Windows
    // GetTempPath() as a long name (uppercase drive letter, "C:/tmp" if none), elsewhere $TMPDIR
    // or "/tmp", cleaned.
    static QString tempPath();
    // The root directories: on Windows the drives that are ready ("C:/", ...; an empty CD drive
    // is left out), elsewhere just "/".
    static QFileInfoList drives();

private:
    struct Cache
    {
        std::u16string absolutePath;
        bool listed = false;
        QFileInfoList infos;
        QStringList names;
    };

    QFileInfoList list(const QStringList &nameFilters, Filters filters, SortFlags sort) const;
    const Cache &defaultList() const;

    std::u16string m_path;
    Filters m_filters = AllEntries;
    // Shared between copies, like Qt's implicitly shared QDirPrivate.
    std::shared_ptr<Cache> m_cache = std::make_shared<Cache>();
};

Q_DECLARE_OPERATORS_FOR_FLAGS(QDir::Filters)
Q_DECLARE_OPERATORS_FOR_FLAGS(QDir::SortFlags)
