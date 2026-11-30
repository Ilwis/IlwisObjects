#pragma once
// IWYU pragma: private, include <QFileInfo>

#include "qglobal.h"
#include "qdatetime.h"
#include "qfile.h"
#include "qstring.h"

#include <string>
#include <vector>

class QDir;

// Drop-in replacement for the subset of Qt 5.12's QFileInfo used by IlwisObjects. As in Qt, the
// file attributes are read from disk once, on first use, and then cached for this object.
// Not supported: Qt resource paths (":/..."), and on Windows the resolving of ".lnk" shortcuts.
class KERNELSHARED_EXPORT QFileInfo
{
public:
    // No file: filePath() is empty and exists() is false.
    QFileInfo() = default;
    QFileInfo(const QString &file);
    QFileInfo(const QFile &file);
    // dir.filePath(file): file is relative to dir, unless file is absolute.
    QFileInfo(const QDir &dir, const QString &file);
    QFileInfo(const QFileInfo &fileinfo) = default;
    QFileInfo(QFileInfo &&other) noexcept = default;
    QFileInfo &operator=(const QFileInfo &fileinfo) = default;
    QFileInfo &operator=(QFileInfo &&other) noexcept = default;

    // Makes this a QFileInfo for file, as QFileInfo(file); cached attributes are dropped.
    void setFile(const QString &file);

    // The name as given (relative or absolute), with '/' separators.
    QString filePath() const;
    // The absolute path including the file name; on Unix a trailing '/' is kept (as in Qt).
    // Empty for an empty file name.
    QString absoluteFilePath() const;
    // The directory part of absoluteFilePath().
    QString absolutePath() const;
    // The directory part of the name as given (not made absolute): "a/b" for "a/b/c.txt", "." for
    // "c.txt"; empty for an empty name.
    QString path() const;
    // The name without the path ("" for a name ending in '/').
    QString fileName() const;
    // fileName() up to its first '.' (so ".bashrc" gives "").
    QString baseName() const;
    // fileName() after its last '.' ("archive.tar.gz" gives "gz"); empty if there is no '.'.
    QString suffix() const;
    // The directory of the (possibly relative) path; QDir(".") if there is none.
    QDir dir() const;
    // The directory of absoluteFilePath(), as QDir(absolutePath()).
    QDir absoluteDir() const;

    // Whether the name is absolute: on Windows "c:/..." or "//server/...", elsewhere "/..."
    // (the file need not exist).
    bool isAbsolute() const;
    // Whether the name is "/" or, on Windows, a drive root ("c:/", which must also exist, as in
    // Qt) or a bare UNC server ("//server").
    bool isRoot() const;

    // When the file was last changed, in local time; invalid if it does not exist.
    QDateTime lastModified() const;
    // Qt 5's created(), in local time; invalid if the file does not exist. Windows: when the file
    // was created. Unix: when its metadata last changed (Qt 5 gives the birth time where statx()
    // provides it, and otherwise this).
    QDateTime created() const;
    // The size in bytes; 0 if the file does not exist (Qt: also for a directory on Windows).
    qint64 size() const;

    bool exists() const;
    bool isFile() const;
    bool isDir() const;
    // Unix: the name starts with '.'. Windows: the hidden attribute.
    bool isHidden() const;
    // Unix: access(). Windows (without NTFS permission lookup, Qt's default): the file exists /
    // is not read-only; executable means a directory or a .exe, .com, .bat, .pif or .cmd file.
    bool isReadable() const;
    bool isWritable() const;
    bool isExecutable() const;

    static bool exists(const QString &file);

private:
    friend class QDir;

    struct Attributes
    {
        bool fetched = false;
        bool exists = false;
        bool isFile = false;
        bool isDir = false;
        bool isSymLink = false;
        bool isHidden = false;
        bool isReadable = false;
        bool isWritable = false;
        bool isExecutable = false;
        long long size = 0;
        long long modificationTime = 0;
        long long creationTime = 0;
    };
    const Attributes &attributes() const;

    std::u16string m_path;  // with '/' separators
    bool m_empty = true;    // Qt's isDefaultConstructed: constructed with an empty name
    mutable Attributes m_attributes;
};

// Stands in for QFileInfoList (QList<QFileInfo>).
using QFileInfoList = std::vector<QFileInfo>;

// So that dir() can be used with only <QFileInfo> included.
#include "qdir.h"
