#include "qfileinfo.h"
#include "qfilesystem_p.h"

namespace fs = qtwrapper::fs;

QFileInfo::QFileInfo(const QString &file)
    : m_path(fs::fromNativeSeparators(file.d)),
      m_empty(file.d.empty())
{
}

QFileInfo::QFileInfo(const QFile &file)
    : QFileInfo(file.fileName())
{
}

QFileInfo::QFileInfo(const QDir &dir, const QString &file)
    : QFileInfo(dir.filePath(file))
{
}

void QFileInfo::setFile(const QString &file)
{
    *this = QFileInfo(file);
}

QString QFileInfo::filePath() const
{
    QString result;
    if (!m_empty)
        result.d = m_path;
    return result;
}

bool QFileInfo::isAbsolute() const
{
    return fs::isAbsolute(m_path);
}

bool QFileInfo::isRoot() const
{
    if (m_empty || !fs::isRoot(m_path))
        return false;
#ifdef _WIN32
    // For backward compatibility Qt only reports an existing drive as root.
    return exists();
#else
    return true;
#endif
}

QDateTime QFileInfo::lastModified() const
{
    if (m_empty || !exists())
        return QDateTime();
    return QDateTime::fromMSecsSinceEpoch(attributes().modificationTime);
}

QDateTime QFileInfo::created() const
{
    if (m_empty || !exists())
        return QDateTime();
    return QDateTime::fromMSecsSinceEpoch(attributes().creationTime);
}

qint64 QFileInfo::size() const
{
    if (m_empty || !exists())
        return 0;
    return attributes().size;
}

// QFileInfoPrivate::checkAttribute with caching: read once, then keep.
const QFileInfo::Attributes &QFileInfo::attributes() const
{
    if (!m_attributes.fetched) {
        const fs::MetaData data = fs::metaData(m_path);
        m_attributes.fetched = true;
        m_attributes.exists = data.exists;
        m_attributes.isFile = data.isFile;
        m_attributes.isDir = data.isDir;
        m_attributes.isSymLink = data.isSymLink;
        m_attributes.size = data.size;
        m_attributes.modificationTime = data.modificationTime;
        m_attributes.creationTime = data.creationTime;
        m_attributes.isHidden = data.isHidden;
        m_attributes.isReadable = data.isReadable;
        m_attributes.isWritable = data.isWritable;
        m_attributes.isExecutable = data.isExecutable;
    }
    return m_attributes;
}

QString QFileInfo::absoluteFilePath() const
{
    QString result;
    if (!m_empty)
        result.d = fs::absoluteName(m_path);
    return result;
}

// QFileSystemEntry::path; empty for a default-constructed QFileInfo, as in Qt.
QString QFileInfo::path() const
{
    QString result;
    if (!m_empty)
        result.d = fs::path(m_path);
    return result;
}

QString QFileInfo::absolutePath() const
{
    QString result;
    if (!m_empty)
        result.d = fs::path(fs::absoluteName(m_path));
    return result;
}

QString QFileInfo::fileName() const
{
    QString result;
    if (!m_empty)
        result.d = fs::fileName(m_path);
    return result;
}

QString QFileInfo::baseName() const
{
    QString result;
    if (!m_empty)
        result.d = fs::baseName(m_path);
    return result;
}

QString QFileInfo::suffix() const
{
    QString result;
    if (m_empty)
        return result;
    const std::u16string name = fs::fileName(m_path);
    const std::size_t dot = name.rfind(u'.');
    if (dot != std::u16string::npos)
        result.d = name.substr(dot + 1);
    return result;
}

QDir QFileInfo::dir() const
{
    QString path;
    path.d = fs::path(m_path);
    return QDir(path);
}

QDir QFileInfo::absoluteDir() const
{
    return QDir(absolutePath());
}

bool QFileInfo::exists() const
{
    return !m_empty && attributes().exists;
}

bool QFileInfo::isFile() const
{
    return !m_empty && attributes().isFile;
}

bool QFileInfo::isDir() const
{
    return !m_empty && attributes().isDir;
}

bool QFileInfo::isHidden() const
{
    return !m_empty && attributes().isHidden;
}

bool QFileInfo::isReadable() const
{
    return !m_empty && attributes().isReadable;
}

bool QFileInfo::isWritable() const
{
    return !m_empty && attributes().isWritable;
}

bool QFileInfo::isExecutable() const
{
    return !m_empty && attributes().isExecutable;
}

bool QFileInfo::exists(const QString &file)
{
    if (file.d.empty())
        return false;
    return fs::metaData(fs::fromNativeSeparators(file.d)).exists;
}
