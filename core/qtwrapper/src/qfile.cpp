#include "qfile.h"
#include "qfileinfo.h"
#include "qfilesystem_p.h"

#include <algorithm>
#include <cerrno>
#include <iostream>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace {

#ifdef _WIN32

HANDLE toHandle(std::intptr_t handle)
{
    return reinterpret_cast<HANDLE>(handle);
}

#endif

qtwrapper::fs::NativePath nativePath(const QString &name)
{
    return qtwrapper::fs::nativeFilePath(
        std::u16string(reinterpret_cast<const char16_t *>(name.begin()), static_cast<std::size_t>(name.size())));
}

} // namespace

QFile::QFile(const QString &name)
    : m_fileName(name)
{
}

QFile::~QFile()
{
    close();
}

// Mirrors QFile::open, processOpenModeFlags and QFSFileEnginePrivate::nativeOpen.
bool QFile::open(OpenMode mode)
{
    if (isOpen()) {
        std::cerr << "QFile::open: File (" << m_fileName.toStdString() << ") already open\n";
        return false;
    }
    if (mode & (Append | NewOnly))
        mode |= WriteOnly;
    if ((mode & (ReadOnly | WriteOnly)) == 0) {
        std::cerr << "QIODevice::open: File access not specified\n";
        return false;
    }

    m_engine = true;
    if (m_fileName.size() == 0) {
        std::cerr << "QFSFileEngine::open: No file name specified\n";
        return false;
    }
    if ((mode & NewOnly) && (mode & ExistingOnly)) {
        std::cerr << "NewOnly and ExistingOnly are mutually exclusive\n";
        return false;
    }

    // WriteOnly implies Truncate when ReadOnly, Append and NewOnly are not set.
    OpenMode engineMode = mode;
    if ((engineMode & WriteOnly) && !(engineMode & (ReadOnly | Append | NewOnly)))
        engineMode |= Truncate;
    const bool canCreate = (engineMode & WriteOnly) && !(engineMode & ExistingOnly);

#ifdef _WIN32
    DWORD access = 0;
    if (engineMode & ReadOnly)
        access |= GENERIC_READ;
    if (engineMode & WriteOnly)
        access |= GENERIC_WRITE;
    const DWORD disposition = (engineMode & NewOnly) ? CREATE_NEW : canCreate ? OPEN_ALWAYS : OPEN_EXISTING;
    SECURITY_ATTRIBUTES securityAtts = {sizeof(SECURITY_ATTRIBUTES), nullptr, FALSE};
    const HANDLE handle = CreateFileW(nativePath(m_fileName).c_str(), access, FILE_SHARE_READ | FILE_SHARE_WRITE,
                                      &securityAtts, disposition, FILE_ATTRIBUTE_NORMAL, nullptr);
    if (handle == INVALID_HANDLE_VALUE)
        return false;
    if (engineMode & Truncate) {
        LARGE_INTEGER zero{};
        SetFilePointerEx(handle, zero, nullptr, FILE_BEGIN);
        SetEndOfFile(handle);
    }
    if (mode & Append) {
        LARGE_INTEGER zero{};
        SetFilePointerEx(handle, zero, nullptr, FILE_END);
    }
    m_handle = reinterpret_cast<std::intptr_t>(handle);
#else
    int flags = O_RDONLY;
    if ((engineMode & ReadWrite) == ReadWrite)
        flags = O_RDWR;
    else if (engineMode & WriteOnly)
        flags = O_WRONLY;
    flags |= O_CLOEXEC;
    if (canCreate)
        flags |= O_CREAT;
    if (engineMode & Truncate)
        flags |= O_TRUNC;
    if (engineMode & Append)
        flags |= O_APPEND;
    if (engineMode & NewOnly)
        flags |= O_EXCL;

    const qtwrapper::fs::NativePath path = nativePath(m_fileName);
    int fd = -1;
    do {
        fd = ::open(path.c_str(), flags, 0666);
    } while (fd == -1 && errno == EINTR);
    if (fd == -1)
        return false;
    if (!(engineMode & WriteOnly)) {
        // opening a directory for reading succeeds on Unix, but it is not a file
        struct stat st;
        if (::fstat(fd, &st) == 0 && S_ISDIR(st.st_mode)) {
            ::close(fd);
            return false;
        }
    }
    if (mode & Append)
        ::lseek(fd, 0, SEEK_END);
    m_handle = fd;
#endif

    QIODevice::open(mode);
    return true;
}

// QFileDevice::close: flush, then close; nothing happens if the file is not open.
void QFile::close()
{
    if (!isOpen())
        return;
    flush();
    QIODevice::close();
#ifdef _WIN32
    CloseHandle(toHandle(m_handle));
#else
    ::close(static_cast<int>(m_handle));
#endif
    m_handle = -1;
}

// QFileDevice::atEnd for a regular file: no bytes available.
bool QFile::atEnd() const
{
    if (!isOpen())
        return true;
    return size() - m_pos <= 0;
}

// QFileDevice::size: the open file's size, or the size on disk of the named file.
qint64 QFile::size() const
{
    m_engine = true;
#ifdef _WIN32
    if (m_handle != -1) {
        LARGE_INTEGER size{};
        return GetFileSizeEx(toHandle(m_handle), &size) ? size.QuadPart : 0;
    }
    if (m_fileName.size() == 0)
        return 0;
    WIN32_FILE_ATTRIBUTE_DATA data;
    if (!GetFileAttributesExW(nativePath(m_fileName).c_str(), GetFileExInfoStandard, &data))
        return 0;
    return (static_cast<qint64>(data.nFileSizeHigh) << 32) | data.nFileSizeLow;
#else
    struct stat st;
    if (m_handle != -1)
        return ::fstat(static_cast<int>(m_handle), &st) == 0 ? static_cast<qint64>(st.st_size) : 0;
    if (m_fileName.size() == 0)
        return 0;
    return ::stat(nativePath(m_fileName).c_str(), &st) == 0 ? static_cast<qint64>(st.st_size) : 0;
#endif
}

QString QFile::fileName() const
{
    m_engine = true;
    return m_fileName;
}

// QFileDevice::flush: with no write buffer and unbuffered native handles, it only fails when
// Qt's file engine has not been created yet.
bool QFile::flush()
{
    if (!m_engine) {
        std::cerr << "QFileDevice::flush: No file engine. Is IODevice open?\n";
        return false;
    }
    return true;
}

// QFile::exists: asks the file engine (creating it), as QFileInfo does.
bool QFile::exists() const
{
    m_engine = true;
    return QFileInfo::exists(m_fileName);
}

bool QFile::exists(const QString &fileName)
{
    return QFileInfo::exists(fileName);
}

void QFile::setFileName(const QString &name)
{
    if (isOpen()) {
        std::cerr << "QFile::setFileName: File (" << m_fileName.toStdString() << ") already open\n";
        close();
    }
    m_engine = false; // Qt gets a new file engine later
    m_fileName = name;
}

bool QFile::nativeSeek(qint64 pos)
{
    if (m_handle == -1 || pos < 0)
        return false;
#ifdef _WIN32
    LARGE_INTEGER offset;
    offset.QuadPart = pos;
    return SetFilePointerEx(toHandle(m_handle), offset, nullptr, FILE_BEGIN) != 0;
#else
    return ::lseek(static_cast<int>(m_handle), static_cast<off_t>(pos), SEEK_SET) != -1;
#endif
}

// QFileDevice::seek: the engine first, then QIODevice's position.
bool QFile::seek(qint64 pos)
{
    if (!isOpen()) {
        std::cerr << "QFileDevice::seek: IODevice is not open\n";
        return false;
    }
    if (!nativeSeek(pos))
        return false;
    m_pos = pos;
    return true;
}

// QFileDevice::resize with QFSFileEngine::setSize.
bool QFile::resize(qint64 sz)
{
    m_engine = true;
    if (sz < 0)
        return false;
    if (!isOpen()) {
        if (m_fileName.size() == 0)
            return false;
#ifdef _WIN32
        // Qt resizes a closed file by opening it (which creates a missing file).
        QFile file(m_fileName);
        return file.open(ReadWrite) && file.resize(sz);
#else
        return ::truncate(nativePath(m_fileName).c_str(), static_cast<off_t>(sz)) == 0;
#endif
    }
    if (m_pos > sz)
        seek(sz);
#ifdef _WIN32
    if (!nativeSeek(sz))
        return false;
    const bool ok = SetEndOfFile(toHandle(m_handle)) != 0;
    nativeSeek(m_pos);
    return ok;
#else
    return ::ftruncate(static_cast<int>(m_handle), static_cast<off_t>(sz)) == 0;
#endif
}

bool QFile::remove()
{
    if (m_fileName.size() == 0) {
        std::cerr << "QFile::remove: Empty or null file name\n";
        return false;
    }
    close();
    m_engine = true;
    return remove(m_fileName);
}

// QFile::copy: fails if newName exists (Qt does not overwrite); the file is closed first.
bool QFile::copy(const QString &newName)
{
    if (m_fileName.size() == 0) {
        std::cerr << "QFile::copy: Empty or null file name\n";
        return false;
    }
    if (QFile::exists(newName))
        return false; // Qt: "Destination file exists"
    close();
    m_engine = true;
#ifdef _WIN32
    // QFSFileEngine::copy
    return CopyFileW(nativePath(m_fileName).c_str(), nativePath(newName).c_str(), TRUE) != 0;
#else
    // Qt's fallback: the contents block by block, then the source's permissions. (Qt writes a
    // temporary file next to newName and renames it; here newName is created exclusively.)
    const int in = ::open(nativePath(m_fileName).c_str(), O_RDONLY);
    if (in < 0)
        return false;
    struct stat st;
    if (::fstat(in, &st) != 0) {
        ::close(in);
        return false;
    }
    const int out = ::open(nativePath(newName).c_str(), O_WRONLY | O_CREAT | O_EXCL, 0600);
    if (out < 0) {
        ::close(in);
        return false;
    }
    bool ok = true;
    char block[4096];
    for (;;) {
        const ssize_t n = ::read(in, block, sizeof block);
        if (n == 0)
            break;
        if (n < 0 || ::write(out, block, static_cast<std::size_t>(n)) != n) {
            ok = false;
            break;
        }
    }
    ok = ok && ::fchmod(out, st.st_mode & 07777) == 0;
    ::close(in);
    ok = ::close(out) == 0 && ok;
    if (!ok)
        ::unlink(nativePath(newName).c_str());
    return ok;
#endif
}

bool QFile::copy(const QString &fileName, const QString &newName)
{
    return QFile(fileName).copy(newName);
}

bool QFile::remove(const QString &fileName)
{
    if (fileName.size() == 0) {
        std::cerr << "QFile::remove: Empty or null file name\n";
        return false;
    }
#ifdef _WIN32
    return DeleteFileW(nativePath(fileName).c_str()) != 0;
#else
    return ::unlink(nativePath(fileName).c_str()) == 0;
#endif
}

// QFSFileEnginePrivate::nativeRead
qint64 QFile::readData(char *data, qint64 maxSize)
{
    if (maxSize == 0)
        return 0;
    if (m_handle == -1)
        return -1;
#ifdef _WIN32
    // Reading fails with ERROR_NO_SYSTEM_RESOURCES for too large chunks; read 32 MB at a time.
    constexpr qint64 blockSize = 32 * 1024 * 1024;
    qint64 totalRead = 0;
    do {
        const DWORD bytesToRead = static_cast<DWORD>(std::min(blockSize, maxSize - totalRead));
        DWORD bytesRead = 0;
        if (!ReadFile(toHandle(m_handle), data + totalRead, bytesToRead, &bytesRead, nullptr)) {
            if (totalRead == 0)
                return -1;
            break;
        }
        if (bytesRead == 0)
            break;
        totalRead += bytesRead;
    } while (totalRead < maxSize);
    return totalRead;
#else
    qint64 readBytes = 0;
    ssize_t result;
    do {
        result = ::read(static_cast<int>(m_handle), data + readBytes, static_cast<size_t>(maxSize - readBytes));
    } while ((result == -1 && errno == EINTR) || (result > 0 && (readBytes += result) < maxSize));
    return readBytes == 0 && result == -1 ? -1 : readBytes;
#endif
}

// QFSFileEnginePrivate::nativeWrite
qint64 QFile::writeData(const char *data, qint64 maxSize)
{
    if (maxSize == 0)
        return 0;
    if (m_handle == -1)
        return -1;
#ifdef _WIN32
    // Writing fails with ERROR_NO_SYSTEM_RESOURCES for too large chunks; write 32 MB at a time.
    constexpr qint64 blockSize = 32 * 1024 * 1024;
    qint64 totalWritten = 0;
    do {
        const DWORD bytesToWrite = static_cast<DWORD>(std::min(blockSize, maxSize - totalWritten));
        DWORD bytesWritten = 0;
        if (!WriteFile(toHandle(m_handle), data + totalWritten, bytesToWrite, &bytesWritten, nullptr)) {
            if (totalWritten == 0)
                return -1;
            break;
        }
        if (bytesWritten == 0)
            break;
        totalWritten += bytesWritten;
    } while (totalWritten < maxSize);
    return totalWritten;
#else
    qint64 writtenBytes = 0;
    ssize_t result;
    do {
        result = ::write(static_cast<int>(m_handle), data + writtenBytes, static_cast<size_t>(maxSize - writtenBytes));
    } while ((result == -1 && errno == EINTR) || (result > 0 && (writtenBytes += result) < maxSize));
    return writtenBytes == 0 ? -1 : writtenBytes;
#endif
}

std::string QFile::warningContext() const
{
    std::string name = m_fileName.toStdString();
#ifdef _WIN32
    std::replace(name.begin(), name.end(), '/', '\\');
#endif
    return " (QFile, \"" + name + "\")";
}
