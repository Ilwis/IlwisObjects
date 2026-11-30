#pragma once
// IWYU pragma: private, include <QIODevice>

#include "qflags.h"
#include "qglobal.h"

#include <cstddef>
#include <string>
#include <vector>

// Drop-in replacement for the subset of Qt 5.12's QIODevice used by IlwisObjects: the base class
// of QFile, holding the open mode and the read functions built on readData(). No QObject parts
// (signals, parent) and no buffering layer; reading goes straight to readData().
class KERNELSHARED_EXPORT QIODevice
{
public:
    enum OpenModeFlag {
        NotOpen = 0x0000,
        ReadOnly = 0x0001,
        WriteOnly = 0x0002,
        ReadWrite = ReadOnly | WriteOnly,
        Append = 0x0004,
        Truncate = 0x0008,
        Text = 0x0010,
        Unbuffered = 0x0020,
        NewOnly = 0x0040,
        ExistingOnly = 0x0080
    };
    Q_DECLARE_FLAGS(OpenMode, OpenModeFlag)

    virtual ~QIODevice() = default;
    QIODevice(const QIODevice &) = delete;
    QIODevice &operator=(const QIODevice &) = delete;

    virtual bool open(OpenMode mode);
    virtual void close();
    bool isOpen() const { return m_openMode != NotOpen; }
    bool isReadable() const { return (m_openMode & ReadOnly) != 0; }
    bool isWritable() const { return (m_openMode & WriteOnly) != 0; }
    // The current position (bytes from the start); 0 when the device is not open.
    virtual qint64 pos() const { return m_pos; }
    // Moves the position to pos. False, with Qt's warning, if the device is not open or pos is
    // negative. Subclasses check their own limits first, then call this.
    virtual bool seek(qint64 pos);

    // Reads at most maxSize bytes; returns the number read, 0 at the end, -1 on error (with a
    // warning when the device is not open or not readable). In Text mode every '\r' is dropped.
    qint64 read(char *data, qint64 maxSize);
    // Stands in for QByteArray read(qint64 maxSize): at most maxSize bytes; empty at the end and
    // on error (with the warnings of read(char *, qint64)). Difference from Qt: maxSize is not
    // capped at QByteArray's size limit (about 2 GB).
    std::vector<std::byte> read(qint64 maxSize);
    // Stands in for QByteArray readAll(): everything from the current position to the end.
    std::vector<std::byte> readAll();

    // Writes maxSize bytes; returns the number of bytes of data written or -1 on error (with a
    // warning when the device is not open or not writable). In Text mode on Windows each '\n' is
    // written as "\r\n" (counted as one byte of data, as in Qt).
    qint64 write(const char *data, qint64 maxSize);
    // A zero-terminated string, without the terminator.
    qint64 write(const char *data);
    // Stands in for write(const QByteArray &).
    qint64 write(const std::vector<std::byte> &data);

    virtual bool atEnd() const;
    virtual qint64 size() const;

protected:
    QIODevice() = default;

    // Reads up to maxSize bytes from the device; returns the number read or -1 on error.
    virtual qint64 readData(char *data, qint64 maxSize) = 0;
    // Writes up to maxSize bytes to the device; returns the number written or -1 on error.
    virtual qint64 writeData(const char *data, qint64 maxSize) = 0;
    // For warnings, as Qt prints it: " (ClassName, \"file name\")".
    virtual std::string warningContext() const { return " (QIODevice)"; }
    void warn(const char *function, const char *what) const;

    OpenMode openMode() const { return m_openMode; }
    qint64 m_pos = 0;

private:
    OpenMode m_openMode = NotOpen;
};

Q_DECLARE_OPERATORS_FOR_FLAGS(QIODevice::OpenMode)
