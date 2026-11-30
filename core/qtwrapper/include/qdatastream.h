#pragma once
// IWYU pragma: private, include <QDataStream>

#include "qglobal.h"
#include "qiodevice.h"
#include "qstring.h"

#include <string>

// Drop-in replacement for the subset of Qt 5.12's QDataStream used by IlwisObjects. The binary
// format is Qt's: big-endian, version Qt_5_12 by default, floats stored as doubles (Qt's default
// DoublePrecision), so files can be exchanged with Qt-based programs.
class KERNELSHARED_EXPORT QDataStream
{
public:
    enum Version {
        Qt_1_0 = 1,
        Qt_2_0 = 2,
        Qt_2_1 = 3,
        Qt_3_0 = 4,
        Qt_3_1 = 5,
        Qt_3_3 = 6,
        Qt_4_0 = 7,
        Qt_4_1 = Qt_4_0,
        Qt_4_2 = 8,
        Qt_4_3 = 9,
        Qt_4_4 = 10,
        Qt_4_5 = 11,
        Qt_4_6 = 12,
        Qt_4_7 = Qt_4_6,
        Qt_4_8 = Qt_4_7,
        Qt_4_9 = Qt_4_8,
        Qt_5_0 = 13,
        Qt_5_1 = 14,
        Qt_5_2 = 15,
        Qt_5_3 = Qt_5_2,
        Qt_5_4 = 16,
        Qt_5_5 = Qt_5_4,
        Qt_5_6 = 17,
        Qt_5_7 = Qt_5_6,
        Qt_5_8 = Qt_5_7,
        Qt_5_9 = Qt_5_8,
        Qt_5_10 = Qt_5_9,
        Qt_5_11 = Qt_5_10,
        Qt_5_12 = 18,
        Qt_5_13 = 19,
        Qt_5_14 = Qt_5_13,
        Qt_5_15 = Qt_5_14,
        Qt_DefaultCompiledVersion = Qt_5_12
    };

    enum Status {
        Ok,
        ReadPastEnd,
        ReadCorruptData,
        WriteFailed
    };

    QDataStream() = default;
    // The device is not owned. Without a device every operation does nothing.
    explicit QDataStream(QIODevice *d) : m_device(d) {}
    QDataStream(const QDataStream &) = delete;
    QDataStream &operator=(const QDataStream &) = delete;

    QIODevice *device() const { return m_device; }
    // True without a device, else the device's atEnd().
    bool atEnd() const { return m_device ? m_device->atEnd() : true; }
    // The first error that occurred (it stays until the stream is recreated). After a write
    // error, writing stops; reading goes on, as in Qt.
    Status status() const { return m_status; }
    // As in Qt: sets the status, unless an earlier error is already recorded.
    void setStatus(Status status);
    int version() const { return m_version; }
    void setVersion(int v) { m_version = v; }

    // Integers big-endian; bool as one byte; float as a double (from version Qt_4_6).
    // A failed read sets the value to 0 and the status to ReadPastEnd.
    QDataStream &operator>>(qint8 &i);
    QDataStream &operator>>(quint8 &i);
    QDataStream &operator>>(qint16 &i);
    QDataStream &operator>>(quint16 &i);
    QDataStream &operator>>(qint32 &i);
    QDataStream &operator>>(quint32 &i);
    QDataStream &operator>>(qint64 &i);
    QDataStream &operator>>(quint64 &i);
    QDataStream &operator>>(bool &i);
    QDataStream &operator>>(float &f);
    QDataStream &operator>>(double &f);
    // Allocated with new[] (delete[] it); nullptr for an empty string. See readBytes().
    QDataStream &operator>>(char *&str);

    QDataStream &operator<<(qint8 i);
    QDataStream &operator<<(quint8 i);
    QDataStream &operator<<(qint16 i);
    QDataStream &operator<<(quint16 i);
    QDataStream &operator<<(qint32 i);
    QDataStream &operator<<(quint32 i);
    QDataStream &operator<<(qint64 i);
    QDataStream &operator<<(quint64 i);
    QDataStream &operator<<(bool i);
    QDataStream &operator<<(float f);
    QDataStream &operator<<(double f);
    // As writeBytes() of the string including its terminating '\0'; a null pointer as length 0.
    QDataStream &operator<<(const char *str);

    // A quint32 length followed by that many bytes. readBytes allocates s with new[] (one extra
    // byte, set to '\0'); for length 0 or a failed read, s is nullptr and l is 0.
    QDataStream &readBytes(char *&s, uint &l);
    QDataStream &writeBytes(const char *s, uint len);
    // The bytes as they are; returns the number read/written or -1.
    int readRawData(char *s, int len);
    int writeRawData(const char *s, int len);

private:
    friend KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QString &str);
    friend QDataStream &qtwrapperReadByteArray(QDataStream &in, std::string &str);

    bool hasDevice() const;
    bool canWrite() const;
    int readBlock(char *data, int len);
    template <typename T>
    bool readBigEndian(T &value);
    template <typename T>
    void writeBigEndian(T value);

    QIODevice *m_device = nullptr;
    int m_version = Qt_DefaultCompiledVersion;
    Status m_status = Ok;
};

// Qt's format: a quint32 byte count, then UTF-16 big-endian. An empty string is written as Qt's
// null string (count 0xFFFFFFFF), since this QString has no separate null state; both a null
// and an empty string read back as empty.
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QString &str);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QString &str);

// Not in Qt: written and read as a QString (the std::string holding UTF-8), so it is
// interchangeable with QString in a stream. Invalid UTF-8 becomes U+FFFD.
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const std::string &str);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, std::string &str);
