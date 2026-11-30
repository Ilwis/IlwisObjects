#include "qdatastream.h"
#include "qdatastream_p.h"

#include <algorithm>
#include <cstring>
#include <iostream>
#include <type_traits>

// CHECK_STREAM_PRECOND: without a device nothing happens (Qt warns in debug builds only).
bool QDataStream::hasDevice() const
{
    if (m_device)
        return true;
#ifndef NDEBUG
    std::cerr << "QDataStream: No device\n";
#endif
    return false;
}

// CHECK_STREAM_WRITE_PRECOND: also no writing after an error.
bool QDataStream::canWrite() const
{
    return hasDevice() && m_status == Ok;
}

void QDataStream::setStatus(Status status)
{
    if (m_status == Ok)
        m_status = status;
}

int QDataStream::readBlock(char *data, int len)
{
    const int readResult = static_cast<int>(m_device->read(data, len));
    if (readResult != len)
        setStatus(ReadPastEnd);
    return readResult;
}

template <typename T>
bool QDataStream::readBigEndian(T &value)
{
    using U = std::make_unsigned_t<T>;
    unsigned char buf[sizeof(T)];
    if (readBlock(reinterpret_cast<char *>(buf), sizeof(T)) != static_cast<int>(sizeof(T)))
        return false;
    U u = 0;
    for (unsigned char b : buf)
        u = static_cast<U>((u << 8) | b);
    value = static_cast<T>(u);
    return true;
}

template <typename T>
void QDataStream::writeBigEndian(T value)
{
    using U = std::make_unsigned_t<T>;
    const U u = static_cast<U>(value);
    unsigned char buf[sizeof(T)];
    for (std::size_t i = 0; i < sizeof(T); ++i)
        buf[i] = static_cast<unsigned char>(u >> (8 * (sizeof(T) - 1 - i)));
    if (m_device->write(reinterpret_cast<const char *>(buf), sizeof(T)) != static_cast<qint64>(sizeof(T)))
        m_status = WriteFailed;
}

// ---- reading ----

QDataStream &QDataStream::operator>>(qint8 &i)
{
    i = 0;
    if (!hasDevice())
        return *this;
    char c;
    if (readBlock(&c, 1) == 1)
        i = static_cast<qint8>(c);
    return *this;
}

QDataStream &QDataStream::operator>>(quint8 &i)
{
    return *this >> reinterpret_cast<qint8 &>(i);
}

QDataStream &QDataStream::operator>>(qint16 &i)
{
    i = 0;
    if (hasDevice() && !readBigEndian(i))
        i = 0;
    return *this;
}

QDataStream &QDataStream::operator>>(quint16 &i)
{
    return *this >> reinterpret_cast<qint16 &>(i);
}

QDataStream &QDataStream::operator>>(qint32 &i)
{
    i = 0;
    if (hasDevice() && !readBigEndian(i))
        i = 0;
    return *this;
}

QDataStream &QDataStream::operator>>(quint32 &i)
{
    return *this >> reinterpret_cast<qint32 &>(i);
}

QDataStream &QDataStream::operator>>(qint64 &i)
{
    i = 0;
    if (!hasDevice())
        return *this;
    if (version() < 6) {
        // As in Qt, which reads the two words of these old versions in swapped order.
        quint32 i1 = 0;
        quint32 i2 = 0;
        *this >> i2 >> i1;
        i = static_cast<qint64>((static_cast<quint64>(i1) << 32) + i2);
    } else if (!readBigEndian(i)) {
        i = 0;
    }
    return *this;
}

QDataStream &QDataStream::operator>>(quint64 &i)
{
    return *this >> reinterpret_cast<qint64 &>(i);
}

QDataStream &QDataStream::operator>>(bool &i)
{
    qint8 v = 0;
    *this >> v;
    i = v != 0;
    return *this;
}

QDataStream &QDataStream::operator>>(float &f)
{
    if (version() >= Qt_4_6) {
        // Qt's default DoublePrecision: floats are stored as doubles
        double d = 0;
        *this >> d;
        f = static_cast<float>(d);
        return *this;
    }
    f = 0.0f;
    std::uint32_t bits = 0;
    if (hasDevice() && readBigEndian(bits))
        std::memcpy(&f, &bits, sizeof f);
    return *this;
}

QDataStream &QDataStream::operator>>(double &f)
{
    f = 0.0;
    std::uint64_t bits = 0;
    if (hasDevice() && readBigEndian(bits))
        std::memcpy(&f, &bits, sizeof f);
    return *this;
}

QDataStream &QDataStream::operator>>(char *&str)
{
    uint len = 0;
    return readBytes(str, len);
}

// Mirrors QDataStream::readBytes, which grows the buffer in 1 MB steps so that a corrupt length
// does not allocate a huge buffer up front.
QDataStream &QDataStream::readBytes(char *&s, uint &l)
{
    s = nullptr;
    l = 0;
    if (!hasDevice())
        return *this;

    quint32 len = 0;
    *this >> len;
    if (len == 0)
        return *this;

    constexpr quint32 Step = 1024 * 1024;
    quint32 allocated = 0;
    char *curBuf = nullptr;
    do {
        const int blockSize = static_cast<int>(std::min(Step, len - allocated));
        char *const newBuf = new char[allocated + blockSize + 1];
        if (curBuf) {
            std::memcpy(newBuf, curBuf, allocated);
            delete[] curBuf;
        }
        curBuf = newBuf;
        if (readBlock(curBuf + allocated, blockSize) != blockSize) {
            delete[] curBuf;
            return *this;
        }
        allocated += blockSize;
    } while (allocated < len);

    s = curBuf;
    s[len] = '\0';
    l = len;
    return *this;
}

int QDataStream::readRawData(char *s, int len)
{
    if (!hasDevice())
        return -1;
    return readBlock(s, len);
}

// ---- writing ----

QDataStream &QDataStream::operator<<(qint8 i)
{
    if (canWrite() && m_device->write(reinterpret_cast<const char *>(&i), 1) != 1)
        m_status = WriteFailed;
    return *this;
}

QDataStream &QDataStream::operator<<(quint8 i)
{
    return *this << static_cast<qint8>(i);
}

QDataStream &QDataStream::operator<<(qint16 i)
{
    if (canWrite())
        writeBigEndian(i);
    return *this;
}

QDataStream &QDataStream::operator<<(quint16 i)
{
    return *this << static_cast<qint16>(i);
}

QDataStream &QDataStream::operator<<(qint32 i)
{
    if (canWrite())
        writeBigEndian(i);
    return *this;
}

QDataStream &QDataStream::operator<<(quint32 i)
{
    return *this << static_cast<qint32>(i);
}

QDataStream &QDataStream::operator<<(qint64 i)
{
    if (!canWrite())
        return *this;
    if (version() < 6) {
        const quint32 i1 = static_cast<quint32>(i & 0xFFFFFFFF);
        const quint32 i2 = static_cast<quint32>(static_cast<quint64>(i) >> 32);
        *this << i2 << i1;
    } else {
        writeBigEndian(i);
    }
    return *this;
}

QDataStream &QDataStream::operator<<(quint64 i)
{
    return *this << static_cast<qint64>(i);
}

QDataStream &QDataStream::operator<<(bool i)
{
    return *this << static_cast<qint8>(i);
}

QDataStream &QDataStream::operator<<(float f)
{
    if (version() >= Qt_4_6)
        return *this << static_cast<double>(f); // Qt's default DoublePrecision
    if (canWrite()) {
        std::uint32_t bits;
        std::memcpy(&bits, &f, sizeof bits);
        writeBigEndian(bits);
    }
    return *this;
}

QDataStream &QDataStream::operator<<(double f)
{
    if (canWrite()) {
        std::uint64_t bits;
        std::memcpy(&bits, &f, sizeof bits);
        writeBigEndian(bits);
    }
    return *this;
}

QDataStream &QDataStream::operator<<(const char *str)
{
    if (!str)
        return *this << quint32(0);
    const uint len = static_cast<uint>(std::strlen(str)) + 1; // with the terminating '\0'
    *this << quint32(len);
    writeRawData(str, static_cast<int>(len));
    return *this;
}

QDataStream &QDataStream::writeBytes(const char *s, uint len)
{
    if (!canWrite())
        return *this;
    *this << quint32(len);
    if (len)
        writeRawData(s, static_cast<int>(len));
    return *this;
}

int QDataStream::writeRawData(const char *s, int len)
{
    if (!canWrite())
        return -1;
    const int ret = static_cast<int>(m_device->write(s, len));
    if (ret != len)
        m_status = WriteFailed;
    return ret;
}

// ---- QString and std::string ----

QDataStream &operator<<(QDataStream &out, const QString &str)
{
    if (out.version() == 1) {
        // Latin-1, as a QByteArray
        const std::vector<std::byte> latin1 = str.toLatin1();
        return out.writeBytes(reinterpret_cast<const char *>(latin1.data()), static_cast<uint>(latin1.size()));
    }
    if (str.size() == 0 && out.version() >= 3)
        return out << quint32(0xFFFFFFFF); // null string
    std::string bytes;
    bytes.reserve(static_cast<std::size_t>(str.size()) * 2);
    for (QChar c : str) {
        bytes.push_back(static_cast<char>(c.unicode() >> 8));
        bytes.push_back(static_cast<char>(c.unicode() & 0xFF));
    }
    return out.writeBytes(bytes.data(), static_cast<uint>(bytes.size()));
}

QDataStream &operator>>(QDataStream &in, QString &str)
{
    if (in.version() == 1) {
        std::string latin1;
        qtwrapperReadByteArray(in, latin1);
        str = QString::fromLatin1(latin1.data(), static_cast<int>(latin1.size()));
        return in;
    }

    quint32 bytes = 0;
    in >> bytes;
    str.d.clear();
    if (bytes == 0xFFFFFFFF || bytes == 0)
        return in; // null or empty string
    if (bytes & 0x1) {
        in.setStatus(QDataStream::ReadCorruptData);
        return in;
    }

    // Read in steps of 1M characters, as Qt does.
    constexpr quint32 Step = 1024 * 1024;
    const quint32 len = bytes / 2;
    std::string buffer;
    quint32 allocated = 0;
    while (allocated < len) {
        const quint32 blockSize = std::min(Step, len - allocated);
        buffer.resize(static_cast<std::size_t>(blockSize) * 2);
        if (in.readRawData(&buffer[0], static_cast<int>(blockSize * 2)) != static_cast<int>(blockSize * 2)) {
            str.d.clear();
            in.setStatus(QDataStream::ReadPastEnd);
            return in;
        }
        for (quint32 i = 0; i < blockSize; ++i) {
            const auto hi = static_cast<unsigned char>(buffer[2 * i]);
            const auto lo = static_cast<unsigned char>(buffer[2 * i + 1]);
            str.d.push_back(static_cast<char16_t>(hi << 8 | lo));
        }
        allocated += blockSize;
    }
    return in;
}

QDataStream &operator<<(QDataStream &out, const std::string &str)
{
    return out << QString(str);
}

QDataStream &operator>>(QDataStream &in, std::string &str)
{
    QString s;
    in >> s;
    str = s.toStdString();
    return in;
}

// QDataStream >> QByteArray, for QString in version 1
QDataStream &qtwrapperReadByteArray(QDataStream &in, std::string &str)
{
    str.clear();
    quint32 len = 0;
    in >> len;
    if (len == 0xFFFFFFFF)
        return in; // a null QByteArray

    constexpr quint32 Step = 1024 * 1024;
    quint32 allocated = 0;
    do {
        const quint32 blockSize = std::min(Step, len - allocated);
        str.resize(allocated + blockSize);
        if (in.readRawData(&str[0] + allocated, static_cast<int>(blockSize)) != static_cast<int>(blockSize)) {
            str.clear();
            in.setStatus(QDataStream::ReadPastEnd);
            return in;
        }
        allocated += blockSize;
    } while (allocated < len);
    return in;
}
