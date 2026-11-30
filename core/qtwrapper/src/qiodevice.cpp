#include "qiodevice.h"

#include <algorithm>
#include <cstring>
#include <iostream>

void QIODevice::warn(const char *function, const char *what) const
{
    std::cerr << "QIODevice::" << function << warningContext() << ": " << what << "\n";
}

// QIODevice::open: QFile calls it after opening the file itself.
bool QIODevice::open(OpenMode mode)
{
    m_openMode = mode;
    m_pos = (mode & Append) ? size() : qint64(0);
    return true;
}

void QIODevice::close()
{
    if (m_openMode == NotOpen)
        return;
    m_openMode = NotOpen;
    m_pos = 0;
}

// QIODevice::seek; all wrapper devices are random access (no "sequential device" case).
bool QIODevice::seek(qint64 pos)
{
    if (m_openMode == NotOpen) {
        warn("seek", "The device is not open");
        return false;
    }
    if (pos < 0) {
        std::cerr << "QIODevice::seek: Invalid pos: " << pos << "\n";
        return false;
    }
    m_pos = pos;
    return true;
}

// Mirrors QIODevice::read / QIODevicePrivate::read without the buffer.
qint64 QIODevice::read(char *data, qint64 maxSize)
{
    if (maxSize < 0) {
        warn("read", "Called with maxSize < 0");
        return -1;
    }
    if ((m_openMode & ReadOnly) == 0) {
        warn("read", m_openMode == NotOpen ? "device not open" : "WriteOnly device");
        return -1;
    }
    if (maxSize == 0) {
        readData(data, 0);
        return 0;
    }

    qint64 readSoFar = 0;
    while (readSoFar < maxSize) {
        const qint64 wanted = maxSize - readSoFar;
        const qint64 got = readData(data + readSoFar, wanted);
        if (got < 0)
            return readSoFar == 0 ? qint64(-1) : readSoFar;
        m_pos += got;

        if (m_openMode & Text) {
            // Drop every '\r' and read on to fill the space that frees.
            char *const begin = data + readSoFar;
            char *const end = std::remove(begin, begin + got, '\r');
            readSoFar += end - begin;
        } else {
            readSoFar += got;
        }
        if (got != wanted || !(m_openMode & Text))
            break;
    }
    return readSoFar;
}

// Mirrors QIODevice::read(qint64) without the read buffer.
std::vector<std::byte> QIODevice::read(qint64 maxSize)
{
    std::vector<std::byte> result;
    if (maxSize < 0) {
        warn("read", "Called with maxSize < 0");
        return result;
    }
    result.resize(static_cast<std::size_t>(maxSize));
    const qint64 readBytes = read(reinterpret_cast<char *>(result.data()), maxSize);
    result.resize(readBytes > 0 ? static_cast<std::size_t>(readBytes) : 0);
    return result;
}

// Mirrors QIODevice::readAll.
std::vector<std::byte> QIODevice::readAll()
{
    std::vector<std::byte> result;
    const qint64 total = size();
    if (total == 0) {
        // size unknown: read in chunks
        constexpr qint64 chunk = 16384;
        qint64 readBytes = 0;
        qint64 readResult = 0;
        do {
            result.resize(static_cast<std::size_t>(readBytes + chunk));
            readResult = read(reinterpret_cast<char *>(result.data()) + readBytes, chunk);
            if (readResult > 0 || readBytes == 0)
                readBytes += readResult;
        } while (readResult > 0);
        result.resize(readBytes > 0 ? static_cast<std::size_t>(readBytes) : 0);
        return result;
    }

    const qint64 remaining = total - m_pos;
    if (remaining < 0) {
        read(nullptr, remaining); // warns, as Qt does
        return result;
    }
    result.resize(static_cast<std::size_t>(remaining));
    const qint64 readBytes = read(reinterpret_cast<char *>(result.data()), remaining);
    result.resize(readBytes > 0 ? static_cast<std::size_t>(readBytes) : 0);
    return result;
}

// Mirrors QIODevice::write without the buffer.
qint64 QIODevice::write(const char *data, qint64 maxSize)
{
    if ((m_openMode & WriteOnly) == 0) {
        warn("write", m_openMode == NotOpen ? "device not open" : "ReadOnly device");
        return -1;
    }
    if (maxSize < 0) {
        warn("write", "Called with maxSize < 0");
        return -1;
    }

#ifdef _WIN32
    if (m_openMode & Text) {
        // Write the blocks between the '\n's, and "\r\n" for each '\n'.
        const char *const endOfData = data + maxSize;
        const char *startOfBlock = data;
        qint64 writtenSoFar = 0;
        while (true) {
            const char *endOfBlock = std::find(startOfBlock, endOfData, '\n');
            const qint64 blockSize = endOfBlock - startOfBlock;
            if (blockSize > 0) {
                const qint64 ret = writeData(startOfBlock, blockSize);
                if (ret <= 0)
                    return writtenSoFar ? writtenSoFar : ret;
                m_pos += ret;
                writtenSoFar += ret;
            }
            if (endOfBlock == endOfData)
                break;
            const qint64 ret = writeData("\r\n", 2);
            if (ret <= 0)
                return writtenSoFar ? writtenSoFar : ret;
            m_pos += ret;
            ++writtenSoFar;
            startOfBlock = endOfBlock + 1;
        }
        return writtenSoFar;
    }
#endif

    const qint64 written = writeData(data, maxSize);
    if (written > 0)
        m_pos += written;
    return written;
}

qint64 QIODevice::write(const char *data)
{
    return write(data, data ? static_cast<qint64>(std::strlen(data)) : 0);
}

qint64 QIODevice::write(const std::vector<std::byte> &data)
{
    return write(reinterpret_cast<const char *>(data.data()), static_cast<qint64>(data.size()));
}

bool QIODevice::atEnd() const
{
    return m_openMode == NotOpen || size() - m_pos <= 0;
}

qint64 QIODevice::size() const
{
    return 0;
}
