#include "qbuffer.h"

#include <algorithm>
#include <cstring>
#include <iostream>

QBuffer::QBuffer() : m_buf(&m_defaultBuf) {}

QBuffer::QBuffer(std::vector<std::byte> *byteArray) : m_buf(byteArray ? byteArray : &m_defaultBuf) {}

QBuffer::~QBuffer() = default;

std::vector<std::byte> &QBuffer::buffer()
{
    return *m_buf;
}

const std::vector<std::byte> &QBuffer::buffer() const
{
    return *m_buf;
}

// QBuffer::open
bool QBuffer::open(OpenMode flags)
{
    if ((flags & (Append | Truncate)) != 0)
        flags |= WriteOnly;
    if ((flags & (ReadOnly | WriteOnly)) == 0) {
        std::cerr << "QBuffer::open: Buffer access not specified\n";
        return false;
    }
    if ((flags & Truncate) == Truncate)
        m_buf->clear();
    return QIODevice::open(flags | QIODevice::Unbuffered);
}

qint64 QBuffer::size() const
{
    return static_cast<qint64>(m_buf->size());
}

// QBuffer::readData
qint64 QBuffer::readData(char *data, qint64 len)
{
    if ((len = std::min(len, static_cast<qint64>(m_buf->size()) - m_pos)) <= 0)
        return 0;
    std::memcpy(data, m_buf->data() + m_pos, static_cast<std::size_t>(len));
    return len;
}

// QBuffer::writeData (without the readyRead / bytesWritten signals)
qint64 QBuffer::writeData(const char *data, qint64 len)
{
    const qint64 extraBytes = m_pos + len - static_cast<qint64>(m_buf->size());
    if (extraBytes > 0)
        m_buf->resize(m_buf->size() + static_cast<std::size_t>(extraBytes));
    if (len > 0)
        std::memcpy(m_buf->data() + m_pos, data, static_cast<std::size_t>(len));
    return len;
}

// QBuffer::seek
bool QBuffer::seek(qint64 pos)
{
    const qint64 oldBufSize = static_cast<qint64>(m_buf->size());
    if (pos > oldBufSize && isWritable()) {
        if (!seek(oldBufSize))
            return false;
        const qint64 gapSize = pos - oldBufSize;
        const std::vector<std::byte> gap(static_cast<std::size_t>(gapSize), std::byte{0});
        if (write(gap) != gapSize) {
            std::cerr << "QBuffer::seek: Unable to fill gap\n";
            return false;
        }
    } else if (pos > oldBufSize || pos < 0) {
        std::cerr << "QBuffer::seek: Invalid pos: " << pos << "\n";
        return false;
    }
    return QIODevice::seek(pos);
}
