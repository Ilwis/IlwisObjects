#pragma once
// IWYU pragma: private, include <QBuffer>

#include "qglobal.h"
#include "qiodevice.h"

#include <cstddef>
#include <vector>

// Drop-in replacement for the subset of Qt 5.12's QBuffer used by IlwisObjects' projects: a
// QIODevice that reads from and writes to a QByteArray (here std::vector<std::byte>, the wrapper's
// stand-in for QByteArray) in memory. As in Qt:
// - QBuffer(QByteArray *) works on that array, which must outlive the buffer; with a null
//   pointer (or the default constructor) the buffer uses an array of its own.
// - open() needs ReadOnly and/or WriteOnly (Append or Truncate imply WriteOnly; Truncate empties
//   the array, Append starts at its end); writing past the end grows the array.
// - readData() / writeData() are protected, as in Qt; use read(), readAll() and write().
// Not provided: the QObject parent and signals, setBuffer / setData / data().
class KERNELSHARED_EXPORT QBuffer : public QIODevice
{
public:
    QBuffer();
    explicit QBuffer(std::vector<std::byte> *byteArray);
    ~QBuffer() override;

    // The array the buffer works on.
    std::vector<std::byte> &buffer();
    const std::vector<std::byte> &buffer() const;

    bool open(OpenMode flags) override;
    qint64 size() const override;
    // As in Qt: seeking past the end of a writable buffer fills the gap with zero bytes; past the
    // end of a read-only buffer (or to a negative pos) fails with a warning.
    bool seek(qint64 pos) override;

protected:
    // At most len bytes from the current position; 0 at the end.
    qint64 readData(char *data, qint64 len) override;
    // Writes len bytes at the current position, growing the array if needed.
    qint64 writeData(const char *data, qint64 len) override;
    std::string warningContext() const override { return " (QBuffer)"; }

private:
    std::vector<std::byte> m_defaultBuf;
    std::vector<std::byte> *m_buf;
};
