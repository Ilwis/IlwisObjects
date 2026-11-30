#pragma once
// IWYU pragma: private, include <QTextCodec>

#include "qglobal.h"

#include <cstddef>
#include <vector>

// The subset of Qt 5.12's QTextCodec used by IlwisObjects (through the bundled QtCSV): looking a
// codec up by name and handing it to QTextStream::setCodec(). Only the encodings QTextStream
// supports are known: "UTF-8", "ISO-8859-1" (with Qt's aliases, e.g. "latin1") and "System"
// (the local 8-bit encoding); names match as in Qt (case and punctuation do not matter).
// codecForName() gives nullptr for any other name, as Qt does for a name it does not know.
// No conversion functions (toUnicode / fromUnicode).
class KERNELSHARED_EXPORT QTextCodec
{
public:
    static QTextCodec *codecForName(const char *name);

    // Stands in for QByteArray name(): "UTF-8", "ISO-8859-1" or "System".
    std::vector<std::byte> name() const;

    QTextCodec(const QTextCodec &) = delete;
    QTextCodec &operator=(const QTextCodec &) = delete;

private:
    friend class QTextStream;
    explicit QTextCodec(const char *canonicalName) : m_name(canonicalName) {}

    const char *m_name;
};
