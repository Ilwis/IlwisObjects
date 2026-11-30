#pragma once
// IWYU pragma: private, include <QDebug>

#include "qchar.h"
#include "qglobal.h"
#include "qstring.h"

#include <cstddef>
#include <string>
#include <vector>

class QThread;

// Qt's message types (qlogging.h).
enum QtMsgType { QtDebugMsg, QtWarningMsg, QtCriticalMsg, QtFatalMsg, QtInfoMsg, QtSystemMsg = QtCriticalMsg };

// Drop-in replacement for the subset of Qt 5.12's QDebug used by IlwisObjects: the stream that
// qDebug() and qWarning() return. As with Qt's default message handler, the message goes to
// stderr (in the local 8-bit encoding) as one line when the last copy of the stream is destroyed.
// As in Qt:
// - Items are separated by a space (space() / nospace()); a trailing space is dropped.
// - Strings are quoted and escaped ("a\"b", "\n", "­"; quote() / noquote()), a const char *
//   is written as it is, a QChar quoted ('x'), numbers as QTextStream writes them (a double with
//   6 significant digits), a bool as true / false, a pointer as 0x... and a QThread * as
//   QThread(0x...).
// Not provided: Qt's message handler, categories and message pattern, the printf-style
// qDebug("...", ...), containers and the other Qt types' operators.
class KERNELSHARED_EXPORT QDebug
{
public:
    explicit QDebug(QtMsgType type);
    QDebug(const QDebug &other);
    QDebug &operator=(const QDebug &other);
    ~QDebug();

    QDebug &space();
    QDebug &nospace();
    QDebug &maybeSpace();
    bool autoInsertSpaces() const;
    void setAutoInsertSpaces(bool b);
    QDebug &quote();
    QDebug &noquote();
    QDebug &maybeQuote(char c = '"');

    QDebug &operator<<(QChar t);
    QDebug &operator<<(bool t);
    QDebug &operator<<(char t);
    QDebug &operator<<(signed short t);
    QDebug &operator<<(unsigned short t);
    QDebug &operator<<(char16_t t) { return *this << QChar(t); }
    QDebug &operator<<(char32_t t);
    QDebug &operator<<(signed int t);
    QDebug &operator<<(unsigned int t);
    QDebug &operator<<(signed long t);
    QDebug &operator<<(unsigned long t);
    QDebug &operator<<(qint64 t);
    QDebug &operator<<(quint64 t);
    QDebug &operator<<(float t);
    QDebug &operator<<(double t);
    // Decoded as UTF-8 and written as it is.
    QDebug &operator<<(const char *t);
    QDebug &operator<<(const QString &t);
    QDebug &operator<<(QLatin1String t);
    // Stands in for operator<<(const QByteArray &).
    QDebug &operator<<(const std::vector<std::byte> &t);
    QDebug &operator<<(const void *t);
    QDebug &operator<<(std::nullptr_t);

private:
    struct Stream;
    void putUcs4(char32_t ucs4);
    void putString(const char16_t *begin, std::size_t length);
    void putByteArray(const char *begin, std::size_t length, bool latin1);
    void write(const std::u16string &text);
    void writeAscii(const std::string &text);

    Stream *stream;
};

// As Qt's QObject operator: "QThread(0x...)", or "QObject(0x0)" for a null pointer.
KERNELSHARED_EXPORT QDebug operator<<(QDebug debug, const QThread *thread);

// qDebug() << ... and qWarning() << ...: a stream for one message of that type.
KERNELSHARED_EXPORT QDebug qDebug();
KERNELSHARED_EXPORT QDebug qWarning();
