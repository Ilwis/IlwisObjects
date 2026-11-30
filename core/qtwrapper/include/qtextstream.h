#pragma once
// IWYU pragma: private, include <QTextStream>

#include "qchar.h"
#include "qglobal.h"
#include "qstring.h"

#include <cstddef>
#include <string>

class QIODevice;
class QTextCodec;

// Drop-in replacement for the subset of Qt 5.12's QTextStream used by IlwisObjects: reads and
// writes text on a QIODevice, in the C locale with Qt's default formatting.
//
// The encoding is the system's local 8-bit one by default (as Qt 5's codecForLocale(): the ANSI
// code page on Windows, UTF-8 elsewhere), or UTF-8 / ISO-8859-1 after setCodec(). Text that
// starts with a UTF-8 byte order mark is read as UTF-8, without the mark, as in Qt.
//
// Not as in Qt:
// - Writes go to the device at once instead of through a buffer (Qt flushes its buffer when the
//   device closes, which needs signals); so flush() has nothing to do.
// - Reading only recognises the ASCII digits 0-9 in numbers (Qt also other Unicode digits).
// - No UTF-16 / UTF-32 (neither by setCodec() nor by their byte order marks).
// - setCodec() affects text that has not been read from the device yet; Qt re-reads from the
//   current position.
class KERNELSHARED_EXPORT QTextStream
{
public:
    enum Status { Ok, ReadPastEnd, ReadCorruptData, WriteFailed };

    explicit QTextStream(QIODevice *device);
    QTextStream(const QTextStream &) = delete;
    QTextStream &operator=(const QTextStream &) = delete;

    // True when no read text is left and the device is at its end (so false for a file that is
    // only open for writing but not at its end, as in Qt). Without a device a warning and true.
    bool atEnd() const;

    // Everything that is left.
    QString readAll();
    // The next line without its "\n" or "\r\n" (empty at the end). With maxlen > 0 a longer line
    // comes in parts of maxlen characters.
    QString readLine(qint64 maxlen = 0);

    // "UTF-8", "ISO-8859-1" (or one of its aliases such as "latin1") or "System" (the local
    // encoding); case and punctuation do not matter, as in Qt. Other names are ignored.
    void setCodec(const char *codecName);
    // As setCodec(codec's name); a null codec changes nothing.
    void setCodec(QTextCodec *codec);

    // Qt writes its buffered text to the device here (and returns at once when nothing is
    // buffered); the wrapper has already written everything, so this does nothing.
    void flush() {}

    // As in Qt: WriteFailed once a write to the device fails. setStatus() only takes effect while
    // the status is Ok; resetStatus() makes it Ok again. Difference from Qt: reading does not set
    // ReadPastEnd / ReadCorruptData.
    Status status() const { return m_status; }
    void setStatus(Status status) { if (m_status == Ok) m_status = status; }
    void resetStatus() { m_status = Ok; }

    QTextStream &operator<<(QChar c);
    // Latin-1, as in Qt.
    QTextStream &operator<<(char c);
    QTextStream &operator<<(short i);
    QTextStream &operator<<(unsigned short i);
    QTextStream &operator<<(int i);
    QTextStream &operator<<(unsigned int i);
    QTextStream &operator<<(long i);
    QTextStream &operator<<(unsigned long i);
    QTextStream &operator<<(qlonglong i);
    QTextStream &operator<<(qulonglong i);
    // At most 6 significant digits ("3.14159", "1e+06"), as in Qt.
    QTextStream &operator<<(float f);
    QTextStream &operator<<(double f);
    QTextStream &operator<<(const QString &s);
    // Latin-1, as in Qt 5 (not UTF-8).
    QTextStream &operator<<(const char *s);
    // Not in Qt: UTF-8, as QString(const std::string &).
    QTextStream &operator<<(const std::string &s);

    // A character, without skipping white space (as in Qt); non-Latin-1 characters give '\0'
    // for char.
    QTextStream &operator>>(QChar &c);
    QTextStream &operator>>(char &c);
    // A number after any white space; 0 if there is none. Integers may have a base prefix
    // ("0x1f", "0b101", and "017" is octal), as in Qt.
    QTextStream &operator>>(short &i);
    QTextStream &operator>>(unsigned short &i);
    QTextStream &operator>>(int &i);
    QTextStream &operator>>(unsigned int &i);
    QTextStream &operator>>(long &i);
    QTextStream &operator>>(unsigned long &i);
    QTextStream &operator>>(qlonglong &i);
    QTextStream &operator>>(qulonglong &i);
    QTextStream &operator>>(float &f);
    QTextStream &operator>>(double &f);
    // A word: after any white space, up to the next white space; empty at the end.
    QTextStream &operator>>(QString &s);
    // The word as Latin-1 with a terminating '\0'; the buffer must be large enough, as in Qt.
    QTextStream &operator>>(char *c);
    // Not in Qt: the word as UTF-8.
    QTextStream &operator>>(std::string &s);

private:
    enum class Codec { Local, Utf8, Latin1 };
    enum class Delimiter { Space, NotSpace, EndOfLine };

    bool fillReadBuffer();
    std::u16string decode(const char *data, std::size_t len) const;
    bool scan(std::size_t *length, int maxlen, Delimiter delimiter);
    void consumeLastToken();
    void consume(std::size_t size);
    bool getChar(char16_t *ch);
    void ungetChar(char16_t ch);
    bool getNumber(qulonglong *ret);
    bool getReal(double *f);
    QString word();
    void write(const std::u16string &text);

    QIODevice *device;
    Codec codec = Codec::Local;
    bool autoDetectUnicode = true;
    std::u16string readBuffer;      // decoded text; the unread part starts at readBufferOffset
    std::size_t readBufferOffset = 0;
    std::size_t lastTokenSize = 0;
    std::string pendingBytes;       // an incomplete character at the end of the last read
    Status m_status = Ok;
};
