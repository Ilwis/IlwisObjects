#include "qdebug.h"
#include "qlocal8bit_p.h"
#include "qstring_p.h"
#include "qunicode_p.h"

#include <cstdio>

// QDebug::Stream: the message being built, shared by the copies of one QDebug.
struct QDebug::Stream
{
    explicit Stream(QtMsgType t) : type(t) {}

    std::u16string buffer;
    QtMsgType type;
    int ref = 1;
    bool space = true;
    bool noQuotes = false;
};

namespace {

char16_t hexLower(unsigned n)
{
    return static_cast<char16_t>("0123456789abcdef"[n & 0xF]);
}

char16_t hexUpper(unsigned n)
{
    return static_cast<char16_t>("0123456789ABCDEF"[n & 0xF]);
}

bool isHexDigit(char32_t c)
{
    return (c >= u'0' && c <= u'9') || (c >= u'a' && c <= u'f') || (c >= u'A' && c <= u'F');
}

bool isHighSurrogate(char32_t c)
{
    return c >= 0xD800 && c <= 0xDBFF;
}

bool isLowSurrogate(char32_t c)
{
    return c >= 0xDC00 && c <= 0xDFFF;
}

// qdebug.cpp putEscapedString: in double quotes, with \" \\ \b \f \n \r \t and \uXXXX /
// \UXXXXXXXX for unprintable characters (\xHH for bytes of binary data, with "" after it when a
// hex digit follows). wide: the units are UTF-16 (QString); otherwise bytes, Latin-1 when
// isUnicode, binary otherwise.
template <typename Char>
void putEscapedString(std::u16string &out, const Char *begin, std::size_t length, bool wide, bool isUnicode)
{
    out.push_back(u'"');
    bool lastWasHexEscape = false;
    const Char *end = begin + length;
    for (const Char *p = begin; p != end; ++p) {
        const char32_t c = static_cast<char32_t>(static_cast<std::make_unsigned_t<Char>>(*p));
        // insert "" to break a hex escape sequence
        if (lastWasHexEscape) {
            if (isHexDigit(c))
                out += u"\"\"";
            lastWasHexEscape = false;
        }

        const bool printable = wide ? qtwrapper::isPrint(c) : (c >= u' ' && c < 0x7F);
        if (printable && c != u'\\' && c != u'"') {
            out.push_back(static_cast<char16_t>(c));
            continue;
        }

        out.push_back(u'\\');
        switch (c) {
        case u'"':
        case u'\\':
            out.push_back(static_cast<char16_t>(c));
            continue;
        case u'\b':
            out.push_back(u'b');
            continue;
        case u'\f':
            out.push_back(u'f');
            continue;
        case u'\n':
            out.push_back(u'n');
            continue;
        case u'\r':
            out.push_back(u'r');
            continue;
        case u'\t':
            out.push_back(u't');
            continue;
        default:
            break;
        }
        if (!isUnicode) {
            out.push_back(u'x');
            out.push_back(hexUpper(c >> 4));
            out.push_back(hexUpper(c));
            lastWasHexEscape = true;
            continue;
        }
        if (wide && isHighSurrogate(c) && p + 1 != end && isLowSurrogate(static_cast<char16_t>(p[1]))) {
            const char32_t ucs4 = 0x10000 + ((c - 0xD800) << 10) + (static_cast<char16_t>(p[1]) - 0xDC00);
            if (qtwrapper::isPrint(ucs4)) {
                out.back() = static_cast<char16_t>(c); // replaces the backslash
                out.push_back(static_cast<char16_t>(p[1]));
            } else {
                out += u"U00";
                for (int shift = 20; shift >= 0; shift -= 4)
                    out.push_back(hexUpper(ucs4 >> shift));
            }
            ++p;
            continue;
        }
        // an unpaired surrogate or another unprintable character
        out.push_back(u'u');
        for (int shift = 12; shift >= 0; shift -= 4)
            out.push_back(hexUpper(c >> shift));
    }
    out.push_back(u'"');
}

} // namespace

QDebug::QDebug(QtMsgType type) : stream(new Stream(type)) {}

QDebug::QDebug(const QDebug &other) : stream(other.stream)
{
    ++stream->ref;
}

QDebug &QDebug::operator=(const QDebug &other)
{
    if (this != &other) {
        QDebug copy(other);
        std::swap(stream, copy.stream);
    }
    return *this;
}

// The last copy writes the message, as Qt's default message handler does: one line on stderr.
QDebug::~QDebug()
{
    if (!stream || --stream->ref)
        return;
    if (stream->space && !stream->buffer.empty() && stream->buffer.back() == u' ')
        stream->buffer.pop_back();
    std::string message = qtwrapper::utf16ToLocal8Bit(stream->buffer);
    message.push_back('\n');
    std::fwrite(message.data(), 1, message.size(), stderr);
    std::fflush(stderr);
    delete stream;
}

QDebug &QDebug::space()
{
    stream->space = true;
    writeAscii(" ");
    return *this;
}

QDebug &QDebug::nospace()
{
    stream->space = false;
    return *this;
}

QDebug &QDebug::maybeSpace()
{
    if (stream->space)
        writeAscii(" ");
    return *this;
}

bool QDebug::autoInsertSpaces() const
{
    return stream->space;
}

void QDebug::setAutoInsertSpaces(bool b)
{
    stream->space = b;
}

QDebug &QDebug::quote()
{
    stream->noQuotes = false;
    return *this;
}

QDebug &QDebug::noquote()
{
    stream->noQuotes = true;
    return *this;
}

QDebug &QDebug::maybeQuote(char c)
{
    if (!stream->noQuotes)
        stream->buffer.push_back(static_cast<char16_t>(c));
    return *this;
}

void QDebug::write(const std::u16string &text)
{
    stream->buffer += text;
}

void QDebug::writeAscii(const std::string &text)
{
    stream->buffer.append(text.begin(), text.end());
}

// QDebug::putUcs4: 'c', with \x.. for control characters and \u.... / \U........ beyond ASCII.
void QDebug::putUcs4(char32_t ucs4)
{
    maybeQuote('\'');
    std::u16string &out = stream->buffer;
    if (ucs4 < 0x20) {
        out += u"\\x";
        if (ucs4 >= 0x10)
            out.push_back(hexLower(ucs4 >> 4));
        out.push_back(hexLower(ucs4));
    } else if (ucs4 < 0x80) {
        out.push_back(static_cast<char16_t>(ucs4));
    } else {
        const int digits = ucs4 < 0x10000 ? 4 : 8;
        out += digits == 4 ? u"\\u" : u"\\U";
        for (int shift = (digits - 1) * 4; shift >= 0; shift -= 4)
            out.push_back(hexLower(ucs4 >> shift));
    }
    maybeQuote('\'');
}

void QDebug::putString(const char16_t *begin, std::size_t length)
{
    if (stream->noQuotes)
        stream->buffer.append(begin, length);
    else
        putEscapedString(stream->buffer, begin, length, true, true);
}

void QDebug::putByteArray(const char *begin, std::size_t length, bool latin1)
{
    if (stream->noQuotes) {
        if (latin1)
            write(QString::fromLatin1(begin, static_cast<int>(length)).d);
        else
            write(QString::fromStdString(std::string(begin, length)).d);
    } else {
        putEscapedString(stream->buffer, begin, length, false, latin1);
    }
}

QDebug &QDebug::operator<<(QChar t)
{
    putUcs4(t.unicode());
    return maybeSpace();
}

QDebug &QDebug::operator<<(bool t)
{
    writeAscii(t ? "true" : "false");
    return maybeSpace();
}

QDebug &QDebug::operator<<(char t)
{
    stream->buffer.push_back(static_cast<char16_t>(static_cast<unsigned char>(t))); // as Latin-1
    return maybeSpace();
}

QDebug &QDebug::operator<<(signed short t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(unsigned short t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(char32_t t)
{
    putUcs4(t);
    return maybeSpace();
}

QDebug &QDebug::operator<<(signed int t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(unsigned int t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(signed long t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(unsigned long t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(qint64 t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(quint64 t)
{
    writeAscii(std::to_string(t));
    return maybeSpace();
}

QDebug &QDebug::operator<<(float t)
{
    return *this << double(t);
}

// QTextStream's default: 6 significant digits, in the C locale.
QDebug &QDebug::operator<<(double t)
{
    writeAscii(qtwrapper::doubleToSignificantDigits(t, 6));
    return maybeSpace();
}

QDebug &QDebug::operator<<(const char *t)
{
    write(QString(t).d);
    return maybeSpace();
}

QDebug &QDebug::operator<<(const QString &t)
{
    putString(t.d.data(), t.d.size());
    return maybeSpace();
}

QDebug &QDebug::operator<<(QLatin1String t)
{
    putByteArray(t.data(), t.data() ? static_cast<std::size_t>(t.size()) : 0, true);
    return maybeSpace();
}

QDebug &QDebug::operator<<(const std::vector<std::byte> &t)
{
    putByteArray(reinterpret_cast<const char *>(t.data()), t.size(), false);
    return maybeSpace();
}

// QTextStream's operator<<(const void *): "0x" and lower-case hex digits.
QDebug &QDebug::operator<<(const void *t)
{
    std::u16string text = u"0x";
    const auto value = reinterpret_cast<std::uintptr_t>(t);
    int shift = static_cast<int>(sizeof value) * 8 - 4;
    while (shift > 0 && ((value >> shift) & 0xF) == 0)
        shift -= 4;
    for (; shift >= 0; shift -= 4)
        text.push_back(hexLower(static_cast<unsigned>(value >> shift)));
    write(text);
    return maybeSpace();
}

QDebug &QDebug::operator<<(std::nullptr_t)
{
    writeAscii("(nullptr)");
    return maybeSpace();
}

// Qt's operator<<(QDebug, const QObject *), with the QDebugStateSaver around it.
QDebug operator<<(QDebug debug, const QThread *thread)
{
    if (!thread)
        return debug << "QObject(0x0)";
    const bool spaces = debug.autoInsertSpaces();
    debug.nospace() << "QThread(" << static_cast<const void *>(thread) << ')';
    if (spaces) {
        debug << ' ';
        debug.setAutoInsertSpaces(true);
    }
    return debug;
}

QDebug qDebug()
{
    return QDebug(QtDebugMsg);
}

QDebug qWarning()
{
    return QDebug(QtWarningMsg);
}
