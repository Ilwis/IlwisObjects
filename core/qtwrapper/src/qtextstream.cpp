#include "qtextstream.h"
#include "qiodevice.h"
#include "qtextcodec.h"
#include "qlocal8bit_p.h"
#include "qstring_p.h"

#include <cctype>
#include <cstring>
#include <iostream>
#include <limits>

using namespace qtwrapper;

namespace {

// As QTEXTSTREAM_BUFFERSIZE.
constexpr std::size_t bufferSize = 16384;

QString toQString(const char16_t *data, std::size_t length)
{
    QString s;
    for (std::size_t i = 0; i < length; ++i)
        s += data[i];
    return s;
}

std::u16string toUtf16(const QString &s)
{
    return std::u16string(reinterpret_cast<const char16_t *>(s.begin()), static_cast<std::size_t>(s.size()));
}

bool isAsciiDigit(char16_t c)
{
    return c >= '0' && c <= '9';
}

// QChar::toLatin1.
char toLatin1(char16_t c)
{
    return c > 0xff ? '\0' : static_cast<char>(c);
}

// Mirrors qTextCodecNameMatch: equal ignoring case, or the same letters and digits.
bool codecNameMatch(const char *n, const char *h)
{
    const auto isAlnum = [](char c) { return std::isalnum(static_cast<unsigned char>(c)) != 0; };
    const auto lower = [](char c) { return static_cast<char>(std::tolower(static_cast<unsigned char>(c))); };
    for (; *n != '\0'; ++n) {
        if (!isAlnum(*n))
            continue;
        while (*h != '\0' && !isAlnum(*h))
            ++h;
        if (*h == '\0' || lower(*n) != lower(*h))
            return false;
        ++h;
    }
    while (*h != '\0' && !isAlnum(*h))
        ++h;
    return *h == '\0';
}

// The canonical name of the codec QTextStream supports for codecName (Qt's names and aliases),
// or nullptr.
const char *canonicalCodecName(const char *codecName)
{
    if (!codecName)
        return nullptr;
    static const char *const latin1Names[] = {"ISO-8859-1", "latin1", "CP819", "IBM819", "iso-ir-100", "csISOLatin1"};
    if (codecNameMatch("UTF-8", codecName))
        return "UTF-8";
    for (const char *name : latin1Names) {
        if (codecNameMatch(name, codecName))
            return "ISO-8859-1";
    }
    if (codecNameMatch("System", codecName))
        return "System";
    return nullptr;
}

} // namespace

QTextStream::QTextStream(QIODevice *device) : device(device) {}

void QTextStream::setCodec(const char *codecName)
{
    const char *name = canonicalCodecName(codecName);
    if (!name)
        return;
    if (std::strcmp(name, "UTF-8") == 0)
        codec = Codec::Utf8;
    else if (std::strcmp(name, "ISO-8859-1") == 0)
        codec = Codec::Latin1;
    else
        codec = Codec::Local;
}

void QTextStream::setCodec(QTextCodec *codec)
{
    if (codec)
        setCodec(codec->m_name);
}

QTextCodec *QTextCodec::codecForName(const char *name)
{
    static QTextCodec utf8("UTF-8");
    static QTextCodec latin1("ISO-8859-1");
    static QTextCodec system("System");
    const char *canonical = canonicalCodecName(name);
    if (!canonical)
        return nullptr;
    if (std::strcmp(canonical, "UTF-8") == 0)
        return &utf8;
    if (std::strcmp(canonical, "ISO-8859-1") == 0)
        return &latin1;
    return &system;
}

std::vector<std::byte> QTextCodec::name() const
{
    std::vector<std::byte> bytes;
    for (const char *p = m_name; *p != '\0'; ++p)
        bytes.push_back(static_cast<std::byte>(*p));
    return bytes;
}

std::u16string QTextStream::decode(const char *data, std::size_t len) const
{
    if (len == 0)
        return std::u16string();
    switch (codec) {
    case Codec::Utf8:
        return utf8ToUtf16(reinterpret_cast<const unsigned char *>(data), len);
    case Codec::Latin1:
        return std::u16string(reinterpret_cast<const unsigned char *>(data),
                              reinterpret_cast<const unsigned char *>(data) + len);
    case Codec::Local:
        break;
    }
    return local8BitToUtf16(data, len);
}

// Mirrors QTextStreamPrivate::fillReadBuffer. Text mode (dropping '\r') is left to the device.
// A character split over two reads is decoded when it is complete (Qt keeps converter state).
bool QTextStream::fillReadBuffer()
{
    char buf[bufferSize];
    const qint64 bytesRead = device->read(buf, static_cast<qint64>(bufferSize));
    if (bytesRead <= 0) {
        // At the end: an incomplete character is decoded as it is.
        if (pendingBytes.empty())
            return false;
        readBuffer += decode(pendingBytes.data(), pendingBytes.size());
        pendingBytes.clear();
        return true;
    }

    std::string data = pendingBytes;
    data.append(buf, static_cast<std::size_t>(bytesRead));
    pendingBytes.clear();
    if (autoDetectUnicode) {
        if (data.size() < 3 && data == std::string("\xef\xbb\xbf", data.size()) && !device->atEnd()) {
            pendingBytes = data; // too little to tell yet
            return true;
        }
        autoDetectUnicode = false;
        if (data.compare(0, 3, "\xef\xbb\xbf") == 0) {
            codec = Codec::Utf8;
            data.erase(0, 3);
        }
    }

    std::size_t complete = data.size();
    if (codec == Codec::Utf8)
        complete = utf8CompleteLength(data.data(), data.size());
    else if (codec == Codec::Local)
        complete = local8BitCompleteLength(data.data(), data.size());
    pendingBytes.assign(data, complete, std::string::npos);
    readBuffer += decode(data.data(), complete);
    return true;
}

// Mirrors QTextStreamPrivate::scan: finds the next delimiter within maxlen characters (0: no
// limit), reading more from the device as needed. On success the token starts at
// readBufferOffset and has *length characters; consumeLastToken() then consumes it (and the
// delimiter, for a line end).
bool QTextStream::scan(std::size_t *length, int maxlen, Delimiter delimiter)
{
    std::size_t totalSize = 0;
    std::size_t delimSize = 0;
    bool consumeDelimiter = false;
    bool foundToken = false;
    std::size_t offset = readBufferOffset;
    char16_t lastChar = 0;
    const auto withinMax = [&] { return maxlen <= 0 || totalSize < static_cast<std::size_t>(maxlen); };

    do {
        for (; !foundToken && offset < readBuffer.size() && withinMax(); ++offset) {
            const char16_t ch = readBuffer[offset];
            ++totalSize;
            switch (delimiter) {
            case Delimiter::Space:
                if (isSpaceChar(ch)) {
                    foundToken = true;
                    delimSize = 1;
                }
                break;
            case Delimiter::NotSpace:
                if (!isSpaceChar(ch)) {
                    foundToken = true;
                    delimSize = 1;
                }
                break;
            case Delimiter::EndOfLine:
                if (ch == '\n') {
                    foundToken = true;
                    delimSize = lastChar == '\r' ? 2 : 1;
                    consumeDelimiter = true;
                }
                lastChar = ch;
                break;
            }
        }
    } while (!foundToken && withinMax() && fillReadBuffer());

    if (totalSize == 0)
        return false;

    // A '\r' at the very end is not part of the last line.
    if (delimiter == Delimiter::EndOfLine && !foundToken && device->atEnd() && pendingBytes.empty()
        && lastChar == '\r') {
        consumeDelimiter = true;
        ++delimSize;
    }

    if (length)
        *length = totalSize - delimSize;
    lastTokenSize = totalSize;
    if (!consumeDelimiter)
        lastTokenSize -= delimSize;
    return true;
}

void QTextStream::consumeLastToken()
{
    if (lastTokenSize)
        consume(lastTokenSize);
    lastTokenSize = 0;
}

void QTextStream::consume(std::size_t size)
{
    readBufferOffset += size;
    if (readBufferOffset >= readBuffer.size()) {
        readBufferOffset = 0;
        readBuffer.clear();
    } else if (readBufferOffset > bufferSize) {
        readBuffer.erase(0, readBufferOffset);
        readBufferOffset = 0;
    }
}

bool QTextStream::getChar(char16_t *ch)
{
    // A read may give no characters yet (only part of a character or of a byte order mark).
    while (readBuffer.empty()) {
        if (!fillReadBuffer()) {
            *ch = 0;
            return false;
        }
    }
    *ch = readBuffer[readBufferOffset];
    consume(1);
    return true;
}

void QTextStream::ungetChar(char16_t ch)
{
    if (readBufferOffset == 0)
        readBuffer.insert(readBuffer.begin(), ch);
    else
        readBuffer[--readBufferOffset] = ch;
}

// QTextStream::atEnd: Qt keeps only unread text in its read buffer.
bool QTextStream::atEnd() const
{
    if (!device) {
        std::cerr << "QTextStream: No device\n";
        return true;
    }
    return readBufferOffset >= readBuffer.size() && device->atEnd();
}

QString QTextStream::readAll()
{
    if (!device)
        return QString();
    while (fillReadBuffer()) {
    }
    const QString result = toQString(readBuffer.data() + readBufferOffset, readBuffer.size() - readBufferOffset);
    readBuffer.clear();
    readBufferOffset = 0;
    return result;
}

QString QTextStream::readLine(qint64 maxlen)
{
    std::size_t length = 0;
    if (!device || !scan(&length, static_cast<int>(maxlen), Delimiter::EndOfLine))
        return QString();
    const QString line = toQString(readBuffer.data() + readBufferOffset, length);
    consumeLastToken();
    return line;
}

// The next word, after any white space.
QString QTextStream::word()
{
    if (!device)
        return QString();
    scan(nullptr, 0, Delimiter::NotSpace);
    consumeLastToken();
    std::size_t length = 0;
    if (!scan(&length, 0, Delimiter::Space))
        return QString();
    const QString result = toQString(readBuffer.data() + readBufferOffset, length);
    consumeLastToken();
    return result;
}

// Mirrors QTextStreamPrivate::getNumber with integer base 0 (detected from the prefix) in the C
// locale.
bool QTextStream::getNumber(qulonglong *ret)
{
    scan(nullptr, 0, Delimiter::NotSpace);
    consumeLastToken();

    int base = 10;
    char16_t ch = 0;
    if (!getChar(&ch))
        return false;
    if (ch == '0') {
        char16_t ch2 = 0;
        if (!getChar(&ch2)) {
            *ret = 0;
            return true;
        }
        const char16_t lower = ch2 < 0x80 ? static_cast<char16_t>(std::tolower(ch2)) : ch2;
        if (lower == 'x')
            base = 16;
        else if (lower == 'b')
            base = 2;
        else if (ch2 >= '0' && ch2 <= '7')
            base = 8;
        ungetChar(ch2);
    } else if (ch != '-' && ch != '+' && !isAsciiDigit(ch)) {
        ungetChar(ch);
        return false;
    }
    ungetChar(ch);

    qulonglong val = 0;
    char16_t dig = 0;
    int ndigits = 0;
    switch (base) {
    case 2:
    case 16: {
        char16_t pf1 = 0;
        char16_t pf2 = 0;
        getChar(&pf1);
        getChar(&pf2);
        while (getChar(&dig)) {
            const char16_t n = dig < 0x80 ? static_cast<char16_t>(std::tolower(dig)) : dig;
            if (base == 2 && (n == '0' || n == '1')) {
                val = (val << 1) + (n - '0');
            } else if (base == 16 && isAsciiDigit(n)) {
                val = (val << 4) + (n - '0');
            } else if (base == 16 && n >= 'a' && n <= 'f') {
                val = (val << 4) + (10 + n - 'a');
            } else {
                ungetChar(dig);
                break;
            }
            ++ndigits;
        }
        if (ndigits == 0) {
            if (base == 2) { // Qt unwinds the prefix for binary only
                ungetChar(pf2);
                ungetChar(pf1);
            }
            return false;
        }
        break;
    }
    case 8: {
        char16_t pf = 0;
        getChar(&pf);
        while (getChar(&dig)) {
            if (dig >= '0' && dig <= '7') {
                val = val * 8 + (dig - '0');
            } else {
                ungetChar(dig);
                break;
            }
            ++ndigits;
        }
        if (ndigits == 0) {
            ungetChar(pf);
            return false;
        }
        break;
    }
    default: {
        char16_t sign = 0;
        if (!getChar(&sign))
            return false;
        if (sign != '-' && sign != '+') {
            if (!isAsciiDigit(sign)) {
                ungetChar(sign);
                return false;
            }
            val += sign - '0';
            ++ndigits;
        }
        while (getChar(&dig)) {
            if (isAsciiDigit(dig)) {
                val = val * 10 + (dig - '0');
            } else {
                ungetChar(dig);
                break;
            }
            ++ndigits;
        }
        if (ndigits == 0)
            return false;
        if (sign == '-') {
            qlonglong ival = static_cast<qlonglong>(val);
            if (ival > 0)
                ival = -ival;
            val = static_cast<qulonglong>(ival);
        }
        break;
    }
    }
    *ret = val;
    return true;
}

// Mirrors QTextStreamPrivate::getReal in the C locale: a state machine collects the characters
// of the number, which QString::toDouble then converts; "nan", "inf" and signed forms in any
// case are accepted too.
bool QTextStream::getReal(double *f)
{
    enum ParserState { Init, Sign, Mantissa, Dot, Abscissa, ExpMark, ExpSign, Exponent, Nan1, Nan2, Inf1, Inf2, NanInf, Done };
    enum InputToken { None, InputSign, InputDigit, InputDot, InputExp, InputI, InputN, InputF, InputA, InputT };
    static const unsigned char table[13][10] = {
        // None InputSign InputDigit InputDot InputExp InputI InputN InputF InputA InputT
        {0, Sign, Mantissa, Dot, 0, Inf1, Nan1, 0, 0, 0},                   // Init
        {0, 0, Mantissa, Dot, 0, Inf1, Nan1, 0, 0, 0},                      // Sign
        {Done, Done, Mantissa, Dot, ExpMark, 0, 0, 0, 0, 0},                // Mantissa
        {0, 0, Abscissa, 0, 0, 0, 0, 0, 0, 0},                              // Dot
        {Done, Done, Abscissa, Done, ExpMark, 0, 0, 0, 0, 0},               // Abscissa
        {0, ExpSign, Exponent, 0, 0, 0, 0, 0, 0, 0},                        // ExpMark
        {0, 0, Exponent, 0, 0, 0, 0, 0, 0, 0},                              // ExpSign
        {Done, Done, Exponent, Done, Done, 0, 0, 0, 0, 0},                  // Exponent
        {0, 0, 0, 0, 0, 0, 0, 0, Nan2, 0},                                  // Nan1
        {0, 0, 0, 0, 0, 0, NanInf, 0, 0, 0},                                // Nan2
        {0, 0, 0, 0, 0, 0, Inf2, 0, 0, 0},                                  // Inf1
        {0, 0, 0, 0, 0, 0, 0, NanInf, 0, 0},                                // Inf2
        {Done, 0, 0, 0, 0, 0, 0, 0, 0, 0},                                  // NanInf
    };

    scan(nullptr, 0, Delimiter::NotSpace);
    consumeLastToken();

    constexpr int maxSize = 128;
    std::string buf;
    ParserState state = Init;
    char16_t c = 0;
    while (getChar(&c)) {
        InputToken input = None;
        switch (c) {
        case '0': case '1': case '2': case '3': case '4':
        case '5': case '6': case '7': case '8': case '9':
            input = InputDigit;
            break;
        case 'i': case 'I': input = InputI; break;
        case 'n': case 'N': input = InputN; break;
        case 'f': case 'F': input = InputF; break;
        case 'a': case 'A': input = InputA; break;
        case 't': case 'T': input = InputT; break;
        case '.': input = InputDot; break;
        case 'e': case 'E': input = InputExp; break;
        case '-': case '+': input = InputSign; break;
        default: break;
        }

        state = ParserState(table[state][input]);
        if (state == Init || state == Done || int(buf.size()) > maxSize - 5) {
            ungetChar(c);
            if (int(buf.size()) > maxSize - 5) { // ignore the rest of the digits
                while (getChar(&c)) {
                    if (!isAsciiDigit(c)) {
                        ungetChar(c);
                        break;
                    }
                }
            }
            break;
        }
        buf += toLatin1(c);
    }

    if (buf.empty())
        return false;

    std::string lower;
    for (char ch : buf)
        lower += static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    if (lower == "nan" || lower == "+nan" || lower == "-nan") {
        *f = std::numeric_limits<double>::quiet_NaN();
        return true;
    }
    if (lower == "inf" || lower == "+inf") {
        *f = std::numeric_limits<double>::infinity();
        return true;
    }
    if (lower == "-inf") {
        *f = -std::numeric_limits<double>::infinity();
        return true;
    }
    bool ok = false;
    *f = QString(buf).toDouble(&ok);
    return ok;
}

void QTextStream::write(const std::u16string &text)
{
    if (!device || text.empty())
        return;
    std::string bytes;
    switch (codec) {
    case Codec::Utf8:
        bytes = utf16ToUtf8(text);
        break;
    case Codec::Latin1:
        for (char16_t c : text)
            bytes += c > 0xff ? '?' : static_cast<char>(c);
        break;
    case Codec::Local:
        bytes = utf16ToLocal8Bit(text);
        break;
    }
    // QTextStreamPrivate::flushWriteBuffer: a failed write sets WriteFailed.
    if (device->write(bytes.data(), static_cast<qint64>(bytes.size())) != static_cast<qint64>(bytes.size()))
        m_status = WriteFailed;
}

QTextStream &QTextStream::operator<<(QChar c)
{
    write(std::u16string(1, c.unicode()));
    return *this;
}

QTextStream &QTextStream::operator<<(char c)
{
    write(std::u16string(1, static_cast<unsigned char>(c)));
    return *this;
}

QTextStream &QTextStream::operator<<(short i) { return *this << qlonglong(i); }
QTextStream &QTextStream::operator<<(unsigned short i) { return *this << qulonglong(i); }
QTextStream &QTextStream::operator<<(int i) { return *this << qlonglong(i); }
QTextStream &QTextStream::operator<<(unsigned int i) { return *this << qulonglong(i); }
QTextStream &QTextStream::operator<<(long i) { return *this << qlonglong(i); }
QTextStream &QTextStream::operator<<(unsigned long i) { return *this << qulonglong(i); }

QTextStream &QTextStream::operator<<(qlonglong i)
{
    const std::string s = std::to_string(i);
    write(std::u16string(s.begin(), s.end()));
    return *this;
}

QTextStream &QTextStream::operator<<(qulonglong i)
{
    const std::string s = std::to_string(i);
    write(std::u16string(s.begin(), s.end()));
    return *this;
}

QTextStream &QTextStream::operator<<(float f)
{
    return *this << double(f);
}

QTextStream &QTextStream::operator<<(double f)
{
    const std::string s = doubleToSignificantDigits(f, 6);
    write(std::u16string(s.begin(), s.end()));
    return *this;
}

QTextStream &QTextStream::operator<<(const QString &s)
{
    write(toUtf16(s));
    return *this;
}

QTextStream &QTextStream::operator<<(const char *s)
{
    if (s)
        write(std::u16string(reinterpret_cast<const unsigned char *>(s),
                             reinterpret_cast<const unsigned char *>(s) + std::char_traits<char>::length(s)));
    return *this;
}

QTextStream &QTextStream::operator<<(const std::string &s)
{
    return *this << QString(s);
}

QTextStream &QTextStream::operator>>(QChar &c)
{
    char16_t ch = 0;
    if (device) {
        scan(nullptr, 0, Delimiter::NotSpace); // reads ahead, but consumes nothing (as in Qt)
        lastTokenSize = 0;
        getChar(&ch);
    }
    c = QChar(ch);
    return *this;
}

QTextStream &QTextStream::operator>>(char &c)
{
    QChar ch;
    *this >> ch;
    c = toLatin1(ch.unicode());
    return *this;
}

namespace {

template <typename T>
T fromNumber(bool ok, qulonglong value)
{
    return ok ? static_cast<T>(value) : T(0);
}

} // namespace

#define QTEXTSTREAM_READ_INTEGER(type)                                \
    QTextStream &QTextStream::operator>>(type &i)                     \
    {                                                                 \
        qulonglong value = 0;                                         \
        const bool ok = device && getNumber(&value);                  \
        i = fromNumber<type>(ok, value);                              \
        return *this;                                                 \
    }

QTEXTSTREAM_READ_INTEGER(short)
QTEXTSTREAM_READ_INTEGER(unsigned short)
QTEXTSTREAM_READ_INTEGER(int)
QTEXTSTREAM_READ_INTEGER(unsigned int)
QTEXTSTREAM_READ_INTEGER(long)
QTEXTSTREAM_READ_INTEGER(unsigned long)
QTEXTSTREAM_READ_INTEGER(qlonglong)
QTEXTSTREAM_READ_INTEGER(qulonglong)

#undef QTEXTSTREAM_READ_INTEGER

QTextStream &QTextStream::operator>>(float &f)
{
    double d = 0;
    f = device && getReal(&d) ? static_cast<float>(d) : 0.0f;
    return *this;
}

QTextStream &QTextStream::operator>>(double &f)
{
    double d = 0;
    f = device && getReal(&d) ? d : 0.0;
    return *this;
}

QTextStream &QTextStream::operator>>(QString &s)
{
    s = word();
    return *this;
}

QTextStream &QTextStream::operator>>(char *c)
{
    const QString w = word();
    for (const QChar ch : w)
        *c++ = toLatin1(ch.unicode());
    *c = '\0';
    return *this;
}

QTextStream &QTextStream::operator>>(std::string &s)
{
    s = word().toStdString();
    return *this;
}
