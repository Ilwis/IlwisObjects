#pragma once
// IWYU pragma: private, include <QString>

#include "qglobal.h"
#include "qchar.h"
#include "qnamespace.h"

#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

class QDataStream;
class QRegExp;
class QRegularExpression;
class QStringList;
struct QStringTestAccess;

// The subset of Qt 5.12's QLatin1String used by IlwisObjects: a view on Latin-1 text, which is
// not copied. Only the constructors and the conversion to QString are provided.
class QLatin1String
{
public:
    constexpr QLatin1String() noexcept = default;
    // A null pointer gives an empty string.
    constexpr explicit QLatin1String(const char *s) noexcept
        : m_size(s ? static_cast<int>(std::char_traits<char>::length(s)) : 0), m_data(s)
    {
    }
    constexpr QLatin1String(const char *s, int size) noexcept : m_size(size), m_data(s) {}

    constexpr const char *latin1() const noexcept { return m_data; }
    constexpr const char *data() const noexcept { return m_data; }
    constexpr int size() const noexcept { return m_size; }

private:
    int m_size = 0;
    const char *m_data = nullptr;
};

class QCharRef;

// Drop-in replacement for the subset of Qt 5.12's QString used by IlwisObjects.
// Storage is UTF-16, so sizes and indices count UTF-16 code units, as in Qt.
// Unlike Qt there is no null state: a null QString and an empty QString are the same thing.
class KERNELSHARED_EXPORT QString
{
public:
    // Plain pointers, as in Qt. Like std::string, any change to the string may invalidate them.
    using iterator = QChar *;
    using const_iterator = const QChar *;
    using Iterator = iterator;
    using ConstIterator = const_iterator;
    using reverse_iterator = std::reverse_iterator<iterator>;
    using const_reverse_iterator = std::reverse_iterator<const_iterator>;

    // STL compatibility (e.g. std::back_inserter); size_type is int, as in Qt 5.
    using size_type = int;
    using difference_type = std::ptrdiff_t;
    using value_type = QChar;
    using reference = QChar &;
    using const_reference = const QChar &;
    using pointer = QChar *;
    using const_pointer = const QChar *;

    QString() = default;
    // Decoded as UTF-8. A null pointer gives an empty string.
    QString(const char *str);
    // Stands in for QString(const QByteArray &): decoded as UTF-8, up to the first zero byte.
    QString(const std::vector<std::byte> &ba);
    // Not in Qt: implicit counterpart of QString::fromStdString(). Decoded as UTF-8, embedded
    // zero bytes included.
    QString(const std::string &str);
    QString(QLatin1String latin1) : QString(fromLatin1(latin1.data(), latin1.size())) {}
    // As in Qt: a one-character string (implicit). A char needs QChar(c), since QChar(char) is explicit.
    QString(QChar c) : d(1, static_cast<char16_t>(c.unicode())) {}
    QString(const QString &other) = default;
    QString(QString &&other) noexcept = default;

    QString &operator=(const QString &other) = default;
    QString &operator=(QString &&other) noexcept = default;
    // As in Qt: const char * is UTF-8, a char is Latin-1. std::string converts implicitly.
    QString &operator=(const char *str) { return *this = QString(str); }
    QString &operator=(char c) { d.assign(1, static_cast<char16_t>(static_cast<unsigned char>(c))); return *this; }
    QString &operator=(QChar c) { d.assign(1, static_cast<char16_t>(c.unicode())); return *this; }
    // Not in Qt: without it a char16_t would convert to char (a standard conversion beats the
    // conversion to QChar) and lose its high byte.
    QString &operator=(char16_t c) { d.assign(1, c); return *this; }

    QString &operator+=(const QString &s) { d += s.d; return *this; }
    QString &operator+=(const char *str) { return *this += QString(str); }
    QString &operator+=(char c) { d.push_back(static_cast<char16_t>(static_cast<unsigned char>(c))); return *this; }
    QString &operator+=(QChar c) { d.push_back(static_cast<char16_t>(c.unicode())); return *this; }
    QString &operator+=(char16_t c) { d.push_back(c); return *this; }  // not in Qt, see operator=

    // Concatenation, with the same argument rules as +=. const char * and std::string convert
    // implicitly on either side.
    friend QString operator+(const QString &a, const QString &b) { QString r(a); r += b; return r; }
    friend QString operator+(const QString &a, char b) { QString r(a); r += b; return r; }
    friend QString operator+(char a, const QString &b) { QString r; r = a; r += b; return r; }
    friend QString operator+(const QString &a, QChar b) { QString r(a); r += b; return r; }
    friend QString operator+(QChar a, const QString &b) { QString r; r = a; r += b; return r; }
    friend QString operator+(const QString &a, char16_t b) { QString r(a); r += b; return r; }
    friend QString operator+(char16_t a, const QString &b) { QString r; r = a; r += b; return r; }

    // Comparison by UTF-16 code unit values, case-sensitive, as in Qt. const char * (UTF-8) and
    // std::string convert implicitly to QString, on either side. A char compares as a QChar,
    // which it converts to through int (as in Qt), i.e. as a one-character string. All six
    // operators are written out (not <=>) so that the header also compiles as C++17.
    friend bool operator==(const QString &a, const QString &b) noexcept { return a.d == b.d; }
    friend bool operator!=(const QString &a, const QString &b) noexcept { return a.d != b.d; }
    friend bool operator<(const QString &a, const QString &b) noexcept { return a.d < b.d; }
    friend bool operator>(const QString &a, const QString &b) noexcept { return a.d > b.d; }
    friend bool operator<=(const QString &a, const QString &b) noexcept { return a.d <= b.d; }
    friend bool operator>=(const QString &a, const QString &b) noexcept { return a.d >= b.d; }

    friend bool operator==(const QString &a, QChar b) noexcept { return compareChar(a, b) == 0; }
    friend bool operator!=(const QString &a, QChar b) noexcept { return compareChar(a, b) != 0; }
    friend bool operator<(const QString &a, QChar b) noexcept { return compareChar(a, b) < 0; }
    friend bool operator>(const QString &a, QChar b) noexcept { return compareChar(a, b) > 0; }
    friend bool operator<=(const QString &a, QChar b) noexcept { return compareChar(a, b) <= 0; }
    friend bool operator>=(const QString &a, QChar b) noexcept { return compareChar(a, b) >= 0; }
    friend bool operator==(QChar a, const QString &b) noexcept { return compareChar(b, a) == 0; }
    friend bool operator!=(QChar a, const QString &b) noexcept { return compareChar(b, a) != 0; }
    friend bool operator<(QChar a, const QString &b) noexcept { return compareChar(b, a) > 0; }
    friend bool operator>(QChar a, const QString &b) noexcept { return compareChar(b, a) < 0; }
    friend bool operator<=(QChar a, const QString &b) noexcept { return compareChar(b, a) >= 0; }
    friend bool operator>=(QChar a, const QString &b) noexcept { return compareChar(b, a) <= 0; }

    // Number of UTF-16 code units (a character above U+FFFF counts as 2). int, as in Qt 5.
    int size() const { return static_cast<int>(d.size()); }
    int length() const { return size(); }
    bool isEmpty() const { return d.empty(); }
    // Difference from Qt: there is no separate null state, so this is the same as isEmpty()
    // (in Qt QString("") is empty but not null).
    bool isNull() const { return d.empty(); }

    // The UTF-16 code unit at i; i must be a valid index (0 <= i < size()).
    const QChar operator[](int i) const { assert(i >= 0 && i < size()); return begin()[i]; }
    // As operator[] const (Qt asserts 0 <= i < size() too).
    const QChar at(int i) const { assert(i >= 0 && i < size()); return begin()[i]; }
    // As in Qt 5, a QCharRef proxy; only i >= 0 is required. Reading at or past the end gives
    // QChar() (so s[0] on an empty string is QChar(0)); writing past the end first pads the
    // string with spaces up to i.
    inline QCharRef operator[](int i);

    // The position of the first occurrence of str / ch at or after from, -1 if there is none
    // (case-sensitive). A negative from counts from the end; for str a from before the start
    // gives -1, for ch it starts at 0 (both as in Qt). An empty str is found at from.
    int indexOf(const QString &str, int from = 0) const;
    int indexOf(QChar ch, int from = 0) const;
    // The position of the last occurrence of str that starts at or before the last code unit,
    // -1 if there is none (case-sensitive). An empty str gives size() - 1, as in Qt 5.
    int lastIndexOf(const QString &str) const;
    // The position of the last ch at or before from, -1 if there is none (case-sensitive). A
    // negative from counts from the end (-1: the last code unit), as in Qt.
    int lastIndexOf(QChar ch, int from = -1) const;
    // The number of (possibly overlapping) occurrences of str; an empty str gives size() + 1.
    int count(const QString &str) const;
    // The number of occurrences of ch; Qt::CaseInsensitive folds each code unit on its own.
    int count(QChar ch, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    // Case-sensitive by default; Qt::CaseInsensitive compares as compare() does (Unicode case
    // folding). Difference from Qt: QString().endsWith("") is true here (Qt: false, as a null
    // string only ends with a null string).
    bool endsWith(const QString &s, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    // As endsWith() (the same difference for QString().startsWith("")).
    bool startsWith(const QString &s, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    // Whether the last / first code unit is c (false for an empty string).
    bool endsWith(QChar c, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    bool startsWith(QChar c, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    // As in Qt: <0, 0 or >0 as this string sorts before, equal to or after s. Case-sensitive
    // compares UTF-16 code units (the difference of the first unequal ones, else -1/0/1 by
    // length); Qt::CaseInsensitive compares the case-folded characters the same way.
    int compare(const QString &s, Qt::CaseSensitivity cs = Qt::CaseSensitive) const noexcept;

    QString &append(const QString &str) { d += str.d; return *this; }
    QString &append(QChar ch) { d.push_back(static_cast<char16_t>(ch.unicode())); return *this; }
    QString &prepend(const QString &str) { d.insert(0, str.d); return *this; }
    QString &prepend(QChar ch) { d.insert(d.begin(), static_cast<char16_t>(ch.unicode())); return *this; }
    // Removes n code units from position (counted from the end when negative). Nothing happens
    // when position is out of range or n <= 0; n past the end removes up to the end.
    QString &remove(int position, int n);

    // Full Unicode lower case, as in Qt: U+0130 (I with dot above) becomes "i" + U+0307.
    QString toLower() const;
    // As in Qt: the full upper case, so a string may grow ("ß" gives "SS", "ﬁ" gives "FI").
    QString toUpper() const;
    // Without white space (QChar::isSpace) at the start and end.
    QString trimmed() const;
    // The string times times; empty for times <= 0.
    QString repeated(int times) const;
    // Stands in for QByteArray toUtf8(); an unpaired surrogate becomes '?' (as toStdString()).
    std::vector<std::byte> toUtf8() const;

    // As in Qt, in the C locale: integers in decimal, a double in format 'g', 'f' or 'e'
    // ('G', 'E' for capitals) with precision digits (significant digits for 'g'; 6 by default).
    static QString number(int n);
    static QString number(unsigned int n);
    static QString number(long n);
    static QString number(unsigned long n);
    static QString number(long long n);
    static QString number(unsigned long long n);
    static QString number(double n, char format = 'g', int precision = 6);

    // The first / last n UTF-16 code units. As in Qt, n < 0 or n >= size() gives the whole string.
    QString left(int n) const;
    QString right(int n) const;
    // n UTF-16 code units from position; n < 0 means up to the end. Out-of-range values are
    // clipped as in Qt: a negative position shortens n by the same amount, a position past the
    // end gives an empty string.
    QString mid(int position, int n = -1) const;

    // UTF-8 encoded; an unpaired surrogate becomes '?'.
    std::string toStdString() const;
    // The UTF-16 code units as they are (e.g. for std::filesystem::path, which then names the file
    // correctly on every platform).
    std::u16string toStdU16String() const { return d; }

    // Same as QString(str): UTF-8, embedded zero bytes kept.
    static QString fromStdString(const std::string &str);
    // The system's local 8-bit encoding: the ANSI code page on Windows (as Qt), UTF-8 elsewhere
    // (Qt follows the locale, which is UTF-8 on current systems). size < 0 means up to the first
    // zero byte; a null str gives an empty string.
    static QString fromLocal8Bit(const char *str, int size = -1);
    // Stands in for fromLocal8Bit(const QByteArray &): converts up to the first zero byte.
    static QString fromLocal8Bit(const std::vector<std::byte> &str);
    // UTF-8 (as QString(const char *)), with Qt's decoder: invalid sequences become U+FFFD. size < 0
    // means up to the first zero byte (with a size, zero bytes are kept); a null str gives an
    // empty string.
    static QString fromUtf8(const char *str, int size = -1);
    // Stands in for fromUtf8(const QByteArray &): converts up to the first zero byte.
    static QString fromUtf8(const std::vector<std::byte> &str);
    // Each byte becomes the character U+0000..U+00FF. size < 0 means up to the first zero byte.
    static QString fromLatin1(const char *str, int size = -1);

    // Stands in for QByteArray toLatin1(): one byte per UTF-16 code unit, '?' for units above
    // U+00FF (so a character stored as a surrogate pair gives "??").
    std::vector<std::byte> toLatin1() const;
    // Stands in for QByteArray toLocal8Bit(): the system's local 8-bit encoding (Windows: the ANSI
    // code page; elsewhere UTF-8); characters it cannot represent become '?'.
    std::vector<std::byte> toLocal8Bit() const;

    // Number conversions as in Qt: always the C locale, leading and trailing white space
    // ignored, no group separators. base is 2..36, or 0 for C notation ("0x1f" hex, "017"
    // octal). On failure 0 is returned. If ok is given it is set to true or false.
    short toShort(bool *ok = nullptr, int base = 10) const;
    unsigned short toUShort(bool *ok = nullptr, int base = 10) const;
    int toInt(bool *ok = nullptr, int base = 10) const;
    unsigned int toUInt(bool *ok = nullptr, int base = 10) const;
    long toLong(bool *ok = nullptr, int base = 10) const;
    unsigned long toULong(bool *ok = nullptr, int base = 10) const;
    long long toLongLong(bool *ok = nullptr, int base = 10) const;
    unsigned long long toULongLong(bool *ok = nullptr, int base = 10) const;
    // Also accepts "nan", "inf", "+inf" and "-inf" in any case. On overflow the result is an
    // infinity, on underflow 0; both count as failure.
    double toDouble(bool *ok = nullptr) const;
    float toFloat(bool *ok = nullptr) const;

    iterator begin() { return reinterpret_cast<QChar *>(d.data()); }
    const_iterator begin() const { return reinterpret_cast<const QChar *>(d.data()); }
    const_iterator cbegin() const { return begin(); }
    iterator end() { return begin() + d.size(); }
    const_iterator end() const { return begin() + d.size(); }
    const_iterator cend() const { return end(); }
    const_iterator constBegin() const { return begin(); }
    const_iterator constEnd() const { return end(); }

    reverse_iterator rbegin() { return reverse_iterator(end()); }
    const_reverse_iterator rbegin() const { return const_reverse_iterator(end()); }
    const_reverse_iterator crbegin() const { return rbegin(); }
    reverse_iterator rend() { return reverse_iterator(begin()); }
    const_reverse_iterator rend() const { return const_reverse_iterator(begin()); }
    const_reverse_iterator crend() const { return rend(); }

    // The const versions require a non-empty string. The non-const ones are operator[](0) and
    // operator[](size() - 1), as in Qt: front() of an empty string reads QChar(), back() asserts.
    QChar front() const { assert(!d.empty()); return QChar(d.front()); }
    inline QCharRef front();
    QChar back() const { assert(!d.empty()); return QChar(d.back()); }
    inline QCharRef back();

    void push_back(QChar c) { d.push_back(c.unicode()); }
    void push_back(const QString &s) { d += s.d; }

    // Replace every occurrence, left to right and without overlap; inserted text is not searched
    // again. An empty before inserts after at every position, including the end. const char *,
    // std::string and char arguments convert implicitly (a char >= 0x80 converts through int to
    // 0xFFxx, as in Qt).
    QString &replace(const QString &before, const QString &after, Qt::CaseSensitivity cs = Qt::CaseSensitive);
    QString &replace(QChar before, QChar after, Qt::CaseSensitivity cs = Qt::CaseSensitive);
    QString &replace(QChar ch, const QString &after, Qt::CaseSensitivity cs = Qt::CaseSensitive);

    // Qt 5.12's QString::SplitBehavior (Qt::SplitBehavior only came in Qt 5.14).
    enum SplitBehavior { KeepEmptyParts, SkipEmptyParts };

    // Splits at every occurrence of sep (case-sensitive). With KeepEmptyParts (the default) an
    // empty string gives one empty part, and an empty sep splits between all code units with an
    // empty part at both ends; SkipEmptyParts leaves out all empty parts. const char *,
    // std::string and char arguments convert implicitly.
    QStringList split(const QString &sep, SplitBehavior behavior = KeepEmptyParts) const;
    QStringList split(QChar sep, SplitBehavior behavior = KeepEmptyParts) const;
    // Splits where sep matches, as Qt does; an empty match splits off one code unit. Needs
    // <QRegExp>, as in Qt.
    QStringList split(const QRegExp &sep, SplitBehavior behavior = KeepEmptyParts) const;
    // Splits where re matches, as Qt does (its global match: after an empty match the next one
    // starts one character further). An invalid re prints a warning and gives an empty list.
    // Needs <QRegularExpression>, as in Qt.
    QStringList split(const QRegularExpression &re, SplitBehavior behavior = KeepEmptyParts) const;

    // Removes every occurrence of str, left to right; an empty str removes nothing. const char *
    // and std::string arguments convert implicitly.
    QString &remove(const QString &str, Qt::CaseSensitivity cs = Qt::CaseSensitive);
    // Removes every occurrence of ch. As in Qt, case-insensitive matching folds each UTF-16
    // code unit on its own (no surrogate pairs).
    QString &remove(QChar ch, Qt::CaseSensitivity cs = Qt::CaseSensitive);

    // Case-insensitive matching uses Unicode simple case folding, as Qt does. An empty str is
    // contained in every string.
    bool contains(const QString &str, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    bool contains(QChar ch, Qt::CaseSensitivity cs = Qt::CaseSensitive) const;
    // An invalid re prints a warning and returns false. Needs <QRegularExpression>, as in Qt.
    bool contains(const QRegularExpression &re) const;

    // QRegExp searches; they need <QRegExp>, as in Qt, and leave rx itself unchanged (cap() still
    // refers to rx's own last indexIn()).
    bool contains(const QRegExp &rx) const;
    // The position of the first match at or after from (counted from the end when negative); -1 if
    // there is none.
    int indexOf(const QRegExp &rx, int from = 0) const;
    // The position of the last match that starts at or before the last code unit (so not an empty
    // match at the very end); -1 if there is none.
    int lastIndexOf(const QRegExp &rx) const;
    // Removes every match, left to right (an empty match removes nothing).
    QString &remove(const QRegExp &rx);
    // Replaces every match, left to right, with after; "\1" ... "\99" in after stand for the
    // captured texts (ASCII digits only: Qt also takes other Unicode digits). After an empty match
    // the search goes on one code unit further, so "abc" with "x*" and "-" gives "-a-b-c-".
    QString &replace(const QRegExp &rx, const QString &after);

    // Each arg() replaces every occurrence of the lowest-numbered place marker (%1 ... %99, or
    // %L1 ...) with the argument. Without a place marker a warning is printed and the string is
    // returned unchanged. %L is formatted like the plain marker (Qt's C locale).
    // const char * and std::string arguments convert implicitly to QString. With a fieldWidth
    // the argument is padded with fillChar to |fieldWidth| characters: right-aligned when
    // fieldWidth > 0, left-aligned when < 0.
    QString arg(const QString &a, int fieldWidth = 0, QChar fillChar = QLatin1Char(' ')) const;
    QString arg(QChar a, int fieldWidth = 0, QChar fillChar = QLatin1Char(' ')) const;
    // An integer in base 2 ... 36 (lower-case letters), as in Qt: padded with fillChar to
    // |fieldWidth| characters, right-aligned when fieldWidth > 0, left-aligned when < 0. A '0'
    // fill goes after the minus sign (arg(-5, 4, 10, QLatin1Char('0')) gives "-005"). In another
    // base than 10 a negative number is written as its two's complement, as Qt does.
    QString arg(long long a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const;
    QString arg(unsigned long long a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const;
    QString arg(long a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const
    {
        return arg(static_cast<long long>(a), fieldWidth, base, fillChar);
    }
    QString arg(unsigned long a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const
    {
        return arg(static_cast<unsigned long long>(a), fieldWidth, base, fillChar);
    }
    QString arg(int a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const
    {
        return arg(static_cast<long long>(a), fieldWidth, base, fillChar);
    }
    QString arg(unsigned int a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const
    {
        return arg(static_cast<unsigned long long>(a), fieldWidth, base, fillChar);
    }
    QString arg(short a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const
    {
        return arg(static_cast<long long>(a), fieldWidth, base, fillChar);
    }
    QString arg(unsigned short a, int fieldWidth = 0, int base = 10, QChar fillChar = QLatin1Char(' ')) const
    {
        return arg(static_cast<unsigned long long>(a), fieldWidth, base, fillChar);
    }
    // Inserted as a Latin-1 character, not as a number.
    QString arg(char a, int fieldWidth = 0, QChar fillChar = QLatin1Char(' ')) const;
    // fmt is 'f', 'e' or 'g' ('F', 'E', 'G' for capitals); prec -1 means 6. fieldWidth pads with
    // fillChar: right-aligned when positive, left-aligned when negative. As in Qt, a '0' fill with
    // a positive fieldWidth zero-pads the number after its sign ("-01.5"); inf and nan are padded
    // with '0' characters in front instead.
    QString arg(double a, int fieldWidth = 0, char fmt = 'g', int prec = -1,
                QChar fillChar = QLatin1Char(' ')) const;

    // Qt 5.12's multi-argument arg(): one pass in which a1 replaces the lowest-numbered place
    // marker, a2 the next lowest, and so on. Unlike chained arg() calls, place markers inside the
    // arguments are not replaced, and markers %1 ... %999 count. Markers beyond the number of
    // arguments stay; with fewer distinct markers than arguments a warning is printed.
    QString arg(const QString &a1, const QString &a2) const;
    QString arg(const QString &a1, const QString &a2, const QString &a3) const;
    QString arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4) const;
    QString arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                const QString &a5) const;
    QString arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                const QString &a5, const QString &a6) const;
    QString arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                const QString &a5, const QString &a6, const QString &a7) const;
    QString arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                const QString &a5, const QString &a6, const QString &a7, const QString &a8) const;
    QString arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                const QString &a5, const QString &a6, const QString &a7, const QString &a8,
                const QString &a9) const;

private:
    friend struct QStringTestAccess;
    friend class QDir;
    friend class QCharRef;
    friend class QFileInfo;
    friend class QUrl;
    friend class QUrlQuery;
    friend class QLibrary;
    friend class QPluginLoader;
    friend class QDebug;
    friend KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QString &str);

    QString argImpl(const std::u16string &a, int fieldWidth = 0, QChar fillChar = QLatin1Char(' ')) const;
    QString multiArg(std::initializer_list<const QString *> args) const;

    // <0, 0 or >0 as a compares to the one-character string b.
    static int compareChar(const QString &a, QChar b) noexcept
    {
        const char16_t c = static_cast<char16_t>(b.unicode());
        return std::u16string_view(a.d).compare(std::u16string_view(&c, 1));
    }

    std::u16string d;
};

// Qt 5's QCharRef: what the non-const QString::operator[], front() and back() return. It reads
// and writes the character at index i of the string when used, so it stays valid while the
// string grows; reads past the end give QChar(), writes past the end pad the string with spaces.
// Like Qt's, it is not a QChar &: QChar &c = s[i] does not compile (const QChar &c = s[i] copies).
class QCharRef
{
public:
    QCharRef(const QCharRef &) = default;

    operator QChar() const
    {
        if (i < s.size())
            return QChar(s.d[static_cast<std::size_t>(i)]);
        return QChar();
    }

    QCharRef &operator=(QChar c)
    {
        if (i >= s.size())
            s.d.resize(static_cast<std::size_t>(i) + 1, u' ');
        s.d[static_cast<std::size_t>(i)] = static_cast<char16_t>(c.unicode());
        return *this;
    }
    // One assignment per QChar constructor, as in Qt (char and uchar as Latin-1).
    QCharRef &operator=(char c) { return operator=(QChar(c)); }
    QCharRef &operator=(unsigned char c) { return operator=(QChar(c)); }
    QCharRef &operator=(const QCharRef &c) { return operator=(QChar(c)); }
    QCharRef &operator=(unsigned short rc) { return operator=(QChar(rc)); }
    QCharRef &operator=(short rc) { return operator=(QChar(rc)); }
    QCharRef &operator=(unsigned int rc) { return operator=(QChar(rc)); }
    QCharRef &operator=(int rc) { return operator=(QChar(rc)); }
    QCharRef &operator=(QLatin1Char c) { return operator=(QChar(c)); }
    QCharRef &operator=(char16_t c) { return operator=(QChar(c)); }

    // The QChar members, applied to the current character.
    unsigned short unicode() const { return QChar(*this).unicode(); }
    char toLatin1() const { return QChar(*this).toLatin1(); }
    bool isDigit() const { return QChar(*this).isDigit(); }
    bool isLetter() const { return QChar(*this).isLetter(); }
    QChar toLower() const { return QChar(*this).toLower(); }
    QChar toUpper() const { return QChar(*this).toUpper(); }

    // Qt's QChar comparisons are free functions that also take a QCharRef (converted to QChar);
    // the wrapper's are hidden friends of QChar, which a QCharRef argument does not find.
    friend bool operator==(const QCharRef &a, QChar b) { return QChar(a) == b; }
    friend bool operator!=(const QCharRef &a, QChar b) { return QChar(a) != b; }
    friend bool operator<(const QCharRef &a, QChar b) { return QChar(a) < b; }
    friend bool operator>(const QCharRef &a, QChar b) { return QChar(a) > b; }
    friend bool operator<=(const QCharRef &a, QChar b) { return QChar(a) <= b; }
    friend bool operator>=(const QCharRef &a, QChar b) { return QChar(a) >= b; }
    friend bool operator==(QChar a, const QCharRef &b) { return a == QChar(b); }
    friend bool operator!=(QChar a, const QCharRef &b) { return a != QChar(b); }
    friend bool operator<(QChar a, const QCharRef &b) { return a < QChar(b); }
    friend bool operator>(QChar a, const QCharRef &b) { return a > QChar(b); }
    friend bool operator<=(QChar a, const QCharRef &b) { return a <= QChar(b); }
    friend bool operator>=(QChar a, const QCharRef &b) { return a >= QChar(b); }
    friend bool operator==(const QCharRef &a, const QCharRef &b) { return QChar(a) == QChar(b); }
    friend bool operator!=(const QCharRef &a, const QCharRef &b) { return QChar(a) != QChar(b); }
    friend bool operator<(const QCharRef &a, const QCharRef &b) { return QChar(a) < QChar(b); }
    friend bool operator>(const QCharRef &a, const QCharRef &b) { return QChar(a) > QChar(b); }
    friend bool operator<=(const QCharRef &a, const QCharRef &b) { return QChar(a) <= QChar(b); }
    friend bool operator>=(const QCharRef &a, const QCharRef &b) { return QChar(a) >= QChar(b); }

private:
    friend class QString;
    QCharRef(QString &str, int idx) : s(str), i(idx) {}

    QString &s;
    int i;
};

inline QCharRef QString::operator[](int i) { assert(i >= 0); return QCharRef(*this, i); }
inline QCharRef QString::front() { return operator[](0); }
inline QCharRef QString::back() { return operator[](size() - 1); }

// A QChar against a string literal, e.g. s[0] == "*", as in operationExpression.cpp. Qt 5 converts
// the literal (UTF-8) to a QString and compares it with the one-character string, so it is equal
// only when the literal is exactly that character. Unlike Qt's QString overloads (which QChar's
// argument-dependent lookup does not find for a const char *) these take only an array, so that
// c == 0 still compares with QChar(0) and not with a null pointer.
template <std::size_t N>
inline bool operator==(QChar a, const char (&b)[N]) { return QString(b) == a; }
template <std::size_t N>
inline bool operator!=(QChar a, const char (&b)[N]) { return QString(b) != a; }
template <std::size_t N>
inline bool operator==(const char (&a)[N], QChar b) { return QString(a) == b; }
template <std::size_t N>
inline bool operator!=(const char (&a)[N], QChar b) { return QString(a) != b; }

// So that split() results can be used with only <QString> included.
#include "qstringlist.h"
