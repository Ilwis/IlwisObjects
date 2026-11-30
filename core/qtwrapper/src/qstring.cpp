#include "qstring.h"
#include "qlocal8bit_p.h"
#include "qstring_p.h"
#include "qregexp.h"
#include "qregularexpression.h"
#include "qunicode_p.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <string_view>
#include <type_traits>
#include <set>
#include <vector>

#include <double-conversion/double-conversion.h>

namespace {

constexpr char16_t ReplacementCharacter = 0xFFFD;

bool isContinuationByte(unsigned char b)
{
    return (b & 0xC0) == 0x80;
}

} // namespace

// Decodes UTF-8 the way Qt 5's QUtf8::convertToUnicode does: a leading BOM is skipped, and
// each decoding error emits one U+FFFD and consumes only the offending lead byte, so the
// bytes after it are decoded again on their own.
std::u16string qtwrapper::utf8ToUtf16(const unsigned char *src, std::size_t len)
{
    std::u16string result;
    result.reserve(len);
    const unsigned char *end = src + len;

    if (len >= 3 && src[0] == 0xEF && src[1] == 0xBB && src[2] == 0xBF)
        src += 3;

    while (src < end) {
        const unsigned char b = *src++;
        if (b < 0x80) {
            result.push_back(b);
            continue;
        }

        int needed;
        char32_t minCodePoint;
        char32_t uc;
        if (b <= 0xC1) {
            // continuation byte, or a lead byte that can only start an overlong sequence
            result.push_back(ReplacementCharacter);
            continue;
        } else if (b < 0xE0) {
            needed = 1;
            minCodePoint = 0x80;
            uc = b & 0x1F;
        } else if (b < 0xF0) {
            needed = 2;
            minCodePoint = 0x800;
            uc = b & 0x0F;
        } else if (b < 0xF5) {
            needed = 3;
            minCodePoint = 0x10000;
            uc = b & 0x07;
        } else {
            result.push_back(ReplacementCharacter);
            continue;
        }

        bool valid = end - src >= needed;
        for (int i = 0; valid && i < needed; ++i) {
            valid = isContinuationByte(src[i]);
            uc = (uc << 6) | (src[i] & 0x3F);
        }
        if (!valid || uc < minCodePoint || (uc >= 0xD800 && uc <= 0xDFFF) || uc > 0x10FFFF) {
            result.push_back(ReplacementCharacter);
            continue;
        }
        src += needed;

        if (uc < 0x10000) {
            result.push_back(static_cast<char16_t>(uc));
        } else {
            uc -= 0x10000;
            result.push_back(static_cast<char16_t>(0xD800 + (uc >> 10)));
            result.push_back(static_cast<char16_t>(0xDC00 + (uc & 0x3FF)));
        }
    }
    return result;
}

// Encodes UTF-16 as UTF-8 the way Qt 5's QUtf8::convertFromUnicode does: no BOM, and each
// unpaired surrogate becomes a single '?'.
std::string qtwrapper::utf16ToUtf8(const std::u16string &s)
{
    std::string result;
    result.reserve(s.size());
    for (std::size_t i = 0; i < s.size(); ++i) {
        char32_t uc = s[i];
        if (uc >= 0xD800 && uc <= 0xDBFF && i + 1 < s.size() && s[i + 1] >= 0xDC00 && s[i + 1] <= 0xDFFF) {
            uc = 0x10000 + ((uc - 0xD800) << 10) + (s[++i] - 0xDC00);
        } else if (uc >= 0xD800 && uc <= 0xDFFF) {
            result += '?';
            continue;
        }

        if (uc < 0x80) {
            result += static_cast<char>(uc);
        } else if (uc < 0x800) {
            result += static_cast<char>(0xC0 | (uc >> 6));
            result += static_cast<char>(0x80 | (uc & 0x3F));
        } else if (uc < 0x10000) {
            result += static_cast<char>(0xE0 | (uc >> 12));
            result += static_cast<char>(0x80 | ((uc >> 6) & 0x3F));
            result += static_cast<char>(0x80 | (uc & 0x3F));
        } else {
            result += static_cast<char>(0xF0 | (uc >> 18));
            result += static_cast<char>(0x80 | ((uc >> 12) & 0x3F));
            result += static_cast<char>(0x80 | ((uc >> 6) & 0x3F));
            result += static_cast<char>(0x80 | (uc & 0x3F));
        }
    }
    return result;
}

using qtwrapper::utf16ToUtf8;
using qtwrapper::utf8ToUtf16;

namespace {

std::u16string asciiToUtf16(std::string_view s)
{
    return std::u16string(s.begin(), s.end());
}

int asciiDigit(char16_t c)
{
    return c >= u'0' && c <= u'9' ? c - u'0' : -1;
}

// Parses a place marker (%N, %NN, %LN, %LNN) starting at the '%' at s[pos]. Returns the marker
// number, or -1 if there is none, and sets pos to the first character after what was consumed.
// As in Qt, a '%' (or "%L") not followed by a digit consumes nothing beyond itself.
int parseArgEscape(const std::u16string &s, std::size_t &pos)
{
    ++pos;
    if (pos < s.size() && s[pos] == u'L')
        ++pos;
    if (pos >= s.size())
        return -1;
    int escape = asciiDigit(s[pos]);
    if (escape < 0)
        return -1;
    ++pos;
    if (pos < s.size() && asciiDigit(s[pos]) >= 0)
        escape = 10 * escape + asciiDigit(s[pos++]);
    return escape;
}

int findLowestArgEscape(const std::u16string &s)
{
    int lowest = -1;
    std::size_t pos = 0;
    while (pos < s.size()) {
        if (s[pos] != u'%') {
            ++pos;
            continue;
        }
        const int escape = parseArgEscape(s, pos);
        if (escape >= 0 && (lowest < 0 || escape < lowest))
            lowest = escape;
    }
    return lowest;
}

// Qt's replaceArgEscapes: every occurrence of the marker becomes arg, padded with fill to
// |fieldWidth| (in front when fieldWidth > 0, behind when < 0).
std::u16string replaceArgEscapes(const std::u16string &s, int escapeToReplace, const std::u16string &arg,
                                 int fieldWidth, char16_t fill)
{
    const std::size_t width = static_cast<std::size_t>(std::abs(fieldWidth));
    const std::size_t padding = width > arg.size() ? width - arg.size() : 0;
    std::u16string result;
    std::size_t pos = 0;
    while (pos < s.size()) {
        if (s[pos] != u'%') {
            result.push_back(s[pos++]);
            continue;
        }
        const std::size_t start = pos;
        if (parseArgEscape(s, pos) == escapeToReplace) {
            if (fieldWidth > 0)
                result.append(padding, fill);
            result += arg;
            if (fieldWidth < 0)
                result.append(padding, fill);
        } else {
            result.append(s, start, pos - start);
        }
    }
    return result;
}

// Qt's qulltoa: digits in base 2 ... 36, lower-case letters; empty for 0.
std::u16string unsignedToDigits(unsigned long long value, int base)
{
    std::u16string digits;
    while (value != 0) {
        const int c = static_cast<int>(value % static_cast<unsigned>(base));
        digits.insert(digits.begin(), static_cast<char16_t>(c < 10 ? u'0' + c : u'a' + c - 10));
        value /= static_cast<unsigned>(base);
    }
    return digits;
}

// QLocaleData::longLongToString / unsLongLongToString for the C locale with no precision, as
// QString::arg uses them: zeroPadded pads with '0' to width, after the sign.
std::u16string integerToArg(unsigned long long magnitude, bool negative, int base, int width,
                            bool zeroPadded)
{
    std::u16string s = unsignedToDigits(magnitude, base);
    if (s.empty())
        s = u"0";
    if (zeroPadded) {
        const int padding = width - static_cast<int>(s.size()) - (negative ? 1 : 0);
        if (padding > 0)
            s.insert(0, static_cast<std::size_t>(padding), u'0');
    }
    if (negative)
        s.insert(s.begin(), u'-');
    return s;
}

// Qt's getEscape for multi-argument arg(): a marker %N or %LN with up to three digits (at most
// 999) starting at the '%' at s[pos]; on success pos is moved past it.
int parseMultiArgEscape(const std::u16string &s, std::size_t &pos)
{
    std::size_t i = pos + 1;
    if (i < s.size() && s[i] == u'L')
        ++i;
    if (i >= s.size())
        return -1;
    int escape = asciiDigit(s[i]);
    if (escape < 0)
        return -1;
    ++i;
    while (i < s.size() && asciiDigit(s[i]) >= 0) {
        escape = escape * 10 + asciiDigit(s[i]);
        ++i;
    }
    if (escape > 999)
        return -1;
    pos = i;
    return escape;
}

// A non-negative decimal number 0.d1d2d3... * 10^decpt; no trailing zeros, empty digits for 0.
struct Decimal
{
    std::string digits;
    int decpt = 1;

    char digitAt(int i) const { return i >= 0 && i < int(digits.size()) ? digits[i] : '0'; }
};

// Mirrors qt_doubleToAscii: the digits come from double-conversion, which Qt bundles for this.
// Note that it rounds exact ties away from zero (2.5 to 0 decimals gives 3), unlike printf.
Decimal doubleToDigits(double magnitude, double_conversion::DoubleToStringConverter::DtoaMode mode,
                       int requestedDigits)
{
    // FIXED needs room for up to 309 digits before the point, PRECISION for requestedDigits.
    std::vector<char> buffer(static_cast<std::size_t>(requestedDigits) + 330);
    bool sign = false;
    int length = 0;
    int point = 0;
    double_conversion::DoubleToStringConverter::DoubleToAscii(
        magnitude, mode, requestedDigits, buffer.data(), static_cast<int>(buffer.size()), &sign, &length, &point);

    Decimal d;
    d.digits.assign(buffer.data(), static_cast<std::size_t>(length));
    d.decpt = point;
    while (!d.digits.empty() && d.digits.back() == '0')
        d.digits.pop_back();
    if (d.digits.empty())
        d.decpt = 1;
    return d;
}

std::string decimalForm(const Decimal &d, int fractionDigits)
{
    std::string s;
    if (d.decpt <= 0)
        s = "0";
    for (int i = 0; i < d.decpt; ++i)
        s += d.digitAt(i);
    if (fractionDigits > 0) {
        s += '.';
        for (int i = 0; i < fractionDigits; ++i)
            s += d.digitAt(d.decpt + i);
    }
    return s;
}

std::string exponentForm(const Decimal &d, int fractionDigits)
{
    std::string s(1, d.digitAt(0));
    if (fractionDigits > 0) {
        s += '.';
        for (int i = 1; i <= fractionDigits; ++i)
            s += d.digitAt(i);
    }
    const int exponent = d.digits.empty() ? 0 : d.decpt - 1;
    s += exponent < 0 ? "e-" : "e+";
    if (std::abs(exponent) < 10)
        s += '0';
    s += std::to_string(std::abs(exponent));
    return s;
}

// Mirrors QLocaleData::doubleToString for the C locale as used by QString::arg(double).
std::string doubleToString(double a, char fmt, int prec)
{
    if (prec < 0)
        prec = 6;
    const bool upper = fmt >= 'A' && fmt <= 'Z';
    const char form = upper ? char(fmt - 'A' + 'a') : fmt;

    std::string s;
    if (std::isinf(a)) {
        s = "inf";
    } else if (std::isnan(a)) {
        s = "nan";
    } else {
        using Converter = double_conversion::DoubleToStringConverter;
        const double magnitude = std::fabs(a);
        if (form == 'e') {
            s = exponentForm(doubleToDigits(magnitude, Converter::PRECISION, prec + 1), prec);
        } else if (form == 'g') {
            const int significant = prec == 0 ? 1 : prec;
            const Decimal d = doubleToDigits(magnitude, Converter::PRECISION, significant);
            const int length = int(d.digits.size());
            if (length > 0 && d.decpt != length && (d.decpt <= -4 || d.decpt > significant))
                s = exponentForm(d, length - 1);
            else
                s = decimalForm(d, std::max(0, length - d.decpt));
        } else { // 'f', and anything unrecognised
            s = decimalForm(doubleToDigits(magnitude, Converter::FIXED, prec), prec);
        }
    }
    if (a < 0) // false for -0.0 and NaN: Qt prints neither "-0" nor "-nan"
        s.insert(s.begin(), '-');
    if (upper)
        std::transform(s.begin(), s.end(), s.begin(), [](char c) { return c >= 'a' && c <= 'z' ? char(c - 'a' + 'A') : c; });
    return s;
}

constexpr std::size_t NotFound = std::u16string::npos;

bool isHighSurrogate(char32_t c)
{
    return c >= 0xD800 && c <= 0xDBFF;
}

bool isLowSurrogate(char32_t c)
{
    return c >= 0xDC00 && c <= 0xDFFF;
}

// Qt's foldCase(uint ch, uint &last): a low surrogate preceded by a high one is folded as the
// whole code point; every other unit is folded on its own.
char32_t foldCase(char16_t ch, char32_t &last)
{
    char32_t ucs4 = ch;
    if (isLowSurrogate(ucs4) && isHighSurrogate(last))
        ucs4 = 0x10000 + ((last - 0xD800) << 10) + (ucs4 - 0xDC00);
    last = ch;
    return qtwrapper::foldCase(ucs4);
}

// Mirrors Qt's qFindChar: case-insensitively each unit is folded on its own.
std::size_t findChar(const std::u16string &s, char16_t c, Qt::CaseSensitivity cs, std::size_t from = 0)
{
    if (cs == Qt::CaseSensitive)
        return s.find(c, from);
    const char32_t folded = qtwrapper::foldCase(c);
    for (std::size_t i = from; i < s.size(); ++i) {
        if (qtwrapper::foldCase(s[i]) == folded)
            return i;
    }
    return NotFound;
}

// Mirrors QtPrivate::findString; case-insensitive windows are compared like Qt's ucstricmp.
std::size_t findString(const std::u16string &haystack, const std::u16string &needle,
                       Qt::CaseSensitivity cs, std::size_t from = 0)
{
    if (from > haystack.size() || needle.size() > haystack.size() - from)
        return NotFound;
    if (needle.empty())
        return from;
    if (needle.size() == 1)
        return findChar(haystack, needle[0], cs, from);
    if (cs == Qt::CaseSensitive)
        return haystack.find(needle, from);

    for (std::size_t i = from; i + needle.size() <= haystack.size(); ++i) {
        char32_t lastHaystack = 0;
        char32_t lastNeedle = 0;
        std::size_t k = 0;
        while (k < needle.size()
               && foldCase(haystack[i + k], lastHaystack) == foldCase(needle[k], lastNeedle))
            ++k;
        if (k == needle.size())
            return i;
    }
    return NotFound;
}

// Mirrors QStringMatcher::indexIn, which replace() uses: an empty needle matches at every
// position up to and including the end, and case-insensitively the unit before a candidate
// match counts as context for folding a surrogate pair.
std::size_t matcherIndexIn(const std::u16string &haystack, const std::u16string &needle,
                           std::size_t from, Qt::CaseSensitivity cs)
{
    if (cs == Qt::CaseSensitive || needle.empty())
        return haystack.find(needle, from);

    for (std::size_t i = from; i + needle.size() <= haystack.size(); ++i) {
        char32_t lastHaystack = i > 0 ? haystack[i - 1] : 0;
        char32_t lastNeedle = 0;
        std::size_t k = 0;
        while (k < needle.size()
               && foldCase(haystack[i + k], lastHaystack) == foldCase(needle[k], lastNeedle))
            ++k;
        if (k == needle.size())
            return i;
    }
    return NotFound;
}

// QChar::isSpace: Unicode categories Zs, Zl and Zp, plus U+0009..U+000D and U+0085.
bool isSpace(char16_t c)
{
    return c == 0x20 || (c >= 0x09 && c <= 0x0D) || c == 0x85 || c == 0xA0 || c == 0x1680
           || (c >= 0x2000 && c <= 0x200A) || c == 0x2028 || c == 0x2029 || c == 0x202F
           || c == 0x205F || c == 0x3000;
}

// Mirrors QLocaleData::numberToCLocale for the C locale with RejectGroupSeparator, as used by
// QString's number conversions: trims white space and maps the rest to ASCII (letters lower
// case, U+2212 to '-'). Fails on blank input, on any other character, on a second '.' and on a
// '.' after an 'e'. A ',' is passed on, so that the parse after this rejects it.
bool numberToCLocale(const std::u16string &s, std::string &out)
{
    std::size_t begin = 0;
    std::size_t end = s.size();
    while (begin < end && isSpace(s[begin]))
        ++begin;
    if (begin == end)
        return false;
    while (isSpace(s[end - 1]))
        --end;

    bool seenPoint = false;
    bool seenExponent = false;
    for (std::size_t i = begin; i < end; ++i) {
        const char16_t c = s[i];
        char mapped;
        if ((c >= u'0' && c <= u'9') || (c >= u'a' && c <= u'z') || c == u'+' || c == u'.'
            || c == u',' || c == u';' || c == u'%')
            mapped = static_cast<char>(c);
        else if (c >= u'A' && c <= u'Z')
            mapped = static_cast<char>(c - u'A' + 'a');
        else if (c == u'-' || c == 0x2212)
            mapped = '-';
        else
            return false;

        if (mapped == '.') {
            if (seenPoint || seenExponent)
                return false;
            seenPoint = true;
        } else if (mapped == 'e') {
            seenExponent = true;
        }
        out.push_back(mapped);
    }
    return true;
}

struct ParsedInteger
{
    bool ok = false;
    bool negative = false;
    unsigned long long magnitude = 0;
};

// Mirrors Qt's qt_strtoll / qt_strtoull (BSD strtoll) together with the checks around them in
// qstrtoll, qstrtoull and QLocaleData::bytearrayTo(Uns)LongLong: the whole buffer must be one
// number that fits in [-limit, limit] (negative) or [0, limit]; unsigned input may not be negative.
ParsedInteger parseInteger(std::string_view s, int base, bool isUnsigned)
{
    ParsedInteger result;
    std::size_t pos = 0;
    if (pos < s.size() && (s[pos] == '-' || s[pos] == '+'))
        result.negative = s[pos++] == '-';
    if (isUnsigned && result.negative)
        return result;

    const auto isHexDigit = [](char c) { return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f'); };
    if ((base == 0 || base == 16) && pos + 2 < s.size() && s[pos] == '0' && s[pos + 1] == 'x'
        && isHexDigit(s[pos + 2])) {
        pos += 2;
        base = 16;
    }
    if (base == 0)
        base = pos < s.size() && s[pos] == '0' ? 8 : 10;
    if (base < 2 || base > 36)
        return result;

    const unsigned long long limit = isUnsigned ? std::numeric_limits<unsigned long long>::max()
                                     : result.negative ? 0x8000000000000000ULL
                                                       : 0x7FFFFFFFFFFFFFFFULL;
    bool anyDigits = false;
    bool overflow = false;
    for (; pos < s.size(); ++pos) {
        const char c = s[pos];
        const int digit = c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'z' ? c - 'a' + 10 : 36;
        if (digit >= base)
            break;
        anyDigits = true;
        if (overflow || result.magnitude > (limit - digit) / static_cast<unsigned>(base))
            overflow = true;
        else
            result.magnitude = result.magnitude * base + digit;
    }
    result.ok = anyDigits && !overflow && pos == s.size();
    return result;
}

// QString::toIntegral_helper<T>: parse as (unsigned) long long, then require that T holds it.
template <typename T>
T toIntegral(const std::u16string &s, bool *ok, int base)
{
    T value = 0;
    bool success = false;
    std::string buffer;
    if (numberToCLocale(s, buffer)) {
        const ParsedInteger parsed = parseInteger(buffer, base, std::is_unsigned_v<T>);
        if (parsed.ok) {
            if constexpr (std::is_unsigned_v<T>) {
                success = parsed.magnitude <= std::numeric_limits<T>::max();
                value = success ? static_cast<T>(parsed.magnitude) : 0;
            } else {
                const long long v = parsed.negative ? static_cast<long long>(0 - parsed.magnitude)
                                                    : static_cast<long long>(parsed.magnitude);
                success = v >= std::numeric_limits<T>::min() && v <= std::numeric_limits<T>::max();
                value = success ? static_cast<T>(v) : 0;
            }
        }
    }
    if (ok)
        *ok = success;
    return value;
}

// Mirrors QLocaleData::stringToDouble and qt_asciiToDouble (double-conversion, no flags).
double stringToDouble(const std::u16string &s, bool *ok)
{
    const auto result = [ok](double value, bool success) {
        if (ok)
            *ok = success;
        return value;
    };
    constexpr double inf = std::numeric_limits<double>::infinity();

    std::string buffer;
    if (!numberToCLocale(s, buffer))
        return result(0.0, false);
    if (buffer == "nan")
        return result(std::numeric_limits<double>::quiet_NaN(), true);
    if (buffer == "inf" || buffer == "+inf")
        return result(inf, true);
    if (buffer == "-inf")
        return result(-inf, true);

    // No white space or trailing junk allowed. Junk gives NaN, overflow an infinity.
    const double_conversion::StringToDoubleConverter converter(
        double_conversion::StringToDoubleConverter::NO_FLAGS, 0.0,
        std::numeric_limits<double>::quiet_NaN(), nullptr, nullptr);
    int processed = 0;
    const double d = converter.StringToDouble(buffer.data(), static_cast<int>(buffer.size()), &processed);
    if (std::isnan(d))
        return result(0.0, false);
    if (std::isinf(d))
        return result(d, false);
    // Underflow to zero is a failure when a non-zero digit was written before the exponent.
    if (d == 0.0) {
        const std::string_view mantissa = std::string_view(buffer).substr(0, buffer.find('e'));
        if (mantissa.find_first_of("123456789") != std::string_view::npos)
            return result(0.0, false);
    }
    return result(d, true);
}


} // namespace

QString::QString(const char *str)
{
    if (str)
        d = utf8ToUtf16(reinterpret_cast<const unsigned char *>(str), std::strlen(str));
}

QString::QString(const std::vector<std::byte> &ba)
{
    const auto firstZero = std::find(ba.begin(), ba.end(), std::byte{0});
    d = utf8ToUtf16(reinterpret_cast<const unsigned char *>(ba.data()),
                    static_cast<std::size_t>(firstZero - ba.begin()));
}

QString::QString(const std::string &str)
    : d(utf8ToUtf16(reinterpret_cast<const unsigned char *>(str.data()), str.size()))
{
}

QString QString::fromStdString(const std::string &str)
{
    return QString(str);
}

// Mirrors QString::fromLocal8Bit_helper.
QString QString::fromLocal8Bit(const char *str, int size)
{
    QString result;
    if (!str)
        return result;
    const std::size_t length = size < 0 ? std::strlen(str) : static_cast<std::size_t>(size);
    if (length > 0)
        result.d = qtwrapper::local8BitToUtf16(str, length);
    return result;
}

QString QString::fromLocal8Bit(const std::vector<std::byte> &str)
{
    const auto firstZero = std::find(str.begin(), str.end(), std::byte{0});
    return fromLocal8Bit(reinterpret_cast<const char *>(str.data()), static_cast<int>(firstZero - str.begin()));
}

// QString::fromUtf8: Qt's UTF-8 decoder (invalid sequences become U+FFFD).
QString QString::fromUtf8(const char *str, int size)
{
    QString result;
    if (!str)
        return result;
    const std::size_t length = size < 0 ? std::strlen(str) : static_cast<std::size_t>(size);
    if (length > 0)
        result.d = qtwrapper::utf8ToUtf16(reinterpret_cast<const unsigned char *>(str), length);
    return result;
}

QString QString::fromUtf8(const std::vector<std::byte> &str)
{
    const auto firstZero = std::find(str.begin(), str.end(), std::byte{0});
    return fromUtf8(reinterpret_cast<const char *>(str.data()), static_cast<int>(firstZero - str.begin()));
}

QString QString::fromLatin1(const char *str, int size)
{
    QString result;
    if (!str)
        return result;
    const std::size_t length = size < 0 ? std::strlen(str) : static_cast<std::size_t>(size);
    result.d.resize(length);
    for (std::size_t i = 0; i < length; ++i)
        result.d[i] = static_cast<unsigned char>(str[i]);
    return result;
}

QString QString::left(int n) const
{
    if (static_cast<unsigned>(n) >= d.size())
        return *this;
    QString result;
    result.d = d.substr(0, static_cast<std::size_t>(n));
    return result;
}

QString QString::right(int n) const
{
    if (static_cast<unsigned>(n) >= d.size())
        return *this;
    QString result;
    result.d = d.substr(d.size() - static_cast<std::size_t>(n));
    return result;
}

// Mirrors QtPrivate::QContainerImplHelper::mid.
QString QString::mid(int position, int n) const
{
    const int size = static_cast<int>(d.size());
    if (position > size)
        return QString();
    if (position < 0) {
        if (n < 0 || n + position >= size)
            return *this;
        if (n + position <= 0)
            return QString();
        n += position;
        position = 0;
    } else if (static_cast<unsigned>(n) > static_cast<unsigned>(size - position)) {
        n = size - position;
    }
    QString result;
    result.d = d.substr(static_cast<std::size_t>(position), static_cast<std::size_t>(n));
    return result;
}

std::string QString::toStdString() const
{
    return utf16ToUtf8(d);
}

short QString::toShort(bool *ok, int base) const
{
    return toIntegral<short>(d, ok, base);
}

unsigned short QString::toUShort(bool *ok, int base) const
{
    return toIntegral<unsigned short>(d, ok, base);
}

int QString::toInt(bool *ok, int base) const
{
    return toIntegral<int>(d, ok, base);
}

unsigned int QString::toUInt(bool *ok, int base) const
{
    return toIntegral<unsigned int>(d, ok, base);
}

long QString::toLong(bool *ok, int base) const
{
    return toIntegral<long>(d, ok, base);
}

unsigned long QString::toULong(bool *ok, int base) const
{
    return toIntegral<unsigned long>(d, ok, base);
}

long long QString::toLongLong(bool *ok, int base) const
{
    return toIntegral<long long>(d, ok, base);
}

unsigned long long QString::toULongLong(bool *ok, int base) const
{
    return toIntegral<unsigned long long>(d, ok, base);
}

double QString::toDouble(bool *ok) const
{
    return stringToDouble(d, ok);
}

// Mirrors QLocaleData::convertDoubleToFloat.
float QString::toFloat(bool *ok) const
{
    const double value = toDouble(ok);
    if (std::isinf(value))
        return static_cast<float>(value);
    if (std::fabs(value) > std::numeric_limits<float>::max()) {
        if (ok)
            *ok = false;
        return value < 0 ? -std::numeric_limits<float>::infinity() : std::numeric_limits<float>::infinity();
    }
    if (value != 0 && static_cast<float>(value) == 0) {
        if (ok)
            *ok = false;
        return 0;
    }
    return static_cast<float>(value);
}

std::vector<std::byte> QString::toLatin1() const
{
    std::vector<std::byte> result;
    result.reserve(d.size());
    for (char16_t c : d)
        result.push_back(static_cast<std::byte>(c > 0xFF ? '?' : c));
    return result;
}

bool QString::contains(const QString &str, Qt::CaseSensitivity cs) const
{
    return findString(d, str.d, cs) != NotFound;
}

bool QString::contains(QChar ch, Qt::CaseSensitivity cs) const
{
    return findChar(d, ch.unicode(), cs) != NotFound;
}

QString &QString::replace(const QString &before, const QString &after, Qt::CaseSensitivity cs)
{
    // Built in a separate buffer, so before and after may refer to this string.
    const std::u16string &b = before.d;
    const std::u16string &a = after.d;
    if (b.empty() && a.empty())
        return *this;

    std::u16string result;
    bool replaced = false;
    std::size_t copied = 0;
    std::size_t index = 0;
    while ((index = matcherIndexIn(d, b, index, cs)) != NotFound) {
        result.append(d, copied, index - copied);
        result += a;
        replaced = true;
        copied = index + b.size();
        index += b.empty() ? 1 : b.size();
    }
    if (replaced) {
        result.append(d, copied);
        d = std::move(result);
    }
    return *this;
}

QString &QString::replace(QChar before, QChar after, Qt::CaseSensitivity cs)
{
    const char16_t a = after.unicode();
    if (cs == Qt::CaseSensitive) {
        std::replace(d.begin(), d.end(), static_cast<char16_t>(before.unicode()), a);
    } else {
        const char32_t b = qtwrapper::foldCase(before.unicode());
        for (char16_t &c : d) {
            if (qtwrapper::foldCase(c) == b)
                c = a;
        }
    }
    return *this;
}

QString &QString::replace(QChar ch, const QString &after, Qt::CaseSensitivity cs)
{
    const char32_t match = cs == Qt::CaseSensitive ? ch.unicode() : qtwrapper::foldCase(ch.unicode());
    std::u16string result;
    result.reserve(d.size());
    for (char16_t c : d) {
        if ((cs == Qt::CaseSensitive ? char32_t(c) : qtwrapper::foldCase(c)) == match)
            result += after.d;
        else
            result.push_back(c);
    }
    d = std::move(result);
    return *this;
}

// Mirrors Qt's splitString with Qt::CaseSensitive.
QStringList QString::split(const QString &sep, SplitBehavior behavior) const
{
    QStringList list;
    std::size_t start = 0;
    std::size_t extra = 0;
    std::size_t end;
    while ((end = findString(d, sep.d, Qt::CaseSensitive, start + extra)) != NotFound) {
        if (start != end || behavior == KeepEmptyParts)
            list.append(mid(static_cast<int>(start), static_cast<int>(end - start)));
        start = end + sep.d.size();
        extra = sep.d.empty() ? 1 : 0;
    }
    if (start != d.size() || behavior == KeepEmptyParts)
        list.append(mid(static_cast<int>(start)));
    return list;
}

QStringList QString::split(QChar sep, SplitBehavior behavior) const
{
    QString separator;
    separator.d.assign(1, static_cast<char16_t>(sep.unicode()));
    return split(separator, behavior);
}

bool QString::contains(const QRegExp &rx) const
{
    return indexOf(rx) != -1;
}

// QRegExp::indexIn(str, from) on a copy of rx, as Qt does.
int QString::indexOf(const QRegExp &rx, int from) const
{
    long long offset = from;
    if (offset < 0)
        offset += static_cast<long long>(d.size());
    std::size_t length = 0;
    return rx.match(d, offset, length);
}

// QRegExp::lastIndexIn(str, -1).
int QString::lastIndexOf(const QRegExp &rx) const
{
    return rx.lastMatch(d, -1);
}

// Qt's replace(rx, QString()): all matches of the original string, left to right; after an empty
// match the search goes on one code unit further.
QString &QString::remove(const QRegExp &rx)
{
    std::u16string result;
    std::size_t copyStart = 0;
    long long index = 0;
    std::size_t length = 0;
    int found;
    while ((found = rx.match(d, index, length)) != -1) {
        const std::size_t pos = static_cast<std::size_t>(found);
        result.append(d, copyStart, pos - copyStart);
        copyStart = pos + length;
        index = static_cast<long long>(pos + length) + (length == 0 ? 1 : 0);
    }
    if (copyStart == 0)
        return *this; // nothing matched, or only empty matches at the start
    result.append(d, copyStart, std::u16string::npos);
    d = std::move(result);
    return *this;
}

// Mirrors Qt's replace(const QRegExp &, const QString &).
QString &QString::replace(const QRegExp &rx, const QString &after)
{
    std::vector<QString> captures;
    std::size_t length = 0;
    int found = rx.match(d, 0, length, false, &captures);
    if (found == -1)
        return *this;
    const int numCaptures = static_cast<int>(captures.size()) - 1;

    // Back-references "\1" ... "\99" in after that refer to existing groups (a second digit only
    // when the two-digit number is still a group), as in Qt.
    struct BackRef
    {
        std::size_t pos;
        std::size_t len;
        int no;
    };
    std::vector<BackRef> refs;
    const std::u16string &a = after.d;
    for (std::size_t i = 0; i + 1 < a.size(); ++i) {
        if (a[i] != u'\\')
            continue;
        int no = asciiDigit(a[i + 1]);
        if (no <= 0 || no > numCaptures)
            continue;
        BackRef ref{i, 2, no};
        if (i + 2 < a.size()) {
            const int second = asciiDigit(a[i + 2]);
            if (second != -1 && no * 10 + second <= numCaptures) {
                ref.no = no * 10 + second;
                ++ref.len;
            }
        }
        refs.push_back(ref);
    }

    if (refs.empty()) {
        // Qt's simple case: all matches of the original string, left to right, replaced by after;
        // after an empty match the search goes on one code unit further.
        std::u16string result;
        std::size_t copyStart = 0;
        do {
            const std::size_t pos = static_cast<std::size_t>(found);
            result.append(d, copyStart, pos - copyStart);
            result += a;
            copyStart = pos + length;
            const long long index = static_cast<long long>(pos + length) + (length == 0 ? 1 : 0);
            found = rx.match(d, index, length);
        } while (found != -1);
        result.append(d, copyStart, std::u16string::npos);
        d = std::move(result);
        return *this;
    }

    // With back-references each match is replaced in turn and the search goes on in the changed
    // string after the inserted text.
    long long index = 0;
    bool first = true; // the first match was found above
    while (index <= static_cast<long long>(d.size())) {
        if (!first) {
            found = rx.match(d, index, length, false, &captures);
            if (found == -1)
                break;
        }
        first = false;
        std::u16string after2 = a;
        for (auto ref = refs.rbegin(); ref != refs.rend(); ++ref)
            after2.replace(ref->pos, ref->len, captures[static_cast<std::size_t>(ref->no)].d);
        d.replace(static_cast<std::size_t>(found), length, after2);
        index = found + static_cast<long long>(after2.size());
        if (length == 0)
            ++index;
    }
    return *this;
}

// Mirrors Qt's splitString for a QRegExp.
QStringList QString::split(const QRegExp &sep, SplitBehavior behavior) const
{
    QStringList list;
    std::size_t start = 0;
    std::size_t extra = 0;
    std::size_t matchedLength = 0;
    int end;
    while ((end = sep.match(d, static_cast<long long>(start + extra), matchedLength)) != -1) {
        const std::size_t e = static_cast<std::size_t>(end);
        if (start != e || behavior == KeepEmptyParts)
            list.append(mid(static_cast<int>(start), static_cast<int>(e - start)));
        start = e + matchedLength;
        extra = matchedLength == 0 ? 1 : 0;
    }
    if (start != d.size() || behavior == KeepEmptyParts)
        list.append(mid(static_cast<int>(start)));
    return list;
}

// Mirrors Qt's splitString for a QRegularExpression (its globalMatch iteration).
QStringList QString::split(const QRegularExpression &re, SplitBehavior behavior) const
{
    QStringList list;
    if (!re.isValid()) {
        std::cerr << "QString::split: invalid QRegularExpression object\n";
        return list;
    }
    std::size_t start = 0;
    std::size_t offset = 0;
    bool previousWasEmpty = false;
    std::size_t matchStart;
    std::size_t matchEnd;
    while (re.matchFrom(d, offset, previousWasEmpty, matchStart, matchEnd)) {
        if (start != matchStart || behavior == KeepEmptyParts)
            list.append(mid(static_cast<int>(start), static_cast<int>(matchStart - start)));
        start = matchEnd;
        offset = matchEnd;
        previousWasEmpty = matchStart == matchEnd;
    }
    if (start != d.size() || behavior == KeepEmptyParts)
        list.append(mid(static_cast<int>(start)));
    return list;
}

// QtPrivate::findString: a negative from counts from the end; still negative gives -1.
int QString::indexOf(const QString &str, int from) const
{
    long long start = from;
    if (start < 0)
        start += static_cast<long long>(d.size());
    if (start < 0)
        return -1;
    const std::size_t hit = findString(d, str.d, Qt::CaseSensitive, static_cast<std::size_t>(start));
    return hit == NotFound ? -1 : static_cast<int>(hit);
}

// QtPrivate::findChar: a from before the start is clamped to 0.
int QString::indexOf(QChar ch, int from) const
{
    long long start = from;
    if (start < 0)
        start = std::max(start + static_cast<long long>(d.size()), 0LL);
    if (start >= static_cast<long long>(d.size()))
        return -1;
    const std::size_t hit = findChar(d, static_cast<char16_t>(ch.unicode()), Qt::CaseSensitive,
                                     static_cast<std::size_t>(start));
    return hit == NotFound ? -1 : static_cast<int>(hit);
}

// Mirrors Qt's qLastIndexOf(QStringView, QChar, from, Qt::CaseSensitive).
int QString::lastIndexOf(QChar ch, int from) const
{
    long long start = from;
    if (start < 0)
        start += static_cast<long long>(d.size());
    if (start < 0 || start >= static_cast<long long>(d.size()))
        return -1;
    const char16_t c = static_cast<char16_t>(ch.unicode());
    for (long long i = start; i >= 0; --i) {
        if (d[static_cast<std::size_t>(i)] == c)
            return static_cast<int>(i);
    }
    return -1;
}

// Qt's qLastIndexOf with from = -1, case-sensitive.
int QString::lastIndexOf(const QString &str) const
{
    const long long l = static_cast<long long>(d.size());
    const long long sl = static_cast<long long>(str.d.size());
    const long long from = l - 1;
    if (sl == 1) {
        // The single-character search.
        for (long long i = from; i >= 0; --i) {
            if (d[static_cast<std::size_t>(i)] == str.d[0])
                return static_cast<int>(i);
        }
        return -1;
    }
    const long long delta = l - sl;
    if (from < 0 || delta < 0)
        return -1;
    for (long long i = std::min(from, delta); i >= 0; --i) {
        if (d.compare(static_cast<std::size_t>(i), str.d.size(), str.d) == 0)
            return static_cast<int>(i);
    }
    return -1;
}

// Qt's qt_string_count: overlapping occurrences.
int QString::count(const QString &str) const
{
    int num = 0;
    std::size_t from = 0;
    std::size_t hit;
    while ((hit = findString(d, str.d, Qt::CaseSensitive, from)) != NotFound) {
        ++num;
        from = hit + 1;
    }
    return num;
}

// qt_string_count(QStringView, QChar, cs)
int QString::count(QChar ch, Qt::CaseSensitivity cs) const
{
    const char16_t c = ch.unicode();
    int num = 0;
    if (cs == Qt::CaseSensitive) {
        for (char16_t u : d)
            num += u == c;
    } else {
        const char32_t folded = qtwrapper::foldCase(c);
        for (char16_t u : d)
            num += qtwrapper::foldCase(u) == folded;
    }
    return num;
}

// qt_ends_with / qt_starts_with with a QChar needle.
bool QString::endsWith(QChar c, Qt::CaseSensitivity cs) const
{
    if (d.empty())
        return false;
    return cs == Qt::CaseSensitive ? d.back() == c.unicode()
                                   : qtwrapper::foldCase(d.back()) == qtwrapper::foldCase(c.unicode());
}

bool QString::startsWith(QChar c, Qt::CaseSensitivity cs) const
{
    if (d.empty())
        return false;
    return cs == Qt::CaseSensitive ? d.front() == c.unicode()
                                   : qtwrapper::foldCase(d.front()) == qtwrapper::foldCase(c.unicode());
}

// qt_ends_with_impl / qt_starts_with_impl: the end / start compared as QString::compare does.
bool QString::endsWith(const QString &s, Qt::CaseSensitivity cs) const
{
    if (s.d.size() > d.size())
        return false;
    if (cs == Qt::CaseSensitive)
        return d.compare(d.size() - s.d.size(), s.d.size(), s.d) == 0;
    QString end;
    end.d = d.substr(d.size() - s.d.size());
    return qtwrapper::equalsCaseInsensitive(end, s);
}

bool QString::startsWith(const QString &s, Qt::CaseSensitivity cs) const
{
    if (s.d.size() > d.size())
        return false;
    if (cs == Qt::CaseSensitive)
        return d.compare(0, s.d.size(), s.d) == 0;
    QString start;
    start.d = d.substr(0, s.d.size());
    return qtwrapper::equalsCaseInsensitive(start, s);
}

int QString::compare(const QString &s, Qt::CaseSensitivity cs) const noexcept
{
    const std::size_t n = std::min(d.size(), s.d.size());
    if (cs == Qt::CaseSensitive) {
        // Qt's ucstrcmp: the difference of the first unequal code units, else lencmp
        for (std::size_t i = 0; i < n; ++i) {
            if (d[i] != s.d[i])
                return int(d[i]) - int(s.d[i]);
        }
    } else {
        // Qt's ucstricmp: the difference of the first unequal case-folded characters
        char32_t lastA = 0;
        char32_t lastB = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const int diff = int(::foldCase(d[i], lastA)) - int(::foldCase(s.d[i], lastB));
            if (diff)
                return diff;
        }
    }
    return d.size() == s.d.size() ? 0 : (d.size() < s.d.size() ? -1 : 1);
}

QString &QString::remove(int position, int n)
{
    long long pos = position;
    if (pos < 0)
        pos += static_cast<long long>(d.size());
    if (pos < 0 || pos >= static_cast<long long>(d.size()))
        return *this;
    if (n >= static_cast<long long>(d.size()) - pos)
        d.resize(static_cast<std::size_t>(pos));
    else if (n > 0)
        d.erase(static_cast<std::size_t>(pos), static_cast<std::size_t>(n));
    return *this;
}

// Qt's convertCase for LowerCase.
QString QString::toLower() const
{
    QString result;
    result.d.reserve(d.size());
    for (std::size_t i = 0; i < d.size(); ++i) {
        char32_t c = d[i];
        if (isHighSurrogate(c) && i + 1 < d.size() && isLowSurrogate(d[i + 1])) {
            c = 0x10000 + ((c - 0xD800) << 10) + (d[i + 1] - 0xDC00);
            ++i;
        }
        if (c == 0x130) {
            // The one character whose full lower case has two characters.
            result.d += u"i̇";
            continue;
        }
        const char32_t lower = qtwrapper::toLower(c);
        if (lower > 0xFFFF) {
            result.d.push_back(static_cast<char16_t>(0xD800 + ((lower - 0x10000) >> 10)));
            result.d.push_back(static_cast<char16_t>(0xDC00 + ((lower - 0x10000) & 0x3FF)));
        } else {
            result.d.push_back(static_cast<char16_t>(lower));
        }
    }
    return result;
}

// Qt's convertCase for UpperCase: SpecialCasing.txt's multi-character mappings, otherwise the simple
// mapping of each code point. A lone surrogate stays as it is.
QString QString::toUpper() const
{
    QString result;
    result.d.reserve(d.size());
    for (std::size_t i = 0; i < d.size(); ++i) {
        char32_t c = d[i];
        if (isHighSurrogate(c) && i + 1 < d.size() && isLowSurrogate(d[i + 1])) {
            c = 0x10000 + ((c - 0xD800) << 10) + (d[i + 1] - 0xDC00);
            ++i;
        }
        const std::u16string_view special = qtwrapper::specialUpperCase(c);
        if (!special.empty()) {
            result.d += special;
            continue;
        }
        const char32_t upper = qtwrapper::toUpper(c);
        if (upper > 0xFFFF) {
            result.d.push_back(static_cast<char16_t>(0xD800 + ((upper - 0x10000) >> 10)));
            result.d.push_back(static_cast<char16_t>(0xDC00 + ((upper - 0x10000) & 0x3FF)));
        } else {
            result.d.push_back(static_cast<char16_t>(upper));
        }
    }
    return result;
}

QString QString::trimmed() const
{
    std::size_t begin = 0;
    std::size_t end = d.size();
    while (begin < end && isSpace(d[end - 1]))
        --end;
    while (begin < end && isSpace(d[begin]))
        ++begin;
    QString result;
    result.d.assign(d, begin, end - begin);
    return result;
}

QString QString::repeated(int times) const
{
    QString result;
    for (int i = 0; i < times; ++i)
        result.d += d;
    return result;
}

std::vector<std::byte> QString::toUtf8() const
{
    const std::string s = toStdString();
    const auto *p = reinterpret_cast<const std::byte *>(s.data());
    return std::vector<std::byte>(p, p + s.size());
}

// QString::toLocal8Bit: the locale's codec (Windows: the ANSI code page, CP_ACP; elsewhere UTF-8).
std::vector<std::byte> QString::toLocal8Bit() const
{
    const std::string s = qtwrapper::utf16ToLocal8Bit(d);
    const auto *p = reinterpret_cast<const std::byte *>(s.data());
    return std::vector<std::byte>(p, p + s.size());
}

namespace {

template <typename T>
QString decimalNumber(T n)
{
    char buf[24];
    const auto r = std::to_chars(buf, buf + sizeof buf, n);
    return QString(std::string(buf, r.ptr));
}

} // namespace

QString QString::number(int n) { return decimalNumber(n); }
QString QString::number(unsigned int n) { return decimalNumber(n); }
QString QString::number(long n) { return decimalNumber(n); }
QString QString::number(unsigned long n) { return decimalNumber(n); }
QString QString::number(long long n) { return decimalNumber(n); }
QString QString::number(unsigned long long n) { return decimalNumber(n); }

// QString::setNum(double, char, int): QLocaleData::doubleToString in the C locale, as arg(double).
QString QString::number(double n, char format, int precision)
{
    return QString(doubleToString(n, format, precision));
}

// Mirrors Qt's removeStringImpl.
// Qt's remove(QChar, Qt::CaseSensitivity): std::remove(_if) with QChar::toCaseFolded().
QString &QString::remove(QChar ch, Qt::CaseSensitivity cs)
{
    if (cs == Qt::CaseSensitive) {
        d.erase(std::remove(d.begin(), d.end(), ch.unicode()), d.end());
    } else {
        const char32_t folded = qtwrapper::foldCase(ch.unicode());
        d.erase(std::remove_if(d.begin(), d.end(),
                               [folded](char16_t c) { return qtwrapper::foldCase(c) == folded; }),
                d.end());
    }
    return *this;
}

QString &QString::remove(const QString &str, Qt::CaseSensitivity cs)
{
    // The result is built separately, so str may refer to this string.
    const std::u16string &needle = str.d;
    if (needle.empty())
        return *this;
    std::size_t hit = findString(d, needle, cs);
    if (hit == NotFound)
        return *this;

    std::u16string result(d, 0, hit);
    std::size_t src = hit + needle.size();
    while (src < d.size()) {
        hit = findString(d, needle, cs, src);
        const std::size_t end = hit == NotFound ? d.size() : hit;
        result.append(d, src, end - src);
        src = end + needle.size();
    }
    d = std::move(result);
    return *this;
}

bool QString::contains(const QRegularExpression &re) const
{
    if (!re.isValid()) {
        std::cerr << "QString::contains: invalid QRegularExpression object\n";
        return false;
    }
    return re.matchesIn(d);
}

QString QString::argImpl(const std::u16string &a, int fieldWidth, QChar fillChar) const
{
    const int escape = findLowestArgEscape(d);
    if (escape < 0) {
        std::cerr << "QString::arg: Argument missing: \"" << utf16ToUtf8(d) << "\", "
                  << utf16ToUtf8(a) << "\n";
        return *this;
    }
    QString result;
    result.d = replaceArgEscapes(d, escape, a, fieldWidth, static_cast<char16_t>(fillChar.unicode()));
    return result;
}

QString QString::arg(const QString &a, int fieldWidth, QChar fillChar) const
{
    return argImpl(a.d, fieldWidth, fillChar);
}

QString QString::arg(QChar a, int fieldWidth, QChar fillChar) const
{
    return argImpl(std::u16string(1, static_cast<char16_t>(a.unicode())), fieldWidth, fillChar);
}

// Qt checks the base only in debug builds (and then misbehaves); here it is asserted.
QString QString::arg(long long a, int fieldWidth, int base, QChar fillChar) const
{
    assert(base >= 2 && base <= 36);
    // Outside base 10 Qt writes a negative number as its two's complement.
    const bool negative = a < 0 && base == 10;
    const unsigned long long magnitude =
        negative ? 0ULL - static_cast<unsigned long long>(a) : static_cast<unsigned long long>(a);
    return argImpl(integerToArg(magnitude, negative, base, fieldWidth, fillChar == QLatin1Char('0')),
                   fieldWidth, fillChar);
}

QString QString::arg(unsigned long long a, int fieldWidth, int base, QChar fillChar) const
{
    assert(base >= 2 && base <= 36);
    return argImpl(integerToArg(a, false, base, fieldWidth, fillChar == QLatin1Char('0')),
                   fieldWidth, fillChar);
}

// Mirrors Qt's argToQStringImpl (multiArg in Qt 5.12).
QString QString::multiArg(std::initializer_list<const QString *> args) const
{
    // The text split into literal parts (number -1) and place markers.
    struct Part
    {
        std::size_t start;
        std::size_t length;
        int number;
    };
    std::vector<Part> parts;
    std::size_t last = 0;
    std::size_t i = 0;
    // As in Qt, a '%' as the very last character is not looked at.
    while (i + 1 < d.size()) {
        if (d[i] == u'%') {
            const std::size_t percent = i;
            const int number = parseMultiArgEscape(d, i);
            if (number != -1) {
                if (last != percent)
                    parts.push_back({last, percent - last, -1});
                parts.push_back({percent, i - percent, number});
                last = i;
                continue;
            }
        }
        ++i;
    }
    if (last < d.size())
        parts.push_back({last, d.size() - last, -1});

    // The distinct marker numbers in ascending order: the i-th belongs to the i-th argument.
    std::vector<int> numbers;
    for (const Part &part : parts) {
        if (part.number >= 0)
            numbers.push_back(part.number);
    }
    std::sort(numbers.begin(), numbers.end());
    numbers.erase(std::unique(numbers.begin(), numbers.end()), numbers.end());
    if (numbers.size() > args.size()) {
        numbers.resize(args.size());
    } else if (numbers.size() < args.size()) {
        std::cerr << "QString::arg: " << (args.size() - numbers.size())
                  << " argument(s) missing in " << utf16ToUtf8(d) << "\n";
    }

    QString result;
    for (const Part &part : parts) {
        const auto it = part.number >= 0 ? std::find(numbers.begin(), numbers.end(), part.number)
                                         : numbers.end();
        if (it != numbers.end())
            result.d += (*(args.begin() + (it - numbers.begin())))->d;
        else
            result.d.append(d, part.start, part.length);
    }
    return result;
}

QString QString::arg(const QString &a1, const QString &a2) const
{
    return multiArg({&a1, &a2});
}

QString QString::arg(const QString &a1, const QString &a2, const QString &a3) const
{
    return multiArg({&a1, &a2, &a3});
}

QString QString::arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4) const
{
    return multiArg({&a1, &a2, &a3, &a4});
}

QString QString::arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                     const QString &a5) const
{
    return multiArg({&a1, &a2, &a3, &a4, &a5});
}

QString QString::arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                     const QString &a5, const QString &a6) const
{
    return multiArg({&a1, &a2, &a3, &a4, &a5, &a6});
}

QString QString::arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                     const QString &a5, const QString &a6, const QString &a7) const
{
    return multiArg({&a1, &a2, &a3, &a4, &a5, &a6, &a7});
}

QString QString::arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                     const QString &a5, const QString &a6, const QString &a7, const QString &a8) const
{
    return multiArg({&a1, &a2, &a3, &a4, &a5, &a6, &a7, &a8});
}

QString QString::arg(const QString &a1, const QString &a2, const QString &a3, const QString &a4,
                     const QString &a5, const QString &a6, const QString &a7, const QString &a8,
                     const QString &a9) const
{
    return multiArg({&a1, &a2, &a3, &a4, &a5, &a6, &a7, &a8, &a9});
}

QString QString::arg(char a, int fieldWidth, QChar fillChar) const
{
    return argImpl(std::u16string(1, static_cast<char16_t>(static_cast<unsigned char>(a))),
                   fieldWidth, fillChar);
}

// Mirrors Qt's arg(double, ...): a '0' fill sets QLocaleData::ZeroPadded, with which
// doubleToString pads finite numbers with zeros after the sign; the field is then padded with
// fillChar as for any argument.
QString QString::arg(double a, int fieldWidth, char fmt, int prec, QChar fillChar) const
{
    std::u16string s = asciiToUtf16(doubleToString(a, fmt, prec));
    if (fillChar == QLatin1Char('0') && fieldWidth > 0 && std::isfinite(a)) {
        const std::size_t signLength = !s.empty() && s[0] == u'-' ? 1 : 0;
        const std::size_t width = static_cast<std::size_t>(fieldWidth);
        if (s.size() < width)
            s.insert(signLength, width - s.size(), u'0');
    }
    return argImpl(s, fieldWidth, fillChar);
}

// Mirrors QLocaleData::doubleToString for DFSignificantDigits with FloatingPointShortest and
// ZeroPadExponent (as QString::number sets), in the C locale.
std::string qtwrapper::doubleToShortestString(double a)
{
    std::string s;
    if (std::isinf(a)) {
        s = "inf";
    } else if (std::isnan(a)) {
        s = "nan";
    } else {
        const Decimal d = doubleToDigits(std::fabs(a), double_conversion::DoubleToStringConverter::SHORTEST, 0);
        const int length = int(d.digits.size());
        // Find out which representation is shorter
        int cutoff = 6;
        if (d.decpt > 0) {
            cutoff = length + 4; // 'e', '+'/'-', one digit exponent
            if (d.decpt <= 10)
                ++cutoff;
            else
                cutoff += d.decpt > 100 ? 2 : 1;
            if (length > d.decpt)
                ++cutoff; // decimal point shown in exponent form, but not in decimal form
        }
        if (length > 0 && d.decpt != length && (d.decpt <= -4 || d.decpt > cutoff))
            s = exponentForm(d, length - 1);
        else
            s = decimalForm(d, std::max(0, length - d.decpt));
    }
    if (a < 0) // false for -0.0 and NaN
        s.insert(s.begin(), '-');
    return s;
}

std::string qtwrapper::doubleToShortestDecimal(double a)
{
    const Decimal d = doubleToDigits(std::fabs(a), double_conversion::DoubleToStringConverter::SHORTEST, 0);
    std::string s = decimalForm(d, std::max(0, int(d.digits.size()) - d.decpt));
    if (a < 0) // false for -0.0, as in doubleToShortestString
        s.insert(s.begin(), '-');
    return s;
}

bool qtwrapper::isSpaceChar(char16_t c)
{
    return isSpace(c);
}

std::string qtwrapper::doubleToSignificantDigits(double a, int precision)
{
    return doubleToString(a, 'g', precision);
}

bool qtwrapper::equalsCaseInsensitive(const QString &a, const QString &b)
{
    // QString::compare(a, b, Qt::CaseInsensitive) == 0, as Qt's ucstricmp.
    if (a.size() != b.size())
        return false;
    char32_t lastA = 0;
    char32_t lastB = 0;
    for (int i = 0; i < a.size(); ++i) {
        if (::foldCase(char16_t(a.begin()[i].unicode()), lastA) != ::foldCase(char16_t(b.begin()[i].unicode()), lastB))
            return false;
    }
    return true;
}

int QStringList::removeDuplicates()
{
    // Qt keeps the first of equal strings and the order of the others.
    std::set<QString> seen;   // operator<: by UTF-16 code units, as ==
    int removed = 0;
    QStringList kept;
    for (const QString &str : *this) {
        if (seen.insert(str).second)
            kept.append(str);
        else
            ++removed;
    }
    if (removed > 0)
        *this = kept;
    return removed;
}

bool QStringList::contains(const QString &str, Qt::CaseSensitivity cs) const
{
    for (const QString &s : *this) {
        if (cs == Qt::CaseSensitive ? s == str : qtwrapper::equalsCaseInsensitive(s, str))
            return true;
    }
    return false;
}
