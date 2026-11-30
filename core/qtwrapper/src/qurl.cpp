#include "qurl.h"
#include "qurlquery.h"
#include "qdatastream_p.h"
#include "qunicode_p.h"

#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <cstring>
#include <string_view>

using u16view = std::u16string_view;

namespace {

constexpr std::size_t npos = std::u16string::npos;

// QUrlPrivate::Section, for QUrl::m_sections
enum Section : unsigned char {
    Scheme = 0x01,
    UserName = 0x02,
    Password = 0x04,
    UserInfo = UserName | Password,
    Host = 0x08,
    Port = 0x10,
    Authority = UserInfo | Host | Port,
    Query = 0x40,
    Fragment = 0x80
};

// ---------------------------------------------------------------------------------------------
// Percent recoding (qurlrecode.cpp), for the formatting options used here: PrettyDecoded when
// parsing and for toString(), FullyDecoded for path(). In both, spaces stay decoded and non-ASCII
// characters stay (or become) decoded.

enum Action : unsigned char {
    DecodeCharacter = 0,
    LeaveCharacter = 1,
    EncodeCharacter = 2
};

// Qt's defaultActionTable for U+0020..U+007F, with the space set to "decode" (no EncodeSpaces).
constexpr unsigned char defaultActionTable[96] = {
    0,                                              // space
    1, 2, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1,    // ! " # $ % & ' ( ) * + , - . /
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,                   // 0-9
    1, 1, 2, 1, 2, 1,                               // : ; < = > ?
    1,                                              // @
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,          // A-M
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,          // N-Z
    1, 2, 1, 2, 0,                                  // [ \ ] ^ _
    2,                                              // `
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,          // a-m
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,          // n-z
    2, 2, 2, 0,                                     // { | } ~
    2                                               // DEL
};

// The table modifications of qurl.cpp (userNameInIsolation etc.): characters and their action.
struct Modifications
{
    const char *chars;
    Action action;
};

constexpr Modifications noModifications{"", DecodeCharacter};
constexpr Modifications userNameInIsolation{":@][/?#\"<>^\\|{}", DecodeCharacter};
constexpr Modifications passwordInIsolation{"@][/?#\"<>^\\|{}", DecodeCharacter};
constexpr Modifications pathInIsolation{"?#\"<>^\\|{}", DecodeCharacter};
constexpr Modifications queryInIsolation{"#\"<>^\\|{}", DecodeCharacter};
constexpr Modifications fragmentInIsolation{"\"<>^\\|{}", DecodeCharacter};
constexpr Modifications userNameInUrl{":@][/?#", EncodeCharacter};
constexpr Modifications passwordInUrl{"@][/?#", EncodeCharacter};
constexpr Modifications pathInUrl{"?#", EncodeCharacter};
constexpr Modifications queryInUrl{"#", EncodeCharacter};
constexpr Modifications decodeColon{":", DecodeCharacter};

bool isHex(char16_t c)
{
    return (c >= u'0' && c <= u'9') || (c >= u'a' && c <= u'f') || (c >= u'A' && c <= u'F');
}

unsigned hexValue(char16_t c)
{
    return c >= u'a' ? c - u'a' + 10 : c >= u'A' ? c - u'A' + 10 : c - u'0';
}

char16_t toUpperHex(char16_t c)
{
    return c >= u'a' ? static_cast<char16_t>(c - 0x20) : c;
}

char16_t encodeNibble(unsigned n)
{
    return static_cast<char16_t>("0123456789ABCDEF"[n & 0xF]);
}

void appendCodePoint(std::u16string &s, char32_t ucs4)
{
    if (ucs4 < 0x10000) {
        s.push_back(static_cast<char16_t>(ucs4));
    } else {
        ucs4 -= 0x10000;
        s.push_back(static_cast<char16_t>(0xD800 + (ucs4 >> 10)));
        s.push_back(static_cast<char16_t>(0xDC00 + (ucs4 & 0x3FF)));
    }
}

// QUtf8Functions::fromUtf8 with QUrlUtf8Traits: decodes the UTF-8 sequence whose percent-encoded
// lead byte is at p. Non-characters are rejected, as are overlong forms and surrogates.
bool decodePercentUtf8(const char16_t *p, const char16_t *end, unsigned lead, char32_t &ucs4, int &bytes)
{
    int needed;
    char32_t minCodePoint;
    char32_t uc;
    if (lead <= 0xC1)
        return false;
    if (lead < 0xE0) {
        needed = 2;
        minCodePoint = 0x80;
        uc = lead & 0x1F;
    } else if (lead < 0xF0) {
        needed = 3;
        minCodePoint = 0x800;
        uc = lead & 0x0F;
    } else if (lead < 0xF5) {
        needed = 4;
        minCodePoint = 0x10000;
        uc = lead & 0x07;
    } else {
        return false;
    }

    const char16_t *src = p + 3;
    if ((end - src) / 3 < needed - 1)
        return false;
    for (int i = 0; i < needed - 1; ++i) {
        const char16_t *q = src + 3 * i;
        const unsigned b = q[0] == u'%' && isHex(q[1]) && isHex(q[2]) ? hexValue(q[1]) << 4 | hexValue(q[2]) : 0;
        if ((b & 0xC0) != 0x80)
            return false;
        uc = (uc << 6) | (b & 0x3F);
    }
    const bool nonCharacter = uc >= 0xFDD0 && (uc <= 0xFDEF || (uc & 0xFFFE) == 0xFFFE);
    if (uc < minCodePoint || (uc >= 0xD800 && uc <= 0xDFFF) || uc > 0x10FFFF || nonCharacter)
        return false;
    ucs4 = uc;
    bytes = needed;
    return true;
}

// The component formatting: Qt's PrettyDecoded (the default) or FullyEncoded (EncodeSpaces and
// EncodeUnicode; its EncodeDelimiters / EncodeReserved only change which table is used).
struct Encoding
{
    bool spaces = false;   // QUrl::EncodeSpaces
    bool unicode = false;  // QUrl::EncodeUnicode
};
constexpr Encoding prettyDecoded{};
constexpr Encoding fullyEncoded{true, true};

// QUtf8Functions::toUtf8 as used by unicodeToEncodedUtf8: the UTF-8 bytes of the character at
// in[i] (a surrogate pair counts as one; i is moved to its second half), percent-encoded. An
// unpaired surrogate is encoded as the three bytes of its value, as Qt does.
void appendEncodedUtf8(std::u16string &out, u16view in, std::size_t &i)
{
    char32_t uc = in[i];
    unsigned char bytes[4];
    int n;
    if (uc >= 0xD800 && uc <= 0xDBFF && i + 1 < in.size() && in[i + 1] >= 0xDC00 && in[i + 1] <= 0xDFFF) {
        uc = 0x10000 + ((uc - 0xD800) << 10) + (in[i + 1] - 0xDC00);
        ++i;
        bytes[0] = static_cast<unsigned char>(0xF0 | (uc >> 18));
        bytes[1] = static_cast<unsigned char>(0x80 | ((uc >> 12) & 0x3F));
        bytes[2] = static_cast<unsigned char>(0x80 | ((uc >> 6) & 0x3F));
        bytes[3] = static_cast<unsigned char>(0x80 | (uc & 0x3F));
        n = 4;
    } else if (uc < 0x800) {
        bytes[0] = static_cast<unsigned char>(0xC0 | (uc >> 6));
        bytes[1] = static_cast<unsigned char>(0x80 | (uc & 0x3F));
        n = 2;
    } else {
        bytes[0] = static_cast<unsigned char>(0xE0 | (uc >> 12));
        bytes[1] = static_cast<unsigned char>(0x80 | ((uc >> 6) & 0x3F));
        bytes[2] = static_cast<unsigned char>(0x80 | (uc & 0x3F));
        n = 3;
    }
    for (int k = 0; k < n; ++k) {
        out.push_back(u'%');
        out.push_back(encodeNibble(bytes[k] >> 4));
        out.push_back(encodeNibble(bytes[k]));
    }
}

// qt_urlRecode / recode() for the options used here. Appends the recoded text to appendTo and
// returns true if anything changed; otherwise appends nothing and returns false. A '%' not
// followed by two hex digits makes every '%' in the input be taken literally (as "%25").
bool recode(std::u16string &appendTo, u16view in, const Modifications &mods, Encoding encoding = prettyDecoded,
            bool retryBadEncoding = false)
{
    std::array<unsigned char, 96> table;
    std::copy(std::begin(defaultActionTable), std::end(defaultActionTable), table.begin());
    if (encoding.spaces)
        table[0] = EncodeCharacter;
    for (const char *c = mods.chars; *c; ++c)
        table[static_cast<unsigned char>(*c) - 0x20] = mods.action;

    std::u16string result;
    result.reserve(in.size());
    bool changed = false;
    const char16_t *const begin = in.data();
    const char16_t *const end = begin + in.size();
    for (const char16_t *p = begin; p != end; ++p) {
        const char16_t c = *p;
        if (c == u'%') {
            if (retryBadEncoding) {
                result += u"%25";
                changed = true;
                continue;
            }
            if (end - p < 3 || !isHex(p[1]) || !isHex(p[2]))
                return recode(appendTo, in, mods, encoding, true);

            const unsigned decoded = hexValue(p[1]) << 4 | hexValue(p[2]);
            Action action = EncodeCharacter; // control characters stay encoded
            if (decoded >= 0x80) {
                char32_t ucs4 = 0;
                int bytes = 0;
                if (!encoding.unicode && decodePercentUtf8(p, end, decoded, ucs4, bytes)) {
                    appendCodePoint(result, ucs4);
                    p += 3 * bytes - 1;
                    changed = true;
                    continue;
                }
                action = LeaveCharacter;
            } else if (decoded >= 0x20) {
                action = Action(table[decoded - 0x20]);
            }

            if (action == DecodeCharacter) {
                result.push_back(static_cast<char16_t>(decoded));
                changed = true;
            } else { // leave it encoded, with uppercase hex digits
                result.push_back(u'%');
                result.push_back(toUpperHex(p[1]));
                result.push_back(toUpperHex(p[2]));
                changed = changed || toUpperHex(p[1]) != p[1] || toUpperHex(p[2]) != p[2];
            }
            p += 2;
        } else if (c < 0x20 || (c < 0x80 && table[c - 0x20] == EncodeCharacter)) {
            result.push_back(u'%');
            result.push_back(encodeNibble(c >> 4));
            result.push_back(encodeNibble(c));
            changed = true;
        } else if (c >= 0x80 && encoding.unicode) {
            std::size_t i = static_cast<std::size_t>(p - begin);
            appendEncodedUtf8(result, in, i);
            p = begin + i;
            changed = true;
        } else {
            result.push_back(c);
        }
    }
    if (!changed)
        return false;
    appendTo += result;
    return true;
}

// qurlrecode.cpp decode() (QUrl::FullyDecoded): every %XX is decoded, those of 0x80 and up to
// U+FFFD (valid UTF-8 has already been decoded); on bad encoding the input is returned unchanged.
std::u16string decodeFully(const std::u16string &in)
{
    std::size_t i = in.find(u'%');
    if (i == npos)
        return in;
    std::u16string out(in, 0, i);
    while (i < in.size()) {
        if (in[i] != u'%') {
            out.push_back(in[i++]);
            continue;
        }
        if (in.size() - i < 3 || !isHex(in[i + 1]) || !isHex(in[i + 2]))
            return in;
        const unsigned v = hexValue(in[i + 1]) << 4 | hexValue(in[i + 2]);
        out.push_back(v >= 0x80 ? char16_t(0xFFFD) : static_cast<char16_t>(v));
        i += 3;
    }
    return out;
}

std::u16string recodeFromUser(const std::u16string &input, const Modifications &mods, std::size_t from, std::size_t to)
{
    std::u16string output;
    if (recode(output, u16view(input).substr(from, to - from), mods))
        return output;
    return input.substr(from, to - from);
}

void appendRecoded(std::u16string &appendTo, const std::u16string &value, const Modifications &mods,
                   Encoding encoding = prettyDecoded)
{
    if (!recode(appendTo, value, mods, encoding))
        appendTo += value;
}

// ---------------------------------------------------------------------------------------------
// IP addresses (qipaddress.cpp)

bool isAsciiSpace(char c)
{
    return c == ' ' || (c >= '\t' && c <= '\r');
}

// Qt's qstrtoull: BSD strtoull (leading space, optional '+', "0x" for base 0/16, octal for base
// 0) that rejects negative numbers and overflow. endp is set past the digits on success.
bool qstrtoull(const char *p, int base, const char *&endp, unsigned long long &value)
{
    const char *s = p;
    while (isAsciiSpace(*s))
        ++s;
    if (*s == '-')
        return false;
    if (*s == '+')
        ++s;
    const auto isHexDigit = [](char c) {
        return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F');
    };
    if ((base == 0 || base == 16) && s[0] == '0' && (s[1] == 'x' || s[1] == 'X') && isHexDigit(s[2])) {
        s += 2;
        base = 16;
    }
    if (base == 0)
        base = *s == '0' ? 8 : 10;

    unsigned long long acc = 0;
    bool any = false;
    bool overflow = false;
    for (;; ++s) {
        const char c = *s;
        const int digit = c >= '0' && c <= '9' ? c - '0'
                        : c >= 'a' && c <= 'z' ? c - 'a' + 10
                        : c >= 'A' && c <= 'Z' ? c - 'A' + 10 : 36;
        if (digit >= base)
            break;
        any = true;
        if (overflow || acc > (ULLONG_MAX - digit) / static_cast<unsigned>(base))
            overflow = true;
        else
            acc = acc * base + digit;
    }
    if (!any || overflow)
        return false;
    endp = s;
    value = acc;
    return true;
}

// QIPAddressUtils parseIp4Internal: inet_aton forms ("1.2.3.4", "1.2.772", "0x7f.1", "16909060").
bool parseIp4Internal(std::uint32_t &address, const char *ptr, bool acceptLeadingZero)
{
    address = 0;
    int dotCount = 0;
    while (dotCount < 4) {
        if (!acceptLeadingZero && *ptr == '0' && ptr[1] != '.' && ptr[1] != '\0')
            return false;

        const char *endptr = nullptr;
        unsigned long long ll = 0;
        if (!qstrtoull(ptr, 0, endptr, ll) || ll > 0xFFFFFFFFull)
            return false;
        const std::uint32_t x = static_cast<std::uint32_t>(ll);

        if (*endptr == '.' || dotCount == 3) {
            if (x & ~0xFFu)
                return false;
            address <<= 8;
        } else if (dotCount == 2) {
            if (x & ~0xFFFFu)
                return false;
            address <<= 16;
        } else if (dotCount == 1) {
            if (x & ~0xFFFFFFu)
                return false;
            address <<= 24;
        }
        address |= x;

        if (dotCount == 3 && *endptr != '\0')
            return false;
        if (dotCount == 3 || *endptr == '\0')
            return true;
        if (*endptr != '.')
            return false;

        ++dotCount;
        ptr = endptr + 1;
    }
    return false;
}

// checkedToAscii: false if any character is >= 0x7F.
bool toAscii(u16view s, std::string &out)
{
    out.clear();
    for (char16_t c : s) {
        if (c >= 0x7F)
            return false;
        out.push_back(static_cast<char>(c));
    }
    return true;
}

bool parseIp4(u16view s, std::uint32_t &address)
{
    std::string ascii;
    return toAscii(s, ascii) && parseIp4Internal(address, ascii.c_str(), true);
}

void appendIp4(std::u16string &out, std::uint32_t address)
{
    for (int shift = 24; shift >= 0; shift -= 8) {
        for (char c : std::to_string((address >> shift) & 0xFF))
            out.push_back(static_cast<char16_t>(c));
        if (shift)
            out.push_back(u'.');
    }
}

// QIPAddressUtils::parseIp6: true on success.
bool parseIp6(u16view s, std::uint8_t (&address)[16])
{
    std::string buffer;
    if (!toAscii(s, buffer))
        return false;
    const char *const ptr0 = buffer.c_str();
    const std::size_t len = buffer.size();

    int colonCount = 0;
    int dotCount = 0;
    for (char c : buffer) {
        colonCount += c == ':';
        dotCount += c == '.';
    }
    if (dotCount != 0 && dotCount != 3)
        return false;

    std::memset(address, 0, sizeof address);
    if (colonCount == 2 && len == 2) // "::"
        return true;

    int zeroWordsToFill;
    if ((ptr0[0] == ':' && ptr0[1] == ':') || (len >= 2 && ptr0[len - 2] == ':' && ptr0[len - 1] == ':'))
        zeroWordsToFill = 9 - colonCount;
    else if (colonCount < 2 || colonCount > 7)
        return false;
    else
        zeroWordsToFill = 8 - colonCount;
    if (dotCount)
        --zeroWordsToFill;

    const char *ptr = ptr0;
    int pos = 0;
    while (pos < 15) {
        if (*ptr == ':') {
            // empty field, we hope it's "::"
            if (zeroWordsToFill < 1)
                return false;
            if (pos == 0 || pos == colonCount * 2) {
                if (ptr[0] == '\0' || ptr[1] != ':')
                    return false;
                ++ptr;
            }
            pos += zeroWordsToFill * 2;
            zeroWordsToFill = 0;
            ++ptr;
            continue;
        }

        const char *endptr = nullptr;
        unsigned long long ll = 0;
        if (!qstrtoull(ptr, 16, endptr, ll) || endptr > ptr + 4)
            return false;
        const std::uint16_t x = static_cast<std::uint16_t>(ll);

        if (*endptr == '.') {
            // an IPv4 address, only valid as the last element
            std::uint32_t ip4 = 0;
            if (pos != 12 || !parseIp4Internal(ip4, ptr, false))
                return false;
            address[12] = static_cast<std::uint8_t>(ip4 >> 24);
            address[13] = static_cast<std::uint8_t>(ip4 >> 16);
            address[14] = static_cast<std::uint8_t>(ip4 >> 8);
            address[15] = static_cast<std::uint8_t>(ip4);
            return true;
        }

        address[pos++] = static_cast<std::uint8_t>(x >> 8);
        address[pos++] = static_cast<std::uint8_t>(x & 0xFF);

        if (*endptr == '\0')
            break;
        if (*endptr != ':')
            return false;
        ptr = endptr + 1;
    }
    return pos == 16;
}

// QIPAddressUtils::toString for IPv6: lower-case hex, the longest run of zero words as "::",
// embedded IPv4 for ::ffff:x.x.x.x and ::x.x.x.x.
void appendIp6(std::u16string &out, const std::uint8_t (&address)[16])
{
    const auto hex = [](unsigned n) { return static_cast<char16_t>("0123456789abcdef"[n & 0xF]); };
    bool embeddedIp4 = false;
    if (std::all_of(address, address + 10, [](std::uint8_t b) { return b == 0; })) {
        if (address[10] == 0xFF && address[11] == 0xFF) {
            embeddedIp4 = true;
        } else if (address[10] == 0 && address[11] == 0) {
            if (address[12] != 0 || address[13] != 0 || address[14] != 0) {
                embeddedIp4 = true;
            } else if (address[15] == 0) {
                out += u"::";
                return;
            }
        }
    }

    int zeroRunLength = 0; // in octets
    int zeroRunOffset = 0;
    for (int i = 0; i < 16; i += 2) {
        if (address[i] == 0 && address[i + 1] == 0) {
            int j;
            for (j = i; j < 16; j += 2) {
                if (address[j] != 0 || address[j + 1] != 0)
                    break;
            }
            if (j - i > zeroRunLength) {
                zeroRunLength = j - i;
                zeroRunOffset = i;
                i = j;
            }
        }
    }

    if (zeroRunLength < 4)
        zeroRunOffset = -1;
    else if (zeroRunOffset == 0)
        out.push_back(u':');

    for (int i = 0; i < 16; i += 2) {
        if (i == zeroRunOffset) {
            out.push_back(u':');
            i += zeroRunLength - 2;
            continue;
        }
        if (i == 12 && embeddedIp4) {
            appendIp4(out, std::uint32_t(address[12]) << 24 | std::uint32_t(address[13]) << 16
                               | std::uint32_t(address[14]) << 8 | address[15]);
            return;
        }
        if (address[i]) {
            if (address[i] >> 4) {
                out.push_back(hex(address[i] >> 4));
                out.push_back(hex(address[i]));
                out.push_back(hex(address[i + 1] >> 4));
                out.push_back(hex(address[i + 1]));
            } else {
                out.push_back(hex(address[i]));
                out.push_back(hex(address[i + 1] >> 4));
                out.push_back(hex(address[i + 1]));
            }
        } else if (address[i + 1] >> 4) {
            out.push_back(hex(address[i + 1] >> 4));
            out.push_back(hex(address[i + 1]));
        } else {
            out.push_back(hex(address[i + 1]));
        }
        if (i != 14)
            out.push_back(u':');
    }
}

// qurl.cpp parseIp6: the part between the brackets, with an optional "%25" zone id.
bool parseIp6Host(std::u16string &host, u16view inner, bool tolerant)
{
    std::u16string decoded;
    if (!tolerant || !recode(decoded, inner, decodeColon))
        decoded = std::u16string(inner);

    std::u16string zoneId;
    std::size_t endBeforeZoneId = decoded.size();
    const std::size_t zoneIdPosition = decoded.find(u"%25");
    if (zoneIdPosition != npos && decoded.rfind(u"%25") == zoneIdPosition) {
        zoneId = decoded.substr(zoneIdPosition + 3);
        endBeforeZoneId = zoneIdPosition;
        if (zoneId.empty())
            return false;
    }
    if (endBeforeZoneId == 0)
        return false;

    std::uint8_t address[16];
    if (!parseIp6(u16view(decoded).substr(0, endBeforeZoneId), address))
        return false;
    host.push_back(u'[');
    appendIp6(host, address);
    if (!zoneId.empty()) {
        host += u"%25";
        host += zoneId;
    }
    host.push_back(u']');
    return true;
}

// qurl.cpp parseIpFuture: "[vH.xxx]", brackets included.
bool parseIpFuture(std::u16string &host, u16view value, bool tolerant)
{
    if (value[3] != u'.' || !isHex(value[2]))
        return false;
    host += value.substr(0, 4);
    if (value[2] >= u'a')
        host[host.size() - 2] = static_cast<char16_t>(value[2] - 0x20);

    std::u16string rest(value.substr(4, value.size() - 5));
    if (tolerant)
        rest = decodeFully(rest);
    static const char acceptable[] = "!$&'()*+,;=:-._~";
    for (char16_t c : rest) {
        const bool alnum = (c >= u'A' && c <= u'Z') || (c >= u'a' && c <= u'z') || (c >= u'0' && c <= u'9');
        if (!alnum && !(c < 0x80 && c != 0 && std::strchr(acceptable, static_cast<char>(c))))
            return false;
        host.push_back(c);
    }
    host.push_back(u']');
    return true;
}

// ---------------------------------------------------------------------------------------------
// Host names (qurlidna.cpp qt_ACE_do with NormalizeAce and ForbidLeadingDot)

bool isDotDelimiter(char16_t c)
{
    return c == 0x2E || c == 0x3002 || c == 0xFF0E || c == 0xFF61;
}

// qt_check_std3rules: at most 63 characters of letters, digits, '-' (not first or last) and '_'.
bool checkStd3(const std::u16string &label)
{
    if (label.size() > 63)
        return false;
    for (std::size_t i = 0; i < label.size(); ++i) {
        const char16_t c = label[i];
        if (c == u'-' && (i == 0 || i == label.size() - 1))
            return false;
        if (!(c == u'-' || c == u'_' || (c >= u'0' && c <= u'9') || (c >= u'a' && c <= u'z') || (c >= u'A' && c <= u'Z')))
            return false;
    }
    return true;
}

// Returns the normalized host name, or an empty string if it is not acceptable. ASCII labels
// follow Qt exactly. Deviation: labels with non-ASCII characters are only lower-cased (Qt
// applies nameprep and IDN rules).
std::u16string normalizeHostName(u16view domain)
{
    std::u16string result;
    std::size_t lastIdx = 0;
    while (true) {
        std::size_t idx = lastIdx;
        while (idx < domain.size() && !isDotDelimiter(domain[idx]))
            ++idx;
        if (idx == lastIdx) {
            if (idx == domain.size())
                break;
            return std::u16string(); // empty label (also: no leading dot)
        }

        std::u16string label;
        bool simple = true;
        for (std::size_t i = lastIdx; i < idx; ++i) {
            const char16_t c = domain[i];
            if (c > 0x7F)
                simple = false;
            label.push_back(c >= u'A' && c <= u'Z' ? static_cast<char16_t>(c | 0x20) : c);
        }
        if (simple) {
            if (!checkStd3(label))
                return std::u16string();
        } else {
            for (char16_t &c : label)
                c = static_cast<char16_t>(qtwrapper::toLower(c));
        }
        result += label;

        lastIdx = idx + 1;
        if (lastIdx < domain.size() + 1)
            result.push_back(u'.');
        else
            break;
    }
    return result;
}

enum class HostResult {
    Ok,
    InvalidRegName,
    OtherError
};

} // namespace

// ---------------------------------------------------------------------------------------------
// The QUrlPrivate parts that QUrl needs.

struct QUrlParser
{
    // QUrlPrivate::setScheme
    static bool setScheme(QUrl &u, u16view value, bool doSetError)
    {
        u.m_scheme.clear();
        if (value.empty())
            return false;
        u.m_sections |= Scheme;
        for (std::size_t i = 0; i < value.size(); ++i) {
            const char16_t c = value[i];
            if ((c >= u'a' && c <= u'z') || (c >= u'A' && c <= u'Z'))
                continue;
            if (i && ((c >= u'0' && c <= u'9') || c == u'+' || c == u'-' || c == u'.'))
                continue;
            if (doSetError)
                u.m_error = true;
            return false;
        }
        for (char16_t c : value)
            u.m_scheme.push_back(c >= u'A' && c <= u'Z' ? static_cast<char16_t>(c + 0x20) : c);
#ifdef _WIN32
        u.m_localFile = u.m_scheme == u"file" || u.m_scheme == u"webdavs";
#else
        u.m_localFile = u.m_scheme == u"file";
#endif
        return true;
    }

    // QUrlPrivate::setHost
    static HostResult setHost(QUrl &u, u16view value, bool tolerant)
    {
        u.m_host.clear();
        u.m_sections |= Host;
        if (value.empty())
            return HostResult::Ok;

        if (value[0] == u'[') {
            // IPv6 address or IPvFuture
            if (value.back() != u']') {
                u.m_error = true;
                return HostResult::OtherError;
            }
            if (value.size() > 5 && value[1] == u'v') {
                if (parseIpFuture(u.m_host, value, tolerant))
                    return HostResult::Ok;
                u.m_error = true;
                return HostResult::OtherError;
            }
            if (value[1] == u'v')
                u.m_error = true;
            if (parseIp6Host(u.m_host, value.substr(1, value.size() - 2), tolerant))
                return HostResult::Ok;
            u.m_error = true;
            return HostResult::OtherError;
        }

        std::uint32_t ip4 = 0;
        if (parseIp4(value, ip4)) {
            appendIp4(u.m_host, ip4);
            return HostResult::Ok;
        }

        // percent-encoded host names are decoded and checked again
        if (tolerant) {
            std::u16string decoded;
            if (recode(decoded, value, noModifications)) {
                if (decoded.find(u'%') != npos) {
                    u.m_error = true;
                    return HostResult::InvalidRegName;
                }
                return setHost(u, decoded, false);
            }
        }

        const std::u16string name = normalizeHostName(value);
        if (name.empty()) {
            u.m_error = true;
            return HostResult::InvalidRegName;
        }
        if (parseIp4(name, ip4))
            appendIp4(u.m_host, ip4);
        else
            u.m_host = name;
        return HostResult::Ok;
    }

    // QUrlPrivate::setUserInfo / setUserName / setPassword
    static void setUserInfo(QUrl &u, const std::u16string &s, std::size_t from, std::size_t end)
    {
        const std::size_t delim = s.find(u':', from);
        u.m_sections |= UserName;
        u.m_userName = recodeFromUser(s, userNameInIsolation, from, std::min(delim, end));
        if (delim >= end) {
            u.m_password.clear();
            u.m_sections &= ~Password;
        } else {
            u.m_sections |= Password;
            u.m_password = recodeFromUser(s, passwordInIsolation, delim + 1, end);
        }
    }

    // QUrlPrivate::setAuthority (TolerantMode)
    static void setAuthority(QUrl &u, const std::u16string &auth, std::size_t from, std::size_t end)
    {
        u.m_sections &= ~Authority;
        u.m_sections |= Host;
        u.m_port = -1;
        if (from == end) {
            u.m_userName.clear();
            u.m_password.clear();
            u.m_host.clear();
            return;
        }

        const std::size_t at = auth.find(u'@', from);
        if (at < end) {
            setUserInfo(u, auth, from, at);
            from = at + 1;
        }

        std::size_t colonIndex = auth.rfind(u':', end - 1);
        if (colonIndex == npos || colonIndex < from)
            colonIndex = npos;
        if (colonIndex < end && auth[from] == u'[') {
            // the colon may be inside the "[...]"
            const std::size_t closingBracket = auth.find(u']', from);
            if (closingBracket == npos || closingBracket > colonIndex)
                colonIndex = npos;
        }

        if (colonIndex != npos && colonIndex < end - 1) {
            // a colon with something after it: the port (unsigned long arithmetic as in Qt)
            unsigned long x = 0;
            for (std::size_t i = colonIndex + 1; i < end; ++i) {
                const char16_t c = auth[i];
                if (c >= u'0' && c <= u'9') {
                    x = x * 10 + (c - u'0');
                } else {
                    x = static_cast<unsigned long>(-1);
                    break;
                }
            }
            if (x == static_cast<unsigned short>(x))
                u.m_port = static_cast<unsigned short>(x);
            else
                u.m_error = true;
        }

        const std::size_t hostEnd = std::min(end, colonIndex);
        setHost(u, u16view(auth).substr(from, hostEnd - from), true);
    }

    // QUrlPrivate::parse (TolerantMode)
    static void parse(QUrl &u, const std::u16string &url)
    {
        u = QUrl();
        const std::size_t len = url.size();
        std::size_t colon = npos;
        std::size_t question = npos;
        std::size_t hash = npos;
        for (std::size_t i = 0; i < len; ++i) {
            const char16_t c = url[i];
            if (c == u'#') {
                hash = i;
                break;
            }
            if (question == npos) {
                if (c == u':' && colon == npos)
                    colon = i;
                else if (c == u'?')
                    question = i;
            }
        }

        std::size_t hierStart = 0;
        if (colon != npos && setScheme(u, u16view(url).substr(0, colon), false)) {
            hierStart = colon + 1;
        } else {
            // it might not have been a scheme at all
            u.m_scheme.clear();
            u.m_sections = 0;
        }

        const std::size_t hierEnd = std::min({question, hash, len});
        if (hierEnd - hierStart >= 2 && url[hierStart] == u'/' && url[hierStart + 1] == u'/') {
            std::size_t authorityEnd = hierEnd;
            for (std::size_t i = hierStart + 2; i < hierEnd; ++i) {
                if (url[i] == u'/') {
                    authorityEnd = i;
                    break;
                }
            }
            setAuthority(u, url, hierStart + 2, authorityEnd);
            u.m_path = recodeFromUser(url, pathInIsolation, authorityEnd, hierEnd);
        } else if (hierStart < hierEnd) {
            u.m_path = recodeFromUser(url, pathInIsolation, hierStart, hierEnd);
        }

        if (question < hash) {
            u.m_sections |= Query;
            u.m_query = recodeFromUser(url, queryInIsolation, question + 1, std::min(hash, len));
        }
        if (hash != npos) {
            u.m_sections |= Fragment;
            u.m_fragment = recodeFromUser(url, fragmentInIsolation, hash + 1, len);
        }
    }

    // QUrl::setPath(path, QUrl::DecodedMode)
    static void setDecodedPath(QUrl &u, const std::u16string &path)
    {
        u.m_error = false;
        std::u16string data;
        for (char16_t c : path) {
            if (c == u'%')
                data += u"%25";
            else
                data.push_back(c);
        }
        u.m_path = recodeFromUser(data, pathInIsolation, 0, data.size());
    }

    static bool isEmpty(const QUrl &u)
    {
        return u.m_sections == 0 && u.m_port == -1 && u.m_path.empty();
    }

    // QUrlPrivate::validityError() == NoError
    static bool hasNoValidityError(const QUrl &u)
    {
        if (u.m_error)
            return false;
        const std::u16string &path = u.m_path;
        if (path.empty())
            return true;
        if (path[0] == u'/')
            return (u.m_sections & Authority) || path.size() == 1 || path[1] != u'/';
        if (u.m_sections & Host)
            return false; // authority present and the path is relative
        if (u.m_sections & Scheme)
            return true;
        // a relative URL's path may not have a ':' before its first '/'
        for (char16_t c : path) {
            if (c == u'/')
                return true;
            if (c == u':')
                return false;
        }
        return true;
    }

    // QUrlPrivate::appendAuthority (FullUrl, PrettyDecoded)
    static void appendAuthority(const QUrl &u, std::u16string &out, QUrl::FormattingOptions options,
                                Encoding encoding)
    {
        if ((options & QUrl::RemoveUserInfo) != QUrl::RemoveUserInfo) {
            const bool withPassword = (u.m_sections & Password) && !(options & QUrl::RemovePassword);
            if (u.m_sections & UserInfo) {
                appendRecoded(out, u.m_userName, userNameInUrl, encoding);
                if (withPassword) {
                    out.push_back(u':');
                    appendRecoded(out, u.m_password, passwordInUrl, encoding);
                }
            }
            // '@' only if something was added.
            if ((u.m_sections & UserName) || withPassword)
                out.push_back(u'@');
        }
        // Difference from Qt: a non-ASCII host name is not converted to its ACE ("xn--") form
        // when fully encoded.
        if (!u.m_host.empty() && u.m_host[0] == u'[')
            appendRecoded(out, u.m_host, noModifications, encoding);
        else
            out += u.m_host;
        if (!(options & QUrl::RemovePort) && u.m_port != -1) {
            out.push_back(u':');
            for (char c : std::to_string(u.m_port))
                out.push_back(static_cast<char16_t>(c));
        }
    }

    // QUrlPrivate::appendPath (without NormalizePathSegments)
    static void appendPath(const QUrl &u, std::u16string &out, QUrl::FormattingOptions options,
                           const Modifications &mods, Encoding encoding)
    {
        u16view path(u.m_path);
        if (options & QUrl::RemoveFilename) {
            const std::size_t slash = path.rfind(u'/');
            if (slash == npos)
                return;
            path = path.substr(0, slash + 1);
        }
        if (options & QUrl::StripTrailingSlash) {
            while (path.size() > 1 && path.back() == u'/')
                path.remove_suffix(1);
        }
        if (!recode(out, path, mods, encoding))
            out += path;
    }
};

// ---------------------------------------------------------------------------------------------

QString QUrl::toQString(std::u16string s)
{
    QString result;
    result.d = std::move(s);
    return result;
}

QUrl::QUrl(const QString &url)
{
    QUrlParser::parse(*this, url.d);
}

QUrl &QUrl::operator=(const QString &url)
{
    if (url.d.empty())
        *this = QUrl();
    else
        QUrlParser::parse(*this, url.d);
    return *this;
}

bool QUrl::isValid() const
{
    return !QUrlParser::isEmpty(*this) && QUrlParser::hasNoValidityError(*this);
}

bool QUrl::isEmpty() const
{
    return QUrlParser::isEmpty(*this);
}

bool QUrl::isRelative() const
{
    return !(m_sections & Scheme);
}

bool QUrl::isLocalFile() const
{
    return m_localFile;
}

// QUrl::operator<.
bool QUrl::operator<(const QUrl &url) const
{
    const bool thisIsEmpty = m_sections == 0 && m_path.empty();
    const bool thatIsEmpty = url.m_sections == 0 && url.m_path.empty();
    if (thisIsEmpty || thatIsEmpty)
        return thisIsEmpty && !thatIsEmpty; // sort an empty URL first

    int cmp = m_scheme.compare(url.m_scheme);
    if (cmp != 0)
        return cmp < 0;
    cmp = m_userName.compare(url.m_userName);
    if (cmp != 0)
        return cmp < 0;
    cmp = m_password.compare(url.m_password);
    if (cmp != 0)
        return cmp < 0;
    cmp = m_host.compare(url.m_host);
    if (cmp != 0)
        return cmp < 0;
    if (m_port != url.m_port)
        return m_port < url.m_port;
    cmp = m_path.compare(url.m_path);
    if (cmp != 0)
        return cmp < 0;
    const bool hasQuery = m_sections & Query;
    const bool otherHasQuery = url.m_sections & Query;
    if (hasQuery != otherHasQuery)
        return otherHasQuery;
    cmp = m_query.compare(url.m_query);
    if (cmp != 0)
        return cmp < 0;
    const bool hasFragment = m_sections & Fragment;
    const bool otherHasFragment = url.m_sections & Fragment;
    if (hasFragment != otherHasFragment)
        return otherHasFragment;
    return m_fragment.compare(url.m_fragment) < 0;
}

bool QUrl::operator==(const QUrl &url) const
{
    // First, compare which sections are present. The host-is-present flag is ignored for local
    // files, due to the XDG file URI specification (as in Qt).
    unsigned char mask = 0xFF;
    if (isLocalFile())
        mask &= ~Host;
    return (m_sections & mask) == (url.m_sections & mask) &&
           m_scheme == url.m_scheme &&
           m_userName == url.m_userName &&
           m_password == url.m_password &&
           m_host == url.m_host &&
           m_port == url.m_port &&
           m_path == url.m_path &&
           m_query == url.m_query &&
           m_fragment == url.m_fragment;
}

// QUrl::toString(PrettyDecoded)
// QUrl::toString: PrettyDecoded, or FullyEncoded for toEncoded().
std::u16string QUrl::format(FormattingOptions options, bool encoded) const
{
    if (!isValid())
        return std::u16string();

    const Encoding encoding = encoded ? fullyEncoded : prettyDecoded;
    std::u16string url;
    if (!(options & RemoveScheme) && (m_sections & Scheme)) {
        url += m_scheme;
        url.push_back(u':');
    }
    if ((options & RemoveAuthority) != RemoveAuthority && (m_sections & Authority)) {
        url += u"//";
        QUrlParser::appendAuthority(*this, url, options, encoding);
    } else if (m_localFile && !m_path.empty() && m_path[0] == u'/') {
        url += u"//"; // file URLs get three slashes (XDG file URI spec)
    }
    if (!(options & RemovePath))
        QUrlParser::appendPath(*this, url, options, pathInUrl, encoding);
    if (!(options & RemoveQuery) && (m_sections & Query)) {
        url.push_back(u'?');
        appendRecoded(url, m_query, queryInUrl, encoding);
    }
    if (!(options & RemoveFragment) && (m_sections & Fragment)) {
        url.push_back(u'#');
        // Qt: fragmentInUrl (encode '#') with EncodeDelimiters, as in FullyEncoded.
        appendRecoded(url, m_fragment, encoded ? queryInUrl : noModifications, encoding);
    }
    return url;
}

QString QUrl::toString(FormattingOptions options) const
{
    return toQString(format(options, false));
}

QString QUrl::url(FormattingOptions options) const
{
    return toString(options);
}

// QUrl::adjusted: the setScheme(QString()), setAuthority(QString()), ... calls Qt makes, inlined.
QUrl QUrl::adjusted(FormattingOptions options) const
{
    if (!isValid())
        return QUrl();
    QUrl that = *this;
    if (options & RemoveScheme) {
        that.m_error = false;
        that.m_sections &= ~Scheme;
        that.m_localFile = false;
        that.m_scheme.clear();
    }
    if ((options & RemoveAuthority) == RemoveAuthority) {
        that.m_error = false;
        QUrlParser::setAuthority(that, std::u16string(), 0, 0);
        that.m_sections &= ~Authority;
    } else {
        if ((options & RemoveUserInfo) == RemoveUserInfo) {
            that.m_error = false;
            that.m_userName.clear();
            that.m_password.clear();
            that.m_sections &= ~UserInfo;
        } else if (options & RemovePassword) {
            that.m_error = false;
            that.m_password.clear();
            that.m_sections &= ~Password;
        }
        if (options & RemovePort) {
            that.m_error = false;
            that.m_port = -1;
        }
    }
    if (options & RemoveQuery)
        that.setQuery(QString());
    if (options & RemoveFragment) {
        that.m_error = false;
        that.m_fragment.clear();
        that.m_sections &= ~Fragment;
    }
    if (options & RemovePath) {
        that.m_error = false;
        that.m_path.clear();
    } else if (options & (StripTrailingSlash | RemoveFilename)) {
        // Qt takes the path fully encoded and sets it again (TolerantMode).
        std::u16string path;
        QUrlParser::appendPath(*this, path, options, pathInUrl, fullyEncoded);
        that.m_path = recodeFromUser(path, pathInIsolation, 0, path.size());
    }
    return that;
}

QString QUrl::scheme() const
{
    return toQString(m_scheme);
}

// QUrl::host(FullyDecoded): appendHost, then the brackets of an IP literal are removed.
QString QUrl::host() const
{
    if (!m_host.empty() && m_host[0] == u'[')
        return toQString(m_host.substr(1, m_host.size() - 2));
    return toQString(m_host);
}

int QUrl::port(int defaultPort) const
{
    return m_port == -1 ? defaultPort : m_port;
}

bool QUrl::hasQuery() const
{
    return (m_sections & Query) != 0;
}

void QUrl::setQuery(const QString &query)
{
    m_error = false;
    if (query.d.empty()) {
        m_query.clear();
        m_sections &= ~Query;
        return;
    }
    m_sections |= Query;
    m_query = recodeFromUser(query.d, queryInIsolation, 0, query.d.size());
}

bool QUrl::hasFragment() const
{
    return (m_sections & Fragment) != 0;
}

QString QUrl::fragment() const
{
    // stored PrettyDecoded, which is what fragment() returns by default
    return toQString(m_fragment);
}

// Qt: out << url.toEncoded(), a QByteArray (null for an invalid URL).
QDataStream &operator<<(QDataStream &out, const QUrl &url)
{
    const std::u16string encoded = url.format(QUrl::None, true);
    if (encoded.empty())
        return out << quint32(0xFFFFFFFF);
    // toEncoded() is toLatin1() of the fully encoded text (all ASCII, except a non-ASCII host).
    std::string bytes;
    bytes.reserve(encoded.size());
    for (char16_t c : encoded)
        bytes.push_back(c < 0x100 ? static_cast<char>(c) : '?');
    out.writeBytes(bytes.data(), static_cast<uint>(bytes.size()));
    return out;
}

// Qt: reads a QByteArray and parses it as Latin-1 text (TolerantMode).
QDataStream &operator>>(QDataStream &in, QUrl &url)
{
    std::string bytes;
    qtwrapperReadByteArray(in, bytes);
    url = QUrl(QString::fromLatin1(bytes.data(), static_cast<int>(bytes.size())));
    return in;
}

QString QUrl::path() const
{
    return toQString(decodeFully(m_path));
}

QString QUrl::fileName() const
{
    const std::u16string path = decodeFully(m_path);
    const std::size_t slash = path.rfind(u'/');
    return toQString(slash == npos ? path : path.substr(slash + 1));
}

// QUrlPrivate::toLocalFile(FullyDecoded)
QString QUrl::toLocalFile() const
{
    if (!m_localFile)
        return QString();

    const std::u16string ourPath = decodeFully(m_path);
    std::u16string result;
    if (!m_host.empty()) {
        // a Windows share: "//host/path"
        result = u"//" + m_host;
#ifdef _WIN32
        if (m_scheme == u"webdavs")
            result += u"@SSL";
#endif
        if (!ourPath.empty() && ourPath[0] != u'/')
            result.push_back(u'/');
        result += ourPath;
    } else {
        result = ourPath;
#ifdef _WIN32
        // a drive: "/C:/..." becomes "C:/..."
        if (ourPath.size() > 2 && ourPath[0] == u'/' && ourPath[2] == u':')
            result.erase(0, 1);
#endif
    }
    return toQString(std::move(result));
}

QString QUrl::fromPercentEncoding(const std::vector<std::byte> &input)
{
    // QByteArray::fromPercentEncoding, then QString::fromUtf8
    auto hex = [](std::byte b) -> int {
        const char c = static_cast<char>(b);
        if (c >= '0' && c <= '9') return c - '0';
        if (c >= 'a' && c <= 'f') return c - 'a' + 10;
        if (c >= 'A' && c <= 'F') return c - 'A' + 10;
        return -1;
    };
    std::vector<std::byte> bytes;
    bytes.reserve(input.size());
    for (std::size_t i = 0; i < input.size(); ++i) {
        if (input[i] == std::byte('%') && i + 2 < input.size()
            && hex(input[i + 1]) >= 0 && hex(input[i + 2]) >= 0) {
            bytes.push_back(std::byte(hex(input[i + 1]) << 4 | hex(input[i + 2])));
            i += 2;
        } else {
            bytes.push_back(input[i]);
        }
    }
    return QString(bytes);
}

QUrl QUrl::fromLocalFile(const QString &localFile)
{
    QUrl url;
    if (localFile.d.empty())
        return url;

    std::u16string scheme = u"file";
    std::u16string deslashified = localFile.d;
#ifdef _WIN32
    std::replace(deslashified.begin(), deslashified.end(), u'\\', u'/');
#endif

    if (deslashified.size() > 1 && deslashified[1] == u':' && deslashified[0] != u'/') {
        // a Windows drive
        deslashified.insert(deslashified.begin(), u'/');
    } else if (deslashified.compare(0, 2, u"//") == 0) {
        // a Windows share: "//host/path", or "//host@SSL/path" for WebDAV
        const std::size_t indexOfPath = deslashified.find(u'/', 2);
        std::u16string hostSpec = indexOfPath == npos ? deslashified.substr(2) : deslashified.substr(2, indexOfPath - 2);
        if (hostSpec.size() >= 4) {
            std::u16string tag = hostSpec.substr(hostSpec.size() - 4);
            for (char16_t &c : tag)
                c = c >= u'a' && c <= u'z' ? static_cast<char16_t>(c - 0x20) : c;
            if (tag == u"@SSL") {
                hostSpec.resize(hostSpec.size() - 4);
                scheme = u"webdavs";
            }
        }

        const HostResult result = QUrlParser::setHost(url, hostSpec, false);
        if (result != HostResult::Ok) {
            if (result != HostResult::InvalidRegName)
                return url;
            // not a valid host name: keep it all in the path
        } else if (indexOfPath != npos && indexOfPath > 2) {
            deslashified.erase(0, indexOfPath);
        } else {
            deslashified.clear();
        }
    }

    url.m_error = false; // QUrl::setScheme clears errors
    QUrlParser::setScheme(url, scheme, true);
    QUrlParser::setDecodedPath(url, deslashified);
    return url;
}

QStringList QUrl::toStringList(const QList<QUrl> &urls)
{
    QStringList list;
    for (const QUrl &url : urls)
        list.append(url.toString());
    return list;
}

void QUrl::setQuery(const QUrlQuery &query)
{
    m_error = false;
    // the data is already in the right format
    m_query = query.toString().d;
    if (query.isEmpty())
        m_sections &= ~Query;
    else
        m_sections |= Query;
}

// ---------------------------------------------------------------------------------------------
// QUrlQuery (qurlquery.cpp), with the default delimiters '=' and '&'

namespace {

// QUrlQueryPrivate::recodeFromUser / setQuery: DecodeReserved, plus the delimiters and '#'.
constexpr Modifications queryItemFromUser{"\"<>\\^`{|}&=#", DecodeCharacter};
// QUrlQuery::query(PrettyDecoded): the delimiters are always encoded.
constexpr Modifications queryItemInQuery{"&=", EncodeCharacter};

std::u16string recodeQueryItem(u16view in)
{
    std::u16string out;
    if (!recode(out, in, queryItemFromUser))
        out = std::u16string(in);
    return out;
}

} // namespace

QUrlQuery::QUrlQuery(const QString &queryString)
{
    parse(queryString.d);
}

QUrlQuery::QUrlQuery(const QUrl &url)
{
    // Qt parses url.query(), which is the stored (PrettyDecoded) query
    if (url.hasQuery())
        parse(url.m_query);
}

void QUrlQuery::parse(const std::u16string &query)
{
    m_items.clear();
    const u16view q(query);
    std::size_t pos = 0;
    while (pos != q.size()) {
        const std::size_t begin = pos;
        std::size_t delimiter = npos;
        while (pos != q.size()) {
            if (delimiter == npos && q[pos] == u'=')
                delimiter = pos;
            if (q[pos] == u'&')
                break;
            ++pos;
        }
        if (delimiter == npos)
            delimiter = pos;

        Item item;
        item.key = recodeQueryItem(q.substr(begin, delimiter - begin));
        if (delimiter != pos) {
            item.hasValue = true;
            item.value = recodeQueryItem(q.substr(delimiter + 1, pos - delimiter - 1));
        }
        m_items.push_back(std::move(item));
        if (pos != q.size())
            ++pos;
    }
}

bool QUrlQuery::isEmpty() const
{
    return m_items.empty();
}

QList<QPair<QString, QString>> QUrlQuery::queryItems() const
{
    QList<QPair<QString, QString>> result;
    result.reserve(static_cast<int>(m_items.size()));
    for (const Item &item : m_items)
        result.append(qMakePair(QUrl::toQString(item.key), QUrl::toQString(item.value)));
    return result;
}

bool QUrlQuery::hasQueryItem(const QString &key) const
{
    for (const Item &item : m_items) {
        if (item.key == key.d)
            return true;
    }
    return false;
}

QString QUrlQuery::queryItemValue(const QString &key) const
{
    for (const Item &item : m_items) {
        if (item.key == key.d)
            return QUrl::toQString(item.value);
    }
    return QString();
}

void QUrlQuery::addQueryItem(const QString &key, const QString &value)
{
    Item item;
    item.key = recodeQueryItem(key.d);
    item.value = recodeQueryItem(value.d);
    item.hasValue = true;
    m_items.push_back(std::move(item));
}

// QUrlQueryPrivate::findKey: the key is recoded as addQueryItem stores it.
void QUrlQuery::removeQueryItem(const QString &key)
{
    const std::u16string recodedKey = recodeQueryItem(key.d);
    for (auto it = m_items.begin(); it != m_items.end(); ++it) {
        if (it->key == recodedKey) {
            m_items.erase(it);
            return;
        }
    }
}

QString QUrlQuery::toString() const
{
    std::u16string result;
    for (const Item &item : m_items) {
        if (!result.empty())
            result.push_back(u'&');
        appendRecoded(result, item.key, queryItemInQuery);
        if (item.hasValue) {
            result.push_back(u'=');
            appendRecoded(result, item.value, queryItemInQuery);
        }
    }
    return QUrl::toQString(std::move(result));
}
