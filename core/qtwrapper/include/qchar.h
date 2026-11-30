#pragma once
// IWYU pragma: private, include <QChar>

#include "qglobal.h"

// Qt's QLatin1Char: a Latin-1 character, e.g. the fill character in
// QString::arg(n, 2, 10, QLatin1Char('0')). Converts implicitly to QChar.
class QLatin1Char
{
public:
    constexpr explicit QLatin1Char(char c) noexcept : ch(c) {}

    constexpr char toLatin1() const noexcept { return ch; }
    constexpr unsigned short unicode() const noexcept { return static_cast<unsigned char>(ch); }

private:
    char ch;
};

// As in Qt: char compares with QLatin1Char by its Latin-1 byte, e.g. c >= QLatin1Char('0').
constexpr inline bool operator==(char lhs, QLatin1Char rhs) noexcept { return lhs == rhs.toLatin1(); }
constexpr inline bool operator!=(char lhs, QLatin1Char rhs) noexcept { return lhs != rhs.toLatin1(); }
constexpr inline bool operator<=(char lhs, QLatin1Char rhs) noexcept { return lhs <= rhs.toLatin1(); }
constexpr inline bool operator>=(char lhs, QLatin1Char rhs) noexcept { return lhs >= rhs.toLatin1(); }
constexpr inline bool operator<(char lhs, QLatin1Char rhs) noexcept { return lhs < rhs.toLatin1(); }
constexpr inline bool operator>(char lhs, QLatin1Char rhs) noexcept { return lhs > rhs.toLatin1(); }

constexpr inline bool operator==(QLatin1Char lhs, char rhs) noexcept { return lhs.toLatin1() == rhs; }
constexpr inline bool operator!=(QLatin1Char lhs, char rhs) noexcept { return lhs.toLatin1() != rhs; }
constexpr inline bool operator<=(QLatin1Char lhs, char rhs) noexcept { return lhs.toLatin1() <= rhs; }
constexpr inline bool operator>=(QLatin1Char lhs, char rhs) noexcept { return lhs.toLatin1() >= rhs; }
constexpr inline bool operator<(QLatin1Char lhs, char rhs) noexcept { return lhs.toLatin1() < rhs; }
constexpr inline bool operator>(QLatin1Char lhs, char rhs) noexcept { return lhs.toLatin1() > rhs; }

// Drop-in replacement for the subset of Qt 5.12's QChar used by IlwisObjects: one UTF-16 code unit.
// The constructor set and its explicitness follow Qt, so implicit conversions resolve as in Qt.
class KERNELSHARED_EXPORT QChar
{
public:
    constexpr QChar() noexcept : ucs(0) {}
    constexpr QChar(QLatin1Char ch) noexcept : ucs(ch.unicode()) {}
    constexpr QChar(unsigned short rc) noexcept : ucs(rc) {}
    constexpr QChar(short rc) noexcept : ucs(static_cast<char16_t>(rc)) {}
    constexpr QChar(unsigned int rc) noexcept : ucs(static_cast<char16_t>(rc & 0xFFFF)) {}
    constexpr QChar(int rc) noexcept : ucs(static_cast<char16_t>(rc & 0xFFFF)) {}
    constexpr QChar(char16_t ch) noexcept : ucs(ch) {}
#ifdef _WIN32
    constexpr QChar(wchar_t ch) noexcept : ucs(static_cast<char16_t>(ch)) {}
#endif
    // Latin-1
    constexpr explicit QChar(char c) noexcept : ucs(static_cast<unsigned char>(c)) {}
    constexpr explicit QChar(unsigned char c) noexcept : ucs(c) {}

    constexpr unsigned short unicode() const noexcept { return ucs; }
    // The Latin-1 character; '\0' for one above U+00FF, as in Qt.
    constexpr char toLatin1() const noexcept { return ucs > 0xFF ? '\0' : static_cast<char>(ucs); }

    // As in Qt, by Unicode category: a decimal digit (Nd, so also e.g. Arabic-Indic digits) and
    // a letter (Lu, Ll, Lt, Lm, Lo). A surrogate is neither.
    bool isDigit() const noexcept { return (ucs >= '0' && ucs <= '9') || (ucs > 127 && isDigit(char32_t(ucs))); }
    bool isLetter() const noexcept
    {
        return (ucs >= 'A' && ucs <= 'z' && (ucs >= 'a' || ucs <= 'Z')) || (ucs > 127 && isLetter(char32_t(ucs)));
    }

    // Unicode simple case mapping, as in Qt. A character whose full mapping has several
    // characters (e.g. U+0130 to lower case) is returned unchanged, as are surrogates.
    QChar toLower() const noexcept { return QChar(static_cast<char16_t>(toLower(ucs))); }
    QChar toUpper() const noexcept { return QChar(static_cast<char16_t>(toUpper(ucs))); }
    // The same for a whole code point; values above U+10FFFF are returned unchanged.
    static unsigned int toLower(unsigned int ucs4) noexcept;
    static unsigned int toUpper(unsigned int ucs4) noexcept;

    // Written out (not <=>) so that the header also compiles as C++17.
    friend constexpr bool operator==(QChar a, QChar b) noexcept { return a.ucs == b.ucs; }
    friend constexpr bool operator!=(QChar a, QChar b) noexcept { return a.ucs != b.ucs; }
    friend constexpr bool operator<(QChar a, QChar b) noexcept { return a.ucs < b.ucs; }
    friend constexpr bool operator>(QChar a, QChar b) noexcept { return a.ucs > b.ucs; }
    friend constexpr bool operator<=(QChar a, QChar b) noexcept { return a.ucs <= b.ucs; }
    friend constexpr bool operator>=(QChar a, QChar b) noexcept { return a.ucs >= b.ucs; }

private:
    // Qt's isDigit / isLetter for a non-ASCII code point (qunicode_category.cpp).
    static bool isDigit(char32_t ucs4) noexcept;
    static bool isLetter(char32_t ucs4) noexcept;

    char16_t ucs;
};

// QString hands out its char16_t storage as QChar*, as Qt does with its ushort storage.
static_assert(sizeof(QChar) == sizeof(char16_t) && alignof(QChar) == alignof(char16_t));
