#include "qlocal8bit_p.h"

#ifdef _WIN32

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

#include <vector>

#ifdef _MSC_VER
#pragma comment(lib, "user32.lib") // CharNextExA; this way users of the static library need no extra setting
#endif

namespace {

// Mirrors QWindowsLocalCodec::convertToUnicodeCharByChar: converts one character at a time and
// drops the ones that cannot be converted. Stops at the first zero byte.
std::u16string convertCharByChar(const char *str, std::size_t len)
{
    std::vector<char> mbcs(str, str + len);
    mbcs.push_back('\0');
    mbcs.push_back('\0');

    std::u16string result;
    const char *mb = mbcs.data();
    const char *next = nullptr;
    while ((next = CharNextExA(CP_ACP, mb, 0)) != mb) {
        wchar_t wc[2] = {0, 0};
        const int converted = MultiByteToWideChar(CP_ACP, MB_PRECOMPOSED | MB_ERR_INVALID_CHARS, mb,
                                                  static_cast<int>(next - mb), wc, 2);
        if (converted > 0)
            result.push_back(static_cast<char16_t>(wc[0]));
        mb = next;
    }
    return result;
}

} // namespace

// Mirrors QWindowsLocalCodec::convertToUnicode without converter state (as QString uses it).
std::u16string qtwrapper::local8BitToUtf16(const char *str, std::size_t len)
{
    int mblen = static_cast<int>(len);
    bool droppedLastByte = false;
    int wclen = 0;
    while ((wclen = MultiByteToWideChar(CP_ACP, MB_PRECOMPOSED | MB_ERR_INVALID_CHARS, str, mblen, nullptr, 0)) == 0) {
        if (GetLastError() != ERROR_NO_UNICODE_TRANSLATION)
            return std::u16string();
        // Ignore trailing zero bytes; if the text is still invalid, try once without its last
        // byte (an incomplete double-byte character), else convert character by character.
        while (mblen > 1 && str[mblen - 1] == '\0')
            --mblen;
        if (mblen <= 1 || droppedLastByte)
            return convertCharByChar(str, len);
        droppedLastByte = true;
        --mblen;
    }

    std::u16string result(static_cast<std::size_t>(wclen), u'\0');
    MultiByteToWideChar(CP_ACP, MB_PRECOMPOSED | MB_ERR_INVALID_CHARS, str, mblen,
                        reinterpret_cast<wchar_t *>(result.data()), wclen);
    if (result.back() == u'\0') // Qt drops one trailing terminator
        result.pop_back();
    return result;
}

// Mirrors QWindowsLocalCodec::convertFromUnicode.
std::string qtwrapper::utf16ToLocal8Bit(const std::u16string &s)
{
    if (s.empty())
        return std::string();
    const wchar_t *wide = reinterpret_cast<const wchar_t *>(s.data());
    const int wideLength = static_cast<int>(s.size());
    const int length = WideCharToMultiByte(CP_ACP, 0, wide, wideLength, nullptr, 0, nullptr, nullptr);
    std::string result(static_cast<std::size_t>(length), '\0');
    WideCharToMultiByte(CP_ACP, 0, wide, wideLength, result.data(), length, nullptr, nullptr);
    return result;
}

// Windows ANSI code pages have characters of one or two bytes (or are UTF-8).
std::size_t qtwrapper::local8BitCompleteLength(const char *str, std::size_t len)
{
    const UINT codePage = GetACP();
    if (codePage == CP_UTF8)
        return utf8CompleteLength(str, len);
    std::size_t i = 0;
    while (i < len) {
        if (IsDBCSLeadByteEx(codePage, static_cast<BYTE>(str[i]))) {
            if (i + 1 == len)
                return i;
            i += 2;
        } else {
            ++i;
        }
    }
    return len;
}

#else

// Qt follows the locale's codeset; UTF-8 is the default on current Unix systems.
std::u16string qtwrapper::local8BitToUtf16(const char *str, std::size_t len)
{
    return utf8ToUtf16(reinterpret_cast<const unsigned char *>(str), len);
}

std::string qtwrapper::utf16ToLocal8Bit(const std::u16string &s)
{
    return utf16ToUtf8(s);
}

std::size_t qtwrapper::local8BitCompleteLength(const char *str, std::size_t len)
{
    return utf8CompleteLength(str, len);
}

#endif

std::size_t qtwrapper::utf8CompleteLength(const char *str, std::size_t len)
{
    // Look back over at most 3 bytes for the start of the last character.
    for (std::size_t back = 1; back <= 3 && back <= len; ++back) {
        const unsigned char c = static_cast<unsigned char>(str[len - back]);
        if (c < 0x80)
            return len;
        if (c >= 0xC0) {
            const std::size_t needed = c >= 0xF0 ? 4 : c >= 0xE0 ? 3 : 2;
            return needed > back ? len - back : len;
        }
    }
    return len;
}
