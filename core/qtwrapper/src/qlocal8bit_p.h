#pragma once

#include <cstddef>
#include <string>

namespace qtwrapper {

// Decodes text in the system's local 8-bit encoding, as Qt 5's QTextCodec::codecForLocale()
// does: the ANSI code page on Windows, UTF-8 elsewhere. len > 0.
std::u16string local8BitToUtf16(const char *str, std::size_t len);
// Encodes text in the system's local 8-bit encoding (QTextCodec::codecForLocale()->fromUnicode);
// characters it cannot represent become '?'.
std::string utf16ToLocal8Bit(const std::u16string &s);
// The length of the longest prefix of str that holds only complete characters of the local 8-bit
// encoding: an incomplete multibyte character at the end is left out.
std::size_t local8BitCompleteLength(const char *str, std::size_t len);
// The same for UTF-8.
std::size_t utf8CompleteLength(const char *str, std::size_t len);

// Qt's UTF-8 decoder and encoder (QUtf8::convertToUnicode / convertFromUnicode); defined in
// qstring.cpp.
std::u16string utf8ToUtf16(const unsigned char *src, std::size_t len);
std::string utf16ToUtf8(const std::u16string &s);

} // namespace qtwrapper
