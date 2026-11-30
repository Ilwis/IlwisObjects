#pragma once

#include <string_view>

// Internal Unicode helpers shared by the wrapper classes; not part of the Qt interface.
namespace qtwrapper {

// Unicode simple case folding of one code point (Qt's QUnicodeTables::CaseFold).
char32_t foldCase(char32_t ucs4) noexcept;

// Lower / upper case of one code point as QChar::toLower/toUpper give it: the simple mapping,
// except that characters whose full mapping has several characters stay unchanged.
char32_t toLower(char32_t ucs4) noexcept;
char32_t toUpper(char32_t ucs4) noexcept;
// The full upper case of ucs4 when it has several characters (SpecialCasing.txt, unconditional
// entries, e.g. U+00DF -> "SS"), as QString::toUpper uses it; empty otherwise.
std::u16string_view specialUpperCase(char32_t ucs4) noexcept;

// Qt's character categories (qunicode_category.cpp): a letter (Lu, Ll, Lt, Lm, Lo) and a decimal
// digit (Nd).
bool isLetter(char32_t ucs4) noexcept;
bool isDigit(char32_t ucs4) noexcept;
// QChar::isPrint: assigned, and not a control, format, surrogate or private-use character.
bool isPrint(char32_t ucs4) noexcept;

} // namespace qtwrapper
