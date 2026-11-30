#include "qchar.h"
#include "qunicode_p.h"

unsigned int QChar::toLower(unsigned int ucs4) noexcept
{
    if (ucs4 > 0x10FFFF)
        return ucs4;
    return qtwrapper::toLower(ucs4);
}

unsigned int QChar::toUpper(unsigned int ucs4) noexcept
{
    if (ucs4 > 0x10FFFF)
        return ucs4;
    return qtwrapper::toUpper(ucs4);
}

bool QChar::isDigit(char32_t ucs4) noexcept
{
    return qtwrapper::isDigit(ucs4);
}

bool QChar::isLetter(char32_t ucs4) noexcept
{
    return qtwrapper::isLetter(ucs4);
}
