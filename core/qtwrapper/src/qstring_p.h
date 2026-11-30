#pragma once

#include <string>

class QString;

namespace qtwrapper {

// QString::number(a, 'g', QLocale::FloatingPointShortest): the fewest digits that read back as
// a, in decimal or exponent form, whichever is shorter (as QVariant uses for double to text).
std::string doubleToShortestString(double a);
// As QByteArray::number(a, 'f', QLocale::FloatingPointShortest) for a finite a.
std::string doubleToShortestDecimal(double a);
// As QString::number(a, 'g', precision): at most precision significant digits, in the C locale.
std::string doubleToSignificantDigits(double a, int precision);
// QChar::isSpace.
bool isSpaceChar(char16_t c);
// QString::compare(a, b, Qt::CaseInsensitive) == 0 (Unicode simple case folding).
bool equalsCaseInsensitive(const QString &a, const QString &b);

} // namespace qtwrapper
