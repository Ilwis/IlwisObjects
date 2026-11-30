#pragma once
// IWYU pragma: private, include <QRegExp>

#include "qglobal.h"
#include "qnamespace.h"
#include "qstring.h"

#include <memory>
#include <string>
#include <vector>

// The subset of Qt 5.12's QRegExp used by IlwisObjects: search with indexIn() and cap(), and the
// QString functions that take a QRegExp (contains, indexOf, lastIndexOf, remove, split).
//
// Backed by the bundled PCRE2, set up to behave like QRegExp: '.' also matches a newline, '$'
// matches only at the very end, and \s, \d, \w follow Unicode (QChar::isSpace etc.). Wildcard and
// FixedString patterns are translated as Qt does; RegExp2 and W3CXmlSchema11 are treated as
// RegExp.
// Differences from Qt: PCRE2 takes the first alternative that matches (Perl), where QRegExp takes
// the longest; this only matters when one alternative can match a prefix of another at the same
// position, as in "a|ab". Perl-only syntax (lazy quantifiers, lookbehind ...) is accepted here
// while QRegExp rejects it. An invalid pattern matches nothing.
class KERNELSHARED_EXPORT QRegExp
{
public:
    enum PatternSyntax { RegExp, Wildcard, FixedString, RegExp2, WildcardUnix, W3CXmlSchema11 };

    explicit QRegExp(const QString &pattern, Qt::CaseSensitivity cs = Qt::CaseSensitive,
                     PatternSyntax syntax = RegExp);

    void setPatternSyntax(PatternSyntax syntax);

    // The position of the first match in str, -1 if there is none. Remembers the captured texts
    // for cap(); as in Qt this changes the (const) QRegExp, so do not share one between threads.
    int indexIn(const QString &str) const;
    // The text of capture group nth (0 is the whole match) of the last indexIn(); empty if that
    // found nothing, the group took no part, or there is no such group.
    QString cap(int nth) const;

private:
    friend class QString;
    struct Private;

    void compile();
    // The first match starting at or after offset (anchored: only at offset): its position, or
    // -1 (also for an offset outside the subject). length is set to the match's length; captures,
    // if given, receives the captured texts.
    int match(const std::u16string &subject, long long offset, std::size_t &length, bool anchored = false,
              std::vector<QString> *captures = nullptr) const;
    // QRegExp::lastIndexIn: the last position at or before offset where a match starts.
    int lastMatch(const std::u16string &subject, long long offset) const;

    QString patternText;
    Qt::CaseSensitivity caseSensitivity;
    PatternSyntax patternSyntax;
    std::shared_ptr<const Private> d;
    // The captured texts of the last indexIn().
    mutable std::vector<QString> captured;
};
