#pragma once
// IWYU pragma: private, include <QRegularExpression>

#include "qglobal.h"
#include "qstring.h"

#include <cstddef>
#include <memory>
#include <string>

// Drop-in replacement for the subset of Qt 5.12's QRegularExpression used by IlwisObjects.
// Like Qt's, it is backed by PCRE2 in UTF-16 mode, so pattern syntax and matching are the same.
// The pattern is compiled once on construction; copies share the compiled pattern.
class KERNELSHARED_EXPORT QRegularExpression
{
public:
    // Empty pattern: valid, and matches at the start of any string.
    QRegularExpression();
    explicit QRegularExpression(const QString &pattern);

    QString pattern() const;
    bool isValid() const;

private:
    friend class QString;
    struct Private;

    // True if the (valid) pattern matches somewhere in subject. Invalid UTF-16 never matches.
    bool matchesIn(const std::u16string &subject) const;
    // One step of Qt's global match (QRegularExpressionMatchIterator): the next match at or after
    // offset, where offset is the end of the previous match and previousWasEmpty says whether that
    // match was empty (offset 0 and false for the first). Sets [start, end) and returns true, or
    // returns false if there is no further match (or the pattern is invalid).
    bool matchFrom(const std::u16string &subject, std::size_t offset, bool previousWasEmpty,
                   std::size_t &start, std::size_t &end) const;

    std::shared_ptr<const Private> d;
};
