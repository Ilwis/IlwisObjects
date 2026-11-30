#pragma once
// IWYU pragma: private, include <QUrlQuery>

#include "qglobal.h"
#include "qlist.h"
#include "qpair.h"
#include "qstring.h"
#include "qurl.h"

#include <string>
#include <vector>

// Drop-in replacement for the subset of Qt 5.12's QUrlQuery used by IlwisObjects: the key-value
// pairs of a URL query string, split on Qt's default delimiters '&' (pairs) and '=' (key and
// value). As in Qt, keys and values are stored in their "pretty decoded" form. Custom delimiters
// (setQueryDelimiters) and the component encodings are not provided.
class KERNELSHARED_EXPORT QUrlQuery
{
public:
    QUrlQuery() = default;
    // Parses queryString ("a=1&b=2"; without the leading '?').
    explicit QUrlQuery(const QString &queryString);
    // Parses the query of url (empty if it has none).
    explicit QUrlQuery(const QUrl &url);

    // True if there are no key-value pairs.
    bool isEmpty() const;

    // The key-value pairs, in order. Difference from Qt: a key without '=' ("a&b=1") gives an
    // empty value where Qt gives a null QString (the wrapper's QString has no null state); its
    // toString() keeps the difference.
    QList<QPair<QString, QString>> queryItems() const;

    // Whether a pair has this key (case-sensitive). Difference from Qt: the key is compared as
    // given; Qt first recodes percent-encoded characters in it the way it stores keys.
    bool hasQueryItem(const QString &key) const;
    // The value of the first pair with this key (case-sensitive); empty if there is none or it
    // has no value (Qt: a null QString when there is none). Compared as hasQueryItem().
    QString queryItemValue(const QString &key) const;
    // Appends a key-value pair (a key may occur more than once). As in Qt, a '&', '=' or '#'
    // in key or value is stored as such and encoded by toString(). Difference from Qt: the value
    // always counts as present ("key=" for an empty value), since the wrapper's QString has no
    // null state; Qt writes just "key" for a null value.
    void addQueryItem(const QString &key, const QString &value);
    // Removes the first pair with this key (case-sensitive); nothing if there is none.
    void removeQueryItem(const QString &key);

    // The query string rebuilt from the pairs (Qt's PrettyDecoded form); a '&' or '=' inside a
    // key or value is percent-encoded.
    QString toString() const;

private:
    friend class QUrl;

    struct Item
    {
        std::u16string key;
        std::u16string value;
        bool hasValue = false; // "key=value" or "key=", not just "key" (Qt: value is not null)
    };

    // QUrlQueryPrivate::setQuery
    void parse(const std::u16string &query);

    std::vector<Item> m_items;
};
