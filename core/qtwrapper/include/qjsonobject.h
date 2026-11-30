#pragma once
// IWYU pragma: private, include <QJsonObject>

#include "qglobal.h"
#include "qjsonvalue.h"

#include <cstddef>
#include <iterator>
#include <map>
#include <memory>

class QStringList;

// The subset of Qt 5.12's QJsonObject needed with QJsonValue and QJsonDocument: members by key,
// kept sorted by key. Copies share their members until one of them is changed, as in Qt.
class KERNELSHARED_EXPORT QJsonObject
{
public:
    QJsonObject() = default;

    int size() const { return d ? static_cast<int>(d->members.size()) : 0; }
    bool isEmpty() const { return size() == 0; }
    bool contains(const QString &key) const;
    // The member names, in key order (as begin() ... end()).
    QStringList keys() const;

    // Undefined if there is no such member, as in Qt.
    QJsonValue value(const QString &key) const;
    QJsonValue operator[](const QString &key) const { return value(key); }

    // A position in the members, in key order. Unlike Qt's, the value can only be read (Qt's
    // QJsonValueRef also writes through), and there is no iterator arithmetic. As in Qt, changing
    // the object may invalidate it.
    class iterator
    {
    public:
        using iterator_category = std::bidirectional_iterator_tag;
        using difference_type = std::ptrdiff_t;
        using value_type = QJsonValue;
        using reference = const QJsonValue &;
        using pointer = const QJsonValue *;

        iterator() = default;

        QString key() const { return it->first; }
        const QJsonValue &value() const { return it->second; }
        const QJsonValue &operator*() const { return it->second; }
        const QJsonValue *operator->() const { return &it->second; }

        bool operator==(const iterator &other) const { return it == other.it; }
        bool operator!=(const iterator &other) const { return it != other.it; }

        iterator &operator++() { ++it; return *this; }
        iterator operator++(int) { iterator r = *this; ++it; return r; }
        iterator &operator--() { --it; return *this; }
        iterator operator--(int) { iterator r = *this; --it; return r; }

    private:
        friend class QJsonObject;
        explicit iterator(std::map<QString, QJsonValue>::iterator i) : it(i) {}

        std::map<QString, QJsonValue>::iterator it;
    };

    // As the iterator is read-only it serves as const_iterator too (in Qt a separate class).
    using const_iterator = iterator;

    // As in Qt the non-const versions first detach from copies sharing the members.
    iterator begin();
    iterator end();
    const_iterator begin() const;
    const_iterator end() const;

    // Adds or replaces the member and returns its position. As in Qt an undefined value removes
    // the member instead, and the position returned is the end.
    iterator insert(const QString &key, const QJsonValue &value);

private:
    friend class QJsonDocument;
    friend class QJsonValue;

    void detach();

    std::shared_ptr<qtwrapper::JsonObjectData> d;
};
