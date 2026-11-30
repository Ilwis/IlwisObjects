#pragma once
// IWYU pragma: private, include <QJsonArray>

#include "qglobal.h"
#include "qjsonvalue.h"

#include <memory>
#include <vector>

// The subset of Qt 5.12's QJsonArray needed with QJsonValue: a list of QJsonValues. Copies share
// their elements until one of them is changed, as in Qt.
class KERNELSHARED_EXPORT QJsonArray
{
public:
    using const_iterator = std::vector<QJsonValue>::const_iterator;

    QJsonArray() = default;

    int size() const { return d ? static_cast<int>(d->size()) : 0; }
    bool isEmpty() const { return size() == 0; }

    // Undefined if i is out of range, as in Qt.
    QJsonValue at(int i) const;
    QJsonValue operator[](int i) const { return at(i); }

    void append(const QJsonValue &value);

    const_iterator begin() const { return elements().begin(); }
    const_iterator end() const { return elements().end(); }

private:
    friend class QJsonValue;

    const std::vector<QJsonValue> &elements() const;

    std::shared_ptr<std::vector<QJsonValue>> d;
};
