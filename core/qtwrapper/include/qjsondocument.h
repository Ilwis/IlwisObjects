#pragma once
// IWYU pragma: private, include <QJsonDocument>

#include "qglobal.h"
#include "qjsonarray.h"
#include "qjsonobject.h"
#include "qjsonvalue.h"

#include <cstddef>
#include <vector>

class QString;

// The subset of Qt 5.12's QJsonDocument used by IlwisObjects: a JSON array or object, read from
// and written as JSON text. A document is null when it was default constructed or when the text
// could not be parsed.
class KERNELSHARED_EXPORT QJsonDocument
{
public:
    QJsonDocument() = default;
    explicit QJsonDocument(const QJsonArray &array) : root(array) {}
    explicit QJsonDocument(const QJsonObject &object) : root(object) {}

    // Parses JSON text (an array or an object), with Qt's leniency: e.g. an unknown escape such as
    // "\x" gives the character itself. A null document if it is not valid. Qt takes the UTF-8
    // bytes; a QByteArray (std::vector<std::byte>) converts to the QString as UTF-8.
    static QJsonDocument fromJson(const QString &json);

    // The text in Qt's indented format (4 spaces per level, members sorted by key), UTF-8
    // encoded; empty for a null document.
    enum JsonFormat { Indented, Compact };

    std::vector<std::byte> toJson(JsonFormat format = Indented) const;

    const QJsonValue operator[](const QString &key) const;
    const QJsonValue operator[](int i) const;

    bool isNull() const { return root.isNull(); }
    // As in Qt: the same as isNull(); a document with an empty array or object is not empty.
    bool isEmpty() const { return isNull(); }
    bool isArray() const { return root.isArray(); }

    // The array / object; an empty one if the document holds the other kind or is null.
    QJsonArray array() const { return root.toArray(); }
    QJsonObject object() const;

private:
    // Null, an array or an object.
    QJsonValue root;
};
