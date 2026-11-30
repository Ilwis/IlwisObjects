#pragma once
// IWYU pragma: private, include <QJsonValue>

#include "qglobal.h"
#include "qstring.h"
#include "qvariant.h"

#include <map>
#include <memory>
#include <variant>
#include <vector>

class QJsonArray;
class QJsonObject;
class QJsonValue;

namespace qtwrapper {
struct JsonAccess;
struct JsonObjectData;
} // namespace qtwrapper

// Drop-in replacement for the subset of Qt 5.12's QJsonValue used by IlwisObjects: null, bool,
// double, string, array, object or undefined. As in Qt 5.12 all numbers are doubles (integers
// beyond 2^53 lose precision). Arrays and objects are shared, not copied, between values.
// Not as in Qt: type() gives IlwisTypes (an object gives itCOLLECTION, null and undefined
// itUNKNOWN), and value(key) is an extra shorthand for (*this)[key].toVariant().
class KERNELSHARED_EXPORT QJsonValue
{
public:
    // Qt's QJsonValue::Type, only to construct a value of a kind, as in
    // "jvalue != QJsonValue::Undefined" (type() itself gives IlwisTypes, see above).
    enum Type { Null = 0x0, Bool = 0x1, Double = 0x2, String = 0x3, Array = 0x4, Object = 0x5, Undefined = 0x80 };

    // Null.
    QJsonValue() = default;
    // As in Qt: a default value of the kind (false, 0, "", an empty array or object, undefined).
    QJsonValue(Type type);
    // Decoded as UTF-8.
    QJsonValue(const char *s) : v(QString(s)) {}
    QJsonValue(QLatin1String s) : v(QString(s)) {}
    QJsonValue(const QString &s) : v(s) {}
    QJsonValue(qint64 i) : v(static_cast<double>(i)) {}
    QJsonValue(int i) : v(static_cast<double>(i)) {}
    QJsonValue(double d) : v(d) {}
    QJsonValue(bool b) : v(b) {}
    QJsonValue(const QJsonArray &a);
    QJsonValue(const QJsonObject &o);

    bool isNull() const { return std::holds_alternative<std::nullptr_t>(v); }
    bool isBool() const { return std::holds_alternative<bool>(v); }
    bool isDouble() const { return std::holds_alternative<double>(v); }
    bool isString() const { return std::holds_alternative<QString>(v); }
    bool isArray() const { return std::holds_alternative<ArrayData>(v); }
    bool isObject() const { return std::holds_alternative<ObjectData>(v); }
    bool isUndefined() const { return std::holds_alternative<UndefinedTag>(v); }

    // itBOOL, itDOUBLE, itSTRING, itARRAY, itCOLLECTION (object) or itUNKNOWN (null, undefined).
    IlwisTypes type() const;

    // The value if it is of that type, else the default (an empty string, an empty array).
    // toInt() also needs a whole number in int's range.
    // The string, or defaultValue if this is not a string.
    QString toString(const QString &defaultValue = QString()) const;
    double toDouble(double defaultValue = 0) const;
    int toInt(int defaultValue = 0) const;
    // The bool for a bool value; defaultValue for every other type (Qt does not convert numbers).
    bool toBool(bool defaultValue = false) const;
    QJsonArray toArray() const;
    // The object (shared, as in Qt), or defaultValue (an empty object) if this is not one.
    QJsonObject toObject() const;
    QJsonObject toObject(const QJsonObject &defaultValue) const;

    // As in Qt 5.12: the same kind and value (numbers as doubles, so 1 == 1.0; NaN never equal;
    // arrays and objects element by element); null equals null, undefined equals undefined.
    friend KERNELSHARED_EXPORT bool operator==(const QJsonValue &a, const QJsonValue &b);
    friend bool operator!=(const QJsonValue &a, const QJsonValue &b) { return !(a == b); }

    // bool, double or QString; an array gives a QVariantList (its elements' toVariant()).
    // Null, undefined and (unlike Qt, which gives a QVariantMap) an object give an invalid QVariant.
    QVariant toVariant() const;
    // Not in Qt: (*this)[key].toVariant().
    QVariant value(const QString &key) const;

    // The member of an object / the element of an array; undefined if there is none or this is
    // not an object / array.
    const QJsonValue operator[](const QString &key) const;
    const QJsonValue operator[](int i) const;

private:
    friend class QJsonArray;
    friend class QJsonDocument;
    friend class QJsonObject;
    friend struct qtwrapper::JsonAccess;

    struct UndefinedTag
    {
    };
    using ArrayData = std::shared_ptr<std::vector<QJsonValue>>;
    using ObjectData = std::shared_ptr<qtwrapper::JsonObjectData>;

    static QJsonValue undefined();

    std::variant<std::nullptr_t, UndefinedTag, bool, double, QString, ArrayData, ObjectData> v;
};

namespace qtwrapper {
// An object's members, sorted by key (as Qt writes them).
struct JsonObjectData
{
    std::map<QString, QJsonValue> members;
};
} // namespace qtwrapper
