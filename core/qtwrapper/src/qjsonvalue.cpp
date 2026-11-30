#include "qjsonvalue.h"
#include "qjsonarray.h"
#include "qjsonobject.h"
#include "ilwistypes_p.h"

#include <climits>
#include <cmath>
#include <utility>

using namespace qtwrapper;

QJsonValue::QJsonValue(const QJsonArray &a)
    : v(a.d ? a.d : std::make_shared<std::vector<QJsonValue>>())
{
}

QJsonValue::QJsonValue(const QJsonObject &o)
    : v(o.d ? o.d : std::make_shared<JsonObjectData>())
{
}

QJsonValue QJsonValue::undefined()
{
    QJsonValue result;
    result.v = UndefinedTag();
    return result;
}

IlwisTypes QJsonValue::type() const
{
    if (isBool())
        return itBOOL;
    if (isDouble())
        return itDOUBLE;
    if (isString())
        return itSTRING;
    if (isArray())
        return itARRAY;
    if (isObject())
        return itCOLLECTION;
    return itUNKNOWN;
}

QJsonValue::QJsonValue(Type type)
{
    switch (type) {
    case Bool: v = false; break;
    case Double: v = 0.0; break;
    case String: v = QString(); break;
    case Array: v = std::make_shared<std::vector<QJsonValue>>(); break;
    case Object: v = std::make_shared<JsonObjectData>(); break;
    case Undefined: v = UndefinedTag{}; break;
    default: break; // Null
    }
}

QString QJsonValue::toString(const QString &defaultValue) const
{
    const QString *s = std::get_if<QString>(&v);
    return s ? *s : defaultValue;
}

QJsonObject QJsonValue::toObject() const
{
    return toObject(QJsonObject());
}

QJsonObject QJsonValue::toObject(const QJsonObject &defaultValue) const
{
    const ObjectData *o = std::get_if<ObjectData>(&v);
    if (!o)
        return defaultValue;
    QJsonObject result;
    result.d = *o;
    return result;
}

// QJsonValue::operator== of Qt 5.12.
bool operator==(const QJsonValue &a, const QJsonValue &b)
{
    if (a.v.index() != b.v.index())
        return false;
    if (const bool *x = std::get_if<bool>(&a.v))
        return *x == std::get<bool>(b.v);
    if (const double *x = std::get_if<double>(&a.v))
        return *x == std::get<double>(b.v);
    if (const QString *x = std::get_if<QString>(&a.v))
        return *x == std::get<QString>(b.v);
    if (const auto *x = std::get_if<QJsonValue::ArrayData>(&a.v)) {
        const auto &y = std::get<QJsonValue::ArrayData>(b.v);
        if (!*x || !y)
            return (!*x || (*x)->empty()) && (!y || y->empty());
        return **x == *y;
    }
    if (const auto *x = std::get_if<QJsonValue::ObjectData>(&a.v)) {
        const auto &y = std::get<QJsonValue::ObjectData>(b.v);
        if (!*x || !y)
            return (!*x || (*x)->members.empty()) && (!y || y->members.empty());
        return (*x)->members == y->members;
    }
    return true; // null, undefined
}

double QJsonValue::toDouble(double defaultValue) const
{
    const double *d = std::get_if<double>(&v);
    return d ? *d : defaultValue;
}

bool QJsonValue::toBool(bool defaultValue) const
{
    const bool *b = std::get_if<bool>(&v);
    return b ? *b : defaultValue;
}

int QJsonValue::toInt(int defaultValue) const
{
    // Qt 5.12: "if (t == Double && int(dbl) == dbl) return int(dbl)", without the undefined
    // behaviour of int(dbl) out of range (NaN fails both comparisons).
    const double *d = std::get_if<double>(&v);
    if (d && *d >= INT_MIN && *d <= INT_MAX && std::trunc(*d) == *d)
        return static_cast<int>(*d);
    return defaultValue;
}

QJsonArray QJsonValue::toArray() const
{
    QJsonArray result;
    if (const ArrayData *a = std::get_if<ArrayData>(&v))
        result.d = *a;
    return result;
}

QVariant QJsonValue::toVariant() const
{
    if (const bool *b = std::get_if<bool>(&v))
        return QVariant(*b);
    if (const double *d = std::get_if<double>(&v))
        return QVariant(*d);
    if (const QString *s = std::get_if<QString>(&v))
        return QVariant(*s);
    if (const ArrayData *a = std::get_if<ArrayData>(&v)) {
        QVariantList list;
        for (const QJsonValue &element : **a)
            list.append(element.toVariant());
        QVariant result;
        result.setValue(list);
        return result;
    }
    return QVariant();
}

QVariant QJsonValue::value(const QString &key) const
{
    return (*this)[key].toVariant();
}

const QJsonValue QJsonValue::operator[](const QString &key) const
{
    if (const ObjectData *o = std::get_if<ObjectData>(&v)) {
        QJsonObject object;
        object.d = *o;
        return object.value(key);
    }
    return undefined();
}

const QJsonValue QJsonValue::operator[](int i) const
{
    if (isArray())
        return toArray().at(i);
    return undefined();
}
