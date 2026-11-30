#pragma once
// IWYU pragma: private, include <QVariant>

#include "qchar.h"
#include "qcolor.h"
#include "qdatetime.h"
#include "qglobal.h"
#include "qlist.h"
#include "qmap.h"
#include "qsize.h"
#include "qstring.h"
#include "qstringlist.h"
#include "qurl.h"

#include <cstddef>
#include <cstring>
#include <memory>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

// IlwisObjects' type code (ilwistypes.h has the same typedef), returned by QVariant::type().
using IlwisTypes = quint64;

class QDataStream;
class QVariant;
using QVariantList = QList<QVariant>;
using QVariantMap = QMap<QString, QVariant>;

// Makes a type usable in QVariant::setValue() / value(), as in Qt. Use the macro outside any
// namespace, after the type is complete:  Q_DECLARE_METATYPE(Ilwis::IRasterCoverage)
// The type needs a default constructor and a copy constructor. The macro argument, as written,
// is the type's name (typeName()) and identifies it, also across libraries.
template <typename T>
struct QMetaTypeId
{
    enum { Defined = 0 };
};

#define Q_DECLARE_METATYPE(TYPE)                                \
    template <>                                                 \
    struct QMetaTypeId<TYPE>                                    \
    {                                                           \
        enum { Defined = 1 };                                   \
        static const char *typeName() { return #TYPE; }         \
    };

namespace qtwrapper {

// The QMetaType::Type ids of the built-in types QVariant handles itself; other types are User.
enum VariantType : int {
    InvalidType = 0,
    BoolType = 1,
    IntType = 2,
    UIntType = 3,
    LongLongType = 4,
    ULongLongType = 5,
    DoubleType = 6,
    QCharType = 7,
    QVariantMapType = 8,
    QVariantListType = 9,
    QStringType = 10,
    QStringListType = 11,
    QByteArrayType = 12,
    QDateType = 14,
    QTimeType = 15,
    QDateTimeType = 16,
    QColorType = 67,
    QUrlType = 17,
    QSizeType = 21,
    LongType = 32,
    ShortType = 33,
    CharType = 34,
    ULongType = 35,
    UShortType = 36,
    UCharType = 37,
    FloatType = 38,
    SCharType = 40,
    UserType = 1024
};

template <typename T> struct BuiltinType { static constexpr int id = InvalidType; };
template <> struct BuiltinType<bool> { static constexpr int id = BoolType; };
template <> struct BuiltinType<int> { static constexpr int id = IntType; };
template <> struct BuiltinType<unsigned int> { static constexpr int id = UIntType; };
template <> struct BuiltinType<long long> { static constexpr int id = LongLongType; };
template <> struct BuiltinType<unsigned long long> { static constexpr int id = ULongLongType; };
template <> struct BuiltinType<double> { static constexpr int id = DoubleType; };
template <> struct BuiltinType<QChar> { static constexpr int id = QCharType; };
template <> struct BuiltinType<QList<QVariant>> { static constexpr int id = QVariantListType; };
template <> struct BuiltinType<QMap<QString, QVariant>> { static constexpr int id = QVariantMapType; };
template <> struct BuiltinType<QString> { static constexpr int id = QStringType; };
template <> struct BuiltinType<QStringList> { static constexpr int id = QStringListType; };
template <> struct BuiltinType<std::vector<std::byte>> { static constexpr int id = QByteArrayType; };
template <> struct BuiltinType<QUrl> { static constexpr int id = QUrlType; };
template <> struct BuiltinType<QDate> { static constexpr int id = QDateType; };
template <> struct BuiltinType<QTime> { static constexpr int id = QTimeType; };
template <> struct BuiltinType<QDateTime> { static constexpr int id = QDateTimeType; };
template <> struct BuiltinType<QColor> { static constexpr int id = QColorType; };
template <> struct BuiltinType<QSize> { static constexpr int id = QSizeType; };
template <> struct BuiltinType<long> { static constexpr int id = LongType; };
template <> struct BuiltinType<short> { static constexpr int id = ShortType; };
template <> struct BuiltinType<char> { static constexpr int id = CharType; };
template <> struct BuiltinType<unsigned long> { static constexpr int id = ULongType; };
template <> struct BuiltinType<unsigned short> { static constexpr int id = UShortType; };
template <> struct BuiltinType<unsigned char> { static constexpr int id = UCharType; };
template <> struct BuiltinType<float> { static constexpr int id = FloatType; };
template <> struct BuiltinType<signed char> { static constexpr int id = SCharType; };

template <typename T, typename = void>
struct HasEqualOperator : std::false_type {};
template <typename T>
struct HasEqualOperator<T, std::void_t<decltype(std::declval<const T &>() == std::declval<const T &>())>>
    : std::true_type {};

// A value too large for the variant itself: the built-in class types and all registered types.
// It is never changed after construction, so variants share it when copied.
struct VariantData
{
    virtual ~VariantData() = default;
    // The Q_DECLARE_METATYPE name of a registered type; nullptr for built-in types.
    virtual const char *typeName() const = 0;
    // other holds the same type.
    virtual bool equals(const VariantData &other) const = 0;
    // True for a null pointer.
    virtual bool isNullPointer() const = 0;
    // An enum's value, as Qt converts enumerations to numbers.
    virtual bool enumValue(long long &value) const = 0;
};

template <typename T>
struct VariantValue final : VariantData
{
    explicit VariantValue(const T &v) : value(v) {}

    const char *typeName() const override
    {
        if constexpr (BuiltinType<T>::id == InvalidType)
            return QMetaTypeId<T>::typeName();
        else
            return nullptr;
    }

    bool equals(const VariantData &other) const override
    {
        const T &o = static_cast<const VariantValue &>(other).value;
        // (Not for a class that converts implicitly to bool: its == may only compare that.)
        if constexpr (HasEqualOperator<T>::value && !(std::is_class_v<T> && std::is_convertible_v<const T &, bool>))
            return static_cast<bool>(value == o);
        else // what Qt does for a type without registered comparators
            return std::memcmp(static_cast<const void *>(&value), static_cast<const void *>(&o), sizeof(T)) == 0;
    }

    bool isNullPointer() const override
    {
        if constexpr (std::is_pointer_v<T>)
            return value == nullptr;
        else
            return false;
    }

    bool enumValue(long long &v) const override
    {
        if constexpr (std::is_enum_v<T>) {
            v = static_cast<long long>(value);
            return true;
        } else {
            return false;
        }
    }

    T value;
};

} // namespace qtwrapper

// Drop-in replacement for the subset of Qt 5.12's QVariant used by IlwisObjects. It holds the
// built-in numeric types, QChar, QString, QByteArray (std::vector<std::byte>), QVariantList,
// QStringList and QUrl, or any type registered with Q_DECLARE_METATYPE. Conversions between the
// built-in types and comparisons follow Qt.
// Differences from Qt: type() returns IlwisTypes, typeName() a std::string; an empty QString or
// QByteArray counts as null (there is no separate null state); registered types compare with
// their operator== when they have one (Qt compares their bytes unless comparators are
// registered); there are no registered converters.
class KERNELSHARED_EXPORT QVariant
{
public:
    QVariant() = default;
    QVariant(const QVariant &other) = default;
    QVariant(QVariant &&other) noexcept = default;
    QVariant &operator=(const QVariant &other) = default;
    QVariant &operator=(QVariant &&other) noexcept = default;

    // As in Qt there are no constructors for char, short and their unsigned versions: those
    // promote to int.
    QVariant(bool b) { setValue(b); }
    QVariant(int i) { setValue(i); }
    QVariant(uint ui) { setValue(ui); }
    QVariant(qlonglong ll) { setValue(ll); }
    QVariant(qulonglong ull) { setValue(ull); }
    QVariant(double d) { setValue(d); }
    QVariant(float f) { setValue(f); }
    // Not in Qt (where a long is ambiguous): stored as long, as setValue(long) does.
    QVariant(long l) { setValue(l); }
    QVariant(unsigned long ul) { setValue(ul); }
    QVariant(const QString &string) { setValue(string); }
    // As in Qt there is no conversion to or from other types; type() gives itUNKNOWN, as
    // TypeHelper::variant2type does for a map.
    QVariant(const QVariantMap &map) { setValue(map); }
    // As in Qt: typeName() is "QVariantList" and toList() gives the list back.
    QVariant(const QVariantList &list) { setValue(list); }
    // As in Qt: typeName() is "QStringList"; value<QStringList>() and toList() give the strings back.
    QVariant(const QStringList &list) { setValue(list); }
    // As in Qt: typeName() is "QUrl"; toUrl() gives it back and toString() the full URL.
    QVariant(const QUrl &url) { setValue(url); }
    // As in Qt: typeName() is "QSize"; it converts to no other type. type() gives itUNKNOWN.
    QVariant(const QSize &size) { setValue(size); }
    // type() gives itDATE, itTIME and itDATETIME, as TypeHelper::variant2type does. As in Qt they
    // convert to QString (ISO: "yyyy-MM-dd", "hh:mm:ss.zzz", "yyyy-MM-ddThh:mm:ss.zzz"), and a
    // QDateTime to its QDate / QTime and back (a QDate as 00:00). Difference from Qt: no
    // conversion from QString to these types (Qt parses ISO text).
    QVariant(const QDate &date) { setValue(date); }
    QVariant(const QTime &time) { setValue(time); }
    QVariant(const QDateTime &dateTime) { setValue(dateTime); }
    // Qt does this with QColor::operator QVariant(). type() gives itUNKNOWN (variant2type knows
    // no colors); it converts to and from QString / QByteArray via QColor's name, as QtGui does.
    QVariant(const QColor &color) { setValue(color); }
    QVariant(QChar c) { setValue(c); }
    // Stands in for QVariant(const QByteArray &).
    QVariant(const std::vector<std::byte> &bytes) { setValue(bytes); }
    // Becomes a QString (UTF-8); a null pointer gives an empty (null) string.
    QVariant(const char *str) { setValue(QString(str)); }
    // As in Qt: stops other pointers from converting to bool.
    QVariant(void *) = delete;

    // False only for a default-constructed QVariant.
    bool isValid() const { return m_type != qtwrapper::InvalidType; }
    // True if not valid, or holding an empty QString or QByteArray, QChar(0) or a null pointer.
    bool isNull() const;

    // Stores a copy of value; T is a built-in type or registered with Q_DECLARE_METATYPE.
    template <typename T>
    void setValue(const T &value);
    // A QVariant holding a copy of value (as setValue()); a QVariant is returned as it is.
    template <typename T>
    static QVariant fromValue(const T &value)
    {
        QVariant v;
        v.setValue(value);
        return v;
    }

    // Conversions as in Qt (e.g. from a QString through QString::toDouble(), from a double to
    // int with rounding). If ok is given it is set to whether the conversion succeeded.
    double toDouble(bool *ok = nullptr) const;
    float toFloat(bool *ok = nullptr) const;
    int toInt(bool *ok = nullptr) const;
    unsigned int toUInt(bool *ok = nullptr) const;
    long long toLongLong(bool *ok = nullptr) const;
    unsigned long long toULongLong(bool *ok = nullptr) const;
    // As in Qt: a number is true when not 0; a QString / QByteArray is false when empty, "0" or
    // "false" (in any case), true otherwise. False for types that do not convert.
    bool toBool() const;
    // As in Qt: numbers in the C locale (a double as the shortest text that reads back as the
    // same value), a bool as "true"/"false", a QStringList with one element as that element,
    // a QUrl in full. Empty for types that do not convert.
    QString toString() const;

    // Whether value<T>() would convert this value, as Qt's canConvert<T>(): built-in types by
    // Qt's conversion rules, a registered type only to itself.
    template <typename T>
    bool canConvert() const;
    // The list for a QVariantList; a QStringList becomes a list of QString variants. Otherwise
    // empty.
    QList<QVariant> toList() const;
    // The URL for a QUrl or a QString; otherwise an empty QUrl.
    QUrl toUrl() const;
    // The size for a QSize; otherwise an invalid QSize (-1 x -1), as in Qt.
    QSize toSize() const;
    // The value for a QDate / QTime / QDateTime (or converted as above); otherwise invalid.
    QDate toDate() const;
    QTime toTime() const;
    QDateTime toDateTime() const;

    // Not Qt's QVariant::Type: the IlwisObjects type code (as TypeHelper::variant2type gives it),
    // itUNKNOWN (0) when there is none.
    IlwisTypes type() const;
    // As in Qt ("int", "QString", "qlonglong", "Ilwis::IRasterCoverage", ...); empty if not
    // valid.
    std::string typeName() const;

    // The value as T: the stored value if it is a T, otherwise converted as in Qt, or T() if
    // that is not possible. T is a built-in type, QVariant, or registered with
    // Q_DECLARE_METATYPE.
    template <typename T>
    T value() const;

    // As in Qt: numbers compare by value whatever their types (doubles fuzzily); otherwise one
    // side is converted to the other's type if possible, else the variants differ. Two invalid
    // variants are equal. Friends rather than members so that either side converts.
    friend bool operator==(const QVariant &a, const QVariant &b) { return a.equals(b); }
    friend bool operator!=(const QVariant &a, const QVariant &b) { return !a.equals(b); }
    // Qt 5's ordering (QVariant::compare), so a QVariant can be a std::set / std::map key:
    // numbers by value (doubles fuzzily), equal variants (as ==) are equivalent, otherwise one
    // side is converted to the other's type if possible and QDate / QTime / QDateTime /
    // QStringList compare as such; everything else compares by toString(), case-insensitively,
    // and variants with the same text but different types are ordered by type.
    friend bool operator<(const QVariant &a, const QVariant &b) { return a.compare(b) < 0; }
    friend bool operator<=(const QVariant &a, const QVariant &b) { return a.compare(b) <= 0; }
    friend bool operator>(const QVariant &a, const QVariant &b) { return a.compare(b) > 0; }
    friend bool operator>=(const QVariant &a, const QVariant &b) { return a.compare(b) >= 0; }

    friend KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QVariant &v);
    friend KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QVariant &v);

private:
    union Scalar {
        bool b;
        int i;
        unsigned int u;
        long long ll;
        unsigned long long ull;
        double d;
        float f;
        long l;
        unsigned long ul;
        short s;
        unsigned short us;
        char c;
        signed char sc;
        unsigned char uc;
        char16_t ch;
    };

    template <typename T>
    T builtinValue() const;
    bool sameType(const QVariant &other) const;
    bool equals(const QVariant &other) const;
    bool equalsSameType(const QVariant &other) const;
    int numericCompare(const QVariant &other) const;
    int typeOrder(const QVariant &other) const;
    int compare(const QVariant &other) const;
    bool canConvert(int targetType) const;
    bool convert(int targetType, QVariant &result, bool *ok) const;
    bool isEnum() const;
    long long number() const;
    unsigned long long unsignedNumber() const;
    long long toNumber(bool *ok) const;
    unsigned long long toUnsignedNumber(bool *ok) const;
    double toRealNumber(bool *ok) const;
    static QVariant defaultValue(int type);

    int m_type = qtwrapper::InvalidType;
    Scalar m_scalar = {};
    std::shared_ptr<const qtwrapper::VariantData> m_data;
};

template <typename T>
void QVariant::setValue(const T &value)
{
    if constexpr (std::is_same_v<T, QVariant>) {
        *this = value;
    } else {
        constexpr int id = qtwrapper::BuiltinType<T>::id;
        if constexpr (id == qtwrapper::InvalidType)
            static_assert(QMetaTypeId<T>::Defined, "Type is not registered, please use the Q_DECLARE_METATYPE macro");
        QVariant v;
        v.m_type = id == qtwrapper::InvalidType ? int(qtwrapper::UserType) : id;
        if constexpr (std::is_arithmetic_v<T>)
            std::memcpy(&v.m_scalar, &value, sizeof(T));
        else if constexpr (std::is_same_v<T, QChar>)
            v.m_scalar.ch = static_cast<char16_t>(value.unicode());
        else
            v.m_data = std::make_shared<const qtwrapper::VariantValue<T>>(value);
        *this = std::move(v);
    }
}

template <typename T>
bool QVariant::canConvert() const
{
    constexpr int id = qtwrapper::BuiltinType<T>::id;
    if constexpr (id != qtwrapper::InvalidType) {
        return canConvert(id);
    } else {
        static_assert(QMetaTypeId<T>::Defined, "Type is not registered, please use the Q_DECLARE_METATYPE macro");
        return m_type == qtwrapper::UserType && std::strcmp(m_data->typeName(), QMetaTypeId<T>::typeName()) == 0;
    }
}

template <typename T>
T QVariant::builtinValue() const
{
    if constexpr (std::is_arithmetic_v<T>) {
        T t;
        std::memcpy(&t, &m_scalar, sizeof(T));
        return t;
    } else if constexpr (std::is_same_v<T, QChar>) {
        return QChar(m_scalar.ch);
    } else {
        return static_cast<const qtwrapper::VariantValue<T> &>(*m_data).value;
    }
}

template <typename T>
T QVariant::value() const
{
    if constexpr (std::is_same_v<T, QVariant>) {
        return *this;
    } else {
        constexpr int id = qtwrapper::BuiltinType<T>::id;
        if constexpr (id != qtwrapper::InvalidType) {
            if (m_type == id)
                return builtinValue<T>();
            QVariant converted;
            if (convert(id, converted, nullptr))
                return converted.builtinValue<T>();
            return T();
        } else {
            static_assert(QMetaTypeId<T>::Defined, "Type is not registered, please use the Q_DECLARE_METATYPE macro");
            if (m_type == qtwrapper::UserType && std::strcmp(m_data->typeName(), QMetaTypeId<T>::typeName()) == 0)
                return static_cast<const qtwrapper::VariantValue<T> &>(*m_data).value;
            return T();
        }
    }
}

// Qt 5's QVariant stream format (QVariant::save / load, for stream versions from Qt_5_0): the
// type id as quint32, a qint8 null flag, then the value in its type's own format. All built-in
// types are supported (a QVariantList / QVariantMap element by element, a map in reverse key
// order as Qt writes it). A registered (Q_DECLARE_METATYPE) type cannot be written or read, as in
// Qt without registered stream operators: writing prints a warning and leaves out the value,
// reading sets the stream status to ReadCorruptData.
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QVariant &v);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QVariant &v);

// Qt 5's (deprecated) QVariant::fromValue(t), as a free function.
template <typename T>
inline QVariant qVariantFromValue(const T &t)
{
    return QVariant::fromValue(t);
}
