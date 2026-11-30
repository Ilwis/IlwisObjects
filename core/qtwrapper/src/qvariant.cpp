#include "qvariant.h"
#include "ilwistypes_p.h"
#include "qdatastream_p.h"
#include "qdatetime_p.h"
#include "qstring_p.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <iostream>
#include <string_view>

using namespace qtwrapper;

namespace {

// The registered IlwisObjects types known to TypeHelper::variant2type, copied as they are there,
// with the "IIlwis::" typos fixed (Ilwis::IFeatureCoverage, Ilwis::IColorDomain). As there,
// CombinationMatrix gives itMODEL.
struct NamedType
{
    const char *name;
    IlwisTypes type;
};

constexpr NamedType ilwisTypeNames[] = {
    {"Ilwis::RasterCoverage", itRASTER}, {"Ilwis::IRasterCoverage", itRASTER},
    {"Ilwis::FeatureCoverage", itFEATURE}, {"Ilwis::IFeatureCoverage", itFEATURE},
    {"Ilwis::Table", itTABLE}, {"Ilwis::ITable", itTABLE},
    {"Ilwis::IlwisObject", itILWISOBJECT}, {"Ilwis::IIlwisObject", itILWISOBJECT},
    {"Ilwis::Coverage", itCOVERAGE}, {"Ilwis::ICoverage", itCOVERAGE},
    {"Ilwis::NumericDomain", itNUMERICDOMAIN}, {"Ilwis::INumericDomain", itNUMERICDOMAIN},
    {"Ilwis::TextDomain", itTEXTDOMAIN}, {"Ilwis::ITextDomain", itTEXTDOMAIN},
    {"Ilwis::ColorDomain", itCOLORDOMAIN}, {"Ilwis::IColorDomain", itCOLORDOMAIN},
    {"Ilwis::Domain", itDOMAIN}, {"Ilwis::IDomain", itDOMAIN},
    {"Ilwis::CoordinateSystem", itCOORDSYSTEM}, {"Ilwis::ICoordinateSystem", itCOORDSYSTEM},
    {"Ilwis::ConventionalCoordinateSystem", itCONVENTIONALCOORDSYSTEM},
    {"Ilwis::IConventionalCoordinateSystem", itCONVENTIONALCOORDSYSTEM},
    {"Ilwis::BoundsOnlyCoordinateSystem", itBOUNDSONLYCSY}, {"Ilwis::IBoundsOnlyCoordinateSystem", itBOUNDSONLYCSY},
    {"Ilwis::GeoReference", itGEOREF}, {"Ilwis::IGeoReference", itGEOREF},
    {"Ilwis::FlatTable", itFLATTABLE}, {"Ilwis::IFlatTable", itFLATTABLE},
    {"Ilwis::AttributeTable", itATTRIBUTETABLE}, {"Ilwis::IAttributeTable", itATTRIBUTETABLE},
    {"Ilwis::Projection", itPROJECTION}, {"Ilwis::IProjection", itPROJECTION},
    {"Ilwis::Ellipsoid", itELLIPSOID}, {"Ilwis::IEllipsoid", itELLIPSOID},
    {"Ilwis::Catalog", itCATALOG}, {"Ilwis::ICatalog", itCATALOG},
    {"Ilwis::SingleOperation", itSINGLEOPERATION}, {"Ilwis::ISingleOperation", itSINGLEOPERATION},
    {"Ilwis::Workflow", itWORKFLOW}, {"Ilwis::IWorkflow", itWORKFLOW},
    {"Ilwis::Script", itSCRIPT}, {"Ilwis::IScript", itSCRIPT},
    {"Ilwis::Model", itMODEL}, {"Ilwis::IModel", itMODEL},
    {"Ilwis::CombinationMatrix", itMODEL}, {"Ilwis::ICombinationMatrix", itMODEL},
    {"Ilwis::Representation", itREPRESENTATION}, {"Ilwis::IRepresentation", itREPRESENTATION},
};

bool isIdentifierChar(char c)
{
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_';
}

// Qt normalizes registered type names; this covers the white space part of that: spaces are
// kept only between two identifier characters ("unsigned int", but "Foo*").
std::string normalizedTypeName(const char *name)
{
    std::string result;
    for (const char *p = name; *p; ++p) {
        if (*p != ' ' && *p != '\t' && *p != '\n') {
            result += *p;
            continue;
        }
        while (p[1] == ' ' || p[1] == '\t' || p[1] == '\n')
            ++p;
        if (!result.empty() && isIdentifierChar(result.back()) && isIdentifierChar(p[1]))
            result += ' ';
    }
    return result;
}

long long qRound64(double d)
{
    return d >= 0.0 ? static_cast<long long>(d + 0.5)
                    : static_cast<long long>(d - double(static_cast<long long>(d - 1)) + 0.5) + static_cast<long long>(d - 1);
}

long long qRound64(float d)
{
    return d >= 0.0f ? static_cast<long long>(d + 0.5f)
                     : static_cast<long long>(d - float(static_cast<long long>(d - 1)) + 0.5f) + static_cast<long long>(d - 1);
}

bool qFuzzyCompare(double p1, double p2)
{
    return std::fabs(p1 - p2) * 1000000000000. <= std::min(std::fabs(p1), std::fabs(p2));
}

const QString &stringOf(const VariantData &data)
{
    return static_cast<const VariantValue<QString> &>(data).value;
}

const std::vector<std::byte> &bytesOf(const VariantData &data)
{
    return static_cast<const VariantValue<std::vector<std::byte>> &>(data).value;
}

const QStringList &stringListOf(const VariantData &data)
{
    return static_cast<const VariantValue<QStringList> &>(data).value;
}

std::vector<std::byte> toBytes(const std::string &s)
{
    std::vector<std::byte> bytes(s.size());
    if (!s.empty())
        std::memcpy(bytes.data(), s.data(), s.size());
    return bytes;
}

// The bytes up to the first zero byte as Latin-1 text, as Qt's QByteArray number parsing reads
// them (only ASCII matters for numbers).
QString latin1Text(const std::vector<std::byte> &bytes)
{
    std::size_t size = 0;
    while (size < bytes.size() && bytes[size] != std::byte{0})
        ++size;
    return QString::fromLatin1(reinterpret_cast<const char *>(bytes.data()), static_cast<int>(size));
}

// qt_convertToBool: false for "", "0" and "false" (in any case), true otherwise.
bool textToBool(const QString &text)
{
    QString lower;
    for (QChar c : text)
        lower += c.toLower();
    return !(lower.size() == 0 || lower == QString("0") || lower == QString("false"));
}

QString shortest(double d)
{
    return QString(doubleToShortestString(d));
}

// Qt's qCanConvertMatrix, rows for the built-in target types handled here: the source types
// that convert to the target.
quint32 canConvertMatrix(int target)
{
    constexpr quint32 bit = 1;
    switch (target) {
    case BoolType:
        return bit << DoubleType | bit << IntType | bit << UIntType | bit << LongLongType | bit << ULongLongType |
               bit << QByteArrayType | bit << QStringType | bit << QCharType;
    case IntType:
        return bit << UIntType | bit << QStringType | bit << DoubleType | bit << BoolType | bit << LongLongType |
               bit << ULongLongType | bit << QCharType | bit << QByteArrayType | bit << IntType;
    case UIntType:
        return bit << IntType | bit << QStringType | bit << DoubleType | bit << BoolType | bit << LongLongType |
               bit << ULongLongType | bit << QCharType | bit << QByteArrayType;
    case LongLongType:
        return bit << IntType | bit << QStringType | bit << DoubleType | bit << BoolType | bit << UIntType |
               bit << ULongLongType | bit << QCharType | bit << QByteArrayType;
    case ULongLongType:
        return bit << IntType | bit << QStringType | bit << DoubleType | bit << BoolType | bit << UIntType |
               bit << LongLongType | bit << QCharType | bit << QByteArrayType;
    case DoubleType:
        return bit << IntType | bit << QStringType | bit << ULongLongType | bit << BoolType | bit << UIntType |
               bit << LongLongType | bit << QByteArrayType;
    case QCharType:
        return bit << IntType | bit << UIntType | bit << LongLongType | bit << ULongLongType;
    case QVariantListType:
        return bit << QStringListType;
    case QStringType: // (Qt also has QUuid here)
        return bit << QStringListType | bit << QByteArrayType | bit << IntType | bit << UIntType | bit << BoolType |
               bit << DoubleType | bit << LongLongType | bit << ULongLongType | bit << QCharType | bit << QUrlType |
               bit << QDateType | bit << QTimeType | bit << QDateTimeType;
    case QStringListType:
        return bit << QVariantListType | bit << QStringType;
    case QByteArrayType:
        return bit << QStringType | bit << IntType | bit << UIntType | bit << BoolType | bit << DoubleType |
               bit << LongLongType | bit << ULongLongType;
    case QUrlType:
        return bit << QStringType;
    // (Qt also converts from QString to these, by parsing ISO text.)
    case QDateType:
    case QTimeType:
        return bit << QDateTimeType;
    case QDateTimeType:
        return bit << QDateType;
    default:
        return 0;
    }
}

bool isNumericType(int type)
{
    switch (type) {
    case BoolType:
    case DoubleType:
    case FloatType:
    case CharType:
    case SCharType:
    case UCharType:
    case ShortType:
    case UShortType:
    case IntType:
    case UIntType:
    case LongType:
    case ULongType:
    case LongLongType:
    case ULongLongType:
        return true;
    default:
        return false;
    }
}

bool isFloatingPoint(int type)
{
    return type == DoubleType || type == FloatType;
}

// Qt's numericTypePromotion (C++ promotion rules, but always double for floating point).
int numericTypePromotion(int t1, int t2)
{
    if (isFloatingPoint(t1) || isFloatingPoint(t2))
        return DoubleType;

    // int can hold the values of all lower-ranked types
    auto normalizeLowerRanks = [](int t) {
        return t == BoolType || t == CharType || t == SCharType || t == UCharType || t == ShortType ||
                       t == UShortType
                   ? int(IntType)
                   : t;
    };
    // long and ulong are either the same as int or as long long
    auto normalizeLong = [](int t) {
        if (t == LongType)
            return sizeof(long) == sizeof(int) ? int(IntType) : int(LongLongType);
        if (t == ULongType)
            return sizeof(unsigned long) == sizeof(unsigned int) ? int(UIntType) : int(ULongLongType);
        return t;
    };
    t1 = normalizeLong(normalizeLowerRanks(t1));
    t2 = normalizeLong(normalizeLowerRanks(t2));

    if (t1 == ULongLongType || t2 == ULongLongType)
        return ULongLongType;
    if (t1 == LongLongType || t2 == LongLongType)
        return LongLongType;
    if (t1 == UIntType || t2 == UIntType)
        return UIntType;
    return IntType;
}

} // namespace

QVariant QVariant::defaultValue(int type)
{
    QVariant v;
    v.m_type = type;
    switch (type) {
    case QStringType:
        v.m_data = std::make_shared<const VariantValue<QString>>(QString());
        break;
    case QByteArrayType:
        v.m_data = std::make_shared<const VariantValue<std::vector<std::byte>>>(std::vector<std::byte>());
        break;
    case QVariantListType:
        v.m_data = std::make_shared<const VariantValue<QVariantList>>(QVariantList());
        break;
    case QVariantMapType:
        v.m_data = std::make_shared<const VariantValue<QVariantMap>>(QVariantMap());
        break;
    case QStringListType:
        v.m_data = std::make_shared<const VariantValue<QStringList>>(QStringList());
        break;
    case QUrlType:
        v.m_data = std::make_shared<const VariantValue<QUrl>>(QUrl());
        break;
    case QDateType:
        v.m_data = std::make_shared<const VariantValue<QDate>>(QDate());
        break;
    case QTimeType:
        v.m_data = std::make_shared<const VariantValue<QTime>>(QTime());
        break;
    case QDateTimeType:
        v.m_data = std::make_shared<const VariantValue<QDateTime>>(QDateTime());
        break;
    case QColorType:
        v.m_data = std::make_shared<const VariantValue<QColor>>(QColor());
        break;
    case QSizeType:
        v.m_data = std::make_shared<const VariantValue<QSize>>(QSize());
        break;
    default: // the scalar types; m_scalar is all zero
        break;
    }
    return v;
}

bool QVariant::isNull() const
{
    switch (m_type) {
    case InvalidType:
        return true;
    case QStringType:
        return stringOf(*m_data).size() == 0;
    case QByteArrayType:
        return bytesOf(*m_data).empty();
    case QCharType:
        return m_scalar.ch == 0;
    case QDateType:
        return builtinValue<QDate>().isNull();
    case QTimeType:
        return builtinValue<QTime>().isNull();
    case QDateTimeType:
        return builtinValue<QDateTime>().isNull();
    case UserType:
        return m_data->isNullPointer();
    default:
        return false;
    }
}

bool QVariant::isEnum() const
{
    long long value;
    return m_type == UserType && m_data->enumValue(value);
}

// qMetaTypeNumber: the signed types (including floating point, rounded) as a long long.
long long QVariant::number() const
{
    switch (m_type) {
    case IntType:
        return m_scalar.i;
    case LongLongType:
        return m_scalar.ll;
    case CharType:
        return m_scalar.c;
    case SCharType:
        return m_scalar.sc;
    case ShortType:
        return m_scalar.s;
    case LongType:
        return m_scalar.l;
    case FloatType:
        return qRound64(m_scalar.f);
    case DoubleType:
        return qRound64(m_scalar.d);
    default:
        return 0;
    }
}

// qMetaTypeUNumber: the unsigned types as an unsigned long long.
unsigned long long QVariant::unsignedNumber() const
{
    switch (m_type) {
    case UIntType:
        return m_scalar.u;
    case ULongLongType:
        return m_scalar.ull;
    case UCharType:
        return m_scalar.uc;
    case UShortType:
        return m_scalar.us;
    case ULongType:
        return m_scalar.ul;
    default:
        return 0;
    }
}

// qConvertToNumber
long long QVariant::toNumber(bool *ok) const
{
    *ok = true;
    switch (m_type) {
    case QStringType:
        return stringOf(*m_data).toLongLong(ok);
    case QCharType:
        return m_scalar.ch;
    case QByteArrayType:
        return latin1Text(bytesOf(*m_data)).toLongLong(ok);
    case BoolType:
        return m_scalar.b;
    case DoubleType:
    case IntType:
    case CharType:
    case SCharType:
    case ShortType:
    case LongType:
    case FloatType:
    case LongLongType:
        return number();
    case ULongLongType:
    case UIntType:
    case UCharType:
    case UShortType:
    case ULongType:
        return static_cast<long long>(unsignedNumber());
    case UserType: {
        long long value;
        if (m_data->enumValue(value))
            return value;
        break;
    }
    default:
        break;
    }
    *ok = false;
    return 0;
}

// qConvertToUnsignedNumber
unsigned long long QVariant::toUnsignedNumber(bool *ok) const
{
    *ok = true;
    switch (m_type) {
    case QStringType:
        return stringOf(*m_data).toULongLong(ok);
    case QCharType:
        return m_scalar.ch;
    case QByteArrayType:
        return latin1Text(bytesOf(*m_data)).toULongLong(ok);
    case BoolType:
        return m_scalar.b;
    case DoubleType:
    case IntType:
    case CharType:
    case SCharType:
    case ShortType:
    case LongType:
    case FloatType:
    case LongLongType:
        return static_cast<unsigned long long>(number());
    case ULongLongType:
    case UIntType:
    case UCharType:
    case UShortType:
    case ULongType:
        return unsignedNumber();
    case UserType: {
        long long value;
        if (m_data->enumValue(value))
            return static_cast<unsigned long long>(value);
        break;
    }
    default:
        break;
    }
    *ok = false;
    return 0;
}

// qConvertToRealNumber
double QVariant::toRealNumber(bool *ok) const
{
    *ok = true;
    switch (m_type) {
    case DoubleType:
        return m_scalar.d;
    case FloatType:
        return double(m_scalar.f);
    case ULongLongType:
    case UIntType:
    case UCharType:
    case UShortType:
    case ULongType:
        return double(unsignedNumber());
    default:
        return double(toNumber(ok));
    }
}

// QVariant::canConvert(int), including its historical oddities.
bool QVariant::canConvert(int targetType) const
{
    if (m_type == targetType)
        return true;

    if (targetType == QVariantListType && (m_type == QVariantListType || m_type == QStringListType))
        return true;

    int currentType = m_type;
    if (currentType == SCharType || currentType == CharType)
        currentType = UIntType;
    if (targetType == SCharType || currentType == CharType)
        targetType = UIntType;
    if (currentType == ShortType || currentType == UShortType)
        currentType = IntType;
    if (targetType == ShortType || currentType == UShortType)
        targetType = IntType;
    if (currentType == FloatType)
        currentType = DoubleType;
    if (targetType == FloatType)
        targetType = DoubleType;

    if (currentType == targetType)
        return true;

    // No conversions to registered types (Qt only has them with registered converters or for
    // QObject pointers).
    if (targetType >= UserType)
        return false;

    // QtGui's QColor conversions: from and to QString and QByteArray.
    if (targetType == QColorType)
        return currentType == QStringType || currentType == QByteArrayType;
    if (currentType == QColorType)
        return targetType == QStringType || targetType == QByteArrayType;

    constexpr int QUuidType = 30;
    if (currentType > QUuidType || targetType > QUuidType) {
        switch (targetType) {
        case IntType:
        case UIntType:
        case LongLongType:
        case ULongLongType:
            return currentType == ULongType || currentType == LongType || currentType == UShortType ||
                   currentType == UCharType || currentType == CharType || currentType == SCharType ||
                   currentType == ShortType || isEnum();
        case LongType:
        case CharType:
        case SCharType:
        case UCharType:
        case ULongType:
        case ShortType:
        case UShortType:
            return currentType == IntType || (currentType < 32 && (canConvertMatrix(IntType) & (1U << currentType))) ||
                   isEnum();
        default: // includes QString and QByteArray, which Qt allows only for QMetaEnum enumerations
            return false;
        }
    }

    if (targetType == QStringType && currentType == QStringListType)
        return stringListOf(*m_data).size() == 1;
    return currentType < 32 && (canConvertMatrix(targetType) & (1U << currentType));
}

// Qt's internal convert() for the built-in target types: result becomes a targetType value.
// Returns false if there is no conversion, or (for the integer types) if it failed. ok, if
// given, is only set by conversions that parse text or need a number.
bool QVariant::convert(int targetType, QVariant &result, bool *ok) const
{
    bool dummy;
    if (!ok)
        ok = &dummy;
    result = defaultValue(targetType);
    Scalar &r = result.m_scalar;

    auto setData = [&result](auto value) {
        result.m_data = std::make_shared<const VariantValue<decltype(value)>>(std::move(value));
    };

    switch (targetType) {
    // Qt: the conversion only succeeds for a valid result.
    case QDateType:
        if (m_type != QDateTimeType)
            return false;
        setData(builtinValue<QDateTime>().date());
        return result.builtinValue<QDate>().isValid();
    case QTimeType:
        if (m_type != QDateTimeType)
            return false;
        setData(builtinValue<QDateTime>().time());
        return result.builtinValue<QTime>().isValid();
    case QDateTimeType:
        if (m_type != QDateType)
            return false;
        setData(QDateTime(builtinValue<QDate>())); // QDate::startOfDay
        return result.builtinValue<QDateTime>().isValid();
    case QUrlType:
        if (m_type != QStringType)
            return false;
        setData(QUrl(stringOf(*m_data)));
        break;
    case QStringType: {
        QString str;
        switch (m_type) {
        case QCharType:
            str = QChar(m_scalar.ch);
            break;
        case CharType:
        case SCharType:
        case UCharType:
            str = QChar(m_scalar.uc);
            break;
        case ShortType:
        case LongType:
        case IntType:
        case LongLongType:
            str = QString(std::to_string(number()));
            break;
        case UIntType:
        case ULongLongType:
        case UShortType:
        case ULongType:
            str = QString(std::to_string(unsignedNumber()));
            break;
        case FloatType:
            str = shortest(double(m_scalar.f));
            break;
        case DoubleType:
            str = shortest(m_scalar.d);
            break;
        case BoolType:
            str = m_scalar.b ? "true" : "false";
            break;
        case QByteArrayType:
            str = QString(bytesOf(*m_data));
            break;
        case QStringListType:
            if (stringListOf(*m_data).size() == 1)
                str = stringListOf(*m_data).at(0);
            break;
        case QUrlType:
            str = static_cast<const VariantValue<QUrl> &>(*m_data).value.toString();
            break;
        case QDateType:
            str = isoDateString(builtinValue<QDate>());
            break;
        case QTimeType:
            str = isoTimeString(builtinValue<QTime>());
            break;
        case QDateTimeType:
            str = isoDateTimeString(builtinValue<QDateTime>());
            break;
        case QColorType: {
            const QColor &c = builtinValue<QColor>();
            str = c.name(c.alpha() != 255 ? QColor::HexArgb : QColor::HexRgb);
            break;
        }
        default:
            return false;
        }
        setData(str);
        break;
    }
    case QCharType:
        switch (m_type) {
        case IntType:
        case LongLongType:
        case CharType:
        case SCharType:
        case ShortType:
        case LongType:
        case FloatType:
            r.ch = static_cast<char16_t>(number());
            break;
        case UIntType:
        case ULongLongType:
        case UCharType:
        case UShortType:
        case ULongType:
            r.ch = static_cast<char16_t>(unsignedNumber());
            break;
        default:
            return false;
        }
        break;
    case QStringListType:
        if (m_type == QVariantListType) {
            QStringList list;
            for (const QVariant &v : static_cast<const VariantValue<QVariantList> &>(*m_data).value)
                list.append(v.value<QString>());
            setData(list);
        } else if (m_type == QStringType) {
            setData(QStringList{stringOf(*m_data)});
        } else {
            return false;
        }
        break;
    case QByteArrayType:
        switch (m_type) {
        case QStringType:
            setData(toBytes(stringOf(*m_data).toStdString()));
            break;
        case DoubleType:
            setData(toBytes(doubleToShortestString(m_scalar.d)));
            break;
        case FloatType:
            setData(toBytes(doubleToShortestString(double(m_scalar.f))));
            break;
        case CharType:
        case SCharType:
        case UCharType:
            setData(std::vector<std::byte>(1, std::byte{m_scalar.uc}));
            break;
        case IntType:
        case LongLongType:
        case ShortType:
        case LongType:
            setData(toBytes(std::to_string(number())));
            break;
        case UIntType:
        case ULongLongType:
        case UShortType:
        case ULongType:
            setData(toBytes(std::to_string(unsignedNumber())));
            break;
        case BoolType:
            setData(toBytes(m_scalar.b ? "true" : "false"));
            break;
        case QColorType: {
            // QtGui's conversion: the name, with alpha only when it is not opaque.
            const QColor &c = builtinValue<QColor>();
            setData(toBytes(c.name(c.alpha() != 255 ? QColor::HexArgb : QColor::HexRgb).toStdString()));
            break;
        }
        default:
            return false;
        }
        break;
    case QColorType: {
        QColor color;
        if (m_type == QStringType) {
            color.setNamedColor(stringOf(*m_data));
            setData(color);
            return color.isValid();
        }
        if (m_type == QByteArrayType) {
            const std::vector<std::byte> &b = bytesOf(*m_data);
            color.setNamedColor(QString::fromLatin1(reinterpret_cast<const char *>(b.data()), int(b.size())));
            setData(color);
            return true; // Qt does not check the result here
        }
        return false;
    }
    case ShortType:
        r.s = static_cast<short>(toNumber(ok));
        return *ok;
    case LongType:
        r.l = static_cast<long>(toNumber(ok));
        return *ok;
    case UShortType:
        r.us = static_cast<unsigned short>(toUnsignedNumber(ok));
        return *ok;
    case ULongType:
        r.ul = static_cast<unsigned long>(toUnsignedNumber(ok));
        return *ok;
    case IntType:
        r.i = static_cast<int>(toNumber(ok));
        return *ok;
    case UIntType:
        r.u = static_cast<unsigned int>(toUnsignedNumber(ok));
        return *ok;
    case LongLongType:
        r.ll = toNumber(ok);
        return *ok;
    case ULongLongType:
        r.ull = toUnsignedNumber(ok);
        return *ok;
    case SCharType:
        r.sc = static_cast<signed char>(toNumber(ok));
        return *ok;
    case UCharType:
        r.uc = static_cast<unsigned char>(toUnsignedNumber(ok));
        return *ok;
    case CharType:
        r.c = static_cast<char>(static_cast<qint8>(toNumber(ok)));
        return *ok;
    case BoolType:
        switch (m_type) {
        case QByteArrayType:
            r.b = textToBool(latin1Text(bytesOf(*m_data)));
            break;
        case QStringType:
            r.b = textToBool(stringOf(*m_data));
            break;
        case QCharType:
            r.b = m_scalar.ch != 0;
            break;
        case DoubleType:
        case IntType:
        case LongLongType:
        case CharType:
        case SCharType:
        case ShortType:
        case LongType:
        case FloatType:
            r.b = number() != 0;
            break;
        case UIntType:
        case ULongLongType:
        case UCharType:
        case UShortType:
        case ULongType:
            r.b = unsignedNumber() != 0;
            break;
        default:
            return false;
        }
        break;
    case DoubleType:
        switch (m_type) {
        case QStringType:
            r.d = stringOf(*m_data).toDouble(ok);
            break;
        case QByteArrayType:
            r.d = latin1Text(bytesOf(*m_data)).toDouble(ok);
            break;
        case BoolType:
            r.d = double(m_scalar.b);
            break;
        case FloatType:
            r.d = double(m_scalar.f);
            break;
        case LongLongType:
        case IntType:
        case CharType:
        case SCharType:
        case ShortType:
        case LongType:
            r.d = double(number());
            break;
        case UIntType:
        case ULongLongType:
        case UCharType:
        case UShortType:
        case ULongType:
            r.d = double(unsignedNumber());
            break;
        default:
            return false;
        }
        break;
    case FloatType:
        switch (m_type) {
        case QStringType:
            r.f = stringOf(*m_data).toFloat(ok);
            break;
        case QByteArrayType:
            r.f = latin1Text(bytesOf(*m_data)).toFloat(ok);
            break;
        case BoolType:
            r.f = float(m_scalar.b);
            break;
        case DoubleType:
            r.f = float(m_scalar.d);
            break;
        case LongLongType:
        case IntType:
        case CharType:
        case SCharType:
        case ShortType:
        case LongType:
            r.f = float(number());
            break;
        case UIntType:
        case ULongLongType:
        case UCharType:
        case UShortType:
        case ULongType:
            r.f = float(unsignedNumber());
            break;
        default:
            return false;
        }
        break;
    case QVariantListType:
        if (m_type != QStringListType)
            return false;
        {
            QVariantList list;
            for (const QString &s : stringListOf(*m_data))
                list.append(QVariant(s));
            setData(list);
        }
        break;
    default:
        return false;
    }
    return true;
}

double QVariant::toDouble(bool *ok) const
{
    if (ok)
        *ok = true;
    if (m_type == DoubleType)
        return m_scalar.d;
    QVariant converted;
    if (!convert(DoubleType, converted, ok) && ok)
        *ok = false;
    return converted.m_scalar.d;
}

float QVariant::toFloat(bool *ok) const
{
    if (ok)
        *ok = true;
    if (m_type == FloatType)
        return m_scalar.f;
    QVariant converted;
    if (!convert(FloatType, converted, ok) && ok)
        *ok = false;
    return converted.m_scalar.f;
}

int QVariant::toInt(bool *ok) const
{
    if (ok)
        *ok = true;
    if (m_type == IntType)
        return m_scalar.i;
    QVariant converted;
    if (!convert(IntType, converted, ok) && ok)
        *ok = false;
    return converted.m_scalar.i;
}

unsigned int QVariant::toUInt(bool *ok) const
{
    if (ok)
        *ok = true;
    if (m_type == UIntType)
        return m_scalar.u;
    QVariant converted;
    if (!convert(UIntType, converted, ok) && ok)
        *ok = false;
    return converted.m_scalar.u;
}

long long QVariant::toLongLong(bool *ok) const
{
    if (ok)
        *ok = true;
    if (m_type == LongLongType)
        return m_scalar.ll;
    QVariant converted;
    if (!convert(LongLongType, converted, ok) && ok)
        *ok = false;
    return converted.m_scalar.ll;
}

unsigned long long QVariant::toULongLong(bool *ok) const
{
    if (ok)
        *ok = true;
    if (m_type == ULongLongType)
        return m_scalar.ull;
    QVariant converted;
    if (!convert(ULongLongType, converted, ok) && ok)
        *ok = false;
    return converted.m_scalar.ull;
}

bool QVariant::toBool() const
{
    return value<bool>();
}

QString QVariant::toString() const
{
    return value<QString>();
}

QList<QVariant> QVariant::toList() const
{
    return value<QVariantList>();
}

QUrl QVariant::toUrl() const
{
    return value<QUrl>();
}

QSize QVariant::toSize() const
{
    return value<QSize>();
}

QDate QVariant::toDate() const
{
    return value<QDate>();
}

QTime QVariant::toTime() const
{
    return value<QTime>();
}

QDateTime QVariant::toDateTime() const
{
    return value<QDateTime>();
}

IlwisTypes QVariant::type() const
{
    switch (m_type) {
    // As TypeHelper::variant2type
    case BoolType:
        return itUINT8;
    case DoubleType:
        return itDOUBLE;
    case IntType:
        return itINT32;
    case LongLongType:
    case ULongLongType:
        return itINT64;
    case UIntType:
        return itUINT32;
    case QStringType:
        return itSTRING;
    case QTimeType:
        return itTIME;
    case QDateType:
        return itDATE;
    case QDateTimeType:
        return itDATETIME;
    case QVariantListType:
        return itCOLLECTION;
    // Types variant2type does not know (it gives itUNKNOWN for them)
    case FloatType:
        return itFLOAT;
    case LongType:
        return sizeof(long) == 4 ? itINT32 : itINT64;
    case ULongType:
        return sizeof(unsigned long) == 4 ? itUINT32 : itUINT64;
    case ShortType:
        return itINT16;
    case UShortType:
        return itUINT16;
    case CharType:
    case SCharType:
        return itINT8;
    case UCharType:
        return itUINT8;
    case QByteArrayType:
        return itBINARY;
    case QStringListType:
        return itCOLLECTION;
    case QUrlType:
        return itURL;
    case UserType: {
        const std::string name = normalizedTypeName(m_data->typeName());
        for (const NamedType &t : ilwisTypeNames) {
            if (name == t.name)
                return t.type;
        }
        if (name.compare(0, 17, "Ilwis::ItemDomain") == 0) // contains template construct
            return itITEMDOMAIN;
        return itUNKNOWN;
    }
    default: // invalid, QChar
        return itUNKNOWN;
    }
}

std::string QVariant::typeName() const
{
    switch (m_type) {
    case BoolType: return "bool";
    case IntType: return "int";
    case UIntType: return "uint";
    case LongLongType: return "qlonglong";
    case ULongLongType: return "qulonglong";
    case DoubleType: return "double";
    case QCharType: return "QChar";
    case QVariantListType: return "QVariantList";
    case QVariantMapType: return "QVariantMap";
    case QDateType: return "QDate";
    case QTimeType: return "QTime";
    case QDateTimeType: return "QDateTime";
    case QColorType: return "QColor";
    case QStringType: return "QString";
    case QStringListType: return "QStringList";
    case QByteArrayType: return "QByteArray";
    case QUrlType: return "QUrl";
    case QSizeType: return "QSize";
    case LongType: return "long";
    case ShortType: return "short";
    case CharType: return "char";
    case ULongType: return "ulong";
    case UShortType: return "ushort";
    case UCharType: return "uchar";
    case FloatType: return "float";
    case SCharType: return "signed char";
    case UserType: return normalizedTypeName(m_data->typeName());
    default: return std::string();
    }
}

bool QVariant::sameType(const QVariant &other) const
{
    if (m_type != other.m_type)
        return false;
    return m_type != UserType || std::strcmp(m_data->typeName(), other.m_data->typeName()) == 0;
}

// Qt's compare handler: other holds the same type.
bool QVariant::equalsSameType(const QVariant &other) const
{
    const Scalar &o = other.m_scalar;
    switch (m_type) {
    case InvalidType:
        return true; // for historical reasons invalid variants are always equal
    case BoolType: return m_scalar.b == o.b;
    case IntType: return m_scalar.i == o.i;
    case UIntType: return m_scalar.u == o.u;
    case LongLongType: return m_scalar.ll == o.ll;
    case ULongLongType: return m_scalar.ull == o.ull;
    case DoubleType: return m_scalar.d == o.d;
    case FloatType: return m_scalar.f == o.f;
    case LongType: return m_scalar.l == o.l;
    case ULongType: return m_scalar.ul == o.ul;
    case ShortType: return m_scalar.s == o.s;
    case UShortType: return m_scalar.us == o.us;
    case CharType: return m_scalar.c == o.c;
    case SCharType: return m_scalar.sc == o.sc;
    case UCharType: return m_scalar.uc == o.uc;
    case QCharType: return m_scalar.ch == o.ch;
    default:
        return m_data->equals(*other.m_data);
    }
}

template <typename T>
static int threeWay(const T &a, const T &b)
{
    return a < b ? -1 : a == b ? 0 : 1;
}

// Qt's numericCompare: both are numeric types, compared with C++ type promotion rules.
int QVariant::numericCompare(const QVariant &other) const
{
    const int promotedType = numericTypePromotion(m_type, other.m_type);
    bool ok;
    if (promotedType != DoubleType) {
        const long long l1 = toNumber(&ok);
        const long long l2 = other.toNumber(&ok);
        switch (promotedType) {
        case IntType: return threeWay(int(l1), int(l2));
        case UIntType: return threeWay(static_cast<unsigned int>(l1), static_cast<unsigned int>(l2));
        case LongLongType: return threeWay(l1, l2);
        default: return threeWay(static_cast<unsigned long long>(l1), static_cast<unsigned long long>(l2));
        }
    }
    const double r1 = toRealNumber(&ok);
    const double r2 = other.toRealNumber(&ok);
    if (r1 == r2)
        return 0;
    // only do fuzzy comparisons for finite, non-zero numbers
    const int c1 = std::fpclassify(r1);
    const int c2 = std::fpclassify(r2);
    if ((c1 == FP_NORMAL || c1 == FP_SUBNORMAL) && (c2 == FP_NORMAL || c2 == FP_SUBNORMAL) &&
        qFuzzyCompare(r1, r2))
        return 0;
    return r1 < r2 ? -1 : 1;
}

// Qt's "(d.type < v.d.type) ? -1 : 1" for variants that compare() could not tell apart; two
// registered types (Qt: by type id) are ordered by type name.
int QVariant::typeOrder(const QVariant &other) const
{
    if (m_type == UserType && other.m_type == UserType)
        return std::strcmp(m_data->typeName(), other.m_data->typeName()) < 0 ? -1 : 1;
    return m_type < other.m_type ? -1 : 1;
}

// QVariant::compare (Qt 5)
int QVariant::compare(const QVariant &other) const
{
    // try numerics first, with C++ type promotion rules (no conversion)
    if (isNumericType(m_type) && isNumericType(other.m_type))
        return numericCompare(other);

    // check for equality next, as more types implement operator== than operator<
    if (equals(other))
        return 0;

    const QVariant *v1 = this;
    const QVariant *v2 = &other;
    QVariant converted1;
    QVariant converted2;
    if (!sameType(other)) {
        // if both types differ, try to convert (registered types never convert into each other)
        bool ok = true;
        if (v1->m_type != UserType && v2->isValid() && v2->canConvert(v1->m_type) &&
            v2->convert(v1->m_type, converted2, &ok) && ok)
            v2 = &converted2;
        ok = true;
        if (!v1->sameType(*v2) && v2->m_type != UserType && v1->isValid() &&
            v1->canConvert(v2->m_type) && v1->convert(v2->m_type, converted1, &ok) && ok)
            v1 = &converted1;
        if (!v1->sameType(*v2)) {
            // if conversion fails, default to toString
            const int r = v1->toString().compare(v2->toString(), Qt::CaseInsensitive);
            if (r == 0) // equals() returned false, so we should try to agree with it
                return v1->typeOrder(*v2);
            return r < 0 ? -1 : 1;
        }
        // did we end up with two numerics? If so, restart
        if (isNumericType(v1->m_type) && isNumericType(v2->m_type))
            return v1->compare(*v2);
    }
    switch (v1->m_type) {
    case QDateType:
        return v1->toDate() < v2->toDate() ? -1 : 1;
    case QTimeType:
        return v1->toTime() < v2->toTime() ? -1 : 1;
    case QDateTimeType:
        return v1->toDateTime() < v2->toDateTime() ? -1 : 1;
    case QStringListType: {
        const QStringList l1 = v1->value<QStringList>();
        const QStringList l2 = v2->value<QStringList>();
        return std::lexicographical_compare(l1.begin(), l1.end(), l2.begin(), l2.end()) ? -1 : 1;
    }
    default:
        break;
    }
    // As Qt without registered comparators, registered types also end up here.
    const int r = v1->toString().compare(v2->toString(), Qt::CaseInsensitive);
    if (r == 0) // equals() returned false, so we should try to agree with it
        return typeOrder(other);
    return r < 0 ? -1 : 1;
}

// QVariant::cmp
bool QVariant::equals(const QVariant &other) const
{
    // try numerics first, with C++ type promotion rules (no conversion)
    if (isNumericType(m_type) && isNumericType(other.m_type))
        return numericCompare(other) == 0;

    if (sameType(other))
        return equalsSameType(other);
    // Different registered types never convert into each other.
    if (m_type == UserType && other.m_type == UserType)
        return false;

    const QVariant *v1 = this;
    const QVariant *v2 = &other;
    if (!v2->canConvert(v1->m_type)) {
        // try the opposite conversion, it might work
        std::swap(v1, v2);
        if (!v2->canConvert(v1->m_type))
            return false;
    }
    // A conversion of an invalid variant fails (it is null in Qt).
    if (!v2->isValid())
        return false;
    // As QVariant::convert(int): fails if the conversion does not exist or did not succeed
    // (e.g. "abc" to a number).
    QVariant converted;
    bool ok = true;
    if (!v2->convert(v1->m_type, converted, &ok) || !ok)
        return false;
    return v1->equalsSameType(converted);
}

// ---- QDataStream (QVariant::save / load, QMetaType::save / load) ----

namespace {

constexpr quint32 StreamUserType = 1024; // QMetaType::User

// A QByteArray as Qt writes it; an empty one as a null QByteArray (this wrapper has no
// separate null state), as QString does.
void writeByteArray(QDataStream &out, const std::vector<std::byte> &bytes)
{
    if (bytes.empty())
        out << quint32(0xFFFFFFFF);
    else
        out.writeBytes(reinterpret_cast<const char *>(bytes.data()), static_cast<uint>(bytes.size()));
}

} // namespace

QDataStream &operator<<(QDataStream &out, const QVariant &v)
{
    const quint32 typeId = v.m_type >= UserType ? StreamUserType : quint32(v.m_type);
    out << typeId;
    if (out.version() >= QDataStream::Qt_4_2)
        out << qint8(v.m_type == InvalidType ? 1 : 0); // Qt's d.is_null: set for an invalid variant
    if (v.m_type == InvalidType)
        return out;
    if (v.m_type >= UserType) {
        const std::string name = v.typeName();
        out << name.c_str();
        std::cerr << "QVariant::save: unable to save type '" << name << "' (type id: " << v.m_type << ").\n\n";
        return out;
    }

    const QVariant::Scalar &s = v.m_scalar;
    switch (v.m_type) {
    case BoolType: out << s.b; break;
    case IntType: out << qint32(s.i); break;
    case UIntType: out << quint32(s.u); break;
    case LongLongType: out << qint64(s.ll); break;
    case ULongLongType: out << quint64(s.ull); break;
    case DoubleType: out << s.d; break;
    case FloatType: out << s.f; break;
    case LongType: out << qint64(s.l); break;     // Qt writes a long as qlonglong
    case ULongType: out << quint64(s.ul); break;  // and an unsigned long as qulonglong
    case ShortType: out << qint16(s.s); break;
    case UShortType: out << quint16(s.us); break;
    case CharType: out << qint8(s.c); break;      // a char as signed
    case SCharType: out << qint8(s.sc); break;
    case UCharType: out << quint8(s.uc); break;
    case QCharType: out << quint16(s.ch); break;
    case QStringType: out << stringOf(*v.m_data); break;
    case QByteArrayType: writeByteArray(out, bytesOf(*v.m_data)); break;
    case QUrlType: out << v.builtinValue<QUrl>(); break;
    case QDateType: out << v.builtinValue<QDate>(); break;
    case QTimeType: out << v.builtinValue<QTime>(); break;
    case QDateTimeType: out << v.builtinValue<QDateTime>(); break;
    case QColorType: out << v.builtinValue<QColor>(); break;
    case QSizeType: out << v.builtinValue<QSize>(); break;
    case QStringListType: {
        const QStringList &list = stringListOf(*v.m_data);
        out << quint32(list.size());
        for (const QString &str : list)
            out << str;
        break;
    }
    case QVariantListType: {
        const QVariantList list = v.builtinValue<QVariantList>();
        out << quint32(list.size());
        for (const QVariant &item : list)
            out << item;
        break;
    }
    case QVariantMapType: {
        const QVariantMap map = v.builtinValue<QVariantMap>();
        out << quint32(map.size());
        // Qt writes the items backwards, so that reading them in order reproduces the map.
        for (auto it = map.constEnd(); it != map.constBegin();) {
            --it;
            out << it.key() << it.value();
        }
        break;
    }
    default:
        break;
    }
    return out;
}

QDataStream &operator>>(QDataStream &in, QVariant &v)
{
    v = QVariant();
    quint32 typeId = 0;
    in >> typeId;
    qint8 isNull = 0;
    if (in.version() >= QDataStream::Qt_4_2)
        in >> isNull;
    if (typeId == StreamUserType) {
        char *name = nullptr;
        in >> name;
        // Without a type registry and stream operators no user type can be read, as in Qt
        // for a type without registered stream operators.
        std::cerr << "QVariant::load: unknown user type with name " << (name ? name : "") << ".\n";
        delete[] name;
        in.setStatus(QDataStream::ReadCorruptData);
        return in;
    }
    if (typeId == InvalidType)
        return in;

    QVariant r = QVariant::defaultValue(static_cast<int>(typeId));
    QVariant::Scalar &s = r.m_scalar;
    switch (typeId) {
    case BoolType: in >> s.b; break;
    case IntType: { qint32 x = 0; in >> x; s.i = x; break; }
    case UIntType: { quint32 x = 0; in >> x; s.u = x; break; }
    case LongLongType: { qint64 x = 0; in >> x; s.ll = x; break; }
    case ULongLongType: { quint64 x = 0; in >> x; s.ull = x; break; }
    case DoubleType: in >> s.d; break;
    case FloatType: in >> s.f; break;
    case LongType: { qint64 x = 0; in >> x; s.l = static_cast<long>(x); break; }
    case ULongType: { qint64 x = 0; in >> x; s.ul = static_cast<unsigned long>(x); break; }
    case ShortType: { qint16 x = 0; in >> x; s.s = x; break; }
    case UShortType: { quint16 x = 0; in >> x; s.us = x; break; }
    case CharType: { qint8 x = 0; in >> x; s.c = static_cast<char>(x); break; }
    case SCharType: { qint8 x = 0; in >> x; s.sc = x; break; }
    case UCharType: { quint8 x = 0; in >> x; s.uc = x; break; }
    case QCharType: { quint16 x = 0; in >> x; s.ch = x; break; }
    case QStringType: { QString str; in >> str; r.setValue(str); break; }
    case QByteArrayType: {
        std::string bytes;
        qtwrapperReadByteArray(in, bytes);
        const auto *p = reinterpret_cast<const std::byte *>(bytes.data());
        r.setValue(std::vector<std::byte>(p, p + bytes.size()));
        break;
    }
    case QUrlType: { QUrl url; in >> url; r.setValue(url); break; }
    case QDateType: { QDate date; in >> date; r.setValue(date); break; }
    case QTimeType: { QTime time; in >> time; r.setValue(time); break; }
    case QDateTimeType: { QDateTime dt; in >> dt; r.setValue(dt); break; }
    case QColorType: { QColor color; in >> color; r.setValue(color); break; }
    case QSizeType: { QSize size; in >> size; r.setValue(size); break; }
    case QStringListType: {
        // Qt's readListBasedContainer: cleared again if an element fails.
        QStringList list;
        quint32 n = 0;
        in >> n;
        for (quint32 i = 0; i < n; ++i) {
            QString str;
            in >> str;
            if (in.status() != QDataStream::Ok) {
                list.clear();
                break;
            }
            list.append(str);
        }
        r.setValue(list);
        break;
    }
    case QVariantListType: {
        QVariantList list;
        quint32 n = 0;
        in >> n;
        for (quint32 i = 0; i < n; ++i) {
            QVariant item;
            in >> item;
            if (in.status() != QDataStream::Ok) {
                list.clear();
                break;
            }
            list.append(item);
        }
        r.setValue(list);
        break;
    }
    case QVariantMapType: {
        // Qt's readAssociativeContainer.
        QVariantMap map;
        quint32 n = 0;
        in >> n;
        for (quint32 i = 0; i < n; ++i) {
            QString key;
            QVariant value;
            in >> key >> value;
            if (in.status() != QDataStream::Ok) {
                map.clear();
                break;
            }
            map.insert(key, value);
        }
        r.setValue(map);
        break;
    }
    default:
        // A Qt type this wrapper does not have (e.g. QDate).
        std::cerr << "QVariant::load: unable to load type " << typeId << ".\n";
        in.setStatus(QDataStream::ReadCorruptData);
        return in;
    }
    v = std::move(r);
    return in;
}
