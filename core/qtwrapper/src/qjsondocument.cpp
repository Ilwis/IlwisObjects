#include "qjsondocument.h"
#include "qstring_p.h"

#include <cmath>
#include <string>
#include <utility>

// For the writer: what QJsonValue doesn't offer publicly.
struct qtwrapper::JsonAccess
{
    static bool toBool(const QJsonValue &v) { return std::get<bool>(v.v); }
    static const std::map<QString, QJsonValue> &members(const QJsonValue &v)
    {
        return std::get<QJsonValue::ObjectData>(v.v)->members;
    }
};

using qtwrapper::JsonAccess;

namespace {

// Mirrors QJsonPrivate::Parser, working on the UTF-16 text instead of UTF-8 bytes. Only success or
// failure is kept, not Qt's error codes and offsets.
class Parser
{
public:
    Parser(const char16_t *begin, const char16_t *end) : json(begin), end(end) {}

    // JSON-text = object / array
    bool parse(QJsonValue &result)
    {
        if (json < end && *json == 0xFEFF) // byte order mark
            ++json;
        const char16_t token = nextToken();
        if (token == '[') {
            QJsonArray array;
            if (!parseArray(array))
                return false;
            result = array;
        } else if (token == '{') {
            QJsonObject object;
            if (!parseObject(object))
                return false;
            result = object;
        } else {
            return false;
        }
        eatSpace();
        return json == end;
    }

private:
    static constexpr int nestingLimit = 1024;

    bool eatSpace()
    {
        while (json < end && (*json == ' ' || *json == '\t' || *json == '\n' || *json == '\r'))
            ++json;
        return json < end;
    }

    // The next structural character (consumed), or 0.
    char16_t nextToken()
    {
        if (!eatSpace())
            return 0;
        const char16_t token = *json++;
        switch (token) {
        case '[': case '{': case ':': case ',': case ']': case '}': case '"':
            return token;
        default:
            return 0;
        }
    }

    // After the '{'.
    bool parseObject(QJsonObject &object)
    {
        if (++nestingLevel > nestingLimit)
            return false;
        char16_t token = nextToken();
        while (token == '"') {
            // member = string name-separator value; a later duplicate key wins, as in Qt.
            QString key;
            if (!parseString(key) || nextToken() != ':' || !eatSpace())
                return false;
            QJsonValue value;
            if (!parseValue(value))
                return false;
            object.insert(key, value);
            token = nextToken();
            if (token != ',')
                break;
            token = nextToken();
            if (token == '}')
                return false;
        }
        if (token != '}')
            return false;
        --nestingLevel;
        return true;
    }

    // After the '['.
    bool parseArray(QJsonArray &array)
    {
        if (++nestingLevel > nestingLimit)
            return false;
        if (!eatSpace())
            return false;
        if (*json == ']') {
            ++json;
        } else {
            while (true) {
                if (!eatSpace())
                    return false;
                QJsonValue value;
                if (!parseValue(value))
                    return false;
                array.append(value);
                const char16_t token = nextToken();
                if (token == ']')
                    break;
                if (token != ',')
                    return false;
            }
        }
        --nestingLevel;
        return true;
    }

    bool parseLiteral(const char *rest)
    {
        for (; *rest; ++rest, ++json) {
            if (json == end || *json != *rest)
                return false;
        }
        return true;
    }

    // value = false / null / true / object / array / number / string; json is at its first
    // character.
    bool parseValue(QJsonValue &value)
    {
        switch (*json++) {
        case 'n':
            value = QJsonValue();
            return parseLiteral("ull");
        case 't':
            value = true;
            return parseLiteral("rue");
        case 'f':
            value = false;
            return parseLiteral("alse");
        case '"': {
            QString s;
            if (!parseString(s))
                return false;
            value = s;
            return true;
        }
        case '[': {
            QJsonArray array;
            if (!parseArray(array))
                return false;
            value = array;
            return true;
        }
        case '{': {
            QJsonObject object;
            if (!parseObject(object))
                return false;
            value = object;
            return true;
        }
        default:
            --json;
            return parseNumber(value);
        }
    }

    static bool isDigit(char16_t c) { return c >= '0' && c <= '9'; }

    // number = [ minus ] int [ frac ] [ exp ], scanned as Qt does and then converted like
    // QByteArray::toDouble(), so e.g. "1." and ".5" are accepted.
    bool parseNumber(QJsonValue &value)
    {
        const char16_t *start = json;
        bool isInt = true;
        if (json < end && *json == '-')
            ++json;
        if (json < end && *json == '0') {
            ++json;
        } else {
            while (json < end && isDigit(*json))
                ++json;
        }
        if (json < end && *json == '.') {
            isInt = false;
            ++json;
            while (json < end && isDigit(*json))
                ++json;
        }
        if (json < end && (*json == 'e' || *json == 'E')) {
            isInt = false;
            ++json;
            if (json < end && (*json == '-' || *json == '+'))
                ++json;
            while (json < end && isDigit(*json))
                ++json;
        }
        if (json >= end)
            return false;

        QString number;
        for (const char16_t *c = start; c < json; ++c)
            number += *c;
        bool ok = false;
        double d = number.toDouble(&ok);
        if (!ok)
            return false;
        // Qt reads whole numbers as integers first, so "-0" gives 0, not -0.0.
        if (isInt && d == 0)
            d = 0;
        value = d;
        return true;
    }

    static bool addHexDigit(char16_t digit, char16_t &result)
    {
        result = static_cast<char16_t>(result << 4);
        if (digit >= '0' && digit <= '9')
            result |= digit - '0';
        else if (digit >= 'a' && digit <= 'f')
            result |= digit - 'a' + 10;
        else if (digit >= 'A' && digit <= 'F')
            result |= digit - 'A' + 10;
        else
            return false;
        return true;
    }

    // After the opening quote. As in Qt, control characters need not be escaped and an unknown
    // escape gives the character itself; \u escapes are kept as UTF-16 code units, so unpaired
    // surrogates pass through.
    bool parseString(QString &s)
    {
        while (json < end && *json != '"') {
            if (*json != '\\') {
                s += *json++;
                continue;
            }
            if (++json >= end)
                return false;
            const char16_t escaped = *json++;
            switch (escaped) {
            case 'b': s += u'\b'; break;
            case 'f': s += u'\f'; break;
            case 'n': s += u'\n'; break;
            case 'r': s += u'\r'; break;
            case 't': s += u'\t'; break;
            case 'u': {
                if (end - json < 4)
                    return false;
                char16_t ch = 0;
                for (int i = 0; i < 4; ++i) {
                    if (!addHexDigit(*json++, ch))
                        return false;
                }
                s += ch;
                break;
            }
            default: // '"', '\\', '/' and anything else
                s += escaped;
                break;
            }
        }
        if (json >= end)
            return false;
        ++json;
        return json < end; // the document can't end with a string
    }

    const char16_t *json;
    const char16_t *end;
    int nestingLevel = 0;
};

// Mirrors QJsonPrivate::Writer, indented or compact (no whitespace; the indent then stays 0).
class Writer
{
public:
    std::string json;
    bool compact = false;

    void value(const QJsonValue &v, int indent)
    {
        if (v.isBool()) {
            json += JsonAccess::toBool(v) ? "true" : "false";
        } else if (v.isDouble()) {
            number(v.toDouble());
        } else if (v.isString()) {
            json += '"';
            escapedString(v.toString());
            json += '"';
        } else if (v.isArray()) {
            json += compact ? "[" : "[\n";
            arrayContent(v.toArray(), indent + (compact ? 0 : 1));
            json.append(4 * indent, ' ');
            json += ']';
        } else if (v.isObject()) {
            json += compact ? "{" : "{\n";
            objectContent(v, indent + (compact ? 0 : 1));
            json.append(4 * indent, ' ');
            json += '}';
        } else {
            json += "null";
        }
    }

    void arrayContent(const QJsonArray &a, int indent)
    {
        bool first = true;
        for (const QJsonValue &element : a) {
            if (!first)
                json += compact ? "," : ",\n";
            first = false;
            json.append(4 * indent, ' ');
            value(element, indent);
        }
        if (!first && !compact)
            json += '\n';
    }

    // v is an object.
    void objectContent(const QJsonValue &v, int indent)
    {
        bool first = true;
        for (const auto &member : JsonAccess::members(v)) {
            if (!first)
                json += compact ? "," : ",\n";
            first = false;
            json.append(4 * indent, ' ');
            json += '"';
            escapedString(member.first);
            json += compact ? "\":" : "\": ";
            value(member.second, indent);
        }
        if (!first && !compact)
            json += '\n';
    }

private:
    // Whole numbers (up to 2^64) without exponent, others in the shortest form; infinities and
    // NaN, which JSON can't represent, as null.
    void number(double d)
    {
        if (!std::isfinite(d)) {
            json += "null";
            return;
        }
        const double magnitude = std::fabs(d);
        if (std::trunc(magnitude) == magnitude && magnitude < 18446744073709551616.0)
            json += qtwrapper::doubleToShortestDecimal(d);
        else
            json += qtwrapper::doubleToShortestString(d);
    }

    static char hexdig(unsigned u) { return static_cast<char>(u < 0xa ? '0' + u : 'a' + u - 0xa); }

    void escapeUnit(char16_t u)
    {
        json += "\\u";
        json += hexdig(u >> 12 & 0xf);
        json += hexdig(u >> 8 & 0xf);
        json += hexdig(u >> 4 & 0xf);
        json += hexdig(u & 0xf);
    }

    // UTF-8, with ", \ and control characters escaped; unpaired surrogates as \u escapes.
    void escapedString(const QString &s)
    {
        const QChar *src = s.begin();
        const QChar *const srcEnd = s.end();
        while (src != srcEnd) {
            char32_t u = (src++)->unicode();
            if (u < 0x80) {
                if (u < 0x20 || u == '"' || u == '\\') {
                    json += '\\';
                    switch (u) {
                    case '"': json += '"'; break;
                    case '\\': json += '\\'; break;
                    case '\b': json += 'b'; break;
                    case '\f': json += 'f'; break;
                    case '\n': json += 'n'; break;
                    case '\r': json += 'r'; break;
                    case '\t': json += 't'; break;
                    default:
                        json += "u00";
                        json += hexdig(u >> 4);
                        json += hexdig(u & 0xf);
                    }
                } else {
                    json += static_cast<char>(u);
                }
                continue;
            }
            if (u >= 0xD800 && u <= 0xDFFF) {
                if (u > 0xDBFF || src == srcEnd || src->unicode() < 0xDC00 || src->unicode() > 0xDFFF) {
                    escapeUnit(static_cast<char16_t>(u));
                    continue;
                }
                u = 0x10000 + ((u - 0xD800) << 10) + (src++->unicode() - 0xDC00);
            }
            if (u < 0x800) {
                json += static_cast<char>(0xC0 | (u >> 6));
            } else {
                if (u < 0x10000) {
                    json += static_cast<char>(0xE0 | (u >> 12));
                } else {
                    json += static_cast<char>(0xF0 | (u >> 18));
                    json += static_cast<char>(0x80 | ((u >> 12) & 0x3F));
                }
                json += static_cast<char>(0x80 | ((u >> 6) & 0x3F));
            }
            json += static_cast<char>(0x80 | (u & 0x3F));
        }
    }
};

} // namespace

QJsonDocument QJsonDocument::fromJson(const QString &json)
{
    const char16_t *begin = reinterpret_cast<const char16_t *>(json.begin());
    Parser parser(begin, begin + json.size());
    QJsonDocument result;
    if (!parser.parse(result.root))
        result.root = QJsonValue();
    return result;
}

std::vector<std::byte> QJsonDocument::toJson(JsonFormat format) const
{
    if (isNull())
        return {};
    Writer writer;
    writer.compact = format == Compact;
    writer.value(root, 0);
    if (!writer.compact)
        writer.json += '\n';
    const auto *bytes = reinterpret_cast<const std::byte *>(writer.json.data());
    return std::vector<std::byte>(bytes, bytes + writer.json.size());
}

// As Qt: Undefined unless the document is an object (for a key) or an array (for an index).
const QJsonValue QJsonDocument::operator[](const QString &key) const
{
    if (!root.isObject())
        return QJsonValue(QJsonValue::Undefined);
    return object().value(key);
}

const QJsonValue QJsonDocument::operator[](int i) const
{
    if (!root.isArray())
        return QJsonValue(QJsonValue::Undefined);
    return root.toArray().at(i);
}

QJsonObject QJsonDocument::object() const
{
    QJsonObject result;
    if (root.isObject())
        result.d = std::get<QJsonValue::ObjectData>(root.v);
    return result;
}
