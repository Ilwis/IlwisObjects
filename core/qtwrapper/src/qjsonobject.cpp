#include "qjsonobject.h"
#include "qstringlist.h"

using namespace qtwrapper;

QJsonValue QJsonObject::value(const QString &key) const
{
    if (d) {
        const auto it = d->members.find(key);
        if (it != d->members.end())
            return it->second;
    }
    return QJsonValue::undefined();
}

bool QJsonObject::contains(const QString &key) const
{
    return d && d->members.count(key) != 0;
}

QStringList QJsonObject::keys() const
{
    QStringList result;
    if (d) {
        for (const auto &member : d->members)
            result.append(member.first);
    }
    return result;
}

QJsonObject::iterator QJsonObject::insert(const QString &key, const QJsonValue &value)
{
    detach();
    if (value.isUndefined()) {
        d->members.erase(key);
        return iterator(d->members.end());
    }
    return iterator(d->members.insert_or_assign(key, value).first);
}

QJsonObject::iterator QJsonObject::begin()
{
    detach();
    return iterator(d->members.begin());
}

QJsonObject::iterator QJsonObject::end()
{
    detach();
    return iterator(d->members.end());
}

// An object without members may have no map; then both give the same position in an empty one.
static std::map<QString, QJsonValue> &emptyMembers()
{
    static std::map<QString, QJsonValue> empty;
    return empty;
}

QJsonObject::const_iterator QJsonObject::begin() const
{
    return const_iterator(d ? d->members.begin() : emptyMembers().begin());
}

QJsonObject::const_iterator QJsonObject::end() const
{
    return const_iterator(d ? d->members.end() : emptyMembers().end());
}

void QJsonObject::detach()
{
    if (!d)
        d = std::make_shared<JsonObjectData>();
    else if (d.use_count() > 1)
        d = std::make_shared<JsonObjectData>(*d);
}
