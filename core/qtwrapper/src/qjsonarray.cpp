#include "qjsonarray.h"

#include <cstddef>

QJsonValue QJsonArray::at(int i) const
{
    if (i < 0 || i >= size())
        return QJsonValue::undefined();
    return (*d)[static_cast<std::size_t>(i)];
}

void QJsonArray::append(const QJsonValue &value)
{
    if (!d)
        d = std::make_shared<std::vector<QJsonValue>>();
    else if (d.use_count() > 1)
        d = std::make_shared<std::vector<QJsonValue>>(*d);
    d->push_back(value);
}

const std::vector<QJsonValue> &QJsonArray::elements() const
{
    static const std::vector<QJsonValue> empty;
    return d ? *d : empty;
}
