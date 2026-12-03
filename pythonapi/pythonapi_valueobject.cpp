#include <string>
#include <QString>
#include <QVariant>
#include "ilwistypes.h"
#include "ilwis.h"
#include "pythonapi_valueobject.h"
#include "pythonapi_qvariant.h"
#include "pythonapi_error.h"

using namespace pythonapi;

ValueObject* ValueObject::toValueObject(Object *obj)
{
    ValueObject* ptr = dynamic_cast<ValueObject*>(obj);
    if (!ptr)
        throw InvalidObject("cast to ValueObject not possible");
    return ptr;
}

bool ValueObject::isValueObject(Object *obj)
{
    return dynamic_cast<ValueObject*>(obj) != nullptr;
}

IlwisTypes ValueObject::valueType(const QVariant &value)
{
    if (!value.isValid())
        return 0;
    const QString t = value.typeName();
    if (t == "QString")
        return itSTRING;
    if (t == "bool")
        return itBOOL;
    if (t == "double" || t == "float")
        return itDOUBLE;
    if (t == "int" || t == "uint" || t == "qlonglong" || t == "qulonglong" || t == "long" || t == "ulong")
        return itINT64;
    if (t == "Ilwis::Time")
        return itDATETIME;
    return 0;
}

ValueObject::ValueObject(const QVariant& value) : _value(value)
{
    if (value.typeName() == QString("float")) // QVariant2PyObject knows double
        _value = QVariant(value.toDouble());
}

bool ValueObject::__bool__() const
{
    return _value.isValid();
}

std::string ValueObject::__str__()
{
    return _value.toString().toStdString();
}

IlwisTypes ValueObject::ilwisType()
{
    return valueType(_value);
}

PyObject* ValueObject::value() const
{
    return QVariant2PyObject(_value);
}
