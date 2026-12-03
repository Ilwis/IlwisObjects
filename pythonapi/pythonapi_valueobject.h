#ifndef PYTHONAPI_VALUEOBJECT_H
#define PYTHONAPI_VALUEOBJECT_H

#include <string>
#include <QVariant>
#include "pythonapi_object.h"
#include "pythonapi_qvariant.h"

namespace pythonapi {

    // A plain value (text, number, bool, time) that an operation returned (e.g. addstrings,
    // rastervalue, compare). Engine.do() returns Objects; object_cast turns this one into the
    // Python value it holds.
    class ValueObject : public Object {
    public:
#ifndef SWIG
        explicit ValueObject(const QVariant& value);
        // the IlwisTypes of a value that a ValueObject holds; 0 when it isn't one
        static IlwisTypes valueType(const QVariant& value);
#endif
        bool __bool__() const override;
        std::string __str__() override;
        // it.STRING, it.BOOL, it.INT64, it.DOUBLE or it.DATETIME
        IlwisTypes ilwisType() override;
        PyObject* value() const;
        // the Object that Engine.do() returned as a ValueObject (as RasterCoverage.toRasterCoverage etc.)
        static ValueObject* toValueObject(Object *obj);
        static bool isValueObject(Object *obj);

    private:
        QVariant _value;
    };

}

#endif // PYTHONAPI_VALUEOBJECT_H
