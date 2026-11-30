#pragma once
// IWYU pragma: private, include <QSqlField>

#include "qglobal.h"
#include "qvariant.h"

class QSqlRecord;

// The subset of Qt 5.12's QSqlField used by IlwisObjects: a column of a QSqlRecord, as returned by
// QSqlRecord::field(name), and its value.
class KERNELSHARED_EXPORT QSqlField
{
public:
    // A field without a value (what QSqlRecord::field gives for an unknown name).
    QSqlField() = default;

    // The field's value; invalid for a field from a record without a current row or for an
    // unknown field.
    QVariant value() const { return val; }

private:
    friend class QSqlRecord;
    explicit QSqlField(const QVariant &value) : val(value) {}

    QVariant val;
};
