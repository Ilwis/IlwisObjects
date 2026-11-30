#pragma once
// IWYU pragma: private, include <QSqlRecord>

#include "qglobal.h"
#include "qsqlfield.h"
#include "qstring.h"
#include "qvariant.h"

#include <vector>

class QSqlQuery;
namespace qtwrapper {
struct SqlResult;
}

// The subset of Qt 5.12's QSqlRecord used by IlwisObjects: the columns of a query's result, with
// the values of the current row (QSqlQuery::record()).
//
// Field names are matched case-insensitively; a name "table.column" also matches column
// "column" of that table. An unknown name or an index out of range gives an invalid QVariant.
// Difference from Qt: a record taken while the query is not on a row holds invalid QVariants
// (Qt holds null values of the column types; both give 0 / empty from toInt(), toString() ...).
class KERNELSHARED_EXPORT QSqlRecord
{
public:
    QSqlRecord() = default;

    QVariant value(int index) const;
    QVariant value(const QString &name) const;
    // The field (only its value() is available); a field without a value for an unknown name.
    QSqlField field(const QString &name) const;
    // As in Qt: the index of the field, or -1 if there is no such field (same matching as value()).
    int indexOf(const QString &name) const;

private:
    friend class QSqlQuery;
    friend struct qtwrapper::SqlResult;

    struct Field
    {
        QString name;
        QString tableName;
        QVariant value;
    };

    std::vector<Field> fields;
};
