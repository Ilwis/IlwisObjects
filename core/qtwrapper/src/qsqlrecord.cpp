#include "qsqlrecord.h"

#include "qstring_p.h"

QVariant QSqlRecord::value(int index) const
{
    if (index < 0 || index >= int(fields.size()))
        return QVariant();
    return fields[std::size_t(index)].value;
}

QVariant QSqlRecord::value(const QString &name) const
{
    return value(indexOf(name));
}

QSqlField QSqlRecord::field(const QString &name) const
{
    return QSqlField(value(name));
}

// QSqlRecord::indexOf as in Qt 5.15: the whole name first (it may be an alias containing a dot),
// then "table.field".
int QSqlRecord::indexOf(const QString &name) const
{
    int dot = -1;
    for (int i = 0; i < name.size(); ++i) {
        if (name.begin()[i] == QChar('.')) {
            dot = i;
            break;
        }
    }
    QString tableName;
    QString fieldName;
    if (dot != -1) {
        tableName = name.left(dot);
        fieldName = name.mid(dot + 1);
    }
    for (std::size_t i = 0; i < fields.size(); ++i) {
        const Field &f = fields[i];
        if (qtwrapper::equalsCaseInsensitive(f.name, name) ||
            (dot != -1 && qtwrapper::equalsCaseInsensitive(f.name, fieldName) &&
             qtwrapper::equalsCaseInsensitive(f.tableName, tableName))) {
            return int(i);
        }
    }
    return -1;
}
