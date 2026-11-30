#pragma once
// IWYU pragma: private, include <QSql>

#include "qflags.h"

// Qt 5.12's QSql namespace (qtsqlglobal.h), as far as the wrapper's SQL classes use it.
namespace QSql {

// The direction of a bound value (QSqlQuery::bindValue); SQLite only uses In.
enum ParamTypeFlag { In = 0x00000001, Out = 0x00000002, InOut = In | Out, Binary = 0x00000004 };
Q_DECLARE_FLAGS(ParamType, ParamTypeFlag)

enum TableType
{
    Tables = 0x01,
    SystemTables = 0x02,
    Views = 0x04,
    AllTables = 0xff
};

} // namespace QSql

Q_DECLARE_OPERATORS_FOR_FLAGS(QSql::ParamType)
