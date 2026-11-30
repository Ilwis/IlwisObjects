#include "qsqlerror.h"

QString QSqlError::text() const
{
    QString result = databaseError;
    const bool endsWithNewline =
        databaseError.size() > 0 && databaseError.begin()[databaseError.size() - 1] == QChar('\n');
    if (databaseError.size() > 0 && driverError.size() > 0 && !endsWithNewline)
        result += QChar(' ');
    result += driverError;
    return result;
}
