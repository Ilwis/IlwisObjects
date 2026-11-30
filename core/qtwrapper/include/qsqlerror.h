#pragma once
// IWYU pragma: private, include <QSqlError>

#include "qglobal.h"
#include "qstring.h"

namespace qtwrapper {
struct SqlResult;
}

// The subset of Qt 5.12's QSqlError used by IlwisObjects: an error reported by QSqlQuery or
// QSqlDatabase. Default constructed it means "no error".
class KERNELSHARED_EXPORT QSqlError
{
public:
    enum ErrorType
    {
        NoError,
        ConnectionError,
        StatementError,
        TransactionError,
        UnknownError
    };

    QSqlError() = default;
    // As in Qt: the wrapper's description, SQLite's message, the kind of error and SQLite's
    // result code (as text).
    QSqlError(const QString &driverText, const QString &databaseText, ErrorType type,
              const QString &code)
        : driverError(driverText), databaseError(databaseText), errorType(type), errorCode(code)
    {
    }

    // SQLite's message and the wrapper's description, separated by a space, e.g.
    // "no such table: x Unable to execute statement"; empty for no error.
    QString text() const;

private:
    friend struct qtwrapper::SqlResult;
    // Qt's isValid(): whether this is an error.
    bool isValid() const { return errorType != NoError; }

    QString driverError;
    QString databaseError;
    ErrorType errorType = NoError;
    QString errorCode;
};
