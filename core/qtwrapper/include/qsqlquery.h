#pragma once
// IWYU pragma: private, include <QSqlQuery>

#include "qglobal.h"
#include "qsqldatabase.h"
#include "qsqlerror.h"
#include "qsqlrecord.h"
#include "qvariant.h"

#include <memory>

class QString;

namespace qtwrapper {
struct SqlConnection;
struct SqlResult;
}

// The subset of Qt 5.12's QSqlQuery used by IlwisObjects: runs one SQL statement at a time on a
// QSqlDatabase (SQLite) and steps through its result rows with next().
//
// As in Qt: copies share the result until one of them calls exec(query) or prepare(); more than
// one statement in a single exec() or prepare() fails. Values come as SQLite stores them: an integer as qlonglong,
// a real as double, text as QString, a blob as a QByteArray (std::vector<std::byte>) and NULL as
// a null QString. Misuse is reported on stderr with Qt's warnings.
class KERNELSHARED_EXPORT QSqlQuery
{
public:
    // A query on db; if db is not valid, on the default connection (QSqlDatabase::addDatabase).
    explicit QSqlQuery(QSqlDatabase db);
    QSqlQuery(const QSqlQuery &other) = default;
    QSqlQuery &operator=(const QSqlQuery &other) = default;
    ~QSqlQuery() = default;

    // Runs query (forgetting earlier bound values). True if it succeeded; for a SELECT the query
    // is then positioned before the first row. False (see lastError()) on an SQL error, if the
    // database is not open, or for a query with placeholders ("Parameter count mismatch").
    bool exec(const QString &query);

    // Prepares query, with named placeholders (":name") for values given with bindValue(); the
    // same name may occur more than once. False (see lastError()) if SQLite rejects it.
    // Difference from Qt: no positional placeholders ("?") with addBindValue().
    bool prepare(const QString &query);
    // Sets the value of placeholder (":name") for the next exec(); an unknown name is ignored and
    // a placeholder without value is NULL, as in Qt. The value is bound by its type as Qt's SQLite
    // driver does: int and bool as integers, double as real, uint and qlonglong as 64-bit
    // integers, a QByteArray as a blob, QDateTime / QTime as ISO text, anything else (also
    // qulonglong) as its toString() text, an invalid QVariant as NULL. Difference from Qt: an empty
    // QString binds as '' (Qt binds a null QString() as NULL). paramType is ignored (SQLite has
    // only input parameters).
    void bindValue(const QString &placeholder, const QVariant &val, QSql::ParamType paramType = QSql::In);
    // Runs the prepared query with the bound values (they stay bound for a next exec()).
    bool exec();
    // Releases the statement, its result and the bound values; the query stays on its database.
    void clear();
    // Moves to the next row of a SELECT: true if there is one.
    bool next();
    // True if positioned on a row.
    bool isValid() const;

    // The value of a column of the current row, by position (0 is the first column) or by name.
    // Invalid if there is no such column or no current row.
    QVariant value(int index) const;
    QVariant value(const QString &name) const;
    // The columns of the result, with the current row's values; empty if the last exec() was not
    // a successful SELECT.
    QSqlRecord record() const;

    QSqlError lastError() const;

private:
    friend class QSqlDatabase;
    explicit QSqlQuery(const std::shared_ptr<qtwrapper::SqlConnection> &connection);

    bool isActive() const;

    std::shared_ptr<qtwrapper::SqlResult> d;
};
