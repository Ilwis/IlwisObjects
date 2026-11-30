#pragma once

#include "qsqlerror.h"
#include "qsqlrecord.h"
#include "qstring.h"
#include "qvariant.h"

#include <map>
#include <memory>
#include <vector>

struct sqlite3;
struct sqlite3_stmt;

namespace qtwrapper {

struct SqlResult;

// The state shared by all QSqlDatabase handles to one connection: Qt's QSqlDatabasePrivate and
// QSQLiteDriver in one.
struct SqlConnection
{
    SqlConnection() = default;
    SqlConnection(const SqlConnection &) = delete;
    SqlConnection &operator=(const SqlConnection &) = delete;
    ~SqlConnection() { close(); }

    bool open();
    // Finalizes the statements of all queries on the connection first, as Qt does (SQLite does
    // not close a connection with live statements).
    void close();
    bool isOpen() const { return access != nullptr; }

    // False for an unknown driver type, and for a connection that addDatabase() replaced while it
    // was still in use (Qt then swaps in its null driver).
    bool valid = false;
    QString databaseName;
    QString hostName;

    sqlite3 *access = nullptr;
    QSqlError lastError;
    // The queries on this connection (QSQLiteDriverPrivate::results).
    std::vector<SqlResult *> results;
};

// Qt's QSQLiteResult with the parts of QSqlResult / QSqlCachedResult that QSqlQuery uses: one
// statement and the current row.
struct SqlResult
{
    // Qt's QSql::Location values for at.
    static constexpr int BeforeFirstRow = -1;
    static constexpr int AfterLastRow = -2;

    explicit SqlResult(const std::shared_ptr<SqlConnection> &connection);
    SqlResult(const SqlResult &) = delete;
    SqlResult &operator=(const SqlResult &) = delete;
    ~SqlResult();

    // QSQLiteResult::reset: prepare and execute.
    bool reset(const QString &query);
    // QSQLiteResult::prepare: compile query into stmt.
    bool prepare(const QString &query);
    // QSqlResult::savePrepare: remember the named placeholders, then prepare.
    bool savePrepare(const QString &query);
    // QSQLiteResult::exec: bind the values and run the prepared statement up to its first row.
    bool exec();
    // QSqlResult::bindValue(placeholder, ...).
    void bindValue(const QString &placeholder, const QVariant &value);
    // QSqlResultPrivate::clear: forget the bound values and placeholders.
    void clearBindings();
    // QSQLiteResultPrivate::fetchNext into row; initialFetch is the step exec() does.
    bool fetchNext(std::vector<QVariant> &row, bool initialFetch);
    // QSqlCachedResult::fetchFirst / fetchNext.
    bool fetchFirst();
    bool fetchNext();
    void finalize();
    // QSQLiteResultPrivate::cleanup.
    void cleanup();
    // QSQLiteResultPrivate::initColumns.
    void initColumns(bool emptyResultset);
    QSqlError makeError(const QString &description, QSqlError::ErrorType type, int code) const;

    std::weak_ptr<SqlConnection> connection;
    sqlite3_stmt *stmt = nullptr;
    bool active = false;
    bool select = false;
    int at = BeforeFirstRow;
    QSqlError lastError;

    // The columns, without values (QSQLiteResultPrivate::rInf).
    QSqlRecord columns;
    // The current row.
    std::vector<QVariant> row;
    // exec() already stepped to the first row: its values and whether there was one.
    std::vector<QVariant> firstRow;
    bool skipRow = false;
    bool skippedStatus = false;

    // The bound values, one per placeholder occurrence in the prepared query, and for each
    // placeholder name (":name") its occurrences (QSqlResultPrivate::values / indexes).
    std::vector<QVariant> values;
    std::map<QString, std::vector<int>> indexes;
};

} // namespace qtwrapper
