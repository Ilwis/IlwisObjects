#include "qsqldatabase.h"

#include "qsqldatabase_p.h"
#include "qsqlquery.h"
#include "qstring.h"

#include <sqlite3.h>

#include <cstdio>
#include <map>
#include <mutex>
#include <string>

namespace {

// Qt's QSqlDatabase::defaultConnection.
const char *const defaultConnectionName = "qt_sql_default_connection";

// Qt's connection dictionary.
struct ConnectionRegistry
{
    std::mutex lock;
    std::map<QString, QSqlDatabase> connections;
};

ConnectionRegistry &registry()
{
    static ConnectionRegistry r;
    return r;
}

void warn(const std::string &message)
{
    std::fprintf(stderr, "%s\n", message.c_str());
}

} // namespace

namespace qtwrapper {

// QSQLiteDriver::open with no connect options.
bool SqlConnection::open()
{
    if (!valid)
        return false;
    if (isOpen())
        close();

    const int openMode =
        SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE | SQLITE_OPEN_PRIVATECACHE | SQLITE_OPEN_NOMUTEX;
    const int res = sqlite3_open_v2(databaseName.toStdString().c_str(), &access, openMode, nullptr);
    if (res == SQLITE_OK) {
        sqlite3_busy_timeout(access, 5000);
        return true;
    }

    // Qt's qMakeError: the message of the connection (or of the result code without one).
    lastError = QSqlError(QString("Error opening database"),
                          QString(access ? sqlite3_errmsg(access) : sqlite3_errstr(res)),
                          QSqlError::ConnectionError, QString(std::to_string(res)));
    if (access) {
        sqlite3_close(access);
        access = nullptr;
    }
    return false;
}

// QSQLiteDriver::close.
void SqlConnection::close()
{
    if (!isOpen())
        return;
    // With unfinalized statements sqlite3_close fails with SQLITE_BUSY and leaves the database
    // open. The queries keep their current row.
    for (SqlResult *result : results)
        result->finalize();
    const int res = sqlite3_close(access);
    if (res != SQLITE_OK) {
        lastError = QSqlError(QString("Error closing database"), QString(sqlite3_errmsg(access)),
                              QSqlError::ConnectionError, QString(std::to_string(res)));
    }
    access = nullptr;
}

} // namespace qtwrapper

QSqlDatabase::QSqlDatabase(std::shared_ptr<qtwrapper::SqlConnection> connection)
    : d(std::move(connection))
{
}

QSqlDatabase QSqlDatabase::addDatabase(const QString &type)
{
    auto connection = std::make_shared<qtwrapper::SqlConnection>();
    connection->valid = (type == QString("QSQLITE"));
    if (!connection->valid) {
        warn("QSqlDatabase: " + type.toStdString() + " driver not loaded");
        warn("QSqlDatabase: available drivers: QSQLITE");
    }
    QSqlDatabase db(connection);

    ConnectionRegistry &r = registry();
    std::lock_guard<std::mutex> locker(r.lock);
    const QString name(defaultConnectionName);
    auto it = r.connections.find(name);
    if (it != r.connections.end()) {
        // QSqlDatabasePrivate::invalidateDb: handles still in use lose their connection.
        std::shared_ptr<qtwrapper::SqlConnection> old = it->second.d;
        r.connections.erase(it);
        if (old && old.use_count() > 1) {
            warn("QSqlDatabasePrivate::removeDatabase: connection '" + name.toStdString() +
                 "' is still in use, all queries will cease to work.");
            old->close();
            old->valid = false;
        }
        warn("QSqlDatabasePrivate::addDatabase: duplicate connection name '" + name.toStdString() +
             "', old connection removed.");
    }
    r.connections.emplace(name, db);
    return db;
}

std::shared_ptr<qtwrapper::SqlConnection> QSqlDatabase::defaultConnection()
{
    ConnectionRegistry &r = registry();
    std::lock_guard<std::mutex> locker(r.lock);
    auto it = r.connections.find(QString(defaultConnectionName));
    return it != r.connections.end() ? it->second.d : nullptr;
}

QSqlDatabase QSqlDatabase::database()
{
    QSqlDatabase db(defaultConnection());
    if (!db.d || !db.d->valid)
        return db;
    if (!db.isOpen() && !db.open()) {
        warn("QSqlDatabasePrivate::database: unable to open database: \"" +
             db.d->lastError.text().toStdString() + "\"");
    }
    return db;
}

void QSqlDatabase::setDatabaseName(const QString &name)
{
    if (d && d->valid)
        d->databaseName = name;
}

void QSqlDatabase::setHostName(const QString &host)
{
    if (d && d->valid)
        d->hostName = host;
}

QSqlQuery QSqlDatabase::exec(const QString &query) const
{
    QSqlQuery r(d);
    if (query.size() > 0) {
        r.exec(query);
        if (d)
            d->lastError = r.lastError();
    }
    return r;
}

bool QSqlDatabase::open()
{
    return d && d->open();
}

void QSqlDatabase::close()
{
    if (d)
        d->close();
}

bool QSqlDatabase::isOpen() const
{
    return d && d->isOpen();
}

// QSQLiteDriver::tables.
QStringList QSqlDatabase::tables(QSql::TableType type) const
{
    QStringList res;
    if (!isOpen())
        return res;

    const char *condition = nullptr;
    if ((type & QSql::Tables) && (type & QSql::Views))
        condition = "type='table' OR type='view'";
    else if (type & QSql::Tables)
        condition = "type='table'";
    else if (type & QSql::Views)
        condition = "type='view'";

    if (condition) {
        const std::string sql = std::string("SELECT name FROM sqlite_master WHERE ") + condition +
                                " UNION ALL SELECT name FROM sqlite_temp_master WHERE " + condition;
        sqlite3_stmt *stmt = nullptr;
        if (sqlite3_prepare_v2(d->access, sql.c_str(), -1, &stmt, nullptr) == SQLITE_OK) {
            while (sqlite3_step(stmt) == SQLITE_ROW) {
                const unsigned char *name = sqlite3_column_text(stmt, 0);
                res.append(QString(name ? reinterpret_cast<const char *>(name) : ""));
            }
        }
        sqlite3_finalize(stmt);
    }

    if (type & QSql::SystemTables) {
        // There are no internal tables beside this one.
        res.append(QString("sqlite_master"));
    }
    return res;
}
