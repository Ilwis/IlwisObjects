#pragma once
// IWYU pragma: private, include <QSqlDatabase>

#include "qglobal.h"
#include "qstringlist.h"
#include "qtsqlglobal.h"

#include <memory>

class QSqlQuery;
class QString;

namespace qtwrapper {
struct SqlConnection;
}

// The subset of Qt 5.12's QSqlDatabase used by IlwisObjects, for SQLite only (the "QSQLITE"
// driver, built on the bundled SQLite 3.43.2).
//
// As in Qt, a QSqlDatabase is a handle to a connection: copies share the connection, its settings
// and its open state, and the connection is closed when the last handle goes. addDatabase()
// registers the connection under Qt's default connection name; the registry keeps a handle, so
// the connection stays until the program ends or another addDatabase() replaces it.
//
// Not in this subset: lastError(), connection names other than the default, and Qt's check that
// a connection is used from the thread that created it.
class KERNELSHARED_EXPORT QSqlDatabase
{
public:
    // An invalid database: it cannot be opened and ignores its settings.
    QSqlDatabase() = default;
    QSqlDatabase(const QSqlDatabase &other) = default;
    QSqlDatabase &operator=(const QSqlDatabase &other) = default;
    ~QSqlDatabase() = default;

    // A new connection of the given driver type, registered as the default connection. Only
    // "QSQLITE" is available; any other type gives an invalid database (with a warning on stderr,
    // as Qt does). An earlier default connection is removed from the registry, with a warning;
    // if handles to it are still in use, it is closed and those handles become invalid.
    static QSqlDatabase addDatabase(const QString &type);
    // The default connection, opened if it is not open yet (a warning on stderr if that fails);
    // an invalid database if there is none.
    static QSqlDatabase database();

    // The SQLite file to open; ":memory:" gives a private in-memory database and an empty name a
    // private temporary one. Takes effect at the next open(). Ignored by an invalid database.
    void setDatabaseName(const QString &name);
    // Stored but not used, as by Qt's SQLite driver.
    void setHostName(const QString &host);

    // Opens the connection (closing it first if it is open), creating the file if needed, as Qt's
    // SQLite driver does: read-write, private cache, 5 s busy timeout. False if SQLite cannot
    // open it, or for an invalid database.
    bool open();
    void close();
    bool isOpen() const;

    // Runs query on this connection (QSqlQuery::exec) and returns the query, positioned before
    // its first row; an empty query is not run. Include <QSqlQuery> to use the result.
    QSqlQuery exec(const QString &query = QString()) const;

    // The names of the tables and/or views (and with SystemTables "sqlite_master"), including
    // temporary ones; empty if the connection is not open.
    QStringList tables(QSql::TableType type = QSql::Tables) const;

private:
    friend class QSqlQuery;
    explicit QSqlDatabase(std::shared_ptr<qtwrapper::SqlConnection> connection);
    // The registered default connection, not opened; null if there is none.
    static std::shared_ptr<qtwrapper::SqlConnection> defaultConnection();

    // Null for a default-constructed database.
    std::shared_ptr<qtwrapper::SqlConnection> d;
};
