#include "qsqlquery.h"

#include "qdatetime_p.h"
#include "qsqldatabase_p.h"
#include "qstring_p.h"

#include <sqlite3.h>

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <string>

namespace {

void warn(const std::string &message)
{
    std::fprintf(stderr, "%s\n", message.c_str());
}

QString withoutQuotes(const char *text)
{
    QString s(text ? text : "");
    s.remove(QString("\""));
    return s;
}

} // namespace

namespace qtwrapper {

SqlResult::SqlResult(const std::shared_ptr<SqlConnection> &c) : connection(c)
{
    if (c)
        c->results.push_back(this);
}

SqlResult::~SqlResult()
{
    if (auto c = connection.lock()) {
        auto &list = c->results;
        list.erase(std::remove(list.begin(), list.end(), this), list.end());
    }
    finalize();
}

void SqlResult::finalize()
{
    if (!stmt)
        return;
    sqlite3_finalize(stmt);
    stmt = nullptr;
}

void SqlResult::cleanup()
{
    finalize();
    columns.fields.clear();
    skippedStatus = false;
    skipRow = false;
    at = BeforeFirstRow;
    active = false;
    row.clear();
}

// Qt's qMakeError: SQLite's message for the connection, and the result code.
QSqlError SqlResult::makeError(const QString &description, QSqlError::ErrorType type, int code) const
{
    auto c = connection.lock();
    const char *message = (c && c->access) ? sqlite3_errmsg(c->access) : sqlite3_errstr(code);
    return QSqlError(description, QString(message), type, QString(std::to_string(code)));
}

void SqlResult::initColumns(bool emptyResultset)
{
    (void)emptyResultset; // Qt only records SQLite's storage class of the first row.
    const int nCols = sqlite3_column_count(stmt);
    if (nCols <= 0)
        return;
    for (int i = 0; i < nCols; ++i) {
        QSqlRecord::Field field;
        field.name = withoutQuotes(sqlite3_column_name(stmt, i));
        field.tableName = withoutQuotes(sqlite3_column_table_name(stmt, i));
        columns.fields.push_back(field);
    }
}

bool SqlResult::fetchNext(std::vector<QVariant> &values, bool initialFetch)
{
    if (skipRow) {
        // Already fetched by exec().
        skipRow = false;
        values = firstRow;
        return skippedStatus;
    }
    skipRow = initialFetch;
    if (initialFetch) {
        firstRow.clear();
        firstRow.resize(std::size_t(std::max(0, sqlite3_column_count(stmt))));
    }
    if (!stmt) {
        lastError = QSqlError(QString("Unable to fetch row"), QString("No query"),
                              QSqlError::ConnectionError, QString());
        at = AfterLastRow;
        return false;
    }

    int res = sqlite3_step(stmt);
    switch (res) {
    case SQLITE_ROW: {
        if (columns.fields.empty())
            initColumns(false);
        const std::size_t count = columns.fields.size();
        values.resize(count);
        for (std::size_t i = 0; i < count; ++i) {
            const int col = int(i);
            switch (sqlite3_column_type(stmt, col)) {
            case SQLITE_BLOB: {
                const auto *data = static_cast<const std::byte *>(sqlite3_column_blob(stmt, col));
                const int size = sqlite3_column_bytes(stmt, col);
                values[i] = QVariant(std::vector<std::byte>(data, data + size));
                break;
            }
            case SQLITE_INTEGER:
                values[i] = QVariant(qlonglong(sqlite3_column_int64(stmt, col)));
                break;
            case SQLITE_FLOAT:
                values[i] = QVariant(sqlite3_column_double(stmt, col));
                break;
            case SQLITE_NULL:
                // Qt: QVariant(QVariant::String), a null string.
                values[i] = QVariant(QString());
                break;
            default: {
                const auto *text = reinterpret_cast<const char *>(sqlite3_column_text(stmt, col));
                const int size = sqlite3_column_bytes(stmt, col);
                values[i] = QVariant(QString(std::string(text ? text : "", std::size_t(size))));
                break;
            }
            }
        }
        return true;
    }
    case SQLITE_DONE:
        if (columns.fields.empty())
            initColumns(true);
        at = AfterLastRow;
        sqlite3_reset(stmt);
        return false;
    case SQLITE_CONSTRAINT:
    case SQLITE_ERROR:
        // SQLITE_ERROR is a generic code; sqlite3_reset() gives the specific one.
        res = sqlite3_reset(stmt);
        lastError = makeError(QString("Unable to fetch row"), QSqlError::ConnectionError, res);
        at = AfterLastRow;
        return false;
    default:
        lastError = makeError(QString("Unable to fetch row"), QSqlError::ConnectionError, res);
        sqlite3_reset(stmt);
        at = AfterLastRow;
        return false;
    }
}

bool SqlResult::reset(const QString &query)
{
    if (!prepare(query))
        return false;
    return exec();
}

void SqlResult::clearBindings()
{
    values.clear();
    indexes.clear();
}

namespace {

// Qt's qIsAlnum for placeholder names: ASCII letters, digits and '_'.
bool isPlaceholderChar(QChar ch)
{
    const unsigned u = ch.unicode();
    return u - 'a' < 26 || u - 'A' < 26 || u - '0' < 10 || u == '_';
}

} // namespace

// QSqlResult::savePrepare with QSqlResultPrivate::namedToPositionalBinding: the occurrences of
// ":name" outside quotes ('...', "...", `...`, [...]) are numbered; SQLite takes the named
// placeholders as they are.
bool SqlResult::savePrepare(const QString &query)
{
    clearBindings();
    char16_t closingQuote = 0; // 0: not inside quotes
    int count = 0;
    const int n = query.size();
    for (int i = 0; i < n;) {
        const QChar ch = query[i];
        if (closingQuote != 0) {
            if (ch.unicode() == closingQuote) {
                if (closingQuote == u']' && i + 1 < n && query[i + 1].unicode() == closingQuote)
                    ++i; // "]]" inside [...]: stays open
                else
                    closingQuote = 0;
            }
            ++i;
        } else if (ch == QChar(u':') && (i == 0 || query[i - 1] != QChar(u':')) && i + 1 < n &&
                   isPlaceholderChar(query[i + 1])) {
            int pos = i + 2;
            while (pos < n && isPlaceholderChar(query[pos]))
                ++pos;
            indexes[query.mid(i, pos - i)].push_back(count++);
            i = pos;
        } else {
            if (ch == QChar(u'\'') || ch == QChar(u'"') || ch == QChar(u'`'))
                closingQuote = static_cast<char16_t>(ch.unicode());
            else if (ch == QChar(u'['))
                closingQuote = u']';
            ++i;
        }
    }
    values.resize(static_cast<std::size_t>(count));
    return prepare(query);
}

void SqlResult::bindValue(const QString &placeholder, const QVariant &value)
{
    const auto it = indexes.find(placeholder);
    if (it == indexes.end())
        return; // Qt ignores an unknown placeholder
    for (int idx : it->second) {
        if (static_cast<int>(values.size()) <= idx)
            values.resize(static_cast<std::size_t>(idx) + 1);
        values[static_cast<std::size_t>(idx)] = value;
    }
}

bool SqlResult::prepare(const QString &query)
{
    // QSQLiteResult::prepare.
    auto c = connection.lock();
    if (!c || !c->isOpen())
        return false;
    cleanup();
    select = false;

    const std::string sql = query.toStdString();
    const char *tail = nullptr;
    int res = sqlite3_prepare_v2(c->access, sql.c_str(), int(sql.size()) + 1, &stmt, &tail);
    if (res != SQLITE_OK) {
        lastError = makeError(QString("Unable to execute statement"), QSqlError::StatementError, res);
        finalize();
        return false;
    }
    if (tail) {
        const QString rest(tail);
        const bool onlySpace = std::all_of(rest.begin(), rest.end(),
                                           [](QChar ch) { return isSpaceChar(char16_t(ch.unicode())); });
        if (!onlySpace) {
            lastError = makeError(QString("Unable to execute multiple statements at a time"),
                                  QSqlError::StatementError, SQLITE_MISUSE);
            finalize();
            return false;
        }
    }
    return true;
}

namespace {

// QSQLiteResult::exec's binding of one value, by its type as in Qt 5.12: int and bool as
// integers, double as real, uint and qlonglong as 64-bit integers, a byte array as a blob, a date-
// time / time as ISO text, everything else (also qulonglong) as its toString() text. An invalid
// variant (and a null date or time) is NULL. Difference from Qt: an empty QString binds as ''
// (Qt binds a null QString() as NULL and only "" as ''; this QString has no separate null state).
int bindOne(sqlite3_stmt *stmt, int pos, const QVariant &value)
{
    const std::string type = value.typeName();
    if (!value.isValid() || (type != "QString" && type != "QByteArray" && value.isNull()))
        return sqlite3_bind_null(stmt, pos);
    if (type == "QByteArray") {
        const std::vector<std::byte> bytes = value.value<std::vector<std::byte>>();
        if (bytes.empty())
            return sqlite3_bind_zeroblob(stmt, pos, 0);
        return sqlite3_bind_blob(stmt, pos, bytes.data(), static_cast<int>(bytes.size()), SQLITE_TRANSIENT);
    }
    if (type == "int" || type == "bool")
        return sqlite3_bind_int(stmt, pos, value.toInt());
    if (type == "double")
        return sqlite3_bind_double(stmt, pos, value.toDouble());
    if (type == "uint" || type == "qlonglong")
        return sqlite3_bind_int64(stmt, pos, value.toLongLong());
    std::string text;
    if (type == "QDateTime")
        text = isoDateTimeString(value.toDateTime()).toStdString();
    else if (type == "QTime")
        text = isoTimeString(value.toTime()).toStdString();
    else
        text = value.toString().toStdString();
    return sqlite3_bind_text(stmt, pos, text.c_str(), static_cast<int>(text.size()), SQLITE_TRANSIENT);
}

} // namespace

bool SqlResult::exec()
{
    // QSQLiteResult::exec.
    std::vector<QVariant> bound = values;
    skippedStatus = false;
    skipRow = false;
    columns.fields.clear();
    row.clear();
    lastError = QSqlError();
    int res = sqlite3_reset(stmt);
    if (res != SQLITE_OK) {
        lastError = makeError(QString("Unable to reset statement"), QSqlError::StatementError, res);
        finalize();
        return false;
    }

    const int paramCount = sqlite3_bind_parameter_count(stmt);
    bool paramCountIsValid = paramCount == static_cast<int>(bound.size());
    // A named placeholder used more than once is one SQLite parameter: keep one value per name.
    if (paramCount >= 1 && paramCount < static_cast<int>(bound.size())) {
        std::size_t bindParamCount = 0;
        for (const auto &entry : indexes)
            bindParamCount += entry.second.size();
        paramCountIsValid = bindParamCount == bound.size();
        std::vector<QVariant> pruned;
        std::vector<int> handled;
        for (int i = 0, current = 0; i < static_cast<int>(bound.size()); ++i) {
            if (std::find(handled.begin(), handled.end(), i) != handled.end())
                continue;
            const char *name = sqlite3_bind_parameter_name(stmt, current + 1);
            if (!name) {
                paramCountIsValid = false;
                continue;
            }
            const auto it = indexes.find(QString(name));
            if (it == indexes.end() || it->second.empty()) {
                paramCountIsValid = false;
                continue;
            }
            handled.insert(handled.end(), it->second.begin(), it->second.end());
            pruned.push_back(bound[static_cast<std::size_t>(it->second.front())]);
            ++current;
        }
        bound = std::move(pruned);
    }
    if (!paramCountIsValid) {
        lastError = QSqlError(QString("Parameter count mismatch"), QString(), QSqlError::StatementError, QString());
        return false;
    }
    for (int i = 0; i < paramCount; ++i) {
        res = bindOne(stmt, i + 1, bound[static_cast<std::size_t>(i)]);
        if (res != SQLITE_OK) {
            lastError = makeError(QString("Unable to bind parameters"), QSqlError::StatementError, res);
            finalize();
            return false;
        }
    }

    skippedStatus = fetchNext(firstRow, true);
    if (lastError.isValid()) {
        select = false;
        active = false;
        return false;
    }
    select = !columns.fields.empty();
    active = true;
    return true;
}

// QSqlCachedResult::fetchFirst, for a forward-moving query.
bool SqlResult::fetchFirst()
{
    if (!fetchNext(row, false))
        return false;
    at = 0;
    return true;
}

// QSqlCachedResult::fetchNext.
bool SqlResult::fetchNext()
{
    if (!fetchNext(row, false))
        return false;
    ++at;
    return true;
}

} // namespace qtwrapper

QSqlQuery::QSqlQuery(const std::shared_ptr<qtwrapper::SqlConnection> &connection)
    : d(std::make_shared<qtwrapper::SqlResult>(connection))
{
}

// Qt's qInit: an invalid db is replaced by the default connection (not opened).
QSqlQuery::QSqlQuery(QSqlDatabase db)
{
    std::shared_ptr<qtwrapper::SqlConnection> connection = db.d;
    if (!connection || !connection->valid)
        connection = QSqlDatabase::defaultConnection();
    if (connection && !connection->valid)
        connection.reset();
    d = std::make_shared<qtwrapper::SqlResult>(connection);
}

bool QSqlQuery::isActive() const
{
    return d->active;
}

bool QSqlQuery::exec(const QString &query)
{
    auto connection = d->connection.lock();
    if (!connection || !connection->valid) {
        warn("QSqlQuery::exec: called before driver has been set up");
        return false;
    }
    if (d.use_count() != 1) {
        // Shared with a copy: continue on a fresh result.
        d = std::make_shared<qtwrapper::SqlResult>(connection);
    } else {
        d->cleanup();
        d->clearBindings(); // QSqlResult::clear
        d->lastError = QSqlError();
    }
    if (!connection->isOpen()) {
        warn("QSqlQuery::exec: database not open");
        return false;
    }
    if (query.size() == 0) {
        warn("QSqlQuery::exec: empty query");
        return false;
    }
    return d->reset(query);
}

bool QSqlQuery::prepare(const QString &query)
{
    auto connection = d->connection.lock();
    if (d.use_count() != 1) {
        d = std::make_shared<qtwrapper::SqlResult>(connection);
    } else {
        d->active = false;
        d->lastError = QSqlError();
        d->at = qtwrapper::SqlResult::BeforeFirstRow;
    }
    if (!connection || !connection->valid) {
        warn("QSqlQuery::prepare: no driver");
        return false;
    }
    if (!connection->isOpen()) {
        warn("QSqlQuery::prepare: database not open");
        return false;
    }
    if (query.size() == 0) {
        warn("QSqlQuery::prepare: empty query");
        return false;
    }
    return d->savePrepare(query);
}

void QSqlQuery::bindValue(const QString &placeholder, const QVariant &val, QSql::ParamType paramType)
{
    (void)paramType; // SQLite has only input parameters
    d->bindValue(placeholder, val);
}

bool QSqlQuery::exec()
{
    d->lastError = QSqlError();
    return d->exec();
}

void QSqlQuery::clear()
{
    d = std::make_shared<qtwrapper::SqlResult>(d->connection.lock());
}

bool QSqlQuery::next()
{
    if (!d->select || !d->active)
        return false;
    switch (d->at) {
    case qtwrapper::SqlResult::BeforeFirstRow:
        return d->fetchFirst();
    case qtwrapper::SqlResult::AfterLastRow:
        return false;
    default:
        if (!d->fetchNext()) {
            d->at = qtwrapper::SqlResult::AfterLastRow;
            return false;
        }
        return true;
    }
}

bool QSqlQuery::isValid() const
{
    return d->at != qtwrapper::SqlResult::BeforeFirstRow &&
           d->at != qtwrapper::SqlResult::AfterLastRow;
}

QVariant QSqlQuery::value(int index) const
{
    if (isActive() && isValid() && index > -1) {
        // QSqlCachedResult::data: invalid for a column that does not exist.
        if (index >= int(d->row.size()))
            return QVariant();
        return d->row[std::size_t(index)];
    }
    warn("QSqlQuery::value: not positioned on a valid record");
    return QVariant();
}

QVariant QSqlQuery::value(const QString &name) const
{
    // QSQLiteResult::record: the columns only for an active SELECT.
    const int index = (d->active && d->select) ? d->columns.indexOf(name) : -1;
    if (index > -1)
        return value(index);
    warn("QSqlQuery::value: unknown field name '" + name.toStdString() + "'");
    return QVariant();
}

QSqlRecord QSqlQuery::record() const
{
    if (!d->active || !d->select)
        return QSqlRecord();
    QSqlRecord rec = d->columns;
    if (isValid()) {
        for (std::size_t i = 0; i < rec.fields.size(); ++i)
            rec.fields[i].value = value(int(i));
    }
    return rec;
}

QSqlError QSqlQuery::lastError() const
{
    return d->lastError;
}
