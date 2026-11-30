#pragma once
// IWYU pragma: private, include <QDateTime>

#include "qglobal.h"
#include "qstring.h"

#include <cstdint>
#include <limits>

class QDataStream;
class QDateTime;
class QFileInfo;

// The subset of Qt 5.12's QDate used by IlwisObjects: a day in the proleptic Gregorian calendar,
// stored as a Julian day number, as in Qt. There is no year 0 (year -1 is 1 BC), as in Qt.
// Default constructed it is null (invalid).
class KERNELSHARED_EXPORT QDate
{
public:
    constexpr QDate() = default;
    // Invalid (null) unless year/month/day is a real date.
    QDate(int y, int m, int d);

    bool isValid() const { return jd >= minJd() && jd <= maxJd(); }
    bool isNull() const { return !isValid(); }

    // 0 for an invalid date.
    int year() const;
    int month() const;
    int day() const;
    // 1 (Monday) ... 7 (Sunday); 0 for an invalid date.
    int dayOfWeek() const;
    // 1 for January 1st; 0 for an invalid date.
    int dayOfYear() const;
    // The ISO 8601 week (1 ... 53); the week's year (which can differ around New Year) goes into
    // yearNumber if given. 0 for an invalid date.
    int weekNumber(int *yearNumber = nullptr) const;
    // The Julian day number (Qt's nullJd, the lowest qint64, for an invalid date).
    qint64 toJulianDay() const { return jd; }

    friend bool operator==(const QDate &a, const QDate &b) { return a.jd == b.jd; }
    friend bool operator!=(const QDate &a, const QDate &b) { return a.jd != b.jd; }
    friend bool operator<(const QDate &a, const QDate &b) { return a.jd < b.jd; }

private:
    friend class QDateTime;
    friend KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QDate &date);

    static constexpr qint64 nullJd() { return (std::numeric_limits<qint64>::min)(); }
    static constexpr qint64 minJd() { return -784350574879LL; }
    static constexpr qint64 maxJd() { return 784354017364LL; }
    static QDate fromJulianDay(qint64 jd);

    qint64 jd = nullJd();
};

// The subset of Qt 5.12's QTime used by IlwisObjects: a time of day with milliseconds, stored as
// milliseconds since midnight, as in Qt. Default constructed it is null (invalid).
class KERNELSHARED_EXPORT QTime
{
public:
    constexpr QTime() = default;
    // Invalid (null) unless 0 <= h < 24, 0 <= m < 60, 0 <= s < 60 and 0 <= ms < 1000.
    QTime(int h, int m, int s = 0, int ms = 0);

    bool isValid() const { return mds >= 0 && mds < 86400000; }
    bool isNull() const { return mds == NullTime; }

    // -1 for an invalid time.
    int hour() const { return isValid() ? mds / 3600000 : -1; }
    int minute() const { return isValid() ? (mds % 3600000) / 60000 : -1; }
    int second() const { return isValid() ? (mds / 1000) % 60 : -1; }
    int msec() const { return isValid() ? mds % 1000 : -1; }

    friend bool operator==(const QTime &a, const QTime &b) { return a.mds == b.mds; }
    friend bool operator!=(const QTime &a, const QTime &b) { return a.mds != b.mds; }
    friend bool operator<(const QTime &a, const QTime &b) { return a.mds < b.mds; }

private:
    friend class QDateTime;
    friend KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QTime &time);
    friend KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QTime &time);

    static constexpr int NullTime = -1;
    int mds = NullTime;
};

// The subset of Qt 5.12's QDateTime used by IlwisObjects: a date and time in local time (Qt's
// Qt::LocalTime, the only time spec here). Default constructed it is invalid.
//
// Conversions between local time and moments (msecs since the epoch) use the C library's
// localtime/mktime, as Qt does. Differences from Qt: a local time in a daylight-saving gap stays
// valid as given (Qt marks it invalid); for moments the C library cannot handle (on Windows before
// 1970 or after 3000) the UTC offset of the nearest year it can handle is used.
class KERNELSHARED_EXPORT QDateTime
{
public:
    QDateTime() = default;
    // date at 00:00:00.
    explicit QDateTime(const QDate &date);
    // As in Qt, a valid date with an invalid time gets 00:00:00.
    QDateTime(const QDate &date, const QTime &time);

    // Valid when both the date and the time are.
    bool isValid() const { return m_date.isValid() && m_time.isValid(); }
    bool isNull() const { return m_date.isNull() && m_time.isNull(); }

    QDate date() const { return m_date; }
    QTime time() const { return m_time; }
    // As in Qt, setting a valid date on a date-time without a valid time gives 00:00:00.
    void setDate(const QDate &date);
    void setTime(const QTime &time);

    // Seconds since 1970-01-01 00:00 UTC; as in Qt (uint)-1 for an invalid date-time or one
    // outside 1970 ... 2106.
    uint toTime_t() const;
    // Milliseconds since 1970-01-01 00:00 UTC (0 for an invalid date-time).
    qint64 toMSecsSinceEpoch() const;

    // Qt::TextDate in local time, e.g. "Wed Nov 5 10:12:34 2026" (no milliseconds, no time
    // zone); empty for an invalid QDateTime. Difference from Qt: the day and month names are
    // always English (Qt uses the system locale's short names).
    QString toString() const;

    static QDateTime currentDateTime();
    static qint64 currentMSecsSinceEpoch();

    friend bool operator==(const QDateTime &a, const QDateTime &b)
    {
        return a.m_date == b.m_date && a.m_time == b.m_time;
    }
    friend bool operator!=(const QDateTime &a, const QDateTime &b) { return !(a == b); }
    friend bool operator<(const QDateTime &a, const QDateTime &b)
    {
        return a.m_date < b.m_date || (a.m_date == b.m_date && a.m_time < b.m_time);
    }

private:
    friend class QFileInfo;
    friend KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QDateTime &dateTime);
    // The local date-time of a moment given as milliseconds since 1970-01-01 00:00 UTC.
    static QDateTime fromMSecsSinceEpoch(qint64 msecs);

    QDate m_date;
    QTime m_time;
};

// As in Qt (stream versions from Qt_5_2): a QDate as its Julian day (qint64), a QTime as
// milliseconds since midnight (quint32, 0xFFFFFFFF when null), a QDateTime as date, time and
// its time spec (qint8, 0 = local time). A QDateTime read with another time spec (UTC, an
// offset or a time zone) is converted to local time.
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QDate &date);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QDate &date);
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QTime &time);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QTime &time);
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QDateTime &dateTime);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QDateTime &dateTime);
