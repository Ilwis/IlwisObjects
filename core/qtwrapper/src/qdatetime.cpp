#include "qdatetime.h"

#include "qdatastream.h"
#include "qdatetime_p.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>

namespace {

constexpr qint64 MSecsPerDay = 86400000;
constexpr qint64 JulianDayOfEpoch = 2440588; // 1970-01-01

// Division and modulo rounding towards negative infinity (Qt's qDiv / qMod).
constexpr qint64 floorDiv(qint64 a, qint64 b)
{
    return a >= 0 ? a / b : (a - b + 1) / b;
}
constexpr qint64 floorMod(qint64 a, qint64 b)
{
    return a - floorDiv(a, b) * b;
}

// QGregorianCalendar::leapTest: no year 0, so -1, -5, ... are leap years.
bool isLeapYear(int year)
{
    if (year < 1)
        ++year;
    return year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
}

// QGregorianCalendar::monthLength.
int monthLength(int month, int year)
{
    if (month < 1 || month > 12)
        return 0;
    if (month == 2)
        return isLeapYear(year) ? 29 : 28;
    return 30 | ((month & 1) ^ (month >> 3));
}

// QGregorianCalendar::julianFromParts.
bool julianFromParts(int year, int month, int day, qint64 &jd)
{
    if (year == 0 || day < 1 || day > monthLength(month, year))
        return false;
    if (year < 0)
        ++year;
    const int a = month < 3 ? 1 : 0;
    const qint64 y = qint64(year) + 4800 - a;
    const int m = month + 12 * a - 3;
    jd = day + floorDiv(153 * m + 2, 5) - 32045 + 365 * y + floorDiv(y, 4) - floorDiv(y, 100) + floorDiv(y, 400);
    return true;
}

struct YearMonthDay
{
    int year;
    int month;
    int day;
};

// QGregorianCalendar::partsFromJulian.
YearMonthDay partsFromJulian(qint64 jd)
{
    const qint64 a = jd + 32044;
    const qint64 b = floorDiv(4 * a + 3, 146097);
    const int c = static_cast<int>(a - floorDiv(146097 * b, 4));
    const int d = static_cast<int>(floorDiv(4 * c + 3, 1461));
    const int e = static_cast<int>(c - floorDiv(1461 * d, 4));
    const int m = static_cast<int>(floorDiv(5 * e + 2, 153));
    const int y = static_cast<int>(100 * b + d - 4800 + floorDiv(m, 10));
    return {y > 0 ? y : y - 1, static_cast<int>(m + 3 - 12 * floorDiv(m, 10)),
            static_cast<int>(e - floorDiv(153 * m + 2, 5) + 1)};
}

// The broken-down local time of t, from the C library; false if it cannot handle t.
bool localTime(std::time_t t, std::tm &out)
{
#ifdef _WIN32
    return localtime_s(&out, &t) == 0;
#else
    return localtime_r(&t, &out) != nullptr;
#endif
}

// The local date-time of t (seconds since the epoch) as milliseconds on a "naive" time line
// (local fields read as if they were UTC); false if the C library cannot handle t.
bool localNaiveMSecs(qint64 seconds, qint64 &naive)
{
    std::tm tm{};
    if (!localTime(static_cast<std::time_t>(seconds), tm))
        return false;
    qint64 jd = 0;
    julianFromParts(tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, jd);
    naive = (jd - JulianDayOfEpoch) * MSecsPerDay + (tm.tm_hour * 3600 + tm.tm_min * 60 + tm.tm_sec) * 1000LL;
    return true;
}

// Seconds the C library can convert on every platform (1970 ... 2999).
constexpr qint64 FirstHandledSecond = 0;
constexpr qint64 LastHandledSecond = 32503679999LL; // 2999-12-31 23:59:59 UTC

// The local UTC offset in milliseconds at a moment, taken at the nearest moment the C library
// can handle when it cannot handle this one.
qint64 localOffsetMSecs(qint64 msecs)
{
    qint64 seconds = floorDiv(msecs, 1000);
    qint64 naive = 0;
    if (!localNaiveMSecs(seconds, naive)) {
        seconds = std::clamp(seconds, FirstHandledSecond, LastHandledSecond);
        if (!localNaiveMSecs(seconds, naive))
            return 0;
    }
    return naive - seconds * 1000;
}

} // namespace

// ---- QDate ----

QDate::QDate(int y, int m, int d)
{
    qint64 j = 0;
    if (julianFromParts(y, m, d, j) && j >= minJd() && j <= maxJd())
        jd = j;
}

QDate QDate::fromJulianDay(qint64 jd)
{
    QDate date;
    if (jd >= minJd() && jd <= maxJd())
        date.jd = jd;
    return date;
}

int QDate::year() const
{
    return isValid() ? partsFromJulian(jd).year : 0;
}

int QDate::month() const
{
    return isValid() ? partsFromJulian(jd).month : 0;
}

int QDate::day() const
{
    return isValid() ? partsFromJulian(jd).day : 0;
}

int QDate::dayOfWeek() const
{
    return isValid() ? static_cast<int>(floorMod(jd, 7)) + 1 : 0;
}

int QDate::dayOfYear() const
{
    if (!isValid())
        return 0;
    qint64 first = 0;
    julianFromParts(year(), 1, 1, first);
    return static_cast<int>(jd - first + 1);
}

// The Thursday of the same week determines the ISO week, as in Qt.
int QDate::weekNumber(int *yearNumber) const
{
    if (!isValid())
        return 0;
    const QDate thursday = fromJulianDay(jd + 4 - dayOfWeek());
    if (yearNumber)
        *yearNumber = thursday.year();
    return (thursday.dayOfYear() + 6) / 7;
}

// ---- QTime ----

QTime::QTime(int h, int m, int s, int ms)
{
    if (unsigned(h) < 24 && unsigned(m) < 60 && unsigned(s) < 60 && unsigned(ms) < 1000)
        mds = ((h * 60 + m) * 60 + s) * 1000 + ms;
}

// ---- QDateTime ----

QDateTime::QDateTime(const QDate &date) : QDateTime(date, QTime(0, 0))
{
}

QDateTime::QDateTime(const QDate &date, const QTime &time) : m_date(date), m_time(time)
{
    if (m_date.isValid() && !m_time.isValid())
        m_time = QTime(0, 0);
}

void QDateTime::setDate(const QDate &date)
{
    *this = QDateTime(date, m_time);
}

void QDateTime::setTime(const QTime &time)
{
    *this = QDateTime(m_date, time);
}

// Local time to a moment: mktime as Qt's qt_mktime; outside what it handles, the offset of the
// nearest moment it does handle.
qint64 QDateTime::toMSecsSinceEpoch() const
{
    if (!isValid())
        return 0;
    const qint64 naive = (m_date.toJulianDay() - JulianDayOfEpoch) * MSecsPerDay + m_time.mds;
    std::tm tm{};
    tm.tm_year = m_date.year() - 1900;
    tm.tm_mon = m_date.month() - 1;
    tm.tm_mday = m_date.day();
    tm.tm_hour = m_time.hour();
    tm.tm_min = m_time.minute();
    tm.tm_sec = m_time.second();
    tm.tm_isdst = -1;
    const bool inRange = naive >= (FirstHandledSecond - 86400) * 1000 && naive <= (LastHandledSecond + 86400) * 1000;
    if (inRange) {
        const std::time_t t = std::mktime(&tm);
        if (t != static_cast<std::time_t>(-1))
            return static_cast<qint64>(t) * 1000 + m_time.msec();
    }
    return naive - localOffsetMSecs(naive);
}

uint QDateTime::toTime_t() const
{
    if (!isValid())
        return uint(-1);
    const qint64 seconds = toMSecsSinceEpoch() / 1000; // truncated, as in Qt
    if (static_cast<quint64>(seconds) >= 0xFFFFFFFFULL)
        return uint(-1);
    return static_cast<uint>(seconds);
}

QDateTime QDateTime::fromMSecsSinceEpoch(qint64 msecs)
{
    const qint64 local = msecs + localOffsetMSecs(msecs);
    const qint64 day = floorDiv(local, MSecsPerDay);
    QDateTime dt;
    dt.m_date = QDate::fromJulianDay(JulianDayOfEpoch + day);
    dt.m_time.mds = static_cast<int>(local - day * MSecsPerDay);
    if (!dt.m_date.isValid())
        dt.m_time = QTime();
    return dt;
}

qint64 QDateTime::currentMSecsSinceEpoch()
{
    using namespace std::chrono;
    return duration_cast<milliseconds>(system_clock::now().time_since_epoch()).count();
}

QDateTime QDateTime::currentDateTime()
{
    return fromMSecsSinceEpoch(currentMSecsSinceEpoch());
}

// QDateTime::toString(Qt::TextDate) for Qt::LocalTime: "ddd MMM d hh:mm:ss yyyy".
QString QDateTime::toString() const
{
    if (!isValid())
        return QString();
    static const char *const days[] = {"Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun"};
    static const char *const months[] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                         "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    char buf[80];
    std::snprintf(buf, sizeof buf, "%s %s %d %02d:%02d:%02d %d", days[m_date.dayOfWeek() - 1],
                  months[m_date.month() - 1], m_date.day(), m_time.hour(), m_time.minute(),
                  m_time.second(), m_date.year());
    return QString(buf);
}

// ---- ISO text (for QVariant) ----

// QDate::toString(Qt::ISODate): "yyyy-MM-dd", empty outside the years 0 ... 9999.
QString qtwrapper::isoDateString(const QDate &date)
{
    const int y = date.year();
    if (!date.isValid() || y < 0 || y > 9999)
        return QString();
    char buf[16];
    std::snprintf(buf, sizeof buf, "%04d-%02d-%02d", y, date.month(), date.day());
    return QString(buf);
}

// QTime::toString(Qt::ISODateWithMs): "hh:mm:ss.zzz".
QString qtwrapper::isoTimeString(const QTime &time)
{
    if (!time.isValid())
        return QString();
    char buf[16];
    std::snprintf(buf, sizeof buf, "%02d:%02d:%02d.%03d", time.hour(), time.minute(), time.second(), time.msec());
    return QString(buf);
}

// QDateTime::toString(Qt::ISODateWithMs) for local time: date 'T' time, no offset.
QString qtwrapper::isoDateTimeString(const QDateTime &dateTime)
{
    if (!dateTime.isValid())
        return QString();
    const QString date = isoDateString(dateTime.date());
    if (date.isEmpty())
        return QString();
    return date + QChar(u'T') + isoTimeString(dateTime.time());
}

// ---- QDataStream ----

QDataStream &operator<<(QDataStream &out, const QDate &date)
{
    if (out.version() < QDataStream::Qt_5_0)
        return out << quint32(date.toJulianDay());
    return out << qint64(date.toJulianDay());
}

QDataStream &operator>>(QDataStream &in, QDate &date)
{
    if (in.version() < QDataStream::Qt_5_0) {
        quint32 jd = 0;
        in >> jd;
        // Older versions consider 0 an invalid jd.
        date.jd = jd != 0 ? qint64(jd) : QDate::nullJd();
    } else {
        qint64 jd = 0;
        in >> jd;
        date.jd = jd;
    }
    return in;
}

QDataStream &operator<<(QDataStream &out, const QTime &time)
{
    return out << quint32(time.mds); // a null time as 0xFFFFFFFF
}

QDataStream &operator>>(QDataStream &in, QTime &time)
{
    quint32 ds = 0;
    in >> ds;
    time.mds = static_cast<int>(ds);
    return in;
}

QDataStream &operator<<(QDataStream &out, const QDateTime &dateTime)
{
    return out << dateTime.date() << dateTime.time() << qint8(0); // Qt::LocalTime
}

QDataStream &operator>>(QDataStream &in, QDateTime &dateTime)
{
    QDate date;
    QTime time;
    qint8 spec = 0;
    in >> date >> time >> spec;
    switch (spec) {
    case 0: // Qt::LocalTime
        dateTime = QDateTime(date, time);
        break;
    case 1: // Qt::UTC
    case 2: { // Qt::OffsetFromUTC
        qint32 offset = 0;
        if (spec == 2)
            in >> offset;
        const QDateTime naive(date, time);
        if (!naive.isValid()) {
            dateTime = QDateTime();
            break;
        }
        const qint64 msecs = (date.toJulianDay() - JulianDayOfEpoch) * MSecsPerDay + time.msec() +
                             (time.hour() * 3600 + time.minute() * 60 + time.second()) * 1000LL - offset * 1000LL;
        dateTime = QDateTime::fromMSecsSinceEpoch(msecs);
        break;
    }
    default: // Qt::TimeZone: a QTimeZone follows, which this wrapper cannot read
        dateTime = QDateTime();
        in.setStatus(QDataStream::ReadCorruptData);
        break;
    }
    return in;
}
