/*IlwisObjects is a framework for analysis, processing and visualization of remote sensing and gis data
Copyright (C) 2018  52n North

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.*/

#include <QDataStream>
#include <QDateTime>        // QDateTime, QDate, QTime
#include <QStringList>
#include <climits>          // INT_MAX
#include <cmath>            // floor
#include <cstdlib>          // abs
#include <ctime>            // mktime, localtime, gmtime
#include "kernelmessages.h" // ERROR2, ERR_COULD_NOT_CONVERT_2
#include "domain.h"         // Domain::ilwType
#include "juliantime.h"

#define YEARDAYS 365.25
#define BIGTIME 1e150
#define NOTIME 1e15

using namespace Ilwis;

const double minDeltaTime = 1e-8;

// ISO 8601 year: at least 4 digits, a minus sign before BC years (-0001 is 1 BC)
static QString yearText(int year) {
    QString digits = QString("%1").arg(std::abs(year), 4, 10, QLatin1Char('0'));
    return year < 0 ? "-" + digits : digits;
}

Time::Time()
{
    _julianday = rUNDEF;
    _valid = false;
    _valuetype = itUNKNOWN;
}


void Time::checkDate(int year, int month, int day){
    if (_valid){
        if ( month >= 1 && month <= 12){ //if valid month
            if ( day >= 1 && day <= 31) { //if valid day of month
                if ( month == 2) { //if February
                    if ( isLeapYear(year) ){ // if leap year
                        if ( day > 29 ) // and dy == 30,31
                            _valid = false;
                    }else if ( day > 28 )  // if not leap year and dy == 29,30,31
                        _valid = false;
                }else if ( day == 31){
                    if (month == 4 || month == 6 || month == 9 || month == 11)// April, June, September, November
                        _valid = false;
                    // January, March, May, July, August, October, December
                }
            } else _valid = false;
        } else _valid = false;
    }
}

void Time::checkTime(int hour, int minute, double seconds){
    if(_valid){
        if ( hour < 0 || hour > 23)
            _valid = false;
        else if ( minute < 0 || minute > 59)
            _valid = false;
        else if ( seconds < 0.0 || seconds >= 60.0)
            _valid = false;
    }
}


Time::Time(int year, int month, int day, int hour, int minute, double seconds){
    _valuetype = itDATETIME;

    _valid = true;
    checkDate(year, month, day);
    checkTime(hour, minute, seconds);

    if ( _valid)
        _julianday = gregorianToJulian(year, month, day, hour, minute, seconds);
    else
        _julianday = rUNDEF;
}

Time::Time(int hour, int minute, double seconds){
    _valuetype = itTIME;

    _valid = true;
    checkTime(hour, minute, seconds);

    if ( _valid)
        _julianday = gregorianToJulian(1900, 1, 1, hour, minute, seconds);
    else
        _julianday = rUNDEF;
}

Time::Time(int year, int month, int day){
    _valuetype = itDATE;

    _valid = true;
    checkDate(year, month, day);

    if ( _valid)
        _julianday = gregorianToJulian(year, month, day, 0, 0, 0);
    else
        _julianday = rUNDEF;
}

Time::Time(const time_t tmt){
    _valid = true;
    _julianday =rUNDEF;
    _valuetype = itDATETIME;
    struct tm *time = gmtime(&tmt);
    int year = time->tm_year + 1900;
    int month = time->tm_mon;
    int day = time->tm_mday;
    int hour = time->tm_hour;
    int minutes = time->tm_min;
    int seconds = time->tm_sec;
    _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
}

Time::Time(const QString& isoQString) {
    _valid = true;
    _julianday = rUNDEF;
    _valuetype = itUNKNOWN;
    setValue(isoQString);
}

Time::Time(const char *isostring) : Time(QString(isostring))
{

}

Time::Time(const QDateTime& time){
    _valid = true;
    int year = time.date().year();
    int month = time.date().month();
    int day = time.date().day();
    int hour = time.time().hour();
    int minutes = time.time().minute();
    double seconds = time.time().second();
    _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
    _valuetype = itDATETIME;

}

Time::Time(const QDate &date) : Time(QDateTime(date))
{

}

Time::Time(const QTime &tm) : Time(QString("%1:%2:%3").arg(tm.hour()).arg(tm.minute()).arg(tm.second()))
{

}

Time::Time(const Time &time)
{
    _julianday = time._julianday;
    _valid = time._valid;
    _valuetype = time._valuetype;
}

Time::Time(const QVariant& v) : _julianday(rUNDEF),_valuetype(itUNKNOWN){
    IlwisTypes type = Domain::ilwType(v);
    _valid = true;
    if ( type == itDOUBLE){
        _valuetype = itDATETIME;
        _julianday = v.toDouble();
    }else if ( hasType(type, itINTEGER)){
        _valuetype = itDATETIME;
        _julianday = v.toDouble();
    } else if ( hasType(type, itSTRING)){
        setValue(v.toString());
    } else if ( type == itDATE){
        *this = Time(v.value<QDate>());
    } else if ( type == itTIME){
        *this = Time(v.value<QTime>());
    } else if (type == itDATETIME){
        *this = Time(v.value<QDateTime>());
    } else{
        QString type = v.typeName();
        if ( type == "Ilwis::Time"){
            *this = v.value<Ilwis::Time>();
        }else{
            _valid = false;
            _julianday = rUNDEF;
            _valuetype = itUNKNOWN;
        }

    }
}

Time::~Time() = default;

Time::Time(double juliand, IlwisTypes tp) {
    _julianday = juliand;
    _valid = juliand != rUNDEF;
    _valuetype = tp;
}

Time::operator QDateTime() const{
    if ( abs(_julianday) > NOTIME)
        return QDateTime();

    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    QDateTime dt;
    dt.setDate(QDate(year,month, day));
    dt.setTime(QTime(hour,minutes,seconds));

    return dt;
}
time_t Time::toTime_t() const{
    if ( abs(_julianday) > NOTIME) {
        return (qint64) iUNDEF;
    }
    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);

    QDateTime t(QDate(year,month,day),QTime(hour,minutes,seconds));

    return t.toTime_t();
}

Time::operator double() const{
    return _julianday;
}

Time& Time::operator=(double t) {
    _julianday = t;
    _valid = _julianday != rUNDEF;
    return *this;
}

bool Time::isLeapYear(int year)  const{
    if ( year == iUNDEF && abs(_julianday) > NOTIME)
         return false;

     int month, day, hour, minutes;
     double seconds;

     if ( year == iUNDEF) {
         julianToGregorian(year,month,day,hour,minutes,seconds);
     }
     if ( year < 0)
         ++year; // historical to astronomical: 1 BC (-1) is year 0, a leap year
     if ( year <= 1582) // Julian calendar (1582 is no leap year in either)
         return year % 4 == 0;
     if((year % 4 == 0 && year % 100 != 0) || year % 400 == 0)
         return true; /* leap */
     else
         return false; /* no leap */
}

double Time::get(TimePart part) const{
    if ( _julianday == rUNDEF)
        return rUNDEF;

    if ( abs(_julianday) > NOTIME)
        return rUNDEF;

    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    if ( hasType(_valuetype, itDATE)) {
        if ( part == tpDATE) {
            QString date = QString("%1%2%3").arg(yearText(year)).arg(month,2,10,QLatin1Char('0')).arg(day,2,10,QLatin1Char('0'));
            return date.toDouble();
        }
        if ( part == tpDAYTIME) {
            QString date = QString("%1%2%3").arg(hour,2,10,QLatin1Char('0')).arg(minutes,2,10,QLatin1Char('0')).arg(seconds,2,'f',2,QLatin1Char('0'));
            return date.toDouble();
        }
        if ( part == tpYEAR)
            return year;
        if ( part == tpMONTH)
            return month;
        if ( part == tpDAYOFMONTH)
            return day;
        if ( part == tpJULIANDAY) {
            QDate date(year,month,day);
            return date.toJulianDay();
        }
        if ( part == tpDAYOFTHEWEEK) {
            QDate date(year,month,day);
            return date.dayOfWeek();
        }
        if ( part == tpDAYOFTHEYEAR) {
            QDate date(year,month,day);
            return date.dayOfYear();
        }
        if ( part == tpWEEKNUMBER) {
            QDate date(year,month,day);
            return date.weekNumber();
        }
    }
    if ( hasType(_valuetype, itTIME)) {
        if ( part == tpHOUR)
            return hour;
        if ( part == tpMINUTE)
            return minutes;
        if ( part == tpSECOND)
            return seconds;
    }
    return tUNDEF;
}

Duration Time::operator-(const Time& time) const {
    if ( _julianday == rUNDEF)
        return Duration();
    if ( abs(_julianday) > NOTIME)
        return Duration(_julianday, valueType());
    double t1 = time;
    double t2 = *this;
    Duration d(t2 - t1, valueType());
    return d;
}

Time Time::operator+(const Duration& time) const {
    if ( _julianday == rUNDEF)
        return tUNDEF;

    if ( abs(_julianday) > NOTIME)
        return Time(_julianday, valueType());
    double t1 = time;
    double t2 = *this;
    return Time(t2 + t1, valueType());
}

#define IGREG (14+31*(10+12*1582))
#define JGREG 2299160

int Time::tolong(double val) const{
    if ( abs(val) > NOTIME || val == rUNDEF || val == iUNDEF)
        return iUNDEF;

    if (val >= 0) {return floor(val);}
    else {return ceil(val);}
}
double Time::gregorianToJulian(int year, int month, int day, int hour, int minutes, double seconds) const {
    if ( year == iUNDEF || month == iUNDEF || day == iUNDEF || minutes == iUNDEF || seconds == rUNDEF)
        return rUNDEF;

    int orgyear = year;
    int orgmonth = month ;
    if (year<0) ++year;
    if (month > 2) ++month;
    else { --year; month+=13;}
    double jul = tolong(floor(365.25*year)+ floor(30.6001*month)+day+1720995);

    if (day+31*(orgmonth+12*orgyear) >= IGREG) {
        int ja = tolong(0.01*year);
        jul += 2-ja+tolong(0.25*ja);
    }
    double fract = (double)hour/24.0 + (double)minutes/(24.0*60.0) + seconds / (24.0*60.0*60);
    return jul + fract - 0.5;
}

void Time::julianToGregorian(int& year, int& month, int& day, int& hour, int& minutes, double& seconds) const{

    if ( _julianday == rUNDEF) {
        year = month = day = minutes = iUNDEF;
        seconds = rUNDEF;
    }

    if ( abs(_julianday) > NOTIME) {
        year = INT_MAX; // doesnt realy matter, just an absurd large number (LONG_MAX does not fit an int on 64-bit Linux)
        month = day = 1;
        hour = minutes = seconds = 0;
        return;
    }
    year = -4713;
    month = day = 1;
    hour = minutes = seconds = 0;
    if ( _julianday == rUNDEF)
        return;

    double ja;
    double julian = tolong(_julianday + 0.5);
    double fract = _julianday - julian;
    if (julian > JGREG) {
        int jalpha = tolong(((julian-1867216)-0.25)/36524.25);
        ja=julian+1+jalpha-tolong(0.25*jalpha);
    } else { ja = julian; }
    int jb=ja+1524;
    int jc=tolong(6680+((jb-2439870)-122.1)/365.25);
    int jd=tolong(365*jc+0.25*jc);
    int je=tolong((jb-jd)/30.6001);
    day = jb-jd-tolong(30.6001*je);
    month = je-1;
    if (month >12) month -= 12;
    year = jc-4715;
    if (month > 2) --year;
    if (year <= 0) --year; // historical years, as gregorianToJulian: no year 0, -1 is 1 BC
    double hr = 12.0 + fract * 24.0;
    double delta =  hr - int(hr);
    hour = std::abs(delta) < 1e-6 ? int(hr + 0.5 ) : hr;
    double min = (hr - hour) * 60.0;
    delta = min - int(min);
    minutes = std::abs(delta)< 1e-6 ? int(min + 0.5) : min;
    seconds = (min - minutes) * 60.0;



}

void Time::setValue(const QString& isoQString) {
    if ( isoQString == "?") {
        _julianday = rUNDEF;
        return;
    }
    if ( isoQString == "*" || isoQString == "+*") {
        _julianday = BIGTIME;
        return;
    }
    if ( isoQString == "-*") {
        _julianday = -BIGTIME;
        return;
    }
    /*accepted iso 8601 QStrings
    YYYY[-MM[-DD[Thh[:mm[:s[Z]]]]]] ,h,m,s may be fractions. internally they are formatted to a correct int representation
    YYYY[MM[DD[Thh[:mm[:s[Z]]]]]*/
    int year=-4713, month=1, day=1, hour=0, minutes=0;
    double seconds = 0;
    parseIsoString(isoQString, year, month, day, hour, minutes,seconds);

    if ( !_valid )
        return;
    Time t(year,month,day,hour,minutes,seconds);
    _julianday = t;
}

void Time::parseOrdinalDate(int ordinal, int year, int& month, int& day) {
    static const int monthDays[] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    int rest = ordinal;
    for(int m = 1; m <= 12 && rest >= 1; ++m) {
        int length = monthDays[m - 1] + (m == 2 && isLeapYear(year) ? 1 : 0);
        if ( rest <= length) {
            month = m;
            day = rest;
            return;
        }
        rest -= length;
    }
    _valid = false; // day 0, or past the end of the year
}

void Time::parseYearPart(const QString& yearpart, int& year, int& month, int& day) {
    // a leading sign belongs to the year: -4713 is 4713 BC (historical, no year 0)
    QString part = yearpart;
    int sign = 1;
    if ( part.startsWith(QChar('-'))) {
        sign = -1;
        part = part.mid(1);
    } else if ( part.startsWith(QChar('+')))
        part = part.mid(1);
    QStringList parts= part.split("-");
    if ( parts.size() < 2) {
        year = sign * part.mid(0,4).toLong();
        if ( part.size() >4)
            month = part.mid(4,2).toLong();
        if ( part.size() > 6)
            day = part.mid(6,2).toLong();
    } else {
        year = sign * parts[0].toLong();
        if ( parts.size() == 2 && parts[1].size() == 3) // ordinal date YYYY-DDD
            parseOrdinalDate(parts[1].toLong(), year, month, day);
        else {
            month = parts[1].toLong();
            if ( parts.size() > 2)
                day = parts[2].toLong();
        }
    }
    if ( month < 1 || month > 12 || day < 1 || day >31){
        _valid = false;
    }
}

void Time::parseDayPart(const QString& daypart, int& hours, int& minutes, double& seconds) {
    QStringList parts = daypart.split(":");
    double hr=0, min=0, sec=0;
    if ( parts.size() < 2) {
        if ( daypart[2] == '.')
            hr = daypart.toDouble();
        else{
            hr = daypart.mid(0,2).toDouble();
            if ( daypart.size() >= 3) {
                if ( daypart[2] == '.') {
                    min = daypart.mid(2, daypart.size() - 2).toDouble();
                } else {
                    min = daypart.mid(2,2).toDouble();
                    if ( daypart.size() >= 5) {
                        sec = daypart.mid(4, daypart.size() - 3).toDouble();
                    }
                }
            }
        }

    } else {
        hr = parts[0].toDouble();
        if ( parts.size() > 1)
            min = parts[1].toDouble();
        if ( parts.size() > 2)
            sec = parts[2].toDouble();
    }
    if ( hr == rUNDEF || min == rUNDEF || sec == rUNDEF) {
        _valid = false;
        return;
    }
    if (( hr - (int)hr) > 0)
        min += (hr - (int)hr) * 60;
    else if (( min - (int)min) > 0) {
        sec += (min - (int)min) * 60;
    }
    hours = hr;
    minutes = min;
    seconds = sec;
}

void Time::parseIsoString(const QString& isoQString, int& year, int& month, int& day, int& hours, int& minutes, double& seconds) {
    year=-4713, month=1, day=1, hours=0, minutes=0;
    seconds = 0;
    if ( isoQString == "?") {
        _julianday = rUNDEF;
        return;
    }
    if ( isoQString == "*" || isoQString == "+*")
        _julianday = BIGTIME;
    if ( isoQString == "-*")
        _julianday = -BIGTIME;
    // special form YYYYMMDDHHMM without the T marker for time, often used in sattelite orbit times
    _valuetype = itDATETIME;
    if ( isoQString.size() == 12 && isoQString.indexOf("T") == -1 &&
        isoQString.indexOf("-") == -1 &&
        isoQString.indexOf(":") == -1 &&
        isoQString.indexOf(".") == -1)
    {
        parseYearPart(isoQString.mid(0,8), year, month, day);
        parseDayPart(isoQString.mid(8,6),hours, minutes, seconds);
    } else{
        QString yearpart = isoQString.split("T").front();

        QString daypart = isoQString.split("T").back().split("Z").front();
        bool hasDate = yearpart != "" && yearpart.indexOf(":") == -1;
        if ( hasDate ){
            parseYearPart(yearpart,year, month,day);
        } else {
            _valuetype = itTIME;
            year = 1900; // a time of day lies on 1900-01-01, as in Time(hour, minute, seconds)
        }

        bool hasTime = daypart != "" && (( isoQString.indexOf("T") >= 0) || (daypart.indexOf(":")>0 ));
        if ( hasTime) {
            parseDayPart(daypart, hours, minutes, seconds);
        }else
            _valuetype = _valuetype == itDATETIME ? itDATE : itUNKNOWN;
    }
}

bool Time::operator <(const Time& time) const{
    if ( _julianday == rUNDEF)
        return false;

    return _julianday < (double)time;
}
bool Time::operator >(const Time& time) const{
    if ( _julianday == rUNDEF)
        return false;

    return _julianday > (double)time;
}
bool Time::operator ==(const Time& time) const{
    if (!_valid && !time._valid)
        return true;
    if ( _julianday == rUNDEF && time._julianday == rUNDEF)
        return true;

    if ( _julianday == rUNDEF)
        return false;

    return std::abs(_julianday - (double)time) <= minDeltaTime;
}

bool Time::operator !=(const Time& time) const{
    if ( _julianday == rUNDEF)
        return false;

    return _julianday != (double)time;
}

bool Time::isValid() const {
    if ( _julianday == rUNDEF)
        return false;

    return _valid && _valuetype != itUNKNOWN;
}

IlwisTypes Time::valueType() const
{
    return _valuetype;
}

void Time::valueType(IlwisTypes tp)
{
    _valuetype = tp;
}

void Time::setYear(int yr) {
    if ( yr == iUNDEF) {
        _julianday = rUNDEF;
        return;
    }
    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    year = yr;
    _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
    if ( _valuetype == itTIME)
        _valuetype = itDATETIME;
}
void Time::setMonth(int mnth){
    if ( mnth == iUNDEF) {
        _julianday = rUNDEF;
        return;
    }
    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    if ( mnth >= 1 && mnth <= 12)
        month = mnth;
    else
        _valid = false;
    if ( _valid){
        _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
        if ( _valuetype == itTIME)
            _valuetype = itDATETIME;
    }
}

void Time::setDay(int dy) {
    if ( dy == iUNDEF) {
        _julianday = rUNDEF;
        return;
    }
    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    if ( dy >= 1 && dy <= 31) {
        if ( month == 2) {
            if ( dy <= 28 && isLeapYear()) {
                day = dy;
            } else if( dy <= 27 && !isLeapYear())
                day = dy;
            else
                _valid = false;
        }else {
            if ( (month - 1) % 2 == 0 && dy <= 30)
                day = dy;
            else if ( dy <= 29)
                day = dy;
            else
                _valid = false;
        }
    }
    if ( _valid){
        _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
        if ( _valuetype == itTIME)
            _valuetype = itDATETIME;
    }
}

void Time::setHour(int hr) {
    if ( hr == iUNDEF) {
        _julianday = rUNDEF;
        return;
    }
    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    if ( hr >= 0 && hr <= 23)
        hour = hr;
    else
        _valid = false;
    if ( _valid){
        _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
        if ( _valuetype == itDATE)
            _valuetype = itDATETIME;
    }

}

void Time::setMinute(int min) {
    if ( min == iUNDEF) {
        _julianday = rUNDEF;
        return;
    }
    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    if ( min >= 0 && min <= 59)
        minutes = min;
    else
        _valid = false;
    if ( _valid){
        _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
        if ( _valuetype == itDATE)
            _valuetype = itDATETIME;
    }

}

void Time::setSecond(double sec) {
    if ( sec == rUNDEF || sec == iUNDEF) {
        _julianday = rUNDEF;
        return;
    }
    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    if ( sec >= 0.0 && sec < 60.0 ) {
        seconds = sec;
    }
    else {
        _valid = false;
    }
    if ( _valid){
        _julianday = gregorianToJulian(year, month, day,hour,minutes,seconds);
        if ( _valuetype == itDATE)
            _valuetype = itDATETIME;
    }
}



QString Time::toString(bool local, IlwisTypes tp, bool raw) const{
    if ( tp == itUNKNOWN)
        tp = _valuetype;
    if ( *this == tUNDEF || _julianday == rUNDEF)
        return "?";
    if ( abs(_julianday) > NOTIME && _julianday > 0)
        return "+*";
    if ( abs(_julianday) > NOTIME && _julianday < 0)
        return "-*";

    int year, month, day, hour, minutes;
    double seconds;
    julianToGregorian(year,month,day,hour,minutes,seconds);
    if ( year == -4172 && tp != itTIME )
        return "?";
    struct tm time;
    time.tm_year = isLeapYear() ? 96 : 97;
    time.tm_mon  = month - 1 ; // 0 based
    time.tm_mday = day;
    time.tm_hour = hour;
    time.tm_min = minutes;
    time.tm_sec = round(seconds);
    time_t t = mktime(&time);
    if ( raw){
        struct tm *timeinfo = localtime(&t);
        if ( tp == itDATE)
            return QString("%1%2%3").arg(yearText(year)).arg(timeinfo->tm_mon + 1,2,10,QLatin1Char('0')).arg(timeinfo->tm_mday,2,10,QLatin1Char('0'));
        else if ( tp == itDATETIME)
            return QString("%1%2%3T%4%5%6").arg(yearText(year)).arg(timeinfo->tm_mon + 1,2,10,QLatin1Char('0')).arg(timeinfo->tm_mday,2,10,QLatin1Char('0')).arg(timeinfo->tm_hour,2,10,QLatin1Char('0')).arg(timeinfo->tm_min,2,10,QLatin1Char('0')).arg(timeinfo->tm_sec,2,10,QLatin1Char('0'));
        else if ( tp == itTIME)
            return QString("%1%2%3").arg(timeinfo->tm_hour,2,10,QLatin1Char('0')).arg(timeinfo->tm_min,2,10,QLatin1Char('0')).arg(timeinfo->tm_sec, 2, 10, QLatin1Char('0'));
    }else if ( local) {
        struct tm *timeinfo = localtime(&t);
        if ( tp == itDATE)
            return QString("%1-%2-%3").arg(yearText(year)).arg(timeinfo->tm_mon + 1,2,10,QLatin1Char('0')).arg(timeinfo->tm_mday,2,10,QLatin1Char('0'));
        else if ( tp == itDATETIME)
            return QString("%1-%2-%3T%4:%5:%6").arg(yearText(year)).arg(timeinfo->tm_mon + 1,2,10,QLatin1Char('0')).arg(timeinfo->tm_mday,2,10,QLatin1Char('0')).arg(timeinfo->tm_hour,2,10,QLatin1Char('0')).arg(timeinfo->tm_min,2,10,QLatin1Char('0')).arg(timeinfo->tm_sec,2,10,QLatin1Char('0'));
        else if ( tp == itTIME)
            return QString("%1:%2:%3").arg(timeinfo->tm_hour,2,10,QLatin1Char('0')).arg(timeinfo->tm_min,2,10,QLatin1Char('0')).arg(timeinfo->tm_sec, 2, 10, QLatin1Char('0'));
    } else {
        //struct tm *timeinfo = gmtime(& t);
        if ( tp == itDATE)
            return QString("%1-%2-%3").arg(yearText(year)).arg(month,2,10,QLatin1Char('0')).arg(day,2,10,QLatin1Char('0'));
        else if ( tp == itDATETIME)
            return QString("%1-%2-%3T%4:%5:%6").arg(yearText(year)).arg(month,2,10,QLatin1Char('0')).arg(day,2,10,QLatin1Char('0')).arg(hour,2,10,QLatin1Char('0')).arg(minutes,2,10,QLatin1Char('0')).arg((int)seconds, 2, 10, QLatin1Char('0'));
        else if ( tp == itTIME)
            return QString("%1:%2:%3").arg(hour,2, 10, QLatin1Char('0')).arg(minutes,2,10,QLatin1Char('0')).arg((int)seconds, 2, 10, QLatin1Char('0'));
    }
    return "?";
}

Time Time::now() {
    return Time(QDateTime::currentDateTime());
}
//-------------------------------------------
Duration::Duration(const QString& duration, IlwisTypes tp) {
    // ISO 8601 PnYnMnWnDTnHnMnS (M is months before the T, minutes after it) and ILWIS' own
    // lowercase h, m and s. Years and months count on the calendar from the start of the julian
    // day count (so P1Y is 366 days: 4713 BC is a leap year), the rest is added in days.
    _valuetype = tp;
    double years = 0, months = 0, days = 0, hours = 0, minutes = 0, seconds = 0;
    bool inTime = false;
    QString v;
    for(int i=0; i < duration.size(); ++i) {
        char c = duration[i].toLatin1();
        if ( (c >= '0' && c <= '9') || c == '.' || c == '-') {
            v += c;
            continue;
        }
        double value = v.toDouble();
        v = "";
        switch (c) {
        case 'T': inTime = true; break;
        case 'Y': years += value; break;
        case 'M': if (inTime) minutes += value; else months += value; break;
        case 'W': days += 7 * value; break;
        case 'D': days += value; break;
        case 'H': case 'h': hours += value; break;
        case 'm': minutes += value; break;
        case 'S': case 's': seconds += value; break;
        default: break; // 'P'
        }
    }
    // whole years and months on the calendar, fractions of them in average lengths
    double wholeYears = std::floor(years);
    double wholeMonths = std::floor(months);
    days += (years - wholeYears) * YEARDAYS + (months - wholeMonths) * YEARDAYS / 12.0;
    int totalMonths = (int)wholeYears * 12 + (int)wholeMonths;
    int year = -4712 + (int)std::floor(totalMonths / 12.0); // astronomical: -4712 is 4713 BC
    int month = totalMonths - (int)std::floor(totalMonths / 12.0) * 12 + 1;
    if ( year <= 0)
        --year; // historical, no year 0
    double base = gregorianToJulian(year, month, 1, 12, 0, 0); // 0 for no years and months
    _julianday = base + days + hours / 24.0 + minutes / (24.0 * 60.0) + seconds / (24.0 * 60.0 * 60.0);
    _valid = true;
}

Duration::Duration(double r, IlwisTypes tp) : Time(r) {
    if ( r == rUNDEF || r == tUNDEF || r == 0)
        _valid = false;
    _valid = true;
    _valuetype = tp;
}

void Duration::parts(int& years, int& months, int& days, int& hours, int& minutes, double& seconds) const
{
    // the calendar from the start of the count at midnight, so that hours count from 0
    Duration fromMidnight(_julianday - 0.5);
    int year, month, day;
    fromMidnight.julianToGregorian(year, month, day, hours, minutes, seconds);
    years = year < 0 ? year + 4713 : year + 4712; // historical years, no year 0
    months = month - 1;
    days = day - 1;
}

QString Duration::toString(bool local, IlwisTypes tp ) const{
    if ( *this == tUNDEF || _julianday == rUNDEF)
        return "";
    int year, month, day, hour, minutes;
    double seconds;
    parts(year, month, day, hour, minutes, seconds);

    QString dur = "P";
    if ( year != 0)
        dur += QString("%1Y").arg(year);
    if ( month != 0)
        dur += QString("%1M").arg(month);
    if ( day != 0)
        dur+= QString("%1D").arg(day);

    QString dur2;
    if ( hour != 0)
        dur2 += QString("%1H").arg(hour);
    if ( minutes != 0)
        dur2 += QString("%1M").arg(minutes);
    if ( std::abs(seconds) > 1e-6)
        dur2 += QString("%1S").arg(seconds);
    if ( dur2 != "")
        dur += "T" + dur2;

    return dur == "P" ? "" : dur;

}

double Duration::get(TimePart part) const{
    if ( _julianday == rUNDEF)
        return rUNDEF;

    if ( abs(_julianday) > NOTIME)
        return rUNDEF;

    int year, month, day, hour, minutes;
    double seconds;
    parts(year, month, day, hour, minutes, seconds);
    switch (part) {
    case tpYEAR: return year;
    case tpMONTH: return month;
    case tpDAYOFMONTH: return day;
    case tpHOUR: return hour;
    case tpMINUTE: return minutes;
    case tpSECOND: return seconds;
    default: return Time::get(part);
    }
}



bool Duration::isValid() const{
    return Time::isValid() && _julianday != 0;
}

bool Duration::isFullDays() const {
	if (!isValid())
		return false;
	return std::abs(_julianday - (quint64)_julianday) < EPS6;
}


//-------------------------------------------
TimeInterval::TimeInterval(IlwisTypes tp) : NumericRange(-BIGTIME, BIGTIME,0){
    _step = Duration(tUNDEF);
    _vt = tp;
}

TimeInterval::TimeInterval(const Time& beg, const Time& en, const Duration& stp, IlwisTypes tp) :
NumericRange((double)beg, (double)en),
_step(stp)
{
    if ( (double)beg == BIGTIME) {
        min(-BIGTIME);
    }
    if ( (double)_step != 0 && (double)_step != rUNDEF) {
        double lo = min(), hi = max();
        resolution(_step); // this snaps min and max to whole steps from 0 ...
        bounds(lo, hi);    // ... but dates lie on .5 julian days: keep them
    }
    _vt = tp;
    if ( tp == itUNKNOWN){
        _vt = itDATETIME;
        if ( beg.valueType() == itDATE && en.valueType() == itDATE)
            _vt = itDATE;
        if ( beg.valueType() == itTIME && en.valueType() == itTIME)
            _vt = itTIME;
        if ( (beg.valueType() == itTIME && en.valueType() == itDATE) ||
             (beg.valueType() == itDATE && en.valueType() == itTIME))
            _vt = itUNKNOWN;
    }

}

QString TimeInterval::toString(bool local, IlwisTypes tp) const{
    if (min() == rUNDEF || max() == rUNDEF)
        return sUNDEF;

    Time begin(min(), tp);
    Time end(max(), tp);
    QString sb = begin.toString(local,tp);
    QString se = end.toString(local,tp);
    return QString("timeinterval:%1|%2").arg(sb ,se);
}

QString TimeInterval::toString() const {
	if (min() == rUNDEF || max() == rUNDEF)
		return sUNDEF;

	Time begin(min(), _step.isFullDays() ? itDATE : itDATETIME);
	Time end(max(), _step.isFullDays() ? itDATE : itDATETIME);
	QString sb = begin.toString();
	QString se = end.toString();
	return QString("timeinterval:%1|%2").arg(sb, se);
}

bool TimeInterval::contains(const QString &value, bool inclusive) const
{
    if (min() == rUNDEF || max() == rUNDEF)
        return false;

    Time t(value);
    if ( !t.isValid())
        return false;
    return NumericRange::contains(t, inclusive);

}

bool TimeInterval::contains(const QVariant& value, bool inclusive) const{
    if (min() == rUNDEF || max() == rUNDEF)
        return false;
    if (!value.isValid() || value.isNull())
        return false;

    QString type = value.typeName();
    if ( type!= "QString" && type != "Ilwis::Time" && type != "double" && type != "QDateTime" && type != "QDate" && type != "QTime"){
        ERROR2(ERR_COULD_NOT_CONVERT_2,value.toString(), "time");
        return false;
    }
    Time t;
    if ( type == "Ilwis::Time")
        t = value.value<Ilwis::Time>();
    else if ( type == "double")
        t = Time(value.toDouble());
    else if ( type == "QDateTime")
        t = Time(value.toDateTime());
    else if ( type == "QTime")
        t = Time(value.toTime());
    else if ( type == "QDate")
        t = Time(value.toDate());
    else if (type == "QString")
        t = Time(value.toString());


    return contains(t, inclusive);

}

bool TimeInterval::contains(const Time &value, bool inclusive) const
{
    return NumericRange::contains(value, inclusive);
}

QVariant TimeInterval::impliedValue(const QVariant &v) const
{

    Time t(v);
    QVariant tvalue;
    tvalue.setValue<Ilwis::Time>(t);
    return ensure(tvalue);
}

QVariant TimeInterval::ensure(const QVariant &v, bool inc) const
{
    Time temp(v); // a Time, julian day, ISO text, date, datetime or time
    if (!temp.isValid())
        return QVariant();
    double value = temp;
    double step = resolution();
    if ( step > 0 && step != rUNDEF && !isNumericalUndef(min()))
        value = min() + std::floor(0.5 + (value - min()) / step) * step; // whole steps from the begin
    if ( !NumericRange::contains(value, inc))
        return QVariant();
    Time t(value);
    t.valueType(temp.valueType());
    QVariant timev;
    timev.setValue<Ilwis::Time>(t);
    return timev;
}

IlwisTypes TimeInterval::valueType() const
{
    return _vt;
}

void TimeInterval::add(const QVariant &time)
{
    if ( contains(time))
        return;
    Time t = impliedValue(time).value<Ilwis::Time>();
    NumericRange::add((double)t);
}

void TimeInterval::store(QDataStream &stream)
{
    NumericRange::store(stream);

    stream << (double)_step << _vt;
}

void TimeInterval::load(QDataStream &stream)
{
    NumericRange::load(stream);
    double step;
    stream >> step >> _vt;
    _step = step;
}

Range *TimeInterval::clone() const
{
    return new TimeInterval(min(), max(), _step, _vt);
}

bool TimeInterval::isValid() const
{
    bool ok = NumericRange::isValid();
    return ok &&  valueType() != itUNKNOWN;
}


TimeInterval& TimeInterval::operator=(const TimeInterval& tiv){
    min(tiv.min());
    max(tiv.max());
    _step = tiv.getStep();
    _vt = tiv._vt;

    return *this;
}

void TimeInterval::begin(const Time &t)
{
    bounds(t, max()); // not snapped to the step, see the constructor
}

void TimeInterval::end(const Time &t)
{
    bounds(min(), t);
}

double TimeInterval::valueAt(quint32& index, const Range *rng)
{
    return NumericRange::valueAt(index, rng) ;
}

QString TimeInterval::valueAsString(quint32 &index, const Range *rng)
{
    double value = TimeInterval::valueAt(index, rng);
    return Time(value).toString();
}









