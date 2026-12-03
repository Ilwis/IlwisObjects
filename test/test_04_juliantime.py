"""JulianTime (Ilwis::Time): a date/time is a Julian day number, counted from 1 January 4713 BC, noon.

Python never sees Ilwis::Time directly; it goes through
  - datetime.date/datetime/time <-> Ilwis::Time (PyObject2QVariant / QVariant2PyObject),
  - TimeInterval: min()/max() are the Julian day numbers, contains(str) runs the ISO 8601 parser,
    str() runs Time::toString,
  - TimeDomain and table columns with a time domain.
Dates before 1582-10-15 are in the Julian calendar (ILWIS convention), later ones Gregorian.
"""
import unittest as ut
import basetest as bt
import ilwis
import datetime as dt

JD_EPS = 1e-6          # ~0.1 s
SECOND = 1.0 / 86400.0
ORDINAL_TO_JD = 1721424.5   # Julian day number (midnight) = date.toordinal() + this, for Gregorian dates


def interval(jdmin, jdmax):
    """A time interval with exactly these Julian day bounds."""
    t = ilwis.TimeInterval(dt.datetime(2000, 1, 1), dt.datetime(2000, 1, 2))
    t.setMin(jdmin)
    t.setMax(jdmax)
    return t


def around(jd, eps=JD_EPS):
    return interval(jd - eps, jd + eps)


class TestJulianTime(bt.BaseTest):

    def setUp(self):
        self.prepare('base')

    def test_01_julianDayNumbers(self):
        # reference epochs, as Julian day numbers
        cases = [
            (dt.datetime(2000, 1, 1, 12), 2451545.0, "J2000.0"),
            (dt.datetime(1858, 11, 17), 2400000.5, "modified julian day 0"),
            (dt.datetime(1970, 1, 1), 2440587.5, "unix epoch"),
            (dt.datetime(1582, 10, 15), 2299160.5, "first day of the Gregorian calendar"),
            (dt.datetime(1900, 1, 1), 2415020.5, "1900-01-01"),
            (dt.datetime(9999, 12, 31), 5373483.5, "9999-12-31, last python date"),
        ]
        for when, jd, label in cases:
            self.isAlmostEqualNum(ilwis.TimeInterval(when, when).min(), jd, JD_EPS, "julian day of " + label)

        # the fraction of the day: day starts at noon
        t = ilwis.TimeInterval(dt.datetime(2000, 1, 1, 18), dt.datetime(2000, 1, 2, 6, 0, 36))
        self.isAlmostEqualNum(t.min(), 2451545.25, JD_EPS, "18:00 is a quarter day after noon")
        self.isAlmostEqualNum(t.max(), 2451545.75 + 36 * SECOND, JD_EPS, "06:00:36 next morning")
        self.isAlmostEqualNum(t.distance(), 0.5 + 36 * SECOND, JD_EPS, "distance is in days")

        # dates are midnight, i.e. .5
        t = ilwis.TimeInterval(dt.date(2024, 2, 29), dt.date(2024, 3, 1))
        self.isAlmostEqualNum(t.min(), dt.date(2024, 2, 29).toordinal() + ORDINAL_TO_JD, JD_EPS, "leap day")
        self.isAlmostEqualNum(t.distance(), 1.0, JD_EPS, "leap day to march 1st is one day")
        t = ilwis.TimeInterval(dt.date(2023, 2, 28), dt.date(2023, 3, 1))
        self.isAlmostEqualNum(t.distance(), 1.0, JD_EPS, "no leap day in 2023")
        t = ilwis.TimeInterval(dt.date(1900, 2, 28), dt.date(1900, 3, 1))
        self.isAlmostEqualNum(t.distance(), 1.0, JD_EPS, "no leap day in 1900 (century)")
        t = ilwis.TimeInterval(dt.date(2000, 2, 28), dt.date(2000, 3, 1))
        self.isAlmostEqualNum(t.distance(), 2.0, JD_EPS, "leap day in 2000 (400 years)")

    def test_02_gregorianRoundTrip(self):
        # every week from 1583 to 2100: python date -> julian day -> python date
        badDate, badJd = [], []
        d = dt.date(1583, 1, 1)
        while d < dt.date(2101, 1, 1):
            t = ilwis.TimeInterval(d, d)
            if t.begin() != d:   # a date interval gives dates
                badDate.append(d)
            if abs(t.min() - (d.toordinal() + ORDINAL_TO_JD)) > JD_EPS:
                badJd.append(d)
            d += dt.timedelta(days=7)
        self.isEqual(badDate[:3], [], "weekly dates 1583-2100 survive the round trip")
        self.isEqual(badJd[:3], [], "weekly dates 1583-2100 have the proleptic julian day number")

        # every second of one day
        bad = []
        base = dt.datetime(2024, 3, 10)
        for s in range(86400):
            x = base + dt.timedelta(seconds=s)
            if ilwis.TimeInterval(x, x).begin() != x:
                bad.append(x)
        self.isEqual(bad[:3], [], "every second of a day survives the round trip")

        # month ends and year ends
        for when in [dt.datetime(2000, 12, 31, 23, 59, 59), dt.datetime(2001, 1, 1, 0, 0, 0),
                     dt.datetime(2024, 2, 29, 23, 59, 59), dt.datetime(2023, 4, 30, 12, 0, 1)]:
            self.isEqual(ilwis.TimeInterval(when, when).begin(), when, "round trip of " + when.isoformat())

    def test_03_calendarReform(self):
        # 1582-10-04 (Julian calendar) is directly followed by 1582-10-15 (Gregorian)
        t = ilwis.TimeInterval(dt.date(1582, 10, 4), dt.date(1582, 10, 15))
        self.isAlmostEqualNum(t.min(), 2299159.5, JD_EPS, "1582-10-04 is in the Julian calendar")
        self.isAlmostEqualNum(t.distance(), 1.0, JD_EPS, "1582-10-04 to 1582-10-15 is one day")
        self.isEqual(str(interval(2299159.5, 2299160.5)), "timeinterval:1582-10-04T00:00:00|1582-10-15T00:00:00",
                     "julian days around the reform print as Julian / Gregorian dates")

        # before the reform python's (proleptic Gregorian) date is read as a Julian calendar date
        t = ilwis.TimeInterval(dt.date(1, 1, 1), dt.date(1000, 3, 1))
        self.isAlmostEqualNum(t.min(), 1721423.5, JD_EPS, "0001-01-01 is the Julian calendar date")
        self.isEqual(t.begin(), dt.date(1, 1, 1), "0001-01-01 survives the round trip")
        self.isEqual(t.end(), dt.date(1000, 3, 1), "1000-03-01 survives the round trip")
        t = ilwis.TimeInterval(dt.date(1000, 2, 28), dt.date(1000, 3, 1))
        self.isAlmostEqualNum(t.distance(), 2.0, JD_EPS, "1000 is a leap year in the Julian calendar")

    def test_04_isoParsing(self):
        # contains() runs the ISO 8601 parser; an interval of +-0.1 s around the expected julian day
        cases = [
            ('2000-01-01T12:00:00Z', 2451545.0, "date and time with Z"),
            ('2000-01-01T12:00', 2451545.0, "date, hours and minutes"),
            ('2000-01-01T18', 2451545.25, "date and hours"),
            ('2000-01-01T12:30', 2451545.0 + 1 / 48.0, "half past twelve"),
            ('2000-01-01T12:00:36', 2451545.0 + 36 * SECOND, "seconds"),
            ('2000-01-01T12.5', 2451545.0 + 0.5 / 24, "fractional hours"),
            ('20000101T1200', 2451545.0, "basic format"),
            ('200001011200', 2451545.0, "YYYYMMDDhhmm (satellite orbit times)"),
            ('2000', 2451544.5, "year only"),
            ('2000-02', 2451575.5, "year and month"),
            ('2000-02-29', 2451603.5, "leap day"),
            ('1600-02-29', 2305506.5, "leap day in 1600 (400 years)"),
            ('0001-01-01T12:00', 1721424.0, "year 1, Julian calendar"),
            ('1582-10-04T12:00', 2299160.0, "last Julian calendar day"),
            ('1582-10-15T12:00', 2299161.0, "first Gregorian calendar day"),
            ('1000-02-29', 2086366.5, "leap day in the Julian calendar (1000)"),
            ('2000-061', 2451604.5, "ordinal date (day 61 = March 1st in a leap year)"),
            ('2000-001T12:00', 2451545.0, "ordinal date with time"),
            ('-4713-01-01T12:00', 0.0, "julian day 0, 1 January 4713 BC noon"),
            ('-4713-01-01', -0.5, "midnight before julian day 0"),
            ('-4712-01-01T12:00', 366.0, "4713 BC is a leap year"),
            ('-0001-12-31T12:00', 1721423.0, "1 BC, the day before 0001-01-01"),
        ]
        for text, jd, label in cases:
            self.isTrue(around(jd).contains(text), "parse '%s': %s" % (text, label))

        wide = ilwis.TimeInterval(dt.date(1, 1, 1), dt.date(9999, 1, 1))
        for text, label in [('1900-02-29', "no leap day in 1900"), ('2000-04-31', "april has 30 days"),
                            ('2000-13-01', "month 13"), ('2000-01-01T24:00', "hour 24"),
                            ('2000-01-01T12:60', "minute 60"), ('garbage', "not a date"), ('?', "undefined")]:
            self.isFalse(wide.contains(text), "rejected '%s': %s" % (text, label))

    def test_05_julianDayToText(self):
        cases = [
            (2451545.0, 2451545.25, "timeinterval:2000-01-01T12:00:00|2000-01-01T18:00:00", "J2000.0"),
            (0.0, 366.0, "timeinterval:-4713-01-01T12:00:00|-4712-01-01T12:00:00", "julian day 0 is 4713 BC"),
            (-0.5, 0.25, "timeinterval:-4713-01-01T00:00:00|-4713-01-01T18:00:00", "the first day of the count"),
            (1721423.0, 1721424.0, "timeinterval:-0001-12-31T12:00:00|0001-01-01T12:00:00", "no year 0 between 1 BC and 1 AD"),
        ]
        for jdmin, jdmax, text, label in cases:
            self.isEqual(str(interval(jdmin, jdmax)), text, label)
        self.isEqual(str(ilwis.TimeInterval()), "timeinterval:-*|+*", "the default interval is unbounded")

    def test_06_subSecond(self):
        # ILWIS keeps centiseconds
        t = ilwis.TimeInterval(dt.datetime(2000, 1, 1, 0, 0, 1, 123456), dt.datetime(2000, 1, 2))
        self.isEqual(t.begin(), dt.datetime(2000, 1, 1, 0, 0, 1, 120000), "microseconds are rounded to centiseconds")
        t = ilwis.TimeInterval(dt.datetime(2020, 2, 29, 23, 59, 59, 500000), dt.datetime(2021, 3, 1))
        self.isEqual(t.begin(), dt.datetime(2020, 2, 29, 23, 59, 59, 500000), "half a second survives")
        t = ilwis.TimeInterval(dt.datetime(2000, 1, 1, 0, 0, 59, 996000), dt.datetime(2000, 1, 2))
        self.isEqual(t.begin(), dt.datetime(2000, 1, 1, 0, 1, 0), "59.996 s rounds up to the next minute")
        t = ilwis.TimeInterval(dt.datetime(2000, 12, 31, 23, 59, 59, 999000), dt.datetime(2001, 1, 2))
        self.isEqual(t.begin(), dt.datetime(2001, 1, 1), "59.999 s on new year's eve rounds up to the next year")

    def test_07_dateTimeTypes(self):
        dates = ilwis.TimeInterval(dt.date(2000, 1, 1), dt.date(2000, 1, 10))
        stamps = ilwis.TimeInterval(dt.datetime(2000, 1, 1), dt.datetime(2000, 1, 10))
        times = ilwis.TimeInterval(dt.time(6, 30, 15), dt.time(18, 0))
        self.isEqual(dates.valueType(), ilwis.it.DATE, "two dates make a date interval")
        self.isEqual(stamps.valueType(), ilwis.it.DATETIME, "two datetimes make a datetime interval")
        self.isEqual(times.valueType(), ilwis.it.TIME, "two times make a time interval")
        mixed = ilwis.TimeInterval(dt.date(2000, 1, 1), dt.time(2))
        self.isFalse(bool(mixed), "a date and a time make no interval")

        self.isEqual(dates.begin(), dt.date(2000, 1, 1), "begin of a date interval is a date")
        self.isEqual(stamps.begin(), dt.datetime(2000, 1, 1), "begin of a datetime interval is a datetime")
        self.isEqual(times.begin(), dt.time(6, 30, 15), "begin of a time interval is a time")
        self.isEqual(times.end(), dt.time(18, 0), "end of a time interval is a time")

        self.isEqual(dates.impliedValue(dt.date(2000, 1, 3)), dt.date(2000, 1, 3), "implied date stays a date")
        self.isEqual(dates.impliedValue('2000-01-03'), dt.date(2000, 1, 3), "implied value of an ISO date")
        self.isEqual(times.impliedValue(dt.time(7, 15)), dt.time(7, 15), "implied time stays a time")
        self.isEqual(stamps.impliedValue(2451545.25), dt.datetime(2000, 1, 1, 18), "implied value of a julian day")

        # a time of day is the same moment whether it comes from python or from text
        self.isTrue(times.contains(dt.time(7, 15)), "time of day inside")
        self.isFalse(times.contains(dt.time(19, 15)), "time of day outside")
        self.isTrue(times.contains('07:15'), "ISO time of day inside")
        self.isTrue(times.contains('T07:15:00'), "ISO time of day with T inside")

    def test_08_timeInterval(self):
        t = ilwis.TimeInterval(dt.date(2000, 1, 1), dt.date(2000, 1, 10))
        self.isTrue(bool(t), "valid interval")
        self.isEqual(str(t), "timeinterval:2000-01-01T00:00:00|2000-01-10T00:00:00", "interval as text")
        self.isTrue(t.contains(dt.date(2000, 1, 5)), "date inside")
        self.isFalse(t.contains(dt.date(1999, 12, 31)), "date before")
        self.isTrue(t.contains(dt.datetime(2000, 1, 9, 23, 59)), "datetime inside")
        self.isTrue(t.contains('2000-01-05T10:00'), "text inside")
        self.isFalse(t.contains('2001-01-05'), "text outside")
        self.isTrue(t.contains(2451548.0), "julian day inside")
        self.isFalse(t.contains(2451000.0), "julian day outside")
        self.isTrue(t.contains(dt.date(2000, 1, 10), True), "end is included when inclusive")
        self.isFalse(t.contains(dt.date(2000, 1, 10), False), "end is excluded when not inclusive")
        self.isFalse(t.contains('2000-01-10', False), "end as text is excluded when not inclusive")

        self.isEqual(t.ensure(dt.date(2000, 1, 5)), dt.date(2000, 1, 5), "ensure keeps a date inside")
        self.isEqual(t.ensure(dt.date(2001, 1, 5)), None, "ensure of a date outside is undefined")
        stamps = ilwis.TimeInterval(dt.datetime(2000, 1, 1), dt.datetime(2000, 1, 10))
        self.isEqual(stamps.ensure(2451545.25), dt.datetime(2000, 1, 1, 18), "ensure of a julian day")

        t.begin(dt.datetime(1999, 5, 5, 5, 5, 5))
        self.isEqual(t.begin(), dt.date(1999, 5, 5), "begin can be set (a date interval gives its date)")
        self.isAlmostEqualNum(t.min(), dt.date(1999, 5, 5).toordinal() + ORDINAL_TO_JD + (5 * 3600 + 5 * 60 + 5) * SECOND,
                              JD_EPS, "setting begin sets the julian day")
        t.end(dt.date(2010, 1, 1))
        self.isAlmostEqualNum(t.max(), dt.date(2010, 1, 1).toordinal() + ORDINAL_TO_JD, JD_EPS, "end can be set")

        self.isFalse(bool(ilwis.TimeInterval(dt.date(2010, 1, 1), dt.date(2000, 1, 1))), "begin after end is no interval")
        self.isFalse(bool(ilwis.TimeInterval()), "the default interval is not valid")
        self.isEqual(str(t.clone()), str(t), "clone")

        s = ilwis.TimeInterval('2000-01-01', '2000-02-01')
        self.isEqual(str(s), "timeinterval:2000-01-01T00:00:00|2000-02-01T00:00:00", "interval from ISO text")

    def test_09_stepInterval(self):
        t = ilwis.TimeInterval(dt.date(2000, 1, 1), dt.date(2000, 1, 10), 'P1D')
        self.isAlmostEqualNum(t.resolution(), 1.0, JD_EPS, "step of a day")
        self.isAlmostEqualNum(t.min(), 2451544.5, JD_EPS, "a daily step keeps the begin date")
        self.isAlmostEqualNum(t.max(), 2451553.5, JD_EPS, "a daily step keeps the end date")
        self.isEqual(str(t), "timeinterval:2000-01-01|2000-01-10", "daily interval as dates")
        self.isTrue(t.contains(dt.date(2000, 1, 1)), "first day inside a daily interval")
        self.isEqual(t.ensure(dt.date(2000, 1, 5)), dt.date(2000, 1, 5), "ensure keeps a date on a daily step")
        for step, days in [('P1W', 7.0), ('P1DT12H', 1.5), ('PT30M', 1 / 48.0), ('PT90S', 90 * SECOND), ('PT1h', 1 / 24.0)]:
            t = ilwis.TimeInterval(dt.datetime(2000, 1, 1), dt.datetime(2000, 3, 1), step)
            self.isAlmostEqualNum(t.resolution(), days, JD_EPS, "step " + step)
        t = ilwis.TimeInterval(dt.datetime(2000, 1, 1, 6), dt.datetime(2000, 1, 2, 6), 'PT1H')
        self.isAlmostEqualNum(t.resolution(), 1 / 24.0, JD_EPS, "step of an hour")
        self.isAlmostEqualNum(t.min(), 2451544.75, JD_EPS, "an hourly step keeps the begin")

    def test_10_timeDomain(self):
        td = ilwis.TimeDomain(ilwis.TimeInterval(dt.date(2014, 2, 17), dt.date(2016, 2, 17)))
        self.isEqual(td.valueType(), ilwis.it.DATE, "time domain of dates")
        self.isEqual(td.contains(dt.datetime(2015, 6, 1, 12)), "cSELF", "datetime inside the domain")
        self.isEqual(td.contains('2015-06-01'), "cSELF", "ISO date inside the domain")
        self.isEqual(td.contains('2200-01-01'), "cNONE", "ISO date outside the domain")
        self.isEqual(td.contains(dt.date(2014, 2, 16)), "cNONE", "the day before the domain")

    def test_11_tableTimeColumn(self):
        tbl = ilwis.Table()
        tbl.addColumn(ilwis.ColumnDefinition('when', ilwis.TimeDomain(ilwis.TimeInterval(dt.date(1900, 1, 1), dt.date(2100, 1, 1))), 0))
        tbl.addColumn('other', 'time')
        values = [
            (dt.date(2000, 1, 1), dt.date(2000, 1, 1), "date"),
            (dt.datetime(2000, 1, 1, 18, 30), dt.datetime(2000, 1, 1, 18, 30), "datetime"),
            ('2010-05-05T06:00', dt.datetime(2010, 5, 5, 6), "ISO text"),
            (2451545.0, dt.datetime(2000, 1, 1, 12), "julian day"),
            (dt.time(6, 0), dt.time(6, 0), "time of day"),
        ]
        for rec, (value, expected, label) in enumerate(values):
            tbl.setCell('when', rec, value)
            self.isEqual(tbl.cell('when', rec), expected, "time cell from a " + label)
        self.isEqual(list(tbl.column('when')), [v[1] for v in values], "time column matches the cells")

        tbl.setCell('when', 5, dt.date(1800, 1, 1))
        self.isEqual(tbl.cell('when', 5), None, "a date outside the domain is undefined")
        self.isEqual(tbl.record(1), (dt.datetime(2000, 1, 1, 18, 30), None), "an empty time cell is None in a record")
        tbl.setCell('other', 0, dt.datetime(2001, 2, 3, 4, 5, 6))
        self.isEqual(tbl.cell('other', 0), dt.datetime(2001, 2, 3, 4, 5, 6), "column made with the 'time' domain")
        self.isEqual(tbl.select("when > '2005-01-01'"), (2,), "select on a time column")


if __name__ == "__main__":
    ut.main(verbosity=2)
