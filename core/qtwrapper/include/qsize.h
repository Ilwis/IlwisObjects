#pragma once
// IWYU pragma: private, include <QSize>

#include "qglobal.h"

#include <cassert>
#include <cmath>

namespace qtwrapper {

// Qt's qRound(double): to the nearest integer, halves up (-2.5 gives -2).
constexpr int roundToInt(double d) noexcept
{
    return d >= 0.0 ? int(d + 0.5) : int(d - double(int(d - 1)) + 0.5) + int(d - 1);
}

} // namespace qtwrapper

// The subset of Qt 5.12's QSize used by IlwisObjects: a width and a height in whole numbers.
// Default constructed it is invalid (-1 x -1).
class KERNELSHARED_EXPORT QSize
{
public:
    constexpr QSize() noexcept = default;
    constexpr QSize(int width, int height) noexcept : wd(width), ht(height) {}

    // Both 0.
    constexpr bool isNull() const noexcept { return wd == 0 && ht == 0; }
    // Either is below 1.
    constexpr bool isEmpty() const noexcept { return wd < 1 || ht < 1; }
    // Neither is negative.
    constexpr bool isValid() const noexcept { return wd >= 0 && ht >= 0; }

    constexpr int width() const noexcept { return wd; }
    constexpr int height() const noexcept { return ht; }
    void setWidth(int width) noexcept { wd = width; }
    void setHeight(int height) noexcept { ht = height; }
    int &rwidth() noexcept { return wd; }
    int &rheight() noexcept { return ht; }

    QSize &operator+=(const QSize &size) noexcept
    {
        wd += size.wd;
        ht += size.ht;
        return *this;
    }
    QSize &operator-=(const QSize &size) noexcept
    {
        wd -= size.wd;
        ht -= size.ht;
        return *this;
    }
    // Both multiplied, then rounded as Qt's qRound (halves up).
    QSize &operator*=(qreal factor) noexcept
    {
        wd = qtwrapper::roundToInt(wd * factor);
        ht = qtwrapper::roundToInt(ht * factor);
        return *this;
    }
    // Both divided, then rounded as by *=. divisor must not be (nearly) 0.
    QSize &operator/=(qreal divisor)
    {
        assert(std::fabs(divisor) > 0.000000000001); // Qt: Q_ASSERT(!qFuzzyIsNull(c))
        wd = qtwrapper::roundToInt(wd / divisor);
        ht = qtwrapper::roundToInt(ht / divisor);
        return *this;
    }

    friend constexpr bool operator==(const QSize &s1, const QSize &s2) noexcept
    {
        return s1.wd == s2.wd && s1.ht == s2.ht;
    }
    friend constexpr bool operator!=(const QSize &s1, const QSize &s2) noexcept
    {
        return s1.wd != s2.wd || s1.ht != s2.ht;
    }
    friend constexpr const QSize operator+(const QSize &s1, const QSize &s2) noexcept
    {
        return QSize(s1.wd + s2.wd, s1.ht + s2.ht);
    }
    friend constexpr const QSize operator-(const QSize &s1, const QSize &s2) noexcept
    {
        return QSize(s1.wd - s2.wd, s1.ht - s2.ht);
    }
    // Rounded as by *= and /=.
    friend constexpr const QSize operator*(const QSize &size, qreal factor) noexcept
    {
        return QSize(qtwrapper::roundToInt(size.wd * factor), qtwrapper::roundToInt(size.ht * factor));
    }
    friend constexpr const QSize operator*(qreal factor, const QSize &size) noexcept
    {
        return size * factor;
    }
    friend const QSize operator/(const QSize &size, qreal divisor)
    {
        QSize result(size);
        return result /= divisor;
    }

private:
    int wd = -1;
    int ht = -1;
};

class QDataStream;

// As in Qt: width and height as qint32 (as qint16 for stream version 1).
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &stream, const QSize &size);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &stream, QSize &size);
