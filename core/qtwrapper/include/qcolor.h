#pragma once
// IWYU pragma: private, include <QColor>

#include "qglobal.h"
#include "qstring.h"

class QDataStream;

// As Qt's qrgb.h: an ARGB quadruplet, 0xAARRGGBB.
typedef unsigned int QRgb;

inline constexpr QRgb qRgba(int r, int g, int b, int a)
{
    return ((a & 0xffu) << 24) | ((r & 0xffu) << 16) | ((g & 0xffu) << 8) | (b & 0xffu);
}

// The subset of Qt 5.12's QColor used by IlwisObjects (and its GDAL connector), ported from Qt's
// qcolor.cpp: a color held as RGB, HSV, HSL or CMYK with 16-bit components plus alpha, converted
// on demand exactly as Qt does (same rounding). The int accessors are 0 ... 255 (hue 0 ... 359,
// -1 for achromatic colors), the F accessors 0.0 ... 1.0.
//
// As in Qt, hue() and saturation() (and hueF / saturationF) are the HSV values; lightness() is
// HSL's. A default constructed QColor is invalid. Out-of-range values are reported on stderr with
// Qt's warnings. Difference from Qt 5.14+: no ExtendedRgb (floating-point) colors, as in Qt 5.12.
class KERNELSHARED_EXPORT QColor
{
public:
    enum Spec { Invalid, Rgb, Hsv, Cmyk, Hsl };
    enum NameFormat { HexRgb, HexArgb };

    QColor() noexcept = default;
    // Invalid when a value is outside 0 ... 255.
    QColor(int r, int g, int b, int a = 255) noexcept;
    // A name as setNamedColor() takes it; invalid if it is not one.
    QColor(const QString &name);
    QColor(const char *name);

    bool isValid() const noexcept { return cspec != Invalid; }

    int red() const noexcept;
    int green() const noexcept;
    int blue() const noexcept;
    int alpha() const noexcept;
    qreal redF() const noexcept;
    qreal greenF() const noexcept;
    qreal blueF() const noexcept;
    qreal alphaF() const noexcept;
    // The color as 0xAARRGGBB (converted to RGB first); an invalid color gives 0xff000000, as in Qt.
    QRgb rgba() const noexcept;

    // HSV hue and saturation.
    int hue() const noexcept;
    int saturation() const noexcept;
    qreal hueF() const noexcept;
    qreal saturationF() const noexcept;
    // HSL lightness.
    int lightness() const noexcept;
    qreal lightnessF() const noexcept;

    int cyan() const noexcept;
    int magenta() const noexcept;
    int yellow() const noexcept;
    int black() const noexcept;
    qreal cyanF() const noexcept;
    qreal magentaF() const noexcept;
    qreal yellowF() const noexcept;
    qreal blackF() const noexcept;

    // Nothing is written through null pointers (a is optional). getRgbF leaves the values
    // alone for an invalid color, as Qt does.
    void getRgbF(qreal *r, qreal *g, qreal *b, qreal *a = nullptr) const;
    void getHslF(qreal *h, qreal *s, qreal *l, qreal *a = nullptr) const;
    void getCmykF(qreal *c, qreal *m, qreal *y, qreal *k, qreal *a = nullptr) const;

    // As in Qt: setRgb/setHsl with a value out of range make the color invalid; setRgbF too;
    // setHslF, setCmyk and setCmykF leave it unchanged. Hue -1 means achromatic.
    void setRgb(int r, int g, int b, int a = 255);
    void setRgbF(qreal r, qreal g, qreal b, qreal a = 1.0);
    void setHsl(int h, int s, int l, int a = 255);
    void setHslF(qreal h, qreal s, qreal l, qreal a = 1.0);
    void setCmyk(int c, int m, int y, int k, int a = 255);
    void setCmykF(qreal c, qreal m, qreal y, qreal k, qreal a = 1.0);
    // Values out of range are clamped (with a warning), as in Qt.
    void setAlpha(int alpha);
    void setAlphaF(qreal alpha);
    void setRed(int red);
    void setGreen(int green);
    void setBlue(int blue);

    // "#rrggbb" or (HexArgb) "#aarrggbb", lower case.
    QString name(NameFormat format = HexRgb) const;
    // "#rgb", "#rrggbb", "#aarrggbb", "#rrrgggbbb", "#rrrrggggbbbb", or one of the 148 SVG/CSS
    // color names ("steelblue", "transparent"; any case, spaces ignored). Anything else makes the
    // color invalid; an empty name too.
    void setNamedColor(const QString &name);

    // As in Qt: the same spec and components (HSL and HSV hues modulo 360 degrees, HSL with a
    // small tolerance).
    friend KERNELSHARED_EXPORT bool operator==(const QColor &a, const QColor &b) noexcept;
    friend bool operator!=(const QColor &a, const QColor &b) noexcept { return !(a == b); }

private:
    friend KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &stream, const QColor &color);
    friend KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &stream, QColor &color);

    // Qt's ct.array: alpha, then red/green/blue/pad, hue/saturation/value/pad,
    // hue/saturation/lightness/pad or cyan/magenta/yellow/black.
    enum { A = 0, C1 = 1, C2 = 2, C3 = 3, C4 = 4 };

    void invalidate() noexcept;
    QColor toRgb() const noexcept;
    QColor toHsv() const noexcept;
    QColor toHsl() const noexcept;
    QColor toCmyk() const noexcept;

    Spec cspec = Invalid;
    unsigned short ct[5] = {0xFFFF, 0, 0, 0, 0};
};

// Qt's format (stream version 7 and later): spec (qint8), then alpha and four components
// (quint16 each).
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &stream, const QColor &color);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &stream, QColor &color);
