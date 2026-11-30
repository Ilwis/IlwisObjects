#include "qcolor.h"

#include "qdatastream.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <iterator>
#include <string>

namespace {

constexpr int UShortMax = 0xFFFF;

// Qt's qRound(double): halves upwards.
int qRound(double d)
{
    return d >= 0.0 ? int(d + 0.5) : int(d - double(int(d - 1)) + 0.5) + int(d - 1);
}

bool qFuzzyCompare(double p1, double p2)
{
    return std::fabs(p1 - p2) * 1000000000000. <= std::min(std::fabs(p1), std::fabs(p2));
}

bool qFuzzyIsNull(double d)
{
    return std::fabs(d) <= 0.000000000001;
}

// qt_div_257: a 16-bit component as 8 bits, rounded.
int div257(int x)
{
    return int((unsigned(x) + 128 - ((unsigned(x) + 128) >> 8)) >> 8);
}

double maxOf3(double a, double b, double c)
{
    return (a > b && a > c) ? a : (b > c ? b : c);
}

double minOf3(double a, double b, double c)
{
    return (a < b && a < c) ? a : (b < c ? b : c);
}

void warn(const char *message)
{
    std::cerr << message << '\n';
}

// QCOLOR_INT_RANGE_CHECK / QCOLOR_REAL_RANGE_CHECK: warn and clamp.
int clampInt(const char *fn, int value)
{
    if (value < 0 || value > 255) {
        std::cerr << fn << ": invalid value " << value << '\n';
        value = std::max(0, std::min(value, 255));
    }
    return value;
}

double clampReal(const char *fn, double value)
{
    if (value < 0.0 || value > 1.0) {
        std::cerr << fn << ": invalid value " << value << '\n';
        value = std::max(0.0, std::min(value, 1.0));
    }
    return value;
}

// Qt's rgbTbl: the SVG 1.0 color names plus "transparent", sorted, as 0xAARRGGBB.
struct RGBData
{
    const char *name;
    unsigned value;
};

constexpr RGBData rgbTbl[] = {
    {"aliceblue", 0xFFF0F8FF},
    {"antiquewhite", 0xFFFAEBD7},
    {"aqua", 0xFF00FFFF},
    {"aquamarine", 0xFF7FFFD4},
    {"azure", 0xFFF0FFFF},
    {"beige", 0xFFF5F5DC},
    {"bisque", 0xFFFFE4C4},
    {"black", 0xFF000000},
    {"blanchedalmond", 0xFFFFEBCD},
    {"blue", 0xFF0000FF},
    {"blueviolet", 0xFF8A2BE2},
    {"brown", 0xFFA52A2A},
    {"burlywood", 0xFFDEB887},
    {"cadetblue", 0xFF5F9EA0},
    {"chartreuse", 0xFF7FFF00},
    {"chocolate", 0xFFD2691E},
    {"coral", 0xFFFF7F50},
    {"cornflowerblue", 0xFF6495ED},
    {"cornsilk", 0xFFFFF8DC},
    {"crimson", 0xFFDC143C},
    {"cyan", 0xFF00FFFF},
    {"darkblue", 0xFF00008B},
    {"darkcyan", 0xFF008B8B},
    {"darkgoldenrod", 0xFFB8860B},
    {"darkgray", 0xFFA9A9A9},
    {"darkgreen", 0xFF006400},
    {"darkgrey", 0xFFA9A9A9},
    {"darkkhaki", 0xFFBDB76B},
    {"darkmagenta", 0xFF8B008B},
    {"darkolivegreen", 0xFF556B2F},
    {"darkorange", 0xFFFF8C00},
    {"darkorchid", 0xFF9932CC},
    {"darkred", 0xFF8B0000},
    {"darksalmon", 0xFFE9967A},
    {"darkseagreen", 0xFF8FBC8F},
    {"darkslateblue", 0xFF483D8B},
    {"darkslategray", 0xFF2F4F4F},
    {"darkslategrey", 0xFF2F4F4F},
    {"darkturquoise", 0xFF00CED1},
    {"darkviolet", 0xFF9400D3},
    {"deeppink", 0xFFFF1493},
    {"deepskyblue", 0xFF00BFFF},
    {"dimgray", 0xFF696969},
    {"dimgrey", 0xFF696969},
    {"dodgerblue", 0xFF1E90FF},
    {"firebrick", 0xFFB22222},
    {"floralwhite", 0xFFFFFAF0},
    {"forestgreen", 0xFF228B22},
    {"fuchsia", 0xFFFF00FF},
    {"gainsboro", 0xFFDCDCDC},
    {"ghostwhite", 0xFFF8F8FF},
    {"gold", 0xFFFFD700},
    {"goldenrod", 0xFFDAA520},
    {"gray", 0xFF808080},
    {"green", 0xFF008000},
    {"greenyellow", 0xFFADFF2F},
    {"grey", 0xFF808080},
    {"honeydew", 0xFFF0FFF0},
    {"hotpink", 0xFFFF69B4},
    {"indianred", 0xFFCD5C5C},
    {"indigo", 0xFF4B0082},
    {"ivory", 0xFFFFFFF0},
    {"khaki", 0xFFF0E68C},
    {"lavender", 0xFFE6E6FA},
    {"lavenderblush", 0xFFFFF0F5},
    {"lawngreen", 0xFF7CFC00},
    {"lemonchiffon", 0xFFFFFACD},
    {"lightblue", 0xFFADD8E6},
    {"lightcoral", 0xFFF08080},
    {"lightcyan", 0xFFE0FFFF},
    {"lightgoldenrodyellow", 0xFFFAFAD2},
    {"lightgray", 0xFFD3D3D3},
    {"lightgreen", 0xFF90EE90},
    {"lightgrey", 0xFFD3D3D3},
    {"lightpink", 0xFFFFB6C1},
    {"lightsalmon", 0xFFFFA07A},
    {"lightseagreen", 0xFF20B2AA},
    {"lightskyblue", 0xFF87CEFA},
    {"lightslategray", 0xFF778899},
    {"lightslategrey", 0xFF778899},
    {"lightsteelblue", 0xFFB0C4DE},
    {"lightyellow", 0xFFFFFFE0},
    {"lime", 0xFF00FF00},
    {"limegreen", 0xFF32CD32},
    {"linen", 0xFFFAF0E6},
    {"magenta", 0xFFFF00FF},
    {"maroon", 0xFF800000},
    {"mediumaquamarine", 0xFF66CDAA},
    {"mediumblue", 0xFF0000CD},
    {"mediumorchid", 0xFFBA55D3},
    {"mediumpurple", 0xFF9370DB},
    {"mediumseagreen", 0xFF3CB371},
    {"mediumslateblue", 0xFF7B68EE},
    {"mediumspringgreen", 0xFF00FA9A},
    {"mediumturquoise", 0xFF48D1CC},
    {"mediumvioletred", 0xFFC71585},
    {"midnightblue", 0xFF191970},
    {"mintcream", 0xFFF5FFFA},
    {"mistyrose", 0xFFFFE4E1},
    {"moccasin", 0xFFFFE4B5},
    {"navajowhite", 0xFFFFDEAD},
    {"navy", 0xFF000080},
    {"oldlace", 0xFFFDF5E6},
    {"olive", 0xFF808000},
    {"olivedrab", 0xFF6B8E23},
    {"orange", 0xFFFFA500},
    {"orangered", 0xFFFF4500},
    {"orchid", 0xFFDA70D6},
    {"palegoldenrod", 0xFFEEE8AA},
    {"palegreen", 0xFF98FB98},
    {"paleturquoise", 0xFFAFEEEE},
    {"palevioletred", 0xFFDB7093},
    {"papayawhip", 0xFFFFEFD5},
    {"peachpuff", 0xFFFFDAB9},
    {"peru", 0xFFCD853F},
    {"pink", 0xFFFFC0CB},
    {"plum", 0xFFDDA0DD},
    {"powderblue", 0xFFB0E0E6},
    {"purple", 0xFF800080},
    {"red", 0xFFFF0000},
    {"rosybrown", 0xFFBC8F8F},
    {"royalblue", 0xFF4169E1},
    {"saddlebrown", 0xFF8B4513},
    {"salmon", 0xFFFA8072},
    {"sandybrown", 0xFFF4A460},
    {"seagreen", 0xFF2E8B57},
    {"seashell", 0xFFFFF5EE},
    {"sienna", 0xFFA0522D},
    {"silver", 0xFFC0C0C0},
    {"skyblue", 0xFF87CEEB},
    {"slateblue", 0xFF6A5ACD},
    {"slategray", 0xFF708090},
    {"slategrey", 0xFF708090},
    {"snow", 0xFFFFFAFA},
    {"springgreen", 0xFF00FF7F},
    {"steelblue", 0xFF4682B4},
    {"tan", 0xFFD2B48C},
    {"teal", 0xFF008080},
    {"thistle", 0xFFD8BFD8},
    {"tomato", 0xFFFF6347},
    {"transparent", 0x00000000},
    {"turquoise", 0xFF40E0D0},
    {"violet", 0xFFEE82EE},
    {"wheat", 0xFFF5DEB3},
    {"white", 0xFFFFFFFF},
    {"whitesmoke", 0xFFF5F5F5},
    {"yellow", 0xFFFFFF00},
    {"yellowgreen", 0xFF9ACD32},
};

// get_named_rgb: lower case, spaces and tabs removed, then looked up.
bool namedRgb(const QString &name, unsigned &rgb)
{
    if (name.size() > 255)
        return false;
    std::string key;
    for (QChar c : name) {
        if (c != QChar(u'\t') && c != QChar(u' '))
            key.push_back(c.toLower().toLatin1());
    }
    const RGBData *end = std::end(rgbTbl);
    const RGBData *r = std::lower_bound(std::begin(rgbTbl), end, key,
                                        [](const RGBData &d, const std::string &k) { return std::strcmp(d.name, k.c_str()) < 0; });
    if (r == end || std::strcmp(key.c_str(), r->name) != 0)
        return false;
    rgb = r->value;
    return true;
}

int hexDigit(char c)
{
    if (c >= '0' && c <= '9')
        return c - '0';
    if (c >= 'a' && c <= 'f')
        return c - 'a' + 10;
    if (c >= 'A' && c <= 'F')
        return c - 'A' + 10;
    return -1;
}

// hex2int: n hex digits, -1 if one is not a hex digit.
int hex2int(const char *s, int n)
{
    int result = 0;
    for (; n > 0; --n) {
        const int h = hexDigit(*s++);
        if (h < 0)
            return -1;
        result = result * 16 + h;
    }
    return result;
}

// get_hex_rgb: "#..." as 16-bit components.
bool hexRgb(const QString &name, int &a, int &r, int &g, int &b)
{
    if (name.size() > 13)
        return false;
    char tmp[16];
    std::size_t len = 0;
    for (QChar c : name)
        tmp[len++] = c.toLatin1();
    tmp[len] = 0;
    const char *s = tmp + 1;
    --len;
    a = 65535;
    if (len == 12) {
        r = hex2int(s + 0, 4);
        g = hex2int(s + 4, 4);
        b = hex2int(s + 8, 4);
    } else if (len == 9) {
        r = hex2int(s + 0, 3);
        g = hex2int(s + 3, 3);
        b = hex2int(s + 6, 3);
        if (r == -1 || g == -1 || b == -1)
            return false;
        r = (r << 4) | (r >> 8);
        g = (g << 4) | (g >> 8);
        b = (b << 4) | (b >> 8);
    } else if (len == 8) {
        a = hex2int(s + 0, 2) * 0x101;
        r = hex2int(s + 2, 2) * 0x101;
        g = hex2int(s + 4, 2) * 0x101;
        b = hex2int(s + 6, 2) * 0x101;
    } else if (len == 6) {
        r = hex2int(s + 0, 2) * 0x101;
        g = hex2int(s + 2, 2) * 0x101;
        b = hex2int(s + 4, 2) * 0x101;
    } else if (len == 3) {
        r = hex2int(s + 0, 1) * 0x1111;
        g = hex2int(s + 1, 1) * 0x1111;
        b = hex2int(s + 2, 1) * 0x1111;
    } else {
        r = g = b = -1;
    }
    return unsigned(r) <= 65535 && unsigned(g) <= 65535 && unsigned(b) <= 65535 && unsigned(a) <= 65535;
}

} // namespace

QColor::QColor(int r, int g, int b, int a) noexcept
{
    if (unsigned(r) <= 255 && unsigned(g) <= 255 && unsigned(b) <= 255 && unsigned(a) <= 255) {
        cspec = Rgb;
        ct[A] = static_cast<unsigned short>(a * 0x101);
        ct[C1] = static_cast<unsigned short>(r * 0x101);
        ct[C2] = static_cast<unsigned short>(g * 0x101);
        ct[C3] = static_cast<unsigned short>(b * 0x101);
        ct[C4] = 0;
    } else {
        // Qt: an invalid spec with all components 0.
        ct[A] = ct[C1] = ct[C2] = ct[C3] = ct[C4] = 0;
    }
}

QColor::QColor(const QString &name)
{
    setNamedColor(name);
}

QColor::QColor(const char *name) : QColor(QString::fromLatin1(name ? name : ""))
{
}

void QColor::invalidate() noexcept
{
    cspec = Invalid;
    ct[A] = UShortMax;
    ct[C1] = ct[C2] = ct[C3] = ct[C4] = 0;
}

// QColor::setColorFromString.
void QColor::setNamedColor(const QString &name)
{
    if (name.size() == 0) {
        invalidate();
        return;
    }
    if (name[0] == QChar(u'#')) {
        int a = 0, r = 0, g = 0, b = 0;
        if (hexRgb(name, a, r, g, b)) {
            cspec = Rgb;
            ct[A] = static_cast<unsigned short>(a);
            ct[C1] = static_cast<unsigned short>(r);
            ct[C2] = static_cast<unsigned short>(g);
            ct[C3] = static_cast<unsigned short>(b);
            ct[C4] = 0;
        } else {
            invalidate();
        }
        return;
    }
    unsigned rgb = 0;
    if (namedRgb(name, rgb)) {
        cspec = Rgb;
        ct[A] = static_cast<unsigned short>((rgb >> 24) * 0x101);
        ct[C1] = static_cast<unsigned short>(((rgb >> 16) & 0xFF) * 0x101);
        ct[C2] = static_cast<unsigned short>(((rgb >> 8) & 0xFF) * 0x101);
        ct[C3] = static_cast<unsigned short>((rgb & 0xFF) * 0x101);
        ct[C4] = 0;
    } else {
        invalidate();
    }
}

QString QColor::name(NameFormat format) const
{
    const QColor c = (cspec != Invalid && cspec != Rgb) ? toRgb() : *this;
    char buf[16];
    if (format == HexArgb)
        std::snprintf(buf, sizeof buf, "#%02x%02x%02x%02x", div257(c.ct[A]), div257(c.ct[C1]), div257(c.ct[C2]),
                      div257(c.ct[C3]));
    else
        std::snprintf(buf, sizeof buf, "#%02x%02x%02x", div257(c.ct[C1]), div257(c.ct[C2]), div257(c.ct[C3]));
    return QString(buf);
}

// ---- conversions (QColor::toRgb / toHsv / toHsl / toCmyk) ----

QColor QColor::toRgb() const noexcept
{
    if (!isValid() || cspec == Rgb)
        return *this;
    QColor color;
    color.cspec = Rgb;
    color.ct[A] = ct[A];
    color.ct[C4] = 0;
    switch (cspec) {
    case Hsv: {
        if (ct[C2] == 0 || ct[C1] == UShortMax) {
            color.ct[C1] = color.ct[C2] = color.ct[C3] = ct[C3];
            break;
        }
        const double h = ct[C1] == 36000 ? 0 : ct[C1] / 6000.;
        const double s = ct[C2] / double(UShortMax);
        const double v = ct[C3] / double(UShortMax);
        const int i = int(h);
        const double f = h - i;
        const double p = v * (1.0 - s);
        double rgb[3] = {0, 0, 0};
        if (i & 1) {
            const double q = v * (1.0 - (s * f));
            switch (i) {
            case 1: rgb[0] = q; rgb[1] = v; rgb[2] = p; break;
            case 3: rgb[0] = p; rgb[1] = q; rgb[2] = v; break;
            case 5: rgb[0] = v; rgb[1] = p; rgb[2] = q; break;
            }
        } else {
            const double t = v * (1.0 - (s * (1.0 - f)));
            switch (i) {
            case 0: rgb[0] = v; rgb[1] = t; rgb[2] = p; break;
            case 2: rgb[0] = p; rgb[1] = v; rgb[2] = t; break;
            case 4: rgb[0] = t; rgb[1] = p; rgb[2] = v; break;
            }
        }
        for (int k = 0; k < 3; ++k)
            color.ct[C1 + k] = static_cast<unsigned short>(qRound(rgb[k] * UShortMax));
        break;
    }
    case Hsl: {
        if (ct[C2] == 0 || ct[C1] == UShortMax) {
            color.ct[C1] = color.ct[C2] = color.ct[C3] = ct[C3];
        } else if (ct[C3] == 0) {
            color.ct[C1] = color.ct[C2] = color.ct[C3] = 0;
        } else {
            const double h = ct[C1] == 36000 ? 0 : ct[C1] / 36000.;
            const double s = ct[C2] / double(UShortMax);
            const double l = ct[C3] / double(UShortMax);
            const double temp2 = l < 0.5 ? l * (1.0 + s) : l + s - (l * s);
            const double temp1 = (2.0 * l) - temp2;
            double temp3[3] = {h + (1.0 / 3.0), h, h - (1.0 / 3.0)};
            for (int i = 0; i != 3; ++i) {
                if (temp3[i] < 0.0)
                    temp3[i] += 1.0;
                else if (temp3[i] > 1.0)
                    temp3[i] -= 1.0;
                const double sixtemp3 = temp3[i] * 6.0;
                double value;
                if (sixtemp3 < 1.0)
                    value = temp1 + (temp2 - temp1) * sixtemp3;
                else if ((temp3[i] * 2.0) < 1.0)
                    value = temp2;
                else if ((temp3[i] * 3.0) < 2.0)
                    value = temp1 + (temp2 - temp1) * (2.0 / 3.0 - temp3[i]) * 6.0;
                else
                    value = temp1;
                color.ct[i + 1] = static_cast<unsigned short>(qRound(value * UShortMax));
            }
            for (int k = C1; k <= C3; ++k) {
                if (color.ct[k] == 1)
                    color.ct[k] = 0;
            }
        }
        break;
    }
    case Cmyk: {
        const double c = ct[C1] / double(UShortMax);
        const double m = ct[C2] / double(UShortMax);
        const double y = ct[C3] / double(UShortMax);
        const double k = ct[C4] / double(UShortMax);
        color.ct[C1] = static_cast<unsigned short>(qRound((1.0 - (c * (1.0 - k) + k)) * UShortMax));
        color.ct[C2] = static_cast<unsigned short>(qRound((1.0 - (m * (1.0 - k) + k)) * UShortMax));
        color.ct[C3] = static_cast<unsigned short>(qRound((1.0 - (y * (1.0 - k) + k)) * UShortMax));
        break;
    }
    default:
        break;
    }
    return color;
}

QColor QColor::toHsv() const noexcept
{
    if (!isValid() || cspec == Hsv)
        return *this;
    if (cspec != Rgb)
        return toRgb().toHsv();
    QColor color;
    color.cspec = Hsv;
    color.ct[A] = ct[A];
    color.ct[C4] = 0;
    const double r = ct[C1] / double(UShortMax);
    const double g = ct[C2] / double(UShortMax);
    const double b = ct[C3] / double(UShortMax);
    const double max = maxOf3(r, g, b);
    const double min = minOf3(r, g, b);
    const double delta = max - min;
    color.ct[C3] = static_cast<unsigned short>(qRound(max * UShortMax));
    if (qFuzzyIsNull(delta)) {
        color.ct[C1] = UShortMax; // achromatic
        color.ct[C2] = 0;
    } else {
        double hue = 0;
        color.ct[C2] = static_cast<unsigned short>(qRound((delta / max) * UShortMax));
        if (qFuzzyCompare(r, max))
            hue = (g - b) / delta;
        else if (qFuzzyCompare(g, max))
            hue = 2.0 + (b - r) / delta;
        else if (qFuzzyCompare(b, max))
            hue = 4.0 + (r - g) / delta;
        hue *= 60.0;
        if (hue < 0.0)
            hue += 360.0;
        color.ct[C1] = static_cast<unsigned short>(qRound(hue * 100));
    }
    return color;
}

QColor QColor::toHsl() const noexcept
{
    if (!isValid() || cspec == Hsl)
        return *this;
    if (cspec != Rgb)
        return toRgb().toHsl();
    QColor color;
    color.cspec = Hsl;
    color.ct[A] = ct[A];
    color.ct[C4] = 0;
    const double r = ct[C1] / double(UShortMax);
    const double g = ct[C2] / double(UShortMax);
    const double b = ct[C3] / double(UShortMax);
    const double max = maxOf3(r, g, b);
    const double min = minOf3(r, g, b);
    const double delta = max - min;
    const double delta2 = max + min;
    const double lightness = 0.5 * delta2;
    color.ct[C3] = static_cast<unsigned short>(qRound(lightness * UShortMax));
    if (qFuzzyIsNull(delta)) {
        color.ct[C1] = UShortMax; // achromatic
        color.ct[C2] = 0;
    } else {
        double hue = 0;
        if (lightness < 0.5)
            color.ct[C2] = static_cast<unsigned short>(qRound((delta / delta2) * UShortMax));
        else
            color.ct[C2] = static_cast<unsigned short>(qRound((delta / (2.0 - delta2)) * UShortMax));
        if (qFuzzyCompare(r, max))
            hue = (g - b) / delta;
        else if (qFuzzyCompare(g, max))
            hue = 2.0 + (b - r) / delta;
        else if (qFuzzyCompare(b, max))
            hue = 4.0 + (r - g) / delta;
        hue *= 60.0;
        if (hue < 0.0)
            hue += 360.0;
        color.ct[C1] = static_cast<unsigned short>(qRound(hue * 100));
    }
    return color;
}

QColor QColor::toCmyk() const noexcept
{
    if (!isValid() || cspec == Cmyk)
        return *this;
    if (cspec != Rgb)
        return toRgb().toCmyk();
    QColor color;
    color.cspec = Cmyk;
    color.ct[A] = ct[A];
    if (!ct[C1] && !ct[C2] && !ct[C3]) {
        color.ct[C1] = color.ct[C2] = color.ct[C3] = 0;
        color.ct[C4] = UShortMax;
    } else {
        double c = 1.0 - ct[C1] / double(UShortMax);
        double m = 1.0 - ct[C2] / double(UShortMax);
        double y = 1.0 - ct[C3] / double(UShortMax);
        const double k = std::min(c, std::min(m, y));
        c = (c - k) / (1.0 - k);
        m = (m - k) / (1.0 - k);
        y = (y - k) / (1.0 - k);
        color.ct[C1] = static_cast<unsigned short>(qRound(c * UShortMax));
        color.ct[C2] = static_cast<unsigned short>(qRound(m * UShortMax));
        color.ct[C3] = static_cast<unsigned short>(qRound(y * UShortMax));
        color.ct[C4] = static_cast<unsigned short>(qRound(k * UShortMax));
    }
    return color;
}

// ---- component accessors ----
// As in Qt, an invalid color reads its stored components directly.

int QColor::red() const noexcept
{
    return (cspec != Invalid && cspec != Rgb) ? toRgb().red() : div257(ct[C1]);
}

int QColor::green() const noexcept
{
    return (cspec != Invalid && cspec != Rgb) ? toRgb().green() : div257(ct[C2]);
}

int QColor::blue() const noexcept
{
    return (cspec != Invalid && cspec != Rgb) ? toRgb().blue() : div257(ct[C3]);
}

int QColor::alpha() const noexcept
{
    return div257(ct[A]);
}

QRgb QColor::rgba() const noexcept
{
    if (cspec != Invalid && cspec != Rgb)
        return toRgb().rgba();
    return qRgba(div257(ct[C1]), div257(ct[C2]), div257(ct[C3]), div257(ct[A]));
}

qreal QColor::redF() const noexcept
{
    return (cspec != Invalid && cspec != Rgb) ? toRgb().redF() : ct[C1] / double(UShortMax);
}

qreal QColor::greenF() const noexcept
{
    return (cspec != Invalid && cspec != Rgb) ? toRgb().greenF() : ct[C2] / double(UShortMax);
}

qreal QColor::blueF() const noexcept
{
    return (cspec != Invalid && cspec != Rgb) ? toRgb().blueF() : ct[C3] / double(UShortMax);
}

qreal QColor::alphaF() const noexcept
{
    return ct[A] / double(UShortMax);
}

int QColor::hue() const noexcept
{
    if (cspec != Invalid && cspec != Hsv)
        return toHsv().hue();
    return ct[C1] == UShortMax ? -1 : ct[C1] / 100;
}

int QColor::saturation() const noexcept
{
    if (cspec != Invalid && cspec != Hsv)
        return toHsv().saturation();
    return div257(ct[C2]);
}

qreal QColor::hueF() const noexcept
{
    if (cspec != Invalid && cspec != Hsv)
        return toHsv().hueF();
    return ct[C1] == UShortMax ? -1.0 : ct[C1] / 36000.0;
}

qreal QColor::saturationF() const noexcept
{
    if (cspec != Invalid && cspec != Hsv)
        return toHsv().saturationF();
    return ct[C2] / double(UShortMax);
}

int QColor::lightness() const noexcept
{
    if (cspec != Invalid && cspec != Hsl)
        return toHsl().lightness();
    return div257(ct[C3]);
}

qreal QColor::lightnessF() const noexcept
{
    if (cspec != Invalid && cspec != Hsl)
        return toHsl().lightnessF();
    return ct[C3] / double(UShortMax);
}

int QColor::cyan() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().cyan() : div257(ct[C1]);
}

int QColor::magenta() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().magenta() : div257(ct[C2]);
}

int QColor::yellow() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().yellow() : div257(ct[C3]);
}

int QColor::black() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().black() : div257(ct[C4]);
}

qreal QColor::cyanF() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().cyanF() : ct[C1] / double(UShortMax);
}

qreal QColor::magentaF() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().magentaF() : ct[C2] / double(UShortMax);
}

qreal QColor::yellowF() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().yellowF() : ct[C3] / double(UShortMax);
}

qreal QColor::blackF() const noexcept
{
    return (cspec != Invalid && cspec != Cmyk) ? toCmyk().blackF() : ct[C4] / double(UShortMax);
}

void QColor::getRgbF(qreal *r, qreal *g, qreal *b, qreal *a) const
{
    if (!r || !g || !b || cspec == Invalid)
        return;
    if (cspec != Rgb) {
        toRgb().getRgbF(r, g, b, a);
        return;
    }
    *r = ct[C1] / double(UShortMax);
    *g = ct[C2] / double(UShortMax);
    *b = ct[C3] / double(UShortMax);
    if (a)
        *a = ct[A] / double(UShortMax);
}

void QColor::getHslF(qreal *h, qreal *s, qreal *l, qreal *a) const
{
    if (!h || !s || !l)
        return;
    if (cspec != Invalid && cspec != Hsl) {
        toHsl().getHslF(h, s, l, a);
        return;
    }
    *h = ct[C1] == UShortMax ? -1.0 : ct[C1] / 36000.0;
    *s = ct[C2] / double(UShortMax);
    *l = ct[C3] / double(UShortMax);
    if (a)
        *a = ct[A] / double(UShortMax);
}

void QColor::getCmykF(qreal *c, qreal *m, qreal *y, qreal *k, qreal *a) const
{
    if (!c || !m || !y || !k)
        return;
    if (cspec != Invalid && cspec != Cmyk) {
        toCmyk().getCmykF(c, m, y, k, a);
        return;
    }
    *c = ct[C1] / double(UShortMax);
    *m = ct[C2] / double(UShortMax);
    *y = ct[C3] / double(UShortMax);
    *k = ct[C4] / double(UShortMax);
    if (a)
        *a = ct[A] / double(UShortMax);
}

// ---- setters ----

void QColor::setRgb(int r, int g, int b, int a)
{
    if (unsigned(r) > 255 || unsigned(g) > 255 || unsigned(b) > 255 || unsigned(a) > 255) {
        warn("QColor::setRgb: RGB parameters out of range");
        invalidate();
        return;
    }
    cspec = Rgb;
    ct[A] = static_cast<unsigned short>(a * 0x101);
    ct[C1] = static_cast<unsigned short>(r * 0x101);
    ct[C2] = static_cast<unsigned short>(g * 0x101);
    ct[C3] = static_cast<unsigned short>(b * 0x101);
    ct[C4] = 0;
}

// Qt 5.12: out-of-range values make the color invalid (later Qt versions use ExtendedRgb).
void QColor::setRgbF(qreal r, qreal g, qreal b, qreal a)
{
    if (r < 0.0 || r > 1.0 || g < 0.0 || g > 1.0 || b < 0.0 || b > 1.0 || a < 0.0 || a > 1.0) {
        warn("QColor::setRgbF: RGB parameters out of range");
        invalidate();
        return;
    }
    cspec = Rgb;
    ct[A] = static_cast<unsigned short>(qRound(a * UShortMax));
    ct[C1] = static_cast<unsigned short>(qRound(r * UShortMax));
    ct[C2] = static_cast<unsigned short>(qRound(g * UShortMax));
    ct[C3] = static_cast<unsigned short>(qRound(b * UShortMax));
    ct[C4] = 0;
}

void QColor::setHsl(int h, int s, int l, int a)
{
    if (h < -1 || unsigned(s) > 255 || unsigned(l) > 255 || unsigned(a) > 255) {
        warn("QColor::setHsl: HSL parameters out of range");
        invalidate();
        return;
    }
    cspec = Hsl;
    ct[A] = static_cast<unsigned short>(a * 0x101);
    ct[C1] = static_cast<unsigned short>(h == -1 ? UShortMax : (h % 360) * 100);
    ct[C2] = static_cast<unsigned short>(s * 0x101);
    ct[C3] = static_cast<unsigned short>(l * 0x101);
    ct[C4] = 0;
}

void QColor::setHslF(qreal h, qreal s, qreal l, qreal a)
{
    if (((h < 0.0 || h > 1.0) && h != -1.0) || s < 0.0 || s > 1.0 || l < 0.0 || l > 1.0 || a < 0.0 || a > 1.0) {
        warn("QColor::setHslF: HSL parameters out of range");
        return;
    }
    cspec = Hsl;
    ct[A] = static_cast<unsigned short>(qRound(a * UShortMax));
    ct[C1] = static_cast<unsigned short>(h == -1.0 ? UShortMax : qRound(h * 36000));
    ct[C2] = static_cast<unsigned short>(qRound(s * UShortMax));
    ct[C3] = static_cast<unsigned short>(qRound(l * UShortMax));
    ct[C4] = 0;
}

void QColor::setCmyk(int c, int m, int y, int k, int a)
{
    if (c < 0 || c > 255 || m < 0 || m > 255 || y < 0 || y > 255 || k < 0 || k > 255 || a < 0 || a > 255) {
        warn("QColor::setCmyk: CMYK parameters out of range");
        return;
    }
    cspec = Cmyk;
    ct[A] = static_cast<unsigned short>(a * 0x101);
    ct[C1] = static_cast<unsigned short>(c * 0x101);
    ct[C2] = static_cast<unsigned short>(m * 0x101);
    ct[C3] = static_cast<unsigned short>(y * 0x101);
    ct[C4] = static_cast<unsigned short>(k * 0x101);
}

void QColor::setCmykF(qreal c, qreal m, qreal y, qreal k, qreal a)
{
    if (c < 0.0 || c > 1.0 || m < 0.0 || m > 1.0 || y < 0.0 || y > 1.0 || k < 0.0 || k > 1.0 || a < 0.0 || a > 1.0) {
        warn("QColor::setCmykF: CMYK parameters out of range");
        return;
    }
    cspec = Cmyk;
    ct[A] = static_cast<unsigned short>(qRound(a * UShortMax));
    ct[C1] = static_cast<unsigned short>(qRound(c * UShortMax));
    ct[C2] = static_cast<unsigned short>(qRound(m * UShortMax));
    ct[C3] = static_cast<unsigned short>(qRound(y * UShortMax));
    ct[C4] = static_cast<unsigned short>(qRound(k * UShortMax));
}

void QColor::setAlpha(int alpha)
{
    ct[A] = static_cast<unsigned short>(clampInt("QColor::setAlpha", alpha) * 0x101);
}

void QColor::setAlphaF(qreal alpha)
{
    ct[A] = static_cast<unsigned short>(qRound(clampReal("QColor::setAlphaF", alpha) * UShortMax));
}

void QColor::setRed(int red)
{
    red = clampInt("QColor::setRed", red);
    if (cspec != Rgb)
        setRgb(red, green(), blue(), alpha());
    else
        ct[C1] = static_cast<unsigned short>(red * 0x101);
}

void QColor::setGreen(int green)
{
    green = clampInt("QColor::setGreen", green);
    if (cspec != Rgb)
        setRgb(red(), green, blue(), alpha());
    else
        ct[C2] = static_cast<unsigned short>(green * 0x101);
}

void QColor::setBlue(int blue)
{
    blue = clampInt("QColor::setBlue", blue);
    if (cspec != Rgb)
        setRgb(red(), green(), blue, alpha());
    else
        ct[C3] = static_cast<unsigned short>(blue * 0x101);
}

// QColor::operator== (without ExtendedRgb).
bool operator==(const QColor &a, const QColor &b) noexcept
{
    if (a.cspec == QColor::Hsl && b.cspec == QColor::Hsl) {
        return a.ct[QColor::A] == b.ct[QColor::A] && a.ct[QColor::C1] % 36000 == b.ct[QColor::C1] % 36000 &&
               (std::abs(a.ct[QColor::C2] - b.ct[QColor::C2]) < 50 || a.ct[QColor::C3] == 0 ||
                b.ct[QColor::C3] == 0 || a.ct[QColor::C3] == UShortMax || b.ct[QColor::C3] == UShortMax) &&
               std::abs(a.ct[QColor::C3] - b.ct[QColor::C3]) < 50;
    }
    return a.cspec == b.cspec && a.ct[QColor::A] == b.ct[QColor::A] &&
           ((a.cspec == QColor::Hsv && a.ct[QColor::C1] % 36000 == b.ct[QColor::C1] % 36000) ||
            a.ct[QColor::C1] == b.ct[QColor::C1]) &&
           a.ct[QColor::C2] == b.ct[QColor::C2] && a.ct[QColor::C3] == b.ct[QColor::C3] &&
           a.ct[QColor::C4] == b.ct[QColor::C4];
}

QDataStream &operator<<(QDataStream &stream, const QColor &color)
{
    stream << qint8(color.cspec);
    for (unsigned short c : color.ct)
        stream << quint16(c);
    return stream;
}

QDataStream &operator>>(QDataStream &stream, QColor &color)
{
    qint8 s = 0;
    stream >> s;
    quint16 v[5] = {0, 0, 0, 0, 0};
    for (quint16 &c : v)
        stream >> c;
    // Qt takes the spec as it is; one this wrapper does not have (ExtendedRgb) reads as invalid.
    color.cspec = (s >= QColor::Invalid && s <= QColor::Hsl) ? QColor::Spec(s) : QColor::Invalid;
    for (int i = 0; i < 5; ++i)
        color.ct[i] = v[i];
    return stream;
}
