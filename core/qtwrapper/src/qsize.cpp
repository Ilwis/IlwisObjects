#include "qsize.h"

#include "qdatastream.h"

QDataStream &operator<<(QDataStream &s, const QSize &sz)
{
    if (s.version() == 1)
        s << qint16(sz.width()) << qint16(sz.height());
    else
        s << qint32(sz.width()) << qint32(sz.height());
    return s;
}

QDataStream &operator>>(QDataStream &s, QSize &sz)
{
    if (s.version() == 1) {
        qint16 w = 0;
        qint16 h = 0;
        s >> w;
        sz.rwidth() = w;
        s >> h;
        sz.rheight() = h;
    } else {
        qint32 w = 0;
        qint32 h = 0;
        s >> w;
        sz.rwidth() = w;
        s >> h;
        sz.rheight() = h;
    }
    return s;
}
