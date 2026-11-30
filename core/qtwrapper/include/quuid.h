#pragma once
// IWYU pragma: private, include <QUuid>

#include "qglobal.h"
#include "qstring.h"

// The subset of Qt 5.12's QUuid used by IlwisObjects: createUuid() and toString().
class KERNELSHARED_EXPORT QUuid
{
public:
    // The null UUID ({00000000-0000-0000-0000-000000000000}).
    QUuid() = default;

    // A new random UUID (version 4, variant DCE 1.1), from the operating system's random source,
    // as Qt does.
    static QUuid createUuid();

    // As in Qt 5: "{xxxxxxxx-xxxx-xxxx-xxxx-xxxxxxxxxxxx}" in lower-case hex.
    QString toString() const;
    bool isNull() const;

    friend KERNELSHARED_EXPORT bool operator==(const QUuid &a, const QUuid &b);
    friend bool operator!=(const QUuid &a, const QUuid &b) { return !(a == b); }

    uint data1 = 0;
    ushort data2 = 0;
    ushort data3 = 0;
    uchar data4[8] = {};
};
