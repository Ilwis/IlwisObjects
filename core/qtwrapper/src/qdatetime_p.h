#pragma once

#include "qdatetime.h"

namespace qtwrapper {

// The ISO texts QVariant converts these types to: QDate::toString(Qt::ISODate) "yyyy-MM-dd",
// QTime / QDateTime::toString(Qt::ISODateWithMs) "hh:mm:ss.zzz" / "yyyy-MM-ddThh:mm:ss.zzz".
// Empty for an invalid value.
QString isoDateString(const QDate &date);
QString isoTimeString(const QTime &time);
QString isoDateTimeString(const QDateTime &dateTime);

} // namespace qtwrapper
