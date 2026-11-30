#pragma once

#include "qdatastream.h"

#include <string>

// Qt's operator>>(QDataStream &, QByteArray &): a quint32 length (0xFFFFFFFF for a null array)
// followed by the bytes; on a short read str is cleared and the status set to ReadPastEnd.
QDataStream &qtwrapperReadByteArray(QDataStream &in, std::string &str);
