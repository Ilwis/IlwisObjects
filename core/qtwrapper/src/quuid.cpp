#include "quuid.h"

#include <cstdio>
#include <cstring>
#include <random>

// Qt fills the UUID from QRandomGenerator::system() (the OS's random source); std::random_device
// is that too (rand_s on Windows, /dev/urandom or the CPU's RDRAND with libstdc++ on Linux).
QUuid QUuid::createUuid()
{
    std::random_device random;
    unsigned char bytes[16];
    for (std::size_t i = 0; i < sizeof bytes; i += 4) {
        const unsigned int r = random();
        std::memcpy(bytes + i, &r, 4);
    }
    QUuid uuid;
    uuid.data1 = (uint(bytes[0]) << 24) | (uint(bytes[1]) << 16) | (uint(bytes[2]) << 8) | bytes[3];
    uuid.data2 = ushort((bytes[4] << 8) | bytes[5]);
    uuid.data3 = ushort((bytes[6] << 8) | bytes[7]);
    std::memcpy(uuid.data4, bytes + 8, 8);
    // As Qt: version 4 (random) and the DCE 1.1 variant.
    uuid.data3 = ushort((uuid.data3 & 0x0FFF) | 0x4000);
    uuid.data4[0] = uchar((uuid.data4[0] & 0x3F) | 0x80);
    return uuid;
}

QString QUuid::toString() const
{
    char text[39];
    std::snprintf(text, sizeof text, "{%08x-%04x-%04x-%02x%02x-%02x%02x%02x%02x%02x%02x}", data1, data2, data3,
                  data4[0], data4[1], data4[2], data4[3], data4[4], data4[5], data4[6], data4[7]);
    return QString(text);
}

bool QUuid::isNull() const
{
    return *this == QUuid();
}

bool operator==(const QUuid &a, const QUuid &b)
{
    return a.data1 == b.data1 && a.data2 == b.data2 && a.data3 == b.data3 &&
           std::memcmp(a.data4, b.data4, sizeof a.data4) == 0;
}
