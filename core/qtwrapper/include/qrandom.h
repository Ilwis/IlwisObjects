#pragma once
// IWYU pragma: private, include <QRandomGenerator>

#include "qglobal.h"

#include <memory>

// The subset of Qt 5.12's QRandomGenerator used by IlwisObjects (through the bundled QtCSV):
// global()->generate(). As in Qt, global() is a shared, thread-safe generator (here std::mt19937,
// Qt uses std::mersenne_twister_engine too) seeded once from the operating system's random source.
class KERNELSHARED_EXPORT QRandomGenerator
{
public:
    static QRandomGenerator *global();

    // The next 32-bit random number.
    quint32 generate();

    QRandomGenerator(const QRandomGenerator &) = delete;
    QRandomGenerator &operator=(const QRandomGenerator &) = delete;
    ~QRandomGenerator();

private:
    QRandomGenerator();
    struct Private;
    std::unique_ptr<Private> d;
};
