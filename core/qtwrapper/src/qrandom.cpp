#include "qrandom.h"

#include <mutex>
#include <random>

struct QRandomGenerator::Private
{
    std::mutex mutex;
    std::mt19937 engine;
};

QRandomGenerator::QRandomGenerator() : d(std::make_unique<Private>())
{
    // As Qt's global(): seeded from the system's random source.
    std::random_device random;
    std::seed_seq seed{random(), random(), random(), random(), random(), random(), random(), random()};
    d->engine.seed(seed);
}

QRandomGenerator::~QRandomGenerator() = default;

QRandomGenerator *QRandomGenerator::global()
{
    static QRandomGenerator generator;
    return &generator;
}

quint32 QRandomGenerator::generate()
{
    std::lock_guard<std::mutex> lock(d->mutex); // global() is shared between threads, as in Qt
    return static_cast<quint32>(d->engine());
}
