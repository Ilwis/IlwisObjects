#pragma once
// IWYU pragma: private, include <QQueue>

#include "qlist.h"

// Drop-in replacement for the subset of Qt 5.12's QQueue used by IlwisObjects: a QList used as a
// first-in, first-out queue. All QList (and std::vector) members work on it.
template <typename T>
class QQueue : public QList<T>
{
public:
    using QList<T>::QList;
    QQueue() = default;
    QQueue(std::initializer_list<T> args) : QList<T>(args) {}

    // Adds t at the end.
    void enqueue(const T &t) { this->append(t); }
    // Removes and returns the first element; the queue must not be empty.
    T dequeue() { return this->takeFirst(); }
    // The first element; the queue must not be empty.
    T &head() { return this->first(); }
    const T &head() const { return this->first(); }
};
