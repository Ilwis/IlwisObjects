#pragma once
// IWYU pragma: private, include <QThread>

#include "qglobal.h"

// Drop-in replacement for the subset of Qt 5.12's QThread used by IlwisObjects: the static
// functions only. There is no QObject part (signals, slots, moveToThread) and no way to start a
// thread; use std::thread for that. A QThread object only stands for a running thread, as Qt's
// "adopted" thread objects do for threads Qt did not start.
class KERNELSHARED_EXPORT QThread
{
public:
    QThread(const QThread &) = delete;
    QThread &operator=(const QThread &) = delete;

    // The object for the calling thread: created on the first call in that thread, the same
    // pointer for every later call there, and deleted when the thread ends (as in Qt, a pointer
    // can then be reused for a later thread). Different threads that run at the same time always
    // get different pointers, so it can be compared and used as a map key.
    static QThread *currentThread();
    // The number of processor cores (logical processors) of the machine; at least 1.
    static int idealThreadCount() noexcept;

private:
    friend struct QThreadHolder;
    QThread() = default;
    ~QThread() = default;
};
