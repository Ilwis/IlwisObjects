#pragma once
// IWYU pragma: private, include <QMutex>

#include "qglobal.h"
#include <chrono>
#include <condition_variable>
#include <limits>
#include <mutex>
#include <thread>

// Drop-in replacement for Qt 5.12's QMutex and QMutexLocker (below). Non-recursive by default; a
// Recursive mutex may be locked again by the thread that holds it and must then be unlocked as
// many times. It meets the standard Lockable concepts (lock / try_lock / unlock, try_lock_for /
// try_lock_until), so std::lock_guard<QMutex> works.
// As with Qt's non-recursive QMutex in practice, a non-recursive mutex may be unlocked by another
// thread than the one that locked it (IlwisObjects' workflow step mode does this); a std::mutex
// would not allow that.
class KERNELSHARED_EXPORT QMutex
{
public:
    enum RecursionMode { NonRecursive, Recursive };

    QMutex() = default;
    explicit QMutex(RecursionMode mode) : m_recursive(mode == Recursive) {}
    ~QMutex() = default;
    QMutex(const QMutex &) = delete;
    QMutex &operator=(const QMutex &) = delete;

    // Waits until the mutex is free (or, if recursive, already held by this thread) and takes it.
    void lock();
    // Takes the mutex if that is possible within timeout milliseconds (0: only if it is free now;
    // negative: waits as lock() does). True if it was taken.
    bool tryLock(int timeout = 0);
    // Releases the mutex (for a recursive mutex: one level of locking).
    void unlock() noexcept;
    bool isRecursive() const noexcept { return m_recursive; }

    // Lockable concepts, as in Qt.
    bool try_lock() { return tryLock(); }
    template <class Rep, class Period>
    bool try_lock_for(std::chrono::duration<Rep, Period> duration)
    {
        return tryLock(convertToMilliseconds(duration));
    }
    template <class Clock, class Duration>
    bool try_lock_until(std::chrono::time_point<Clock, Duration> timePoint)
    {
        return try_lock_for(timePoint - Clock::now());
    }

private:
    // Qt's QMutex::convertToMilliseconds: zero or less becomes a plain try (0), otherwise rounded
    // up to whole milliseconds, at most INT_MAX.
    template <class Rep, class Period>
    static int convertToMilliseconds(std::chrono::duration<Rep, Period> duration)
    {
        if (duration <= duration.zero())
            return 0;
        std::chrono::milliseconds wait = std::chrono::duration_cast<std::chrono::milliseconds>(duration);
        if (wait < duration)
            wait += std::chrono::milliseconds(1);
        const auto ms = wait.count();
        const auto maxInt = (std::numeric_limits<int>::max)();
        return ms < maxInt ? int(ms) : maxInt;
    }

    // Takes the underlying lock (a binary semaphore); timeout as tryLock().
    bool acquire(int timeout);

    const bool m_recursive = false;
    std::mutex m_mutex;
    std::condition_variable m_released;
    bool m_locked = false;
    // Recursive mode only (Qt's QRecursiveMutexPrivate): the holder and its extra lock count.
    std::thread::id m_owner;
    unsigned m_count = 0;
};

// Qt's QMutexLocker: locks the mutex on construction (nothing for a null pointer) and unlocks it
// when destroyed, unless unlock() was called and relock() was not.
class QMutexLocker
{
public:
    explicit QMutexLocker(QMutex *m) : m_mutex(m)
    {
        if (m_mutex) {
            m_mutex->lock();
            m_locked = true;
        }
    }
    ~QMutexLocker() { unlock(); }
    QMutexLocker(const QMutexLocker &) = delete;
    QMutexLocker &operator=(const QMutexLocker &) = delete;

    // Unlocks the mutex if this locker holds it.
    void unlock() noexcept
    {
        if (m_locked) {
            m_locked = false;
            m_mutex->unlock();
        }
    }
    // Locks the mutex again after unlock(); nothing if it is held or there is no mutex.
    void relock()
    {
        if (m_mutex && !m_locked) {
            m_mutex->lock();
            m_locked = true;
        }
    }
    QMutex *mutex() const { return m_mutex; }

private:
    QMutex *m_mutex;
    bool m_locked = false;
};
