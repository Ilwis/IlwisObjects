#include "qmutex.h"

bool QMutex::acquire(int timeout)
{
    std::unique_lock<std::mutex> guard(m_mutex);
    if (timeout < 0) {
        m_released.wait(guard, [this] { return !m_locked; });
    } else if (!m_released.wait_for(guard, std::chrono::milliseconds(timeout), [this] { return !m_locked; })) {
        return false;
    }
    m_locked = true;
    return true;
}

void QMutex::lock()
{
    tryLock(-1);
}

// QMutex::tryLock, with QRecursiveMutexPrivate::lock for a recursive mutex.
bool QMutex::tryLock(int timeout)
{
    if (!m_recursive)
        return acquire(timeout);

    const std::thread::id self = std::this_thread::get_id();
    {
        std::lock_guard<std::mutex> guard(m_mutex);
        if (m_locked && m_owner == self) {
            ++m_count;
            return true;
        }
    }
    if (!acquire(timeout))
        return false;
    std::lock_guard<std::mutex> guard(m_mutex);
    m_owner = self;
    return true;
}

// QMutex::unlock, with QRecursiveMutexPrivate::unlock for a recursive mutex.
void QMutex::unlock() noexcept
{
    {
        std::lock_guard<std::mutex> guard(m_mutex);
        if (m_recursive) {
            if (m_count > 0) {
                --m_count;
                return;
            }
            m_owner = std::thread::id();
        }
        m_locked = false;
    }
    m_released.notify_one();
}
