#include "qthread.h"

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <unistd.h>
#endif

// The calling thread's QThread (Qt's QAdoptedThread in QThreadData::current()), deleted when the
// thread ends.
struct QThreadHolder
{
    QThread *thread = nullptr;
    ~QThreadHolder() { delete thread; }
};

QThread *QThread::currentThread()
{
    thread_local QThreadHolder holder;
    if (!holder.thread)
        holder.thread = new QThread;
    return holder.thread;
}

int QThread::idealThreadCount() noexcept
{
#ifdef _WIN32
    SYSTEM_INFO sysinfo;
    GetSystemInfo(&sysinfo);
    return static_cast<int>(sysinfo.dwNumberOfProcessors);
#else
    // Linux and the other Unix systems that have it
    const long cores = sysconf(_SC_NPROCESSORS_ONLN);
    if (cores == -1)
        return 1;
    return static_cast<int>(cores);
#endif
}
