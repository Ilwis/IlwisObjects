#pragma once
// IWYU pragma: private, include <QThreadStorage>

#include "qglobal.h"

// Drop-in replacement for Qt 5.12's QThreadStorage: per-thread data, with Qt's ownership rules.
// - Each thread has its own value; hasLocalData() is false until the thread sets one.
// - For a pointer type T (as IlwisObjects uses it: QThreadStorage<QCache<...> *>), the storage
//   owns the object pointed to: setLocalData() deletes the previous one, and the one left when
//   the thread ends is deleted then. For other types the value is copied in and destroyed the
//   same way.
// - Destroying the QThreadStorage does not delete the values of threads still running (as in
//   Qt); when such a thread ends, a warning is printed and its value is not deleted.
// Difference from Qt: a QThreadStorage created after another was destroyed never sees that one's
// leftover values (Qt reuses the slot, so a new storage could find another type's value).
class KERNELSHARED_EXPORT QThreadStorageData
{
public:
    explicit QThreadStorageData(void (*func)(void *));
    ~QThreadStorageData();
    QThreadStorageData(const QThreadStorageData &) = delete;
    QThreadStorageData &operator=(const QThreadStorageData &) = delete;

    // The calling thread's slot if it holds a value, otherwise nullptr.
    void **get() const;
    // Stores p in the calling thread's slot (deleting the value it held) and returns the slot.
    void **set(void *p);

    int id;
};

// pointer specialization
template <typename T>
inline T *&qThreadStorage_localData(QThreadStorageData &d, T **)
{
    void **v = d.get();
    if (!v)
        v = d.set(nullptr);
    return *(reinterpret_cast<T **>(v));
}

template <typename T>
inline T *qThreadStorage_localData_const(const QThreadStorageData &d, T **)
{
    void **v = d.get();
    return v ? *(reinterpret_cast<T **>(v)) : nullptr;
}

template <typename T>
inline void qThreadStorage_setLocalData(QThreadStorageData &d, T **t)
{
    (void)d.set(*t);
}

template <typename T>
inline void qThreadStorage_deleteData(void *d, T **)
{
    delete static_cast<T *>(d);
}

// value-based specialization
template <typename T>
inline T &qThreadStorage_localData(QThreadStorageData &d, T *)
{
    void **v = d.get();
    if (!v)
        v = d.set(new T());
    return *(reinterpret_cast<T *>(*v));
}

template <typename T>
inline T qThreadStorage_localData_const(const QThreadStorageData &d, T *)
{
    void **v = d.get();
    return v ? *(reinterpret_cast<T *>(*v)) : T();
}

template <typename T>
inline void qThreadStorage_setLocalData(QThreadStorageData &d, T *t)
{
    (void)d.set(new T(*t));
}

template <typename T>
inline void qThreadStorage_deleteData(void *d, T *)
{
    delete static_cast<T *>(d);
}

template <class T>
class QThreadStorage
{
public:
    QThreadStorage() : d(deleteData) {}
    ~QThreadStorage() = default;
    QThreadStorage(const QThreadStorage &) = delete;
    QThreadStorage &operator=(const QThreadStorage &) = delete;

    // Whether the calling thread has a value (for a pointer type: a non-null pointer).
    bool hasLocalData() const { return d.get() != nullptr; }
    // The calling thread's value; created (null pointer, or T()) if it has none yet.
    T &localData() { return qThreadStorage_localData(d, reinterpret_cast<T *>(0)); }
    // A copy of the calling thread's value; a null pointer or T() if it has none (nothing is
    // created).
    T localData() const { return qThreadStorage_localData_const(d, reinterpret_cast<T *>(0)); }
    // Sets the calling thread's value, deleting the previous one (for a pointer type: the object
    // it pointed to).
    void setLocalData(T t) { qThreadStorage_setLocalData(d, &t); }

private:
    static void deleteData(void *x) { qThreadStorage_deleteData(x, reinterpret_cast<T *>(0)); }

    QThreadStorageData d;
};
