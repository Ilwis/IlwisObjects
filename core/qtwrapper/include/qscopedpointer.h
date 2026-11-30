#pragma once
// IWYU pragma: private, include <QScopedPointer>

#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <memory>

// Qt 5's cleanup handlers for QScopedPointer.
template <typename T>
struct QScopedPointerDeleter
{
    static inline void cleanup(T *pointer)
    {
        // Enforce a complete type, as Qt does (deleting an incomplete type is undefined).
        static_assert(sizeof(T) > 0, "QScopedPointer: cannot delete an incomplete type");
        delete pointer;
    }
};

template <typename T>
struct QScopedPointerArrayDeleter
{
    static inline void cleanup(T *pointer)
    {
        static_assert(sizeof(T) > 0, "QScopedPointer: cannot delete an incomplete type");
        delete[] pointer;
    }
};

struct QScopedPointerPodDeleter
{
    static inline void cleanup(void *pointer) { std::free(pointer); }
};

// Drop-in replacement for Qt 5.12's QScopedPointer: a std::unique_ptr whose deleter calls
// Cleanup::cleanup. As in Qt 5 it can be neither copied nor moved, and it converts implicitly to
// a "restricted bool" (so both "if (p)" and "bool b = p;" work, but not arithmetic).
template <typename T, typename Cleanup = QScopedPointerDeleter<T>>
class QScopedPointer
{
    struct Deleter
    {
        void operator()(T *pointer) const { Cleanup::cleanup(pointer); }
    };
    struct RestrictedBoolHelper
    {
        int member;
    };
    using RestrictedBool = int RestrictedBoolHelper::*;

public:
    using pointer = T *;

    explicit QScopedPointer(T *p = nullptr) noexcept : d(p) {}
    QScopedPointer(const QScopedPointer &) = delete;
    QScopedPointer &operator=(const QScopedPointer &) = delete;

    T &operator*() const
    {
        assert(d);
        return *d;
    }
    T *operator->() const noexcept { return d.get(); }

    bool operator!() const noexcept { return !d; }
    operator RestrictedBool() const noexcept { return d ? &RestrictedBoolHelper::member : nullptr; }

    T *data() const noexcept { return d.get(); }
    T *get() const noexcept { return d.get(); }
    bool isNull() const noexcept { return !d; }

    // Cleans up the current object and takes other; resetting to the same pointer does nothing.
    void reset(T *other = nullptr) noexcept
    {
        if (d.get() != other)
            d.reset(other);
    }
    // Gives up ownership without cleaning up.
    T *take() noexcept { return d.release(); }
    void swap(QScopedPointer &other) noexcept { d.swap(other.d); }

private:
    std::unique_ptr<T, Deleter> d;
};

template <typename T, typename Cleanup>
inline bool operator==(const QScopedPointer<T, Cleanup> &lhs, const QScopedPointer<T, Cleanup> &rhs) noexcept
{
    return lhs.data() == rhs.data();
}

template <typename T, typename Cleanup>
inline bool operator!=(const QScopedPointer<T, Cleanup> &lhs, const QScopedPointer<T, Cleanup> &rhs) noexcept
{
    return lhs.data() != rhs.data();
}

template <typename T, typename Cleanup>
inline bool operator==(const QScopedPointer<T, Cleanup> &lhs, std::nullptr_t) noexcept
{
    return lhs.isNull();
}

template <typename T, typename Cleanup>
inline bool operator==(std::nullptr_t, const QScopedPointer<T, Cleanup> &rhs) noexcept
{
    return rhs.isNull();
}

template <typename T, typename Cleanup>
inline bool operator!=(const QScopedPointer<T, Cleanup> &lhs, std::nullptr_t) noexcept
{
    return !lhs.isNull();
}

template <typename T, typename Cleanup>
inline bool operator!=(std::nullptr_t, const QScopedPointer<T, Cleanup> &rhs) noexcept
{
    return !rhs.isNull();
}

template <typename T, typename Cleanup>
inline void swap(QScopedPointer<T, Cleanup> &p1, QScopedPointer<T, Cleanup> &p2) noexcept
{
    p1.swap(p2);
}
