#pragma once
// IWYU pragma: private, include <QSharedPointer>

#include "qglobal.h"

#include <cstddef>
#include <functional>
#include <memory>
#include <type_traits>
#include <utility>

template <typename T>
class QSharedPointer;

template <class X, class T>
QSharedPointer<X> qSharedPointerCast(const QSharedPointer<T> &src);
template <class X, class T>
QSharedPointer<X> qSharedPointerDynamicCast(const QSharedPointer<T> &src);
template <class X, class T>
QSharedPointer<X> qSharedPointerConstCast(const QSharedPointer<T> &src);

// Drop-in replacement for Qt 5.12's QSharedPointer: a std::shared_ptr. Copies share ownership;
// the object is deleted (with its own type, also when held as a base class) when the last copy
// goes. As in Qt it converts implicitly to a "restricted bool" (so both "if (p)" and
// "bool b = p;" work, but not arithmetic). There is no QWeakPointer / QEnableSharedFromThis.
template <typename T>
class QSharedPointer
{
    template <class X>
    using IfCompatible = std::enable_if_t<std::is_convertible_v<X *, T *>, bool>;

    struct RestrictedBoolHelper
    {
        int member;
    };
    using RestrictedBool = int RestrictedBoolHelper::*;

public:
    using Type = T;
    using element_type = T;
    using value_type = T;
    using pointer = value_type *;
    using const_pointer = const value_type *;
    using reference = value_type &;
    using const_reference = const value_type &;
    using difference_type = qsizetype;

    constexpr QSharedPointer() noexcept = default;
    constexpr QSharedPointer(std::nullptr_t) noexcept {}

    // Takes ownership of ptr; it is deleted as an X.
    template <class X, IfCompatible<X> = true>
    explicit QSharedPointer(X *ptr) : d(ptr) {}

    // Takes ownership of ptr; deleter(ptr) is called instead of delete. As in Qt the deleter may
    // also be a member function of X without arguments (e.g. &Foo::release).
    template <class X, typename Deleter, IfCompatible<X> = true>
    QSharedPointer(X *ptr, Deleter deleter) : d(ptr, [deleter](X *p) mutable { std::invoke(deleter, p); })
    {
    }
    template <typename Deleter>
    QSharedPointer(std::nullptr_t, Deleter deleter)
        : d(static_cast<T *>(nullptr), [deleter](T *p) mutable { std::invoke(deleter, p); })
    {
    }

    QSharedPointer(const QSharedPointer &other) noexcept = default;
    QSharedPointer(QSharedPointer &&other) noexcept = default;
    QSharedPointer &operator=(const QSharedPointer &other) noexcept = default;
    QSharedPointer &operator=(QSharedPointer &&other) noexcept = default;

    template <class X, IfCompatible<X> = true>
    QSharedPointer(const QSharedPointer<X> &other) noexcept : d(other.d) {}
    template <class X, IfCompatible<X> = true>
    QSharedPointer(QSharedPointer<X> &&other) noexcept : d(std::move(other.d)) {}
    template <class X, IfCompatible<X> = true>
    QSharedPointer &operator=(const QSharedPointer<X> &other) noexcept
    {
        d = other.d;
        return *this;
    }
    template <class X, IfCompatible<X> = true>
    QSharedPointer &operator=(QSharedPointer<X> &&other) noexcept
    {
        d = std::move(other.d);
        return *this;
    }

    T *data() const noexcept { return d.get(); }
    T *get() const noexcept { return d.get(); }
    bool isNull() const noexcept { return !d.get(); }
    operator RestrictedBool() const noexcept { return isNull() ? nullptr : &RestrictedBoolHelper::member; }
    bool operator!() const noexcept { return isNull(); }
    T &operator*() const { return *d; }
    T *operator->() const noexcept { return d.get(); }

    void swap(QSharedPointer &other) noexcept { d.swap(other.d); }

    // Drops this reference (deleting the object if it was the last one); then null.
    void clear() { d.reset(); }
    void reset() { d.reset(); }
    // Drops this reference and takes ownership of t.
    void reset(T *t) { QSharedPointer(t).swap(*this); }
    template <typename Deleter>
    void reset(T *t, Deleter deleter)
    {
        QSharedPointer(t, deleter).swap(*this);
    }

    // Pointers to the same object, sharing ownership with this one. dynamicCast() gives a null
    // pointer if the object is not an X.
    template <class X>
    QSharedPointer<X> staticCast() const
    {
        return qSharedPointerCast<X, T>(*this);
    }
    template <class X>
    QSharedPointer<X> dynamicCast() const
    {
        return qSharedPointerDynamicCast<X, T>(*this);
    }
    template <class X>
    QSharedPointer<X> constCast() const
    {
        return qSharedPointerConstCast<X, T>(*this);
    }

    // A new T constructed from arguments, with one allocation (std::make_shared).
    template <typename... Args>
    static QSharedPointer create(Args &&...arguments)
    {
        QSharedPointer result;
        result.d = std::make_shared<T>(std::forward<Args>(arguments)...);
        return result;
    }

private:
    template <class X>
    friend class QSharedPointer;
    template <class X, class Y>
    friend QSharedPointer<X> qSharedPointerCast(const QSharedPointer<Y> &src);
    template <class X, class Y>
    friend QSharedPointer<X> qSharedPointerDynamicCast(const QSharedPointer<Y> &src);
    template <class X, class Y>
    friend QSharedPointer<X> qSharedPointerConstCast(const QSharedPointer<Y> &src);

    // Shares src's ownership but points to ptr (std::shared_ptr's aliasing constructor).
    template <class Y>
    static QSharedPointer copyAndSetPointer(T *ptr, const QSharedPointer<Y> &src)
    {
        QSharedPointer result;
        result.d = std::shared_ptr<T>(src.d, ptr);
        return result;
    }

    std::shared_ptr<T> d;
};

template <class X, class T>
QSharedPointer<X> qSharedPointerCast(const QSharedPointer<T> &src)
{
    return QSharedPointer<X>::copyAndSetPointer(static_cast<X *>(src.data()), src);
}

template <class X, class T>
QSharedPointer<X> qSharedPointerDynamicCast(const QSharedPointer<T> &src)
{
    X *ptr = dynamic_cast<X *>(src.data());
    if (!ptr)
        return QSharedPointer<X>();
    return QSharedPointer<X>::copyAndSetPointer(ptr, src);
}

template <class X, class T>
QSharedPointer<X> qSharedPointerConstCast(const QSharedPointer<T> &src)
{
    return QSharedPointer<X>::copyAndSetPointer(const_cast<X *>(src.data()), src);
}

// Comparisons are by the pointers held, as in Qt.
template <class T, class X>
bool operator==(const QSharedPointer<T> &ptr1, const QSharedPointer<X> &ptr2) noexcept
{
    return ptr1.data() == ptr2.data();
}
template <class T, class X>
bool operator!=(const QSharedPointer<T> &ptr1, const QSharedPointer<X> &ptr2) noexcept
{
    return ptr1.data() != ptr2.data();
}

template <class T, class X>
bool operator==(const QSharedPointer<T> &ptr1, const X *ptr2) noexcept
{
    return ptr1.data() == ptr2;
}
template <class T, class X>
bool operator==(const T *ptr1, const QSharedPointer<X> &ptr2) noexcept
{
    return ptr1 == ptr2.data();
}
template <class T, class X>
bool operator!=(const QSharedPointer<T> &ptr1, const X *ptr2) noexcept
{
    return !(ptr1 == ptr2);
}
template <class T, class X>
bool operator!=(const T *ptr1, const QSharedPointer<X> &ptr2) noexcept
{
    return !(ptr2 == ptr1);
}

template <class T>
bool operator==(const QSharedPointer<T> &lhs, std::nullptr_t) noexcept
{
    return lhs.isNull();
}
template <class T>
bool operator!=(const QSharedPointer<T> &lhs, std::nullptr_t) noexcept
{
    return !lhs.isNull();
}
template <class T>
bool operator==(std::nullptr_t, const QSharedPointer<T> &rhs) noexcept
{
    return rhs.isNull();
}
template <class T>
bool operator!=(std::nullptr_t, const QSharedPointer<T> &rhs) noexcept
{
    return !rhs.isNull();
}

template <class T, class X>
typename QSharedPointer<T>::difference_type operator-(const QSharedPointer<T> &ptr1, const QSharedPointer<X> &ptr2)
{
    return ptr1.data() - ptr2.data();
}
template <class T, class X>
typename QSharedPointer<T>::difference_type operator-(const QSharedPointer<T> &ptr1, X *ptr2)
{
    return ptr1.data() - ptr2;
}
template <class T, class X>
typename QSharedPointer<X>::difference_type operator-(T *ptr1, const QSharedPointer<X> &ptr2)
{
    return ptr1 - ptr2.data();
}

// So that QSharedPointers can be keys of ordered containers (e.g. std::map), as in Qt.
template <class T, class X>
bool operator<(const QSharedPointer<T> &ptr1, const QSharedPointer<X> &ptr2)
{
    using CT = std::common_type_t<T *, X *>;
    return std::less<CT>()(ptr1.data(), ptr2.data());
}
template <class T, class X>
bool operator<(const QSharedPointer<T> &ptr1, X *ptr2)
{
    using CT = std::common_type_t<T *, X *>;
    return std::less<CT>()(ptr1.data(), ptr2);
}
template <class T, class X>
bool operator<(T *ptr1, const QSharedPointer<X> &ptr2)
{
    using CT = std::common_type_t<T *, X *>;
    return std::less<CT>()(ptr1, ptr2.data());
}

template <class T>
void swap(QSharedPointer<T> &p1, QSharedPointer<T> &p2) noexcept
{
    p1.swap(p2);
}
