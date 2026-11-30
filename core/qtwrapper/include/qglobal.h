#pragma once
// IWYU pragma: private, include <QtGlobal>

#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <utility>

// The operating system, as Qt's qsystemdetection.h names it (for the systems IlwisObjects builds
// on): Q_OS_WIN32 / Q_OS_WIN64 and Q_OS_WIN (also Q_OS_WINDOWS) on Windows; Q_OS_LINUX on Linux;
// Q_OS_UNIX on everything but Windows.
#if defined(WIN64) || defined(_WIN64) || defined(__WIN64__)
#  define Q_OS_WIN32
#  define Q_OS_WIN64
#elif defined(WIN32) || defined(_WIN32) || defined(__WIN32__) || defined(__NT__)
#  define Q_OS_WIN32
#elif defined(__linux__) || defined(__linux)
#  define Q_OS_LINUX
#endif
#if defined(Q_OS_WIN32) || defined(Q_OS_WIN64)
#  define Q_OS_WINDOWS
#  define Q_OS_WIN
#elif !defined(Q_OS_UNIX)
#  define Q_OS_UNIX
#endif

// The Qt version the wrapper follows (Qt 5.12 semantics), as qconfig.h / qglobal.h define it, so
// that "#if QT_VERSION < QT_VERSION_CHECK(5, 15, 0)" code paths take the Qt 5.12 branch (e.g.
// IlwisObjects' inifile.h then supplies its own std::hash<QString>, which Qt only has from 5.14).
#define QT_VERSION_STR "5.12.12"
#define QT_VERSION 0x050C0C
#define QT_VERSION_CHECK(major, minor, patch) (((major) << 16) | ((minor) << 8) | (patch))

// As in Qt: QT_DEBUG unless QT_NO_DEBUG is defined. Qt's qmake adds QT_NO_DEBUG to release builds
// only for projects that use Qt, so a project with "CONFIG -= qt" must add it itself
// (qtwrapper.pri does).
#if !defined(QT_NO_DEBUG) && !defined(QT_DEBUG)
#  define QT_DEBUG
#endif

// Qt's symbol export and import decorations for shared libraries.
#ifdef Q_OS_WIN
#  define Q_DECL_EXPORT __declspec(dllexport)
#  define Q_DECL_IMPORT __declspec(dllimport)
#else
#  define Q_DECL_EXPORT __attribute__((visibility("default")))
#  define Q_DECL_IMPORT __attribute__((visibility("default")))
#endif

// The decoration of the wrapper's classes and functions. The wrapper is built into IlwisObjects'
// core library, so they are exported from it and imported by the projects that use core, with
// core's own macro and switch (defined as in core's kernel_global.h, which may define it again).
// QTWRAPPER_STATIC (the wrapper's own static library and tests) leaves it empty.
#ifndef KERNELSHARED_EXPORT
#  if defined(QTWRAPPER_STATIC)
#    define KERNELSHARED_EXPORT
#  elif defined(CORE_LIBRARY)
#    define KERNELSHARED_EXPORT Q_DECL_EXPORT
#  else
#    define KERNELSHARED_EXPORT Q_DECL_IMPORT
#  endif
#endif

// MSVC warns (C4251) about every standard-library member (std::u16string, std::shared_ptr, ...) of
// an exported class. Those members are only used through the class's own functions, and core and
// the libraries using it must be built with the same compiler and runtime library anyway (as with
// any C++ class interface between DLLs), so the warning is switched off for DLL builds.
#if defined(_MSC_VER) && !defined(QTWRAPPER_STATIC)
#  pragma warning(disable : 4251)
#endif

// The integer and other basic type names of Qt 5.12's qglobal.h.
using qint8 = std::int8_t;
using quint8 = std::uint8_t;
using qint16 = std::int16_t;
using quint16 = std::uint16_t;
using qint32 = std::int32_t;
using quint32 = std::uint32_t;
using qint64 = long long;
using quint64 = unsigned long long;
using qlonglong = long long;
using qulonglong = unsigned long long;
using qsizetype = std::ptrdiff_t;
using qreal = double;

using uchar = unsigned char;
using ushort = unsigned short;
using uint = unsigned int;
using ulong = unsigned long;

// A function pointer of unknown signature, as QLibrary::resolve() returns it.
typedef void (*QFunctionPointer)();

// Qt's foreach / Q_FOREACH: loops over a copy of the container (taken before the loop starts,
// so changing the container inside the loop does not affect it), with break and continue as in
// a normal loop. The variable may be declared in place ("foreach (const QString &s, list)") or be
// an existing one. Defining QT_NO_FOREACH or QT_NO_KEYWORDS leaves them out, as in Qt
// (QT_NO_KEYWORDS only leaves out the lower-case foreach).
// As in Qt: marks a parameter or variable as deliberately unused.
#define Q_UNUSED(x) (void)x;

// As in Qt: the smaller / larger of a and b (b when they are equal for qMax, a for qMin), and val
// clamped to [min, max].
template <typename T>
constexpr inline const T &qMin(const T &a, const T &b) { return (a < b) ? a : b; }
template <typename T>
constexpr inline const T &qMax(const T &a, const T &b) { return (a < b) ? b : a; }
template <typename T>
constexpr inline const T &qBound(const T &min, const T &val, const T &max) { return qMax(min, qMin(max, val)); }

#ifndef QT_NO_FOREACH
namespace QtPrivate {

template <typename T>
class QForeachContainer
{
public:
    QForeachContainer(const T &t) : c(t), i(std::as_const(c).begin()), e(std::as_const(c).end()) {}
    QForeachContainer(T &&t) : c(std::move(t)), i(std::as_const(c).begin()), e(std::as_const(c).end()) {}
    QForeachContainer(const QForeachContainer &) = delete;
    QForeachContainer &operator=(const QForeachContainer &) = delete;
    QForeachContainer(QForeachContainer &&other)
        : c(std::move(other.c)), i(std::as_const(c).begin()), e(std::as_const(c).end()), control(other.control)
    {
    }
    QForeachContainer &operator=(QForeachContainer &&other)
    {
        c = std::move(other.c);
        i = std::as_const(c).begin();
        e = std::as_const(c).end();
        control = other.control;
        return *this;
    }

    T c;
    typename T::const_iterator i, e;
    int control = 1;
};

template <typename T>
QForeachContainer<typename std::decay<T>::type> qMakeForeachContainer(T &&t)
{
    return QForeachContainer<typename std::decay<T>::type>(std::forward<T>(t));
}

} // namespace QtPrivate

#define Q_FOREACH_JOIN(A, B) Q_FOREACH_JOIN_IMPL(A, B)
#define Q_FOREACH_JOIN_IMPL(A, B) A##B

// Qt's C++17 form (the wrapper needs C++17): the user's statement ends up in an else, so it
// pairs with no if of the surrounding code.
#define Q_FOREACH_IMPL(variable, name, container)                 \
    for (auto name = QtPrivate::qMakeForeachContainer(container); \
         name.i != name.e; ++name.i)                              \
        if (variable = *name.i; false) {} else

#define Q_FOREACH(variable, container) \
    Q_FOREACH_IMPL(variable, Q_FOREACH_JOIN(_container_, __LINE__), container)

#ifndef QT_NO_KEYWORDS
#define foreach Q_FOREACH
#endif
#endif // QT_NO_FOREACH
