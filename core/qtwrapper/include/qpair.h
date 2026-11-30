#pragma once
// IWYU pragma: private, include <QPair>

#include <utility>

// Qt's QPair is std::pair, as in Qt 6 (Qt 5's QPair has the same first/second interface).
template <typename T1, typename T2>
using QPair = std::pair<T1, T2>;

template <typename T1, typename T2>
constexpr QPair<T1, T2> qMakePair(const T1 &value1, const T2 &value2)
{
    return QPair<T1, T2>(value1, value2);
}
