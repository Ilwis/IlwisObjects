#pragma once
// IWYU pragma: private, include <QList>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <utility>
#include <vector>

// Drop-in replacement for the subset of Qt 5.12's QList (and QVector, an alias of it here, as in
// Qt 6) used by IlwisObjects.
//
// It is a std::vector, so all std::vector members (push_back, back, front, erase, iterators ...)
// work as usual; on top of that come Qt's members. As in Qt 5, sizes and indices are int:
// size() returns int (so size() - 1 is -1 for an empty list, not a huge number).
// Differences from Qt: no implicit sharing (a copy copies the elements), and Qt 5's QList of
// large types keeps its elements at stable addresses, this one does not (references and
// iterators are invalidated as with std::vector).
template <typename T>
class QList : public std::vector<T>
{
    using Base = std::vector<T>;

public:
    using size_type = int;

    using Base::Base;
    QList() = default;
    QList(std::initializer_list<T> args) : Base(args) {}

    // Sizes as int.
    int size() const { return static_cast<int>(Base::size()); }
    int count() const { return size(); }
    int length() const { return size(); }
    bool isEmpty() const { return Base::empty(); }
    // The number of elements equal to t.
    int count(const T &t) const { return static_cast<int>(std::count(Base::begin(), Base::end(), t)); }

    // i must be a valid index (0 <= i < size()), as in Qt.
    const T &at(int i) const { assert(i >= 0 && i < size()); return Base::operator[](static_cast<std::size_t>(i)); }
    const T &operator[](int i) const { return at(i); }
    T &operator[](int i) { assert(i >= 0 && i < size()); return Base::operator[](static_cast<std::size_t>(i)); }
    // The element at i, or a default-constructed (or the given) value when i is out of range.
    T value(int i) const { return i >= 0 && i < size() ? at(i) : T(); }
    T value(int i, const T &defaultValue) const { return i >= 0 && i < size() ? at(i) : defaultValue; }

    // The list must not be empty.
    T &first() { assert(!isEmpty()); return Base::front(); }
    const T &first() const { assert(!isEmpty()); return Base::front(); }
    T &last() { assert(!isEmpty()); return Base::back(); }
    const T &last() const { assert(!isEmpty()); return Base::back(); }

    // The length elements from pos on (all of them for length -1), clipped to the list as Qt's
    // QContainerImplHelper::mid does: a negative pos shortens length by -pos and starts at 0.
    QList mid(int pos, int length = -1) const
    {
        const int n = size();
        if (pos > n)
            return QList();
        if (pos < 0) {
            if (length < 0 || length + pos >= n)
                return *this;
            if (length + pos <= 0)
                return QList();
            length += pos;
            pos = 0;
        } else if (static_cast<unsigned>(length) > static_cast<unsigned>(n - pos)) {
            length = n - pos;
        }
        if (length <= 0)
            return QList();
        return QList(Base::begin() + pos, Base::begin() + pos + length);
    }

    void append(const T &t) { Base::push_back(t); }
    void append(const QList &other) { Base::insert(Base::end(), other.begin(), other.end()); }
    void prepend(const T &t) { Base::insert(Base::begin(), t); }
    void push_front(const T &t) { prepend(t); }
    // Inserts t before position i (0 <= i <= size()); std::vector's insert overloads remain.
    using Base::insert;
    void insert(int i, const T &t)
    {
        assert(i >= 0 && i <= size());
        Base::insert(Base::begin() + i, t);
    }

    // Replaces the element at i (0 <= i < size(), as in Qt) with t.
    void replace(int i, const T &t) { assert(i >= 0 && i < size()); Base::operator[](static_cast<std::size_t>(i)) = t; }

    // These need a valid index / a non-empty list, as in Qt.
    void removeAt(int i) { assert(i >= 0 && i < size()); Base::erase(Base::begin() + i); }
    void removeFirst() { assert(!isEmpty()); Base::erase(Base::begin()); }
    void removeLast() { assert(!isEmpty()); Base::pop_back(); }
    T takeAt(int i) { T t = std::move((*this)[i]); removeAt(i); return t; }
    T takeFirst() { assert(!isEmpty()); T t = std::move(Base::front()); removeFirst(); return t; }
    T takeLast() { assert(!isEmpty()); T t = std::move(Base::back()); removeLast(); return t; }
    // Removes all elements equal to t; returns how many.
    int removeAll(const T &t)
    {
        const auto it = std::remove(Base::begin(), Base::end(), t);
        const int removed = static_cast<int>(Base::end() - it);
        Base::erase(it, Base::end());
        return removed;
    }
    // Removes the first element equal to t; returns whether there was one.
    bool removeOne(const T &t)
    {
        const int i = indexOf(t);
        if (i < 0)
            return false;
        removeAt(i);
        return true;
    }

    bool contains(const T &t) const { return std::find(Base::begin(), Base::end(), t) != Base::end(); }
    // The position of the first element equal to t at or after from (counted from the end when
    // negative), -1 if there is none.
    int indexOf(const T &t, int from = 0) const
    {
        if (from < 0)
            from = std::max(from + size(), 0);
        for (int i = from; i < size(); ++i) {
            if (at(i) == t)
                return i;
        }
        return -1;
    }
    // The position of the last element equal to t at or before from (-1: the last element).
    int lastIndexOf(const T &t, int from = -1) const
    {
        if (from < 0)
            from += size();
        else if (from >= size())
            from = size() - 1;
        for (int i = from; i >= 0; --i) {
            if (at(i) == t)
                return i;
        }
        return -1;
    }

    QList &operator+=(const T &t) { append(t); return *this; }
    QList &operator+=(const QList &other) { append(other); return *this; }
    QList &operator<<(const T &t) { append(t); return *this; }
    QList &operator<<(const QList &other) { append(other); return *this; }
    friend QList operator+(const QList &a, const QList &b) { QList r(a); r.append(b); return r; }

    typename Base::const_iterator constBegin() const { return Base::cbegin(); }
    typename Base::const_iterator constEnd() const { return Base::cend(); }

    // Element by element, as in Qt (only usable when T has an operator==).
    friend bool operator==(const QList &a, const QList &b)
    {
        return static_cast<const Base &>(a) == static_cast<const Base &>(b);
    }
    friend bool operator!=(const QList &a, const QList &b) { return !(a == b); }
};

// QVector is an alias of QList, as in Qt 6 (in Qt 5 they are separate classes with the same
// interface for what IlwisObjects uses).
template <typename T>
using QVector = QList<T>;

// Qt's Java-style read-only list iterator. It iterates over a copy of the list made at
// construction, as Qt's does (Qt shares the data implicitly).
template <typename T>
class QListIterator
{
public:
    explicit QListIterator(const QList<T> &list) : c(list) {}

    bool hasNext() const { return i < c.size(); }
    // Returns the next element and moves past it; there must be one (hasNext()).
    const T &next() { assert(hasNext()); return c.at(i++); }

private:
    QList<T> c;
    int i = 0;
};
