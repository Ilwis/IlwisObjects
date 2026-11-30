#pragma once
// IWYU pragma: private, include <QMap>

#include "qlist.h"

#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <iterator>
#include <map>
#include <utility>

// Drop-in replacement for the subset of Qt 5.12's QMap used by IlwisObjects, backed by std::map:
// keys are unique and kept sorted by operator<.
//
// As in Qt, the iterators give the value (*it, it->) and have key() and value(); a range-for over
// a QMap visits the values. Differences from Qt: no implicit sharing (a copy copies the
// elements) and no multi-map functions (insertMulti, values(key)).
template <typename Key, typename T>
class QMap
{
    using Map = std::map<Key, T>;

public:
    class const_iterator;

    class iterator
    {
    public:
        using iterator_category = std::bidirectional_iterator_tag;
        using value_type = T;
        using difference_type = std::ptrdiff_t;
        using pointer = T *;
        using reference = T &;

        iterator() = default;

        const Key &key() const { return i->first; }
        T &value() const { return i->second; }
        T &operator*() const { return i->second; }
        T *operator->() const { return &i->second; }

        iterator &operator++() { ++i; return *this; }
        iterator operator++(int) { iterator r = *this; ++i; return r; }
        iterator &operator--() { --i; return *this; }
        iterator operator--(int) { iterator r = *this; --i; return r; }

        bool operator==(const iterator &o) const { return i == o.i; }
        bool operator!=(const iterator &o) const { return i != o.i; }

    private:
        friend class QMap;
        friend class const_iterator;
        explicit iterator(typename Map::iterator it) : i(it) {}
        typename Map::iterator i;
    };

    class const_iterator
    {
    public:
        using iterator_category = std::bidirectional_iterator_tag;
        using value_type = T;
        using difference_type = std::ptrdiff_t;
        using pointer = const T *;
        using reference = const T &;

        const_iterator() = default;
        const_iterator(const iterator &o) : i(o.i) {}

        const Key &key() const { return i->first; }
        const T &value() const { return i->second; }
        const T &operator*() const { return i->second; }
        const T *operator->() const { return &i->second; }

        const_iterator &operator++() { ++i; return *this; }
        const_iterator operator++(int) { const_iterator r = *this; ++i; return r; }
        const_iterator &operator--() { --i; return *this; }
        const_iterator operator--(int) { const_iterator r = *this; --i; return r; }

        // Friends, so that an iterator on either side converts.
        friend bool operator==(const const_iterator &a, const const_iterator &b) { return a.i == b.i; }
        friend bool operator!=(const const_iterator &a, const const_iterator &b) { return a.i != b.i; }

    private:
        friend class QMap;
        explicit const_iterator(typename Map::const_iterator it) : i(it) {}
        typename Map::const_iterator i;
    };

    using ConstIterator = const_iterator;
    using Iterator = iterator;
    using key_type = Key;
    using mapped_type = T;
    using size_type = int;

    QMap() = default;
    QMap(std::initializer_list<std::pair<Key, T>> list)
    {
        for (const auto &p : list)
            insert(p.first, p.second);
    }
    explicit QMap(const std::map<Key, T> &other) : m(other) {}
    std::map<Key, T> toStdMap() const { return m; }

    int size() const { return static_cast<int>(m.size()); }
    int count() const { return size(); }
    // 1 if key is in the map, else 0.
    int count(const Key &key) const { return static_cast<int>(m.count(key)); }
    bool isEmpty() const { return m.empty(); }
    bool empty() const { return m.empty(); }
    void clear() { m.clear(); }

    bool contains(const Key &key) const { return m.find(key) != m.end(); }
    // The value for key, or a default-constructed (or the given) value if there is none.
    T value(const Key &key) const
    {
        const auto it = m.find(key);
        return it == m.end() ? T() : it->second;
    }
    T value(const Key &key, const T &defaultValue) const
    {
        const auto it = m.find(key);
        return it == m.end() ? defaultValue : it->second;
    }
    // The first key (in key order) whose value equals value, or defaultKey.
    Key key(const T &value, const Key &defaultKey = Key()) const
    {
        for (const auto &p : m) {
            if (p.second == value)
                return p.first;
        }
        return defaultKey;
    }
    // The keys / values in key order.
    QList<Key> keys() const
    {
        QList<Key> r;
        for (const auto &p : m)
            r.append(p.first);
        return r;
    }
    QList<T> values() const
    {
        QList<T> r;
        for (const auto &p : m)
            r.append(p.second);
        return r;
    }

    // Inserts a default-constructed value when key is not there yet.
    T &operator[](const Key &key) { return m[key]; }
    // Same as value(key): does not insert.
    const T operator[](const Key &key) const { return value(key); }

    // Inserts, or replaces the value of an existing key.
    iterator insert(const Key &key, const T &value) { return iterator(m.insert_or_assign(key, value).first); }
    // Removes key; returns the number of removed items (0 or 1).
    int remove(const Key &key) { return static_cast<int>(m.erase(key)); }
    // Removes key and returns its value (a default-constructed one if it is not there).
    T take(const Key &key)
    {
        const auto it = m.find(key);
        if (it == m.end())
            return T();
        T t = std::move(it->second);
        m.erase(it);
        return t;
    }

    iterator find(const Key &key) { return iterator(m.find(key)); }
    const_iterator find(const Key &key) const { return const_iterator(m.find(key)); }
    const_iterator constFind(const Key &key) const { return const_iterator(m.find(key)); }
    // Removes the item at it; returns an iterator to the next one.
    iterator erase(iterator it) { return iterator(m.erase(it.i)); }

    // The first / last value and key in key order; the map must not be empty.
    T &first() { assert(!isEmpty()); return m.begin()->second; }
    const T &first() const { assert(!isEmpty()); return m.begin()->second; }
    T &last() { assert(!isEmpty()); return std::prev(m.end())->second; }
    const T &last() const { assert(!isEmpty()); return std::prev(m.end())->second; }
    const Key &firstKey() const { assert(!isEmpty()); return m.begin()->first; }
    const Key &lastKey() const { assert(!isEmpty()); return std::prev(m.end())->first; }

    iterator begin() { return iterator(m.begin()); }
    const_iterator begin() const { return const_iterator(m.begin()); }
    const_iterator cbegin() const { return const_iterator(m.cbegin()); }
    const_iterator constBegin() const { return const_iterator(m.cbegin()); }
    iterator end() { return iterator(m.end()); }
    const_iterator end() const { return const_iterator(m.end()); }
    const_iterator cend() const { return const_iterator(m.cend()); }
    const_iterator constEnd() const { return const_iterator(m.cend()); }

    friend bool operator==(const QMap &a, const QMap &b) { return a.m == b.m; }
    friend bool operator!=(const QMap &a, const QMap &b) { return !(a.m == b.m); }

private:
    Map m;
};

// Qt's Java-style read-only map iterator: next() moves past an item, key() and value() then give
// that item. It iterates over a copy of the map made at construction, as Qt's does.
template <typename Key, typename T>
class QMapIterator
{
public:
    explicit QMapIterator(const QMap<Key, T> &map) : c(map), i(c.constBegin()) {}

    bool hasNext() const { return i != c.constEnd(); }
    // There must be a next item (hasNext()).
    void next() { assert(hasNext()); n = i++; }
    const Key &key() const { return n.key(); }
    const T &value() const { return n.value(); }

private:
    QMap<Key, T> c;
    typename QMap<Key, T>::const_iterator i;
    typename QMap<Key, T>::const_iterator n;
};
