#pragma once
// IWYU pragma: private, include <QHash>

#include "qglobal.h"
#include "qlist.h"
#include "qstring.h"

#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iterator>
#include <unordered_map>
#include <utility>

// Qt 5's qHash functions, with the same results as Qt for seed 0 (Qt's default), so hash values
// IlwisObjects computes or stores stay the same. (With a non-zero seed Qt may use CRC32
// instructions for strings; here the seed is always mixed in as below.)
constexpr uint qHash(char key, uint seed = 0) noexcept { return uint(key) ^ seed; }
constexpr uint qHash(uchar key, uint seed = 0) noexcept { return uint(key) ^ seed; }
constexpr uint qHash(signed char key, uint seed = 0) noexcept { return uint(key) ^ seed; }
constexpr uint qHash(ushort key, uint seed = 0) noexcept { return uint(key) ^ seed; }
constexpr uint qHash(short key, uint seed = 0) noexcept { return uint(key) ^ seed; }
constexpr uint qHash(uint key, uint seed = 0) noexcept { return key ^ seed; }
constexpr uint qHash(int key, uint seed = 0) noexcept { return uint(key) ^ seed; }
constexpr uint qHash(ulong key, uint seed = 0) noexcept
{
    return (sizeof(ulong) > sizeof(uint)) ? (uint(((key >> (8 * sizeof(uint) - 1)) ^ key) & (~0U)) ^ seed)
                                          : (uint(key & (~0U)) ^ seed);
}
constexpr uint qHash(long key, uint seed = 0) noexcept { return qHash(ulong(key), seed); }
constexpr uint qHash(quint64 key, uint seed = 0) noexcept
{
    return uint(((key >> (8 * sizeof(uint) - 1)) ^ key) & (~0U)) ^ seed;
}
constexpr uint qHash(qint64 key, uint seed = 0) noexcept { return qHash(quint64(key), seed); }
template <typename T>
uint qHash(const T *key, uint seed = 0) noexcept
{
    return qHash(quint64(reinterpret_cast<std::uintptr_t>(key)), seed);
}
// Qt: h = 31 * h + unit over the UTF-16 code units.
inline uint qHash(const QString &key, uint seed = 0) noexcept
{
    uint h = seed;
    for (QChar c : key)
        h = 31 * h + c.unicode();
    return h;
}

namespace qtwrapper {

// Hashes with qHash(key), found as in Qt: the overloads above, or one next to the key's type
// (e.g. Ilwis::qHash(const Ilwis::Resource &)). (No qHash may be declared in this namespace.)
template <typename Key>
struct QHashHasher
{
    std::size_t operator()(const Key &key) const { return qHash(key); }
};

} // namespace qtwrapper

// Drop-in replacement for the subset of Qt 5.12's QHash used by IlwisObjects, backed by
// std::unordered_map with qHash as hash function and operator== for keys.
//
// As in Qt, the iterators give the value (*it, it->) and have key() and value(); a range-for over
// a QHash visits the values. The order of the items is unspecified (in Qt it even differs from
// run to run). Differences from Qt: no implicit sharing, no multi-hash functions, and the
// iterators only go forward.
template <typename Key, typename T>
class QHash
{
    using Map = std::unordered_map<Key, T, qtwrapper::QHashHasher<Key>>;

public:
    class const_iterator;

    class iterator
    {
    public:
        using iterator_category = std::forward_iterator_tag;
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

        bool operator==(const iterator &o) const { return i == o.i; }
        bool operator!=(const iterator &o) const { return i != o.i; }

    private:
        friend class QHash;
        friend class const_iterator;
        explicit iterator(typename Map::iterator it) : i(it) {}
        typename Map::iterator i;
    };

    class const_iterator
    {
    public:
        using iterator_category = std::forward_iterator_tag;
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

        // Friends, so that an iterator on either side converts.
        friend bool operator==(const const_iterator &a, const const_iterator &b) { return a.i == b.i; }
        friend bool operator!=(const const_iterator &a, const const_iterator &b) { return a.i != b.i; }

    private:
        friend class QHash;
        explicit const_iterator(typename Map::const_iterator it) : i(it) {}
        typename Map::const_iterator i;
    };

    using ConstIterator = const_iterator;
    using Iterator = iterator;
    using key_type = Key;
    using mapped_type = T;
    using size_type = int;

    QHash() = default;
    QHash(std::initializer_list<std::pair<Key, T>> list)
    {
        for (const auto &p : list)
            insert(p.first, p.second);
    }

    int size() const { return static_cast<int>(m.size()); }
    int count() const { return size(); }
    // 1 if key is in the hash, else 0.
    int count(const Key &key) const { return static_cast<int>(m.count(key)); }
    bool isEmpty() const { return m.empty(); }
    bool empty() const { return m.empty(); }
    void clear() { m.clear(); }
    void reserve(int size) { m.reserve(static_cast<std::size_t>(size)); }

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
    // The keys / values, in the hash's (unspecified) order.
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
    iterator erase(const_iterator it) { return iterator(m.erase(it.i)); }

    iterator begin() { return iterator(m.begin()); }
    const_iterator begin() const { return const_iterator(m.begin()); }
    const_iterator cbegin() const { return const_iterator(m.cbegin()); }
    const_iterator constBegin() const { return const_iterator(m.cbegin()); }
    iterator end() { return iterator(m.end()); }
    const_iterator end() const { return const_iterator(m.end()); }
    const_iterator cend() const { return const_iterator(m.cend()); }
    const_iterator constEnd() const { return const_iterator(m.cend()); }

    friend bool operator==(const QHash &a, const QHash &b) { return a.m == b.m; }
    friend bool operator!=(const QHash &a, const QHash &b) { return !(a.m == b.m); }

private:
    Map m;
};
