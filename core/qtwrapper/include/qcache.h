#pragma once
// IWYU pragma: private, include <QCache>

#include "qhash.h"

#include <list>
#include <unordered_map>

// Drop-in replacement for the subset of Qt 5.12's QCache used by IlwisObjects: a cache that owns
// its objects (deletes them) and holds at most maxCost() worth of them; when an insert needs
// room, the least recently used objects (inserted or looked up with object()) are deleted first.
template <typename Key, typename T>
class QCache
{
public:
    explicit QCache(int maxCost = 100) : mx(maxCost) {}
    QCache(const QCache &) = delete;
    QCache &operator=(const QCache &) = delete;
    ~QCache() { clear(); }

    int maxCost() const { return mx; }
    int totalCost() const { return total; }
    int size() const { return static_cast<int>(nodes.size()); }
    int count() const { return size(); }
    bool isEmpty() const { return nodes.empty(); }
    bool contains(const Key &key) const { return nodes.find(key) != nodes.end(); }

    // Takes ownership of object. An existing object for key is deleted first. If cost exceeds
    // maxCost() the object is deleted at once and false is returned.
    bool insert(const Key &key, T *object, int cost = 1)
    {
        remove(key);
        if (cost > mx) {
            delete object;
            return false;
        }
        trim(mx - cost);
        order.push_front(key);
        nodes.emplace(key, Node{object, cost, order.begin()});
        total += cost;
        return true;
    }
    // The object for key (now the most recently used), or nullptr. The cache keeps owning it.
    T *object(const Key &key) const
    {
        const auto it = nodes.find(key);
        if (it == nodes.end())
            return nullptr;
        order.splice(order.begin(), order, it->second.pos);
        return it->second.t;
    }
    // Deletes the object for key; false if there is none.
    bool remove(const Key &key)
    {
        const auto it = nodes.find(key);
        if (it == nodes.end())
            return false;
        unlink(it);
        return true;
    }
    // Deletes all objects.
    void clear()
    {
        while (!nodes.empty())
            unlink(nodes.begin());
    }

private:
    struct Node
    {
        T *t;
        int cost;
        typename std::list<Key>::iterator pos;
    };
    using Nodes = std::unordered_map<Key, Node, qtwrapper::QHashHasher<Key>>;

    void unlink(typename Nodes::iterator it)
    {
        T *obj = it->second.t;
        total -= it->second.cost;
        order.erase(it->second.pos);
        nodes.erase(it);
        delete obj;
    }
    // Deletes least recently used objects until the total cost is at most m.
    void trim(int m)
    {
        while (!order.empty() && total > m)
            unlink(nodes.find(order.back()));
    }

    // Most recently used first.
    mutable std::list<Key> order;
    Nodes nodes;
    int mx;
    int total = 0;
};
