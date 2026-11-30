#include "qthreadstorage.h"

#include <cstdio>
#include <mutex>
#include <vector>

namespace {

using Destructor = void (*)(void *);

// Qt's destructors() map: the delete function of each QThreadStorage by id, nullptr once that
// storage is destroyed. Never freed, so that threads ending during static destruction can still
// look it up (Qt: "the destructors vector has already been destroyed").
struct Registry
{
    std::mutex mutex;
    std::vector<Destructor> destructors;
};

Registry &registry()
{
    static Registry *const instance = new Registry;
    return *instance;
}

Destructor destructorFor(int id)
{
    Registry &r = registry();
    std::lock_guard<std::mutex> locker(r.mutex);
    return id < static_cast<int>(r.destructors.size()) ? r.destructors[static_cast<std::size_t>(id)] : nullptr;
}

// QThreadData::tls with QThreadStorageData::finish run when the thread ends.
struct ThreadLocalValues
{
    std::vector<void *> tls;

    ~ThreadLocalValues()
    {
        while (!tls.empty()) {
            void *q = tls.back();
            const int i = static_cast<int>(tls.size()) - 1;
            tls.pop_back();

            if (!q)
                continue; // data already deleted

            const Destructor destructor = destructorFor(i);
            if (!destructor) {
                // Qt also prints the QThread pointer; that thread-local may already be gone here.
                std::fprintf(stderr, "QThreadStorage: Thread exited after QThreadStorage %d destroyed\n", i);
                continue;
            }
            destructor(q);

            // reset the slot in case the destructor recreated it
            if (static_cast<int>(tls.size()) > i)
                tls[static_cast<std::size_t>(i)] = nullptr;
        }
    }
};

std::vector<void *> &currentTls()
{
    thread_local ThreadLocalValues values;
    return values.tls;
}

} // namespace

QThreadStorageData::QThreadStorageData(void (*func)(void *))
{
    Registry &r = registry();
    std::lock_guard<std::mutex> locker(r.mutex);
    // Difference from Qt: ids are not reused (see qthreadstorage.h).
    id = static_cast<int>(r.destructors.size());
    r.destructors.push_back(func);
}

QThreadStorageData::~QThreadStorageData()
{
    Registry &r = registry();
    std::lock_guard<std::mutex> locker(r.mutex);
    r.destructors[static_cast<std::size_t>(id)] = nullptr;
}

void **QThreadStorageData::get() const
{
    std::vector<void *> &tls = currentTls();
    if (static_cast<int>(tls.size()) <= id)
        tls.resize(static_cast<std::size_t>(id) + 1);
    void **v = &tls[static_cast<std::size_t>(id)];
    return *v ? v : nullptr;
}

void **QThreadStorageData::set(void *p)
{
    std::vector<void *> &tls = currentTls();
    if (static_cast<int>(tls.size()) <= id)
        tls.resize(static_cast<std::size_t>(id) + 1);
    void *&value = tls[static_cast<std::size_t>(id)];
    if (value != nullptr) {
        const Destructor destructor = destructorFor(id);
        void *q = value;
        value = nullptr;
        if (destructor)
            destructor(q);
    }
    // the destructor may have grown tls (by using another storage), so look the slot up again
    void *&slot = tls[static_cast<std::size_t>(id)];
    slot = p;
    return &slot;
}
