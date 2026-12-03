#ifndef PYTHONAPI_COLLECTION_H
#define PYTHONAPI_COLLECTION_H

#include <string>
#include <vector>
#include "pythonapi_object.h"

namespace pythonapi {
    class Collection : public Object {
    friend class Engine;
    public:
        ~Collection() override;
        bool __bool__() const override;
        std::string __str__() override;
        IlwisTypes ilwisType() override;
        int __len__();
        Object* _getitem(quint32 colIndex);
        static Collection* toCollection(Object *obj);
    protected:
        Collection(std::vector<Object*> items);
    private:
        std::vector<Object*> _items;
    };
}
#endif // PYTHONAPI_COLLECTION_H
