#ifndef PYTHONAPI_CATALOG_H
#define PYTHONAPI_CATALOG_H

#include <string>
#include "catalog/catalog.h"
#include "ilwistypes.h"
#include "pythonapi_ilwisobject.h"
#include "pythonapi_object.h"
/*
namespace Ilwis {
    class ICatalog;
}
*/

typedef struct _object PyObject;

namespace pythonapi {

    class Catalog : public Object{
        public:
            Catalog(const std::string& url, const std::string& = "");
            ~Catalog() override;

            bool __bool__() const override;
            std::string __str__() override;
            IlwisTypes ilwisType() override;

            PyObject* items();
            Object* _getitem(const std::string &name);

            static Catalog* toCatalog(Object* obj);
    protected:
            Catalog(Ilwis::ICatalog & cat);
            Ilwis::ICatalog _catalog;
    };

} // namespace pythonapi

#endif // PYTHONAPI_CATALOG_H
