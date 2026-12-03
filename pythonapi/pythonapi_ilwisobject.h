#ifndef PYTHONAPI_ILWISOBJECT_H
#define PYTHONAPI_ILWISOBJECT_H

#include <QString>
#include <string>
#undef HAVE_IEEEFP_H
#define PY_SSIZE_T_CLEAN

// As SWIG_PYTHON_INTERPRETER_NO_DEBUG does in ilwisobjects_wrap.cxx: in a Debug build Python.h is
// read without _DEBUG, so pyconfig.h selects the release python3x.lib and ABI (not python3x_d /
// Py_DEBUG). (The push/pop of Qt's "slots" macro that was here is not needed without Qt.)
#if defined(_DEBUG) && defined(SWIG_PYTHON_INTERPRETER_NO_DEBUG)
# undef _DEBUG
# include "Python.h" // IWYU pragma: keep
# define _DEBUG 1
#else
# include "Python.h" // IWYU pragma: keep
#endif
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION


#include <memory>
#include "pythonapi_object.h"
#include "pythonapi_util.h"

namespace Ilwis {
    class IlwisObject;

    template<class T> class IlwisData;
    using IIlwisObject = IlwisData<IlwisObject>;
}

namespace pythonapi {

    class IlwisObject: public Object{
        friend class Engine;
        friend class Catalog;
    public:
        //should be the same as enum Ilwis::IlwisObject::ConnectorMode (ilwisobject.h)
        enum ConnectorMode{cmINPUT=1, cmOUTPUT=2, cmEXTENDED=4};
        enum StoreMode{smMETADATA=1, smBINARYDATA=2};

    protected:
        IlwisObject();
        IlwisObject(Ilwis::IIlwisObject* object);
        std::shared_ptr<Ilwis::IIlwisObject> _ilwisObject;
        std::shared_ptr<Ilwis::IIlwisObject> ptr() const;
        virtual const QString getStoreFormat() const;
        static QString constructPath(std::string resource);
        static IlwisTypes determineBufferFormat(const Py_buffer &pybuf);
    public:
        ~IlwisObject() override;

        void open( const std::string& url,  const std::string& format  = "",  const std::string& fnamespace = "", const pythonapi::IOOptions& options = pythonapi::IOOptions());
        void store( const std::string& url,  const std::string& format  = "",  const std::string& fnamespace = "", const pythonapi::IOOptions& options = pythonapi::IOOptions());
        bool __bool__() const override;
        std::string __str__() override;
        std::string __add__(std::string value);
        std::string __radd__(std::string value);
        std::string name();
        void name(std::string name);
        bool isInternal() const;
        std::string type();
        std::string type2Name(IlwisTypes ilwType);
        std::string code();
        std::string url();
        quint64 ilwisID() const;
        IlwisTypes ilwisType() override;
    };

}

#endif // PYTHONAPI_ILWISOBJECT_H
