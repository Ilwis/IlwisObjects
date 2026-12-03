#ifndef PYTHONAPI_OBJECT_H
#define PYTHONAPI_OBJECT_H

#include <QtGlobal>  // quint64 (came with pythonapi_extension.h)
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



using IlwisTypes = quint64;

namespace pythonapi{

    class Object{
    public:
        Object() = default;
        virtual ~Object() = default;
        virtual bool __bool__() const = 0;
        virtual std::string __str__() = 0;
        virtual IlwisTypes ilwisType() = 0;
    };

}
#endif // PYTHONAPI_OBJECT_H
