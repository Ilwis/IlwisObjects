#include "../../core/ilwisobjects/ilwisdata.h"
#include "coordinatesystem.h"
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

#include "../../core/ilwisobjects/coverage/coverage.h"


#include "pythonapi_coverage.h"
#include "pythonapi_util.h"

using namespace pythonapi;

Coverage::Coverage():IlwisObject(){}

Coverage::Coverage(const Ilwis::ICoverage &coverage):IlwisObject(new Ilwis::IIlwisObject(coverage)){
}

CoordinateSystem Coverage::coordinateSystem(){
    return CoordinateSystem(Ilwis::ICoordinateSystem(this->ptr()->as<Ilwis::Coverage>()->coordinateSystem()));
}

Envelope Coverage::envelope(){
    return Envelope(this->ptr()->as<Ilwis::Coverage>()->envelope());
}

void Coverage::setEnvelope(const Envelope &env){
    this->ptr()->as<Ilwis::Coverage>()->envelope(env.data());
}


