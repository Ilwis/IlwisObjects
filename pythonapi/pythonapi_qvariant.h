#ifndef PYTHONAPI_QVARIANT_H
#define PYTHONAPI_QVARIANT_H

#include <QtGlobal>
#include <vector>

//Qt typedefs
using uint = unsigned int;
using qlonglong = qint64;
using qulonglong = quint64;

class QVariant;

using PyObject = struct _object;

namespace pythonapi{

    QVariant* PyObject2QVariant(const PyObject* obj);
    PyObject* QVariant2PyObject(const QVariant& var);
    PyObject* StdVectorOfQVariant2PyTuple(const std::vector<QVariant>& vec);
}

#endif // PYTHONAPI_QVARIANT_H
