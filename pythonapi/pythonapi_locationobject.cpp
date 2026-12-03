#include <string>
#include "ilwistypes.h"
#include "ilwis.h"
#include "ilwiscoordinate.h"
#include "location.h"
#include "pythonapi_locationobject.h"
#include "pythonapi_error.h"

using namespace pythonapi;

LocationObject* LocationObject::toLocationObject(Object *obj)
{
    LocationObject* ptr = dynamic_cast<LocationObject*>(obj);
    if (!ptr)
        throw InvalidObject("cast to LocationObject not possible");
    return ptr;
}

LocationObject::LocationObject(const Ilwis::Location<qint32, false>& pixel)
    : _type(itPIXEL), _x(pixel.x), _y(pixel.y), _z(pixel.is3D() ? pixel.z : rUNDEF)
{
}

LocationObject::LocationObject(const Ilwis::Coordinate& coordinate)
    : _type(itMETRICCOORDINATE), _x(coordinate.x), _y(coordinate.y), _z(coordinate.is3D() ? coordinate.z : rUNDEF)
{
}

bool LocationObject::__bool__() const
{
    return _x != rUNDEF && _y != rUNDEF;
}

std::string LocationObject::__str__()
{
    return _type == itPIXEL ? toPixel().__str__() : toCoordinate().__str__();
}

IlwisTypes LocationObject::ilwisType()
{
    return _type;
}

Pixel LocationObject::toPixel() const
{
    if (_z == rUNDEF)
        return Pixel(qint32(_x), qint32(_y));
    return Pixel(qint32(_x), qint32(_y), qint32(_z));
}

Coordinate LocationObject::toCoordinate() const
{
    if (_z == rUNDEF)
        return Coordinate(_x, _y);
    return Coordinate(_x, _y, _z);
}
