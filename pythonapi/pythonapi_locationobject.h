#ifndef PYTHONAPI_LOCATIONOBJECT_H
#define PYTHONAPI_LOCATIONOBJECT_H

#include <string>
#include "pythonapi_object.h"
#include "pythonapi_util.h"

#ifndef SWIG
namespace Ilwis {
class Coordinate;
template<class CrdType, bool useDouble> class Location;
}
#endif

namespace pythonapi {

    // A pixel or coordinate that an operation returned (e.g. coord2pixel, pixel2coord). Engine.do()
    // returns Objects; object_cast turns this one into the Pixel or Coordinate it holds.
    class LocationObject : public Object {
    public:
#ifndef SWIG
        explicit LocationObject(const Ilwis::Location<qint32, false>& pixel);
        explicit LocationObject(const Ilwis::Coordinate& coordinate);
#endif
        bool __bool__() const override;
        std::string __str__() override;
        // it.PIXEL or it.METRICCOORDINATE
        IlwisTypes ilwisType() override;
        Pixel toPixel() const;
        Coordinate toCoordinate() const;
        // the Object that Engine.do() returned as a LocationObject (as RasterCoverage.toRasterCoverage etc.)
        static LocationObject* toLocationObject(Object *obj);

    private:
        IlwisTypes _type;
        double _x;
        double _y;
        double _z;
    };

}

#endif // PYTHONAPI_LOCATIONOBJECT_H
