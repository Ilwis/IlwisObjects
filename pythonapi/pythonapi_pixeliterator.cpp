#include <algorithm>
#include <string>
#include "../../core/ilwisobjects/coverage/pixeliterator.h"
#include "geos/geom/Geometry.h"
#include "pythonapi_pixeliterator.h"
#include "pythonapi_geometry.h"
#include "pythonapi_rastercoverage.h"
#include "pythonapi_pyobject.h"
#include "pythonapi_error.h"
#include "pythonapi_util.h"

namespace pythonapi {

static qint64 boxIndex(const Ilwis::PixelIterator& iter, const Ilwis::Pixel& pix);
static qint64 boxCount(const Ilwis::PixelIterator& iter);

PixelIterator::PixelIterator(const PixelIterator& pi): _coverage(pi._coverage), _ilwisPixelIterator(new Ilwis::PixelIterator(pi.ptr())), _endposition(pi._endposition){
}

PixelIterator::PixelIterator(RasterCoverage *rc, const Box &b): _coverage(rc){
    if (rc && rc->__bool__())
    {
        this->_ilwisPixelIterator.reset(new Ilwis::PixelIterator((*rc->ptr()), b.data()));
        if ((bool)this->_ilwisPixelIterator && this->_ilwisPixelIterator->isValid())
            this->_endposition = this->_ilwisPixelIterator->end().linearPosition();
    }
}

PixelIterator::PixelIterator(RasterCoverage *rc, const Geometry& geom): _coverage(rc){
    if (rc && rc->__bool__() && geom.__bool__())
    {
        geos::geom::Geometry* geometry = geom.ptr().get();
        this->_ilwisPixelIterator.reset(new Ilwis::PixelIterator((*rc->ptr()), geometry));
        if ((bool)this->_ilwisPixelIterator && this->_ilwisPixelIterator->isValid())
            this->_endposition = this->_ilwisPixelIterator->end().linearPosition();
    }
}

PixelIterator::PixelIterator(Ilwis::PixelIterator* ilwIt){
    this->_ilwisPixelIterator.reset(ilwIt);
    if ((bool)this->_ilwisPixelIterator && this->_ilwisPixelIterator->isValid())
    {
        this->_endposition = this->_ilwisPixelIterator->end().linearPosition();
        RasterCoverage* rc = new RasterCoverage(_ilwisPixelIterator->raster());
        this->_coverage = rc;
    }

}

PixelIterator::~PixelIterator() = default;

PixelIterator* PixelIterator::__iter__(){
    return this;
}

double PixelIterator::__next__(){
    Ilwis::PixelIterator& iter = this->ptr();
    if (iter.linearPosition() != this->_endposition){
        double d = (*iter);
        ++iter;
        return d;
    }else{
        throw StopIteration();
    }
}

bool PixelIterator::__bool__() const{
    return (this->_coverage && this->_coverage->__bool__() && (bool)this->_ilwisPixelIterator && this->_ilwisPixelIterator->isValid());
}

std::string PixelIterator::__str__(){
    if (this->__bool__())
        return QString("PixelIterator for %1 at position %2").arg(QString::fromStdString(this->_coverage->name())).arg((QString::fromStdString(this->position().__str__()))).toStdString();
    else
        return  std::string("invalid PixelIterator");
}

double PixelIterator::__float__(){
    return (*this->ptr());
}

quint64 PixelIterator::__int__(){
    // counted from the upper corner of the box, in the flow order (see boxIndex below)
    if (this->ptr().linearPosition() == this->_endposition)
        return boxCount(this->ptr()); // one beyond the last reachable pixel
    return boxIndex(this->ptr(), this->ptr().position());
}

bool PixelIterator::__contains__(const Pixel &vox){
    return this->ptr().contains(vox.data());
}

Box PixelIterator::box(){
    return Box(this->ptr().box());
}

Pixel PixelIterator::position(){
    return Pixel(this->ptr().position());
}

void PixelIterator::setPosition(const Pixel& px){
    this->ptr() = Ilwis::Pixel(px.x(), px.y(), px.z());
}

void PixelIterator::setFlow(Flow flw){
    this->ptr().setFlow(static_cast<Ilwis::PixelIterator::Flow> (flw));
}

bool PixelIterator::xChanged(){
    return this->ptr().xchanged();
}

bool PixelIterator::yChanged(){
    return this->ptr().ychanged();
}

bool PixelIterator::zChanged(){
    return this->ptr().zchanged();
}

PixelIterator* PixelIterator::__set__(const PixelIterator& otherIt){
    this->ptr() = otherIt.ptr();
    return this;
}

PixelIterator& PixelIterator::__getitem__(const Pixel &vox){
    this->ptr()[vox.data()];
    return (*this);
}

// Python's linear positions count from the upper corner of the box (the first reachable pixel), in the
// flow order; the core's linearPosition() counts on the whole raster (it addresses the blocks).
static void boxLengths(const Ilwis::PixelIterator& iter, qint64& bx, qint64& by, qint64& bz){
    const Ilwis::BoundingBox& box = iter.box();
    bx = std::max<qint64>(1, box.xlength());
    by = std::max<qint64>(1, box.ylength());
    bz = std::max<qint64>(1, box.zlength());
}

static qint64 boxIndex(const Ilwis::PixelIterator& iter, const Ilwis::Pixel& pix){
    qint64 bx, by, bz;
    boxLengths(iter, bx, by, bz);
    const Ilwis::BoundingBox& box = iter.box();
    qint64 x = pix.x - box.min_corner().x, y = pix.y - box.min_corner().y;
    qint64 z = isNumericalUndef(box.min_corner().z) ? pix.z : pix.z - box.min_corner().z;
    if (iter.flow() == Ilwis::PixelIterator::fZXY)
        return z + x * bz + y * bz * bx;
    return x + y * bx + z * bx * by;
}

static Ilwis::Pixel boxPixel(const Ilwis::PixelIterator& iter, qint64 n){
    qint64 bx, by, bz;
    boxLengths(iter, bx, by, bz);
    const Ilwis::BoundingBox& box = iter.box();
    qint64 x, y, z;
    if (iter.flow() == Ilwis::PixelIterator::fZXY) {
        z = n % bz; x = (n / bz) % bx; y = n / (bz * bx);
    } else {
        x = n % bx; y = (n / bx) % by; z = n / (bx * by);
    }
    qint64 z0 = isNumericalUndef(box.min_corner().z) ? 0 : box.min_corner().z;
    return Ilwis::Pixel(box.min_corner().x + x, box.min_corner().y + y, z0 + z);
}

static qint64 boxCount(const Ilwis::PixelIterator& iter){
    qint64 bx, by, bz;
    boxLengths(iter, bx, by, bz);
    return bx * by * bz;
}

double PixelIterator::__getitem__(quint32 linearPosition){
    if (linearPosition >= boxCount(this->ptr()))
        return rUNDEF;
    Ilwis::PixelIterator iter(this->ptr()); // reading does not move this iterator
    iter = boxPixel(iter, linearPosition);
    return *iter;
}

void PixelIterator::__setitem__(quint32 linearPosition, double value){
    if (linearPosition >= boxCount(this->ptr()))
        return;
    Ilwis::PixelIterator iter(this->ptr());
    iter = boxPixel(iter, linearPosition);
    *iter = value;
}

PixelIterator PixelIterator::operator+ (int n){
    PixelIterator iter(*this);
    iter.ptr() += n;
    return iter;
}

PixelIterator PixelIterator::__radd__(int n){
    PixelIterator iter(*this);
    iter.ptr() += n;
    return iter;
}

PixelIterator* PixelIterator::operator+= (int n){
    this->ptr() += n;
    return this;
}

bool PixelIterator::operator== (const PixelIterator &other){
    return this->ptr() == other.ptr();
}

bool PixelIterator::operator!= (const PixelIterator &other){
    return this->ptr() != other.ptr();
}

bool PixelIterator::operator<=(const PixelIterator &other){
    return this->ptr() <= other.ptr();
}

bool PixelIterator::operator< (const PixelIterator &other){
    return this->ptr() < other.ptr();
}

bool PixelIterator::operator>=(const PixelIterator &other){
    return this->ptr() >= other.ptr();
}

bool PixelIterator::operator> (const PixelIterator &other){
    return this->ptr() > other.ptr();
}

Py_buffer* PixelIterator::asBuffer(){
    return newPyBuffer(this->ptr().operator->(),sizeof(double)*this->ptr().box().size().linearSize(), false);
}

PixelIterator PixelIterator::end(){
    PixelIterator newIter = PixelIterator(*this);
    newIter._ilwisPixelIterator.reset(new Ilwis::PixelIterator(newIter.ptr().end()));
    return newIter;
}

RasterCoverage* PixelIterator::raster(){
    return _coverage;
}

Ilwis::PixelIterator& PixelIterator::ptr() const{
    if (!this->__bool__())
        throw InvalidObject("use of invalid PixelIterator (ptr)");
    return (*this->_ilwisPixelIterator);
}

} // namespace pythonapi
