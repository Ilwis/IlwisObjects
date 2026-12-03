/*IlwisObjects is a framework for analysis, processing and visualization of remote sensing and gis data
Copyright (C) 2018  52n North

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.*/

#include <set>
#include "geos/geom/PrecisionModel.h"
#include "geos/algorithm/locate/SimplePointInAreaLocator.h"
#include "geos/geom/Point.h"
#ifdef Q_OS_WIN
#include "geos/geom/Envelope.h"
//#include "geos/geom/PrecisionModel.h" // already included in featurecoverage.cpp
#endif
#include "geos/geom/GeometryFactory.h"
#include "table.h"
#include "feature.h"
#include "pixeliterator.h"
#include "bresenham.h"
#include "vertexiterator.h"
#include "operationhelpergrid.h"

using namespace Ilwis;

PixelIterator::PixelIterator() :
    _grid(nullptr),
    _x(0),
    _y(0),
    _z(0),
    _localOffset(0),
    _currentBlock(0),
    _flow(fXYZ),
    _isValid(true),
    _endx(0),
    _endy(0),
    _endz(0),
    _linearposition(0),
    _endposition(0),
    _xChanged(false),
    _yChanged(false),
    _zChanged(false)
{

}

PixelIterator::PixelIterator(const IRasterCoverage& raster, geos::geom::Geometry* selection) :
    _raster(raster),
    _localOffset(0),
    _currentBlock(0),
    _flow(fXYZ),
    _isValid(false)
{
    //geos::geom::GeometryTypeId type = selection->getGeometryTypeId();
    const geos::geom::Envelope *env = selection->getEnvelopeInternal();
    Coordinate crdMin = Coordinate(env->getMinX(), env->getMinY());
    Coordinate crdMax = Coordinate(env->getMaxX(), env->getMaxY());
    _box = raster->georeference()->coord2Pixel(Box<Coordinate>(crdMin, crdMax));
    _box.min_corner().x = std::max(_box.min_corner().x, 0);
    _box.min_corner().y = std::max(_box.min_corner().y, 0);
    _box.max_corner().x = std::min(_box.max_corner().x, (int)(raster->size().xsize() - 1));
    _box.max_corner().y = std::min(_box.max_corner().y, (int)(raster->size().ysize() - 1));
    // the polygon limits x and y; every band is reachable
    _box.min_corner().z = 0;
    _box.max_corner().z = (int)raster->size().zsize() - 1;
    bool outside = _box.min_corner().x > _box.max_corner().x || _box.min_corner().y > _box.max_corner().y;
    init();
    if ( outside) {
        // the selection doesn't overlap the raster: an empty iteration, so begin == end() (it started
        // at a pixel outside the raster before, and the first read crashed)
        _x = _endx;
        _y = _endy;
        _z = _endz;
        _linearposition = _endposition;
        _isValid = false;
        return;
    }
    Bresenham algo(_raster->georeference());
    VertexIterator iter(selection);

    std::vector<Pixel> selectionPix = algo.rasterize(::begin(iter), ::end(iter));
    if ( selectionPix.size() == 0){
        _isValid = false;
        return;
    }
    _selectionPixels.resize(_raster->size().ysize());
    // we use  a vector of sets to store the final cleaned selection as sets are both ordered and have no duplicates,
    if ( selection->getGeometryTypeId() == geos::geom::GEOS_POLYGON || selection->getGeometryTypeId() == geos::geom::GEOS_MULTIPOLYGON)
        cleanUp4PolyBoundaries(selectionPix, selection);
    else{
        // lines and points: the rasterized pixels, as runs of adjacent pixels per row
        std::vector<std::set<qint32>> rows(_selectionPixels.size());
        for(const Pixel& pixel : selectionPix){
            if ( pixel.y >= 0 && pixel.y < (qint32)rows.size() && pixel.x >= _box.min_corner().x && pixel.x <= _box.max_corner().x)
                rows[pixel.y].insert(pixel.x);
        }
        for(quint32 y = 0; y < rows.size(); ++y){
            for(qint32 x : rows[y]){
                std::vector<qint64>& runs = _selectionPixels[y];
                if ( runs.size() > 0 && runs.back() == x - 1)
                    runs.back() = x; // extends the run
                else {
                    runs.push_back(x);
                    runs.push_back(x);
                }
            }
        }
    }
    // start at the first run
    _selectionIndex = 0;
    bool found = false;
    for(quint32 y = _box.min_corner().y; y <= (quint32)_box.max_corner().y && y < _selectionPixels.size(); ++y){
        if ( _selectionPixels[y].size() > 0){
            _y = y;
            _x = _selectionPixels[y][0];
            found = true;
            break;
        }
    }
    if (!found){
        _isValid = false;
        return;
    }
    initPosition();
}

bool PixelIterator::stepInSelection()
{
    const std::vector<qint64>& runs = _selectionPixels[_y];
    if ( _x < runs[_selectionIndex + 1]) { // within the run (its end is reachable too)
        ++_x;
        ++_linearposition;
        ++_localOffset;
        _xChanged = true;
        _yChanged = _zChanged = false;
        return true;
    }
    if ( _selectionIndex + 2 < (qint64)runs.size()) { // the next run on this row
        qint64 xnew = runs[_selectionIndex + 2];
        _linearposition += xnew - _x;
        _localOffset += xnew - _x;
        _x = xnew;
        _selectionIndex += 2;
        _xChanged = true;
        _yChanged = _zChanged = false;
        return true;
    }
    // the first run of the next row (or band) that has one
    do {
        _x = _endx + 1; // beyond the box, so moveYZ moves on a row (and a band after the last row)
        if (!moveYZ(1))
            return false; // at the end
    } while (_selectionPixels[_y].size() == 0);
    qint64 xnew = _selectionPixels[_y][0];
    _localOffset += xnew - _x;
    _x = xnew;
    _selectionIndex = 0;
    const Size<>& sz = _raster->size();
    _linearposition = _x + _y * sz.xsize() + _z * sz.xsize() * sz.ysize();
    _xChanged = true;
    return true;
}

PixelIterator::PixelIterator(const IRasterCoverage &raster, const BoundingBox& box, Flow flow) :
    _raster(raster),
    _box(box),
    _localOffset(0),
    _currentBlock(0),
    _flow(flow),
    _isValid(false)
{
    init();
}

PixelIterator::PixelIterator(const IRasterCoverage& raster, int threadIdx, const BoundingBox& box, Flow flow)  :
	_raster(raster),
	_box(box),
	_localOffset(0),
	_currentBlock(0),
	_flow(flow),
	_isValid(false),
	_threadIndex(threadIdx)
{
	init();
}

PixelIterator::PixelIterator(const IRasterCoverage& raster, int threadIdx, const ProcessingBoundingBoxes& boxes, Flow flow)  :
    _raster(raster),
    _box(boxes.box(raster, threadIdx)),
    _localOffset(0),
    _currentBlock(0),
    _flow(flow),
    _isValid(false),
    _threadIndex(threadIdx)
{
    init();
}

PixelIterator::PixelIterator(const IRasterCoverage &raster, PixelIterator::Flow flow) :
    _raster(raster),
    _box(BoundingBox()),
    _localOffset(0),
    _currentBlock(0),
    _flow(flow),
    _isValid(false)
{
    init();
}

PixelIterator::PixelIterator(PixelIterator&& iter) :
    _raster(std::move(iter._raster)),
    _grid(std::move(iter._grid)),
    _box(std::move(iter._box)),
    _x(iter._x),
    _y(iter._y),
    _z(iter._z),
    _localOffset(iter._localOffset),
    _currentBlock(iter._currentBlock),
    _flow(iter._flow),
    _isValid(iter._isValid),
    _endx(iter._endx),
    _endy(iter._endy),
    _endz(iter._endz),
    _linearposition(iter._linearposition),
    _endposition(iter._endposition),
    _xChanged(iter._xChanged),
    _yChanged(iter._yChanged),
    _zChanged(iter._zChanged),
    _selectionPixels(iter._selectionPixels),
    _selectionIndex(iter._selectionIndex),
    _insideSelection (iter._insideSelection)
{
}

PixelIterator::PixelIterator(const PixelIterator& iter)  {
    copy(iter);
}

void PixelIterator::copy(const PixelIterator &iter) {
    _raster = iter._raster;
    if ( _raster.isValid())
        _grid = _raster->_grid.get();
    _box = iter._box;
    _isValid = iter._isValid;
    _flow = iter._flow;
    _x = iter._x;
    _y = iter._y;
    _z = iter._z;
    _endx = iter._endx;
    _endy = iter._endy;
    _endz = iter._endz;
    _linearposition = iter._linearposition;
    _endposition = iter._endposition;
    _localOffset = iter._localOffset;
    _currentBlock = iter._currentBlock;
    _selectionPixels  = iter._selectionPixels;
    _selectionIndex = iter._selectionIndex;
    _insideSelection = iter._insideSelection;

}

void PixelIterator::init() {
    const Size<>& sz = _raster->size();
    if ( !_box.isValid()) {
        _box = BoundingBox(sz);
    }
    _box.ensure(sz);

    _x = _box.min_corner().x;
    _y = _box.min_corner().y;
    _z = _box.min_corner().z;
    if ( isNumericalUndef(_z))
        _z = 0;

    _endx = _box.max_corner().x;
    _endy = _box.max_corner().y;
    _endz = _box.max_corner().z;
    if ( isNumericalUndef(_endz))
        _endz = 0;

    _grid = _raster->gridRef().get();
    if ( _grid == nullptr) {
        _isValid = false;
        if (!isValid())
            throw ErrorObject(TR("Using invalid pixeliterator, are all data sources accessible?"));
    }

    initPosition();
    bool inside = contains(Pixel(_x,_y, _z));
    _isValid = inside;
    _xChanged = _yChanged = _zChanged = false;
}

bool PixelIterator::moveXY(qint64 delta){
    qint64 oldz = _z - delta; // moveZXY already added delta
    qint64 tempx = _x + (_z - _box.min_corner().z) / _box.zlength();
    _z = _box.min_corner().z + (_z - _box.min_corner().z) % (qint64)_box.zlength();
    _zChanged = _z != oldz; // also in a box that does not start at band 0
    _xChanged = tempx != _x;
    std::swap(_x,tempx);
    if ( _x > _endx) {
        quint64 newy = _y + (_x - _box.min_corner().x) / _box.xlength();
        _yChanged = newy != _y;
        _y = newy;
        _x = _box.min_corner().x + (_x - _box.min_corner().x) % (qint64)_box.xlength();
        _xChanged = _x != tempx;
        if ( _y > _endy) { // done with this iteration block
            _linearposition = _endposition;
            return false;
        }
    }
    qint64 ylocal = _y % _grid->maxLines();
    _localOffset = _x + ylocal * _grid->size().xsize();
    _currentBlock = _z * _grid->blocksPerBand() + _y / _grid->maxLines();
    _linearposition = _x + _y * _grid->size().xsize() + _z * _grid->size().xsize() * _grid->size().ysize();
    return true;
}

bool PixelIterator::moveXZ(qint64 delta)
{
    qint64 tempy = _y;
    qint64 tempx = _x;
    _y = _box.min_corner().y + ( _y - _box.min_corner().y) % (qint64)_box.ylength();
    _x += (tempy - _y) / _box.ylength();
    _xChanged = tempx != _x;
    qint64 ylocal = _y % _grid->maxLines();
    _localOffset = _x + ylocal * _grid->size().xsize();
    _linearposition = _x + _y * _grid->size().xsize() + _z * _grid->size().xsize() * _grid->size().ysize();

    move2NextBlock();

    if ( _x > _endx){
        quint64 newz = _z + (_x - _box.min_corner().x) / _box.xlength();
        _currentBlock = newz * _grid->blocksPerBand() + _y / _grid->maxLines();
        _zChanged = newz != _z;
        _z = newz;
        tempx = _x;
        _x = _box.min_corner().x + (_x - _box.min_corner().x) % (qint64)_box.xlength();
        _xChanged = _x != tempx;
        quint64 localblock = _y /  _grid->maxLines();
        _localOffset = _y * _grid->size().xsize() + _x - localblock * _grid->maxLines() * _grid->size().xsize();
        if ( _z > _endz) { // done with this iteration block
            _linearposition = _endposition;
            return false;
        }
    }
    return true;
}

bool PixelIterator::move2NextBlock() {
    quint64 localblock = _y /  _grid->maxLines();
    quint64 bandblocks = _grid->blocksPerBand() * _z;
    if ( bandblocks + localblock != _currentBlock) {
        _currentBlock = bandblocks + localblock;
        _localOffset = _x + (_y % _grid->maxLines()) * _grid->size().xsize() ; // needs to be revised for z-dimension change (formula is wrong when moving with -- from topleft of band2 to bottomright of band1)
    }
    if ( _currentBlock >= _grid->blocks()){
        _linearposition = _endposition;
        return false;
    }
    return true;
}

bool PixelIterator::moveYZ(qint64 delta){
    qint64 tempy;
    if ( _x < _box.min_corner().x){

        int xdelta = _box.min_corner().x - _x;
        _x += _box.xlength() * ceil((_box.min_corner().x - _x) / _box.xlength());
        if ( _endposition == _linearposition - delta) { // special case, we were at one beyond the end;
            tempy = _box.max_corner().y;
            --_z;
            --_currentBlock;
            _linearposition = _z * _box.size().linearSize() + _box.max_corner().y * _grid->size().xsize() + _box.max_corner().x + delta + 1; // +1 because we were at 1 beyound the end.
        } else
            tempy = _y - ceil(xdelta / _box.xlength()) + (_x - _box.min_corner().x) / _box.xlength();

        _xChanged = delta %  (qint64)_box.xlength() != 0;
    }
    else{
        tempy = _y + (_x - _box.min_corner().x) / _box.xlength(); // with a big delta, y might jump more number of lines == xdistance / box xsize
        _xChanged = (_x - delta) %  (qint64)_box.xlength() != 0;
        _x = _box.min_corner().x + (_x - _box.min_corner().x) % (qint64)_box.xlength(); //  the modulo xlength gives the jump in one line
    }

    _yChanged = tempy != _y;
    std::swap(_y,tempy);
    qint64 ylocal = _y % _grid->maxLines();
    _localOffset = _x + ylocal * _grid->size().xsize();

    move2NextBlock();
    if ( _y > _endy) {
        quint64 newz = _z + (_y - _box.min_corner().y) / _box.ylength();
        _zChanged = newz != _z;
        _z = newz;
        _y = _box.min_corner().y + (_y - _box.min_corner().y) % (qint64)_box.ylength();
        _currentBlock = newz * _grid->blocksPerBand() + _y / _grid->maxLines();
        _yChanged = _y != tempy;
        quint64 localblock = _y /  _grid->maxLines();
        _localOffset = _y * _grid->size().xsize() + _x - localblock * _grid->maxLines() * _grid->size().xsize();
        if ( _z > _endz) { // done with this iteration block
            _linearposition = _endposition;
            return false;
        }
    }else if ( _y < _box.min_corner().y){
        _y = _box.max_corner().y;
        --_z;
        _zChanged = true;
         quint64 localblock = _y /  _grid->maxLines();
        _localOffset = _y * _grid->size().xsize() + _x - localblock * _grid->maxLines() * _grid->size().xsize();
        if ( _z < 0) {
            return false;
        }

    }
    return true;
}

Pixel PixelIterator::position() const
{
    return Pixel(_x, _y, _z);
}

const BoundingBox &PixelIterator::box() const
{
    return _box;
}

void PixelIterator::box(const BoundingBox& box) {
	_box = box;
	init();
}

quint64 PixelIterator::linearPosition() const
{
   // return sz.xsize() * sz.ysize() * _z + sz.xsize() * _y + _x;
    return _linearposition;
}

void PixelIterator::setRaster(const IRasterCoverage &raster) {
    const BoundingBox box;

    _raster = raster;
    _box = box;
    _localOffset = 0;
    _currentBlock = 0;
    _flow = fXYZ;
    _isValid = false;

    init();
}

PixelIterator& PixelIterator::operator=(const PixelIterator& iter) {
    copy(iter);
    return *this;
}

PixelIterator& PixelIterator::operator=(const PixelIterator&& iter) {
    copy(iter);
    return *this;
}

QVariant PixelIterator::operator()(const QString &column)
{
    quint32 raw = operator *();
    return _raster->attributeTable()->cell(column, raw);
}

inline PixelIterator PixelIterator::operator++(int) {
    PixelIterator temp(*this);
    if(!move(1))
        return end();
    return temp;
}
inline PixelIterator PixelIterator::operator--(int) {
    PixelIterator temp(*this);
    move(-1);
    return temp;
}

bool PixelIterator::operator==(const PixelIterator& iter) const{
    return _linearposition == iter._linearposition;
}

bool PixelIterator::operator!=(const PixelIterator& iter) const{
    return ! operator ==(iter);
}

bool PixelIterator::operator<(const PixelIterator &iter) const
{
    return _linearposition < iter._linearposition;
}

bool PixelIterator::operator>(const PixelIterator &iter) const
{
    return _linearposition > iter._linearposition;
}

bool PixelIterator::operator<=(const PixelIterator &iter) const
{
    return _linearposition <= iter._linearposition;
}

bool PixelIterator::operator>=(const PixelIterator &iter) const
{
    return _linearposition >= iter._linearposition;
}

PixelIterator PixelIterator::end() const {
    // the end state directly, as moveXY() leaves it at the end of the box. Moving a copy by the box
    // size gave another linear position for a selection (polygon) iterator, so iteration never met
    // end() and ran on into a nonexistent band (normalizerelativedem crashed)
    PixelIterator iter(*this);
    iter._x = _box.min_corner().x; // as moveXY() leaves it when it runs past the last row
    iter._y = _endy + 1;
    iter._z = _endz;
    iter._linearposition = _endposition;
    return iter;
}

void PixelIterator::toEnd()
{
    _x = _endx;
    _z = _endz;
    _y = _endy;
    _linearposition = (_endx + 1) * (_endy + 1) * (_endz + 1)  -1;
    _localOffset = _grid->blockSize(_grid->blocks() -1 ) - 1;
}

void PixelIterator::setFlow(Flow flw) {
    _flow = flw;
}

bool PixelIterator::contains(const Pixel& pix) {
    // the box is inclusive (max_corner is the last reachable pixel), as for z below
    bool ok =  pix.x >= _box.min_corner().x &&
            pix.x <= _box.max_corner().x  &&
            pix.y >= _box.min_corner().y &&
            pix.y <= _box.max_corner().y;
    if (isNumericalUndef(pix.z)){
        if( _box.min_corner().z == 0 && _box.max_corner().z == 0)
            return ok;
        if ( isNumericalUndef(_box.min_corner().z) && isNumericalUndef(_box.max_corner().z))
             return ok;
        return false;
    }
    if ( _box.is3D())
        ok = ok && pix.z  >= _box.min_corner().z &&  pix.z <= _box.max_corner().z;
    else
        ok = ok && ( pix.z == 0 || isNumericalUndef(pix.z));
    return ok;
}

bool PixelIterator::xchanged() const {
    return _xChanged;
}

bool PixelIterator::ychanged() const {
    return _yChanged;
}

bool PixelIterator::zchanged() const {
    return _zChanged;
}

void PixelIterator::initPosition() {
    const Size<>& sz = _raster->size();
    quint64 linpos = _y * sz.xsize() + _x;
    quint64 endpos = _endy * sz.xsize() + _endx;
    _currentBlock = _y / _grid->maxLines();
    _localOffset = linpos - _currentBlock * _grid->maxLines() * sz.xsize();
    _currentBlock += _z * _grid->blocksPerBand();
    _linearposition = sz.xsize() * sz.ysize() * _z + linpos;
    _endposition = sz.xsize() * sz.ysize() * _endz + endpos + 1; // one past the last valid position
}

qint64 PixelIterator:: operator-(const PixelIterator& iter) {
    return linearPosition() - iter.linearPosition();
}

const IRasterCoverage& PixelIterator::raster() const
{
    return _raster;
}


void PixelIterator::cleanUp4PolyBoundaries(const std::vector<Pixel>& selectionPix, geos::geom::Geometry* selection)
{
    std::vector<std::set<qint32>> boundaries(_selectionPixels.size());
    for(const Pixel& pixel : selectionPix){
        if ( (pixel.y >= 0) && (pixel.y < _selectionPixels.size())){
            boundaries[pixel.y].insert(pixel.x);
        }
    }
    int y = 0;
    int ystart = iUNDEF;
    // getting rid of all unneeded pixels. adjacent pixels are not needed as you can't rasterize between them
    const geos::geom::PrecisionModel precisionModel(geos::geom::PrecisionModel::FLOATING);
    const geos::geom::GeometryFactory::Ptr geometryFactory = geos::geom::GeometryFactory::create(&precisionModel, -1);

    for(std::set<qint32> &borders : boundaries){
        borders.insert(_box.min_corner().x);
        borders.insert(_box.max_corner().x);
        std::vector<qint32> cleaned;
        std::vector<std::pair<qint32,qint32>> pairs;
        qint32 prev = iUNDEF;
        qint32 run = iUNDEF;
        for (qint32 xpos : borders) {
            if (run == iUNDEF)
                run = xpos;
            if (prev != iUNDEF) {
                if (xpos - prev != 1) {
                    if (run != prev) {
                        // if a run was detected save it
                        std::pair<qint32,qint32> p1(run, prev);
                        pairs.push_back(p1);
                    }
                    // regular case: save pair
                    std::pair<qint32,qint32> p(prev, xpos);
                    pairs.push_back(p);
                    run = xpos;
                } else if (xpos == _box.max_corner().x) {   // special case
                    // happens when we have a run up until and including the right edge
                    std::pair<qint32,qint32> p(run, xpos);
                    pairs.push_back(p);
                }
            }
            prev = xpos;
        }
        for (std::pair<qint32,qint32> p : pairs) {
            PIXVALUETYPE middle = (p.first + p.second - 1) / 2.0;
            Pixeld position (middle + 0.5, y + 0.5); // inspect relationship with the given geometry in the middle between two borders
            Coordinate crd = _raster->georeference()->pixel2Coord(position);
            const std::unique_ptr<geos::geom::Point> pnt = geometryFactory->createPoint(crd);
            if (selection->contains(pnt.get())) {
                if ((cleaned.size() > 0) && (cleaned[cleaned.size() - 1]) == p.first) {
                    cleaned[cleaned.size() - 1] = p.second;
                } else {
                    cleaned.push_back(p.first);
                    cleaned.push_back(p.second);
                }
            }
        }

        _selectionPixels[y].resize(cleaned.size());
        std::copy(cleaned.begin(), cleaned.end(), _selectionPixels[y].begin() ); //copy pixels to output vector
        if (ystart == iUNDEF && cleaned.size() != 0) {
            ystart = y;
        }
        ++y;
    }
    if ( ystart != iUNDEF){
        _y = ystart;
        _x =  _selectionPixels[_y][0];
    }
}
