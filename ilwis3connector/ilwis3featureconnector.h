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

#ifndef FEATURECONNECTOR_H
#define FEATURECONNECTOR_H

#include <QString>
#include <fstream>
#include <map>
#include <memory>
#include <vector>
#include "connectorinterface.h"
#include "containerstatistics.h"
#include "geos/geom/Coordinate.h"
#include "ilwisdata.h"
#include "ilwisinterfaces.h"
#include "coverageconnector.h"
#include "catalog/resource.h"
#include "ilwisobject.h"
#include "ilwistypes.h"

namespace geos {
    namespace geom{
    class Polygon;
    }
}
namespace geos {
namespace geom {
class CoordinateSequence;
class Geometry;
class LinearRing;
class LineString;
class Point;
}
}
namespace Ilwis {
class Table;
typedef IlwisData<Table> ITable;

class FeatureCoverage;

namespace Ilwis3{

class BinaryIlwis3Table;

class FeatureConnector : public CoverageConnector
{
public:
    FeatureConnector(const Ilwis::Resource &resource, bool load,const IOOptions& options=IOOptions());
    bool loadMetaData(Ilwis::IlwisObject *data, const IOOptions &options) override;
    bool loadData(Ilwis::IlwisObject *obj, const IOOptions& options = IOOptions()) override;
    bool storeMetaData(IlwisObject *obj, const IOOptions &options) override ;
    bool storeBinaryData(IlwisObject *obj) override;

    static ConnectorInterface *create(const Resource &resource, bool load,const IOOptions& options=IOOptions());
    Ilwis::IlwisObject *create() const override;
    void calcStatistics(const IlwisObject *obj,NumericStatistics::PropertySets set) const override;


    QString format() const override;
private:
    bool loadBinaryPoints(FeatureCoverage *fcoverage);
    bool loadBinarySegments(FeatureCoverage *fcoverage);
    bool loadBinaryPolygons(FeatureCoverage *fcoverage);
    bool loadBinaryPolygons30(FeatureCoverage *fcoverage, ITable &tbl);
    bool loadBinaryPolygons37(FeatureCoverage *fcoverage, ITable& tbl);
    //bool readRing(QDataStream &stream,boost::geometry::model::ring<Coordinate2d>& ring);
    std::unique_ptr<geos::geom::CoordinateSequence> readRing(QDataStream &stream, double &outerArea);
    bool getRings(Ilwis::FeatureCoverage *fcoverage, qint32 startIndex, const BinaryIlwis3Table &topTable, const BinaryIlwis3Table& polTable, std::vector<std::unique_ptr<geos::geom::LinearRing>> &rings);
    bool isForwardStartDirection(const BinaryIlwis3Table &topTable, qint32 colForward, qint32 colBackward, qint32 colCoords, long index);

    void writeCoords(std::ofstream &output_file, const std::vector<geos::geom::Coordinate>* coords, bool singleton=false);
    bool storeMetaPolygon(FeatureCoverage *fcov, const QString &dataFile);
    bool storeMetaLine(FeatureCoverage *fcov, const QString &dataFile);
    bool storeMetaPoint(FeatureCoverage *fcov, const QString &filepath);
    bool storeBinaryDataPolygon(Ilwis::FeatureCoverage *fcov, const QString &baseName);
    bool storeBinaryDataPoints(FeatureCoverage *fcov, const QString &baseName);
    bool storeBinaryDataLine(FeatureCoverage *fcov, const QString &baseName);
    bool storeMetaData(Ilwis::FeatureCoverage *fcov, IlwisTypes type);
    bool storeBinaryData(Ilwis::FeatureCoverage *fcov, bool isMulti, IlwisTypes type);

    void storeColumn(const QString &colName, const QString &domName, const QString &domInfo, const QString &storeType);

    // Only x and y are written; CoordinateXY so that Point::getCoordinate() (GEOS 3.15) can be passed.
    void writeCoord(std::ofstream& output_file, const geos::geom::CoordinateXY& crd) {
        double x = crd.x;
        double y = crd.y;
        output_file.write((char *)&x, 8);
        output_file.write((char *)&y, 8);
    }
    void writeLine(const geos::geom::LineString *line, std::ofstream &output_file, long raw);
    void writePolygon(const geos::geom::Polygon *polygon, std::ofstream &output_file, double raw);
    void writePoint(const geos::geom::Point *point, std::ofstream &output_file, long raw);
    void addFeatures(map<quint32, vector<std::unique_ptr<geos::geom::Geometry>> > &geometries, FeatureCoverage *fcoverage, const std::vector<double>& featureValues, IlwisTypes tp);
    bool storeBinaryDataTable(IlwisObject *obj, IlwisTypes tp, const QString &baseName);
    void storeSegment(const UPGeometry &geom, const FeatureCoverage *fcov, std::ofstream &output_file, double &raw);
    void storePolygon(const UPGeometry &geom, const FeatureCoverage *fcov, std::ofstream &output_file, double &raw);
    void storePoint(const UPGeometry &geom, const FeatureCoverage *fcov, std::ofstream &output_file, double &raw);
    void countPlainGeometries(FeatureCoverage *fcov, quint32 &points, quint32 &segments, quint32 &polygons);
};
}
}

#endif // FEATURECONNECTOR_H
