# Turns the result of an operation into plain JSON data, so it can be stored as a "golden" file
# (test/golden/<operation>__<case>.json) and compared with later runs.
import json
import math

import numpy as np
import ilwis


def _number(v):
    v = float(v)
    if math.isnan(v) or v == ilwis.Const.rUNDEF or v == ilwis.Const.iUNDEF:
        return None   # undefined
    return v


def _value(v):
    if isinstance(v, bool) or v is None or isinstance(v, str):
        return v
    if isinstance(v, (int, float, np.number)):
        return _number(v)
    if isinstance(v, (tuple, list)):
        return [_value(x) for x in v]
    return snapshot(v)


def _record(table, r, columns):
    # Table.record() fails on a column it can't convert (e.g. coordinates); cell() returns those as text
    try:
        return _value(table.record(r))
    except ValueError:
        return [_value(table.cell(c, r)) for c in columns]


def _featureRecord(f):
    # as _record: Feature.record() fails on coordinate attributes, attribute(i) gives those as text
    try:
        return _value(f.record())
    except ValueError:
        return [_value(f.attribute(f.attributeDefinition(i).name())) for i in range(f.attributeColumnCount())]


def snapshot(obj):
    if isinstance(obj, ilwis.RasterCoverage):
        sz = obj.size()
        values = np.fromiter(ilwis.PixelIterator(obj), dtype=np.float64)
        return {'type': 'raster', 'size': [sz.xsize, sz.ysize, sz.zsize],
                'values': [_number(v) for v in values]}
    if isinstance(obj, ilwis.FeatureCoverage):
        features = [{'wkt': f.geometry().toWKT(), 'record': _featureRecord(f)} for f in obj]
        return {'type': 'features', 'count': obj.featureCount(), 'features': features}
    if isinstance(obj, ilwis.Table):
        columns = [obj.columnDefinition(i).name() for i in range(obj.columnCount())]
        return {'type': 'table', 'columns': columns,
                'records': [_record(obj, r, columns) for r in range(obj.recordCount())]}
    if isinstance(obj, ilwis.Collection):   # several results, e.g. DrainageNetworkOrdering
        return {'type': 'collection', 'items': [snapshot(obj[i]) for i in range(len(obj))]}
    if isinstance(obj, (ilwis.Pixel, ilwis.Coordinate)):
        xyz = [obj.x, obj.y] + ([obj.z] if obj.is3D() else [])
        return {'type': 'pixel' if isinstance(obj, ilwis.Pixel) else 'coordinate', 'value': _value(xyz)}
    if isinstance(obj, (bool, int, float, str, tuple, list, np.number)) or obj is None:
        return {'type': 'value', 'value': _value(obj)}
    # names of ILWIS objects are generated, so they are left out
    if isinstance(obj, ilwis.Domain):        # Domain, NumericDomain; the range text holds the items
        return {'type': type(obj).__name__, 'valueType': obj.valueType(), 'range': str(obj.getRange())}
    if isinstance(obj, ilwis.CoordinateSystem):
        try:
            proj4 = obj.toProj4()
        except (ilwis.IlwisException, ilwis.InvalidObjectException):  # e.g. bounds-only: has none
            proj4 = None
        return {'type': 'CoordinateSystem', 'proj4': proj4, 'envelope': _envelope(obj.envelope())}
    if isinstance(obj, ilwis.GeoReference):
        sz = obj.size()
        box = ilwis.Box(ilwis.Pixel(0, 0), ilwis.Pixel(sz.xsize - 1, sz.ysize - 1))
        return {'type': 'GeoReference', 'size': [sz.xsize, sz.ysize], 'pixelSize': _number(obj.pixelSize()),
                'centerOfPixel': obj.centerOfPixel(), 'envelope': _envelope(obj.box2Envelope(box)),
                'coordinateSystem': snapshot(obj.coordinateSystem())}
    # other ILWIS objects (representations, ...): only their kind
    return {'type': type(obj).__name__}


def _envelope(env):
    """[minx, miny, maxx, maxy] (or with z), None for an undefined envelope ('?')"""
    try:
        return [_number(v) for v in str(env).split()]
    except ValueError:
        return None


def firstDifference(expected, actual, path='', tolerance=1e-6):
    """None if equal (numbers within a relative tolerance), else where and how they differ."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        for k in sorted(set(expected) | set(actual)):
            if k not in expected or k not in actual:
                return '%s/%s: only in %s' % (path, k, 'expected' if k in expected else 'actual')
            d = firstDifference(expected[k], actual[k], path + '/' + str(k), tolerance)
            if d:
                return d
        return None
    if isinstance(expected, list) and isinstance(actual, list):
        if len(expected) != len(actual):
            return '%s: length %d, expected %d' % (path, len(actual), len(expected))
        for i, (e, a) in enumerate(zip(expected, actual)):
            d = firstDifference(e, a, '%s[%d]' % (path, i), tolerance)
            if d:
                return d
        return None
    if isinstance(expected, float) and isinstance(actual, (int, float)) and not isinstance(actual, bool):
        if math.isclose(expected, actual, rel_tol=tolerance, abs_tol=tolerance):
            return None
    elif expected == actual:
        return None
    return '%s: %r, expected %r' % (path, actual, expected)


def load(path):
    with open(path) as f:
        return json.load(f)


def save(path, data):
    with open(path, 'w') as f:
        json.dump(data, f, indent=1)
        f.write('\n')
