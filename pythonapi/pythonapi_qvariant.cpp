#include <QString>
#include <QVariant>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include "pythonapi_qvariant.h"
#include "../../core/ilwisobjects/ilwisobject.h"
#include "ilwistypes.h"
#include "ilwiscoordinate.h"
#include "pythonapi_pyobject.h"
#include "../../core/util/juliantime.h"
namespace pythonapi{

    // ILWIS keeps times from python to the centisecond: rounding the julian day (not the seconds)
    // carries 59.996 s into the next minute, hour, day or year.
    static const long long CENTISECONDS_PER_DAY = 8640000;

    static Ilwis::Time centiseconds(const Ilwis::Time& time){
        if (!time.isValid())
            return time;
        return Ilwis::Time(std::round((double)time * CENTISECONDS_PER_DAY) / CENTISECONDS_PER_DAY, time.valueType());
    }

    // The calendar parts of a time, counted in whole centiseconds from midnight so that rounding
    // errors in the julian day never give 60 seconds.
    static void timeParts(const Ilwis::Time& time, int& year, int& month, int& day, int& hour, int& minute, int& second, int& usecond){
        long long cs = std::llround(((double)time + 0.5) * CENTISECONDS_PER_DAY); // from the midnight before julian day 0
        long long dayNo = cs >= 0 ? cs / CENTISECONDS_PER_DAY : -((-cs + CENTISECONDS_PER_DAY - 1) / CENTISECONDS_PER_DAY);
        long long ofDay = cs - dayNo * CENTISECONDS_PER_DAY;
        Ilwis::Time midnight((double)dayNo - 0.5, itDATE);
        year = midnight.get(Ilwis::Time::tpYEAR);
        month = midnight.get(Ilwis::Time::tpMONTH);
        day = midnight.get(Ilwis::Time::tpDAYOFMONTH);
        hour = ofDay / 360000;
        minute = (ofDay / 6000) % 60;
        second = (ofDay / 100) % 60;
        usecond = (ofDay % 100) * 10000;
    }

    static double pySeconds(int second, int usecond){
        return (double)second + usecond / 1e6;
    }

    QVariant* PyObject2QVariant(const PyObject* obj){
        if (obj){
            if(PyLongCheckExact(obj)){
                return new QVariant(IVARIANT(PyLongAsLong(obj)));
            }else if(PyFloatCheckExact(obj)){
                return new QVariant(IVARIANT(PyFloatAsDouble(obj)));
            }else if(PyUnicodeCheckExact(obj)){
                return new QVariant(QString::fromStdString(PyBytesAsString(obj)));
            }else if(PyDateCheckExact(obj)){
                Ilwis::Time time(
                            PyDateTimeGET_YEAR(obj),
                            PyDateTimeGET_MONTH(obj),
                            PyDateTimeGET_DAY(obj)
                            );
                return new QVariant(IVARIANT(time));
            }else if(PyTimeCheckExact(obj)){
                Ilwis::Time time = centiseconds(Ilwis::Time(
                            PyDateTimeTIME_GET_HOUR(obj),
                            PyDateTimeTIME_GET_MINUTE(obj),
                            pySeconds(PyDateTimeTIME_GET_SECOND(obj), PyDateTimeTIME_GET_MICROSECOND(obj))
                            ));
                return new QVariant(IVARIANT(time));
            }else if(PyDateTimeCheckExact(obj)){
                Ilwis::Time time = centiseconds(Ilwis::Time(
                            PyDateTimeGET_YEAR(obj),
                            PyDateTimeGET_MONTH(obj),
                            PyDateTimeGET_DAY(obj),
                            PyDateTimeDATE_GET_HOUR(obj),
                            PyDateTimeDATE_GET_MINUTE(obj),
                            pySeconds(PyDateTimeDATE_GET_SECOND(obj), PyDateTimeDATE_GET_MICROSECOND(obj))
                            ));
                return new QVariant(IVARIANT(time));
            } else if(PyDeltaCheckExact(obj)){
                Ilwis::Duration dur(QString::fromStdString(
                            std::to_string(PyDateTimeDELTA_GET_DAYS(obj)) + "D" +
                            std::to_string(PyDateTimeDELTA_GET_SECONDS(obj)) + "s")
                            );
                return new QVariant(IVARIANT(dur));
            }
            throw std::domain_error(QString("Cannot convert PyObject of type %1").arg(typeName(obj)).toStdString());
        }
        throw std::domain_error(QString("Cannot convert NULL pointer").toStdString());
    }//PyObject2QVariant

    PyObject* QVariant2PyObject(const QVariant& var){
        bool ok = false;
        if (!var.isValid()) // an empty cell, e.g. an attribute with no value (record() raised before)
            return PyNone();
        // Qt's type names: the wrapper's type() gives IlwisTypes, which do not tell bool from
        // uchar or qlonglong from qulonglong.
        const std::string t = var.typeName();
        if (t == "QString"){
            const std::string utf8 = var.toString().toStdString();
            return PyUnicodeFromString(utf8.c_str());
        }else if(t == "bool"){
            return PyBoolFromLong(var.toBool());
        }else if(t == "double"){
            double ret = var.toDouble(&ok);
            if (!ok)
                throw std::domain_error(QString("Cannot convert '%1' to float").arg(var.toString()).toStdString());
            return PyFloatFromDouble(ret);
        }else if((t == "qlonglong") || (t == "long") || (t == "ulong") || (t == "int") || (t == "uint")){
            qlonglong ret = var.toLongLong(&ok);
            if (!ok)
                throw std::domain_error(QString("Cannot convert '%1' to int(qlonglong)").arg(var.toString()).toStdString());
            return PyLongFromLongLong(ret);
        }else if(t == "qulonglong"){
            qulonglong ret = var.toULongLong(&ok);
            if (!ok)
                throw std::domain_error(QString("Cannot convert '%1' to int(qulonglong)").arg(var.toString()).toStdString());
            return PyLongFromUnsignedLongLong(ret);
        }else if(QString(var.typeName()).compare("Ilwis::Time") == 0){
            if (var.canConvert<Ilwis::Time>()){
                Ilwis::Time time = var.value<Ilwis::Time>();
                if (!time.isValid())
                    return PyNone(); // an undefined time
                int year, month, day, hour, minute, second, usecond;
                timeParts(time, year, month, day, hour, minute, second, usecond);
                switch(time.valueType()){
                    case itTIME:
                        return PyTimeFromTime(hour, minute, second, usecond);
                    case itDATE:
                        return PyDateFromDate(year, month, day);
                    case itDATETIME:
                        return PyDateTimeFromDateAndTime(year, month, day, hour, minute, second, usecond);
                    default: throw std::domain_error(QString("Cannot convert Ilwis::Time object to datetime").toStdString());
                }
            }else{
                throw std::domain_error(QString("Cannot convert Ilwis::Time object to datetime").toStdString());
            }
        }else if (t == "Ilwis::Coordinate" && var.canConvert<Ilwis::Coordinate>()) {
            const Ilwis::Coordinate c = var.value<Ilwis::Coordinate>();
            PyObject* crd = PyCoordinate(c.x, c.y, c.z, c.is3D());
            if (!crd)
                throw std::domain_error(QString("Cannot convert %1 to ilwis.Coordinate").arg(var.toString()).toStdString());
            return crd;
        }
        throw std::domain_error(QString("Cannot convert: %1 of type %2").arg(var.toString()).arg(QString::fromStdString(t)).toStdString());
    }


    PyObject* StdVectorOfQVariant2PyTuple(const std::vector<QVariant>& vec){
        PyObject* list = newPyTuple(vec.size());
        int i = 0;
        for(auto it = vec.begin(); it != vec.end(); it++){
            setTupleItem(list, i++, QVariant2PyObject(*it));
        }
        return list;
    }

}//namespace pythonapi
