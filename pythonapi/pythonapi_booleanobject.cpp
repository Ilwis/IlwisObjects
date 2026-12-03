#include <string>
#include "pythonapi_booleanobject.h"
#include "ilwistypes.h"
#include "pythonapi_util.h"
#include "pythonapi_pyobject.h"

using namespace pythonapi;

BooleanObject::BooleanObject() = default;

void BooleanObject::open(const std::string& url, const std::string& format, const std::string& fnamespace, const IOOptions& options){
}

void BooleanObject::store(const std::string& url, const std::string& format, const std::string& fnamespace, const IOOptions& options){
}

bool BooleanObject::__bool__() const{
    return true;
}

std::string BooleanObject::__str__(){
    return  std::string("true");
}

std::string BooleanObject::name(){
    return  std::string("BooleanObject");
}

void BooleanObject::name(std::string name){
}

bool BooleanObject::isInternal() const{
    return true;
}

std::string BooleanObject::type(){
    return Ilwis::TypeHelper::type2name(itBOOL).toStdString();
}

quint64 BooleanObject::ilwisID() const{
    return i64UNDEF;
}

IlwisTypes BooleanObject::ilwisType(){
    return itBOOL;
}
