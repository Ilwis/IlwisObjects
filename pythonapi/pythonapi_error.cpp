#include <exception>
#include <string>
#include <typeinfo>
#include "pythonapi_error.h"
#include "../../core/errorobject.h"

namespace pythonapi {

    InvalidObject::InvalidObject(const std::string& what ){
        this->_what = what;
    }

    const char *InvalidObject::what() const throw(){
        return this->_what.c_str();
    }

    ImportError::ImportError(const std::string &what){
        this->_what = what;
    }

    const char *ImportError::what() const throw(){
        return this->_what.c_str();
    }

    OSError::OSError(const std::string &what){
        this->_what = what;
    }

    const char *OSError::what() const throw(){
        return this->_what.c_str();
    }

    NotImplementedError::NotImplementedError(const std::string &what){
        this->_what = what;
    }

    const char *NotImplementedError::what() const throw(){
        return this->_what.c_str();
    }

    std::string get_err_message(std::exception &e){
        Ilwis::ErrorObject* err = dynamic_cast<Ilwis::ErrorObject*>(&e);
        if (err)
            return QString("ILWIS %1: %2").arg(err->what(), err->message()).toStdString();
        else
            return e.what();
    }

    // dynamic_cast, not a typeid comparison: ILWIS throws subclasses of ErrorObject
    // (CheckExpressionError, InternalError, ...), which must map to the same Python exception.
    bool isIlwisErrorObject(const std::exception& e){
        return dynamic_cast<const Ilwis::ErrorObject*>(&e) != nullptr;
    }

    bool isIlwisFeatureCreationError(const std::exception& e){
        return dynamic_cast<const Ilwis::FeatureCreationError*>(&e) != nullptr;
    }

}//namespace pythonapi

