#ifndef PYTHONAPI_ERROR_H
#define PYTHONAPI_ERROR_H

#include <exception>
#include <string>
#include <typeinfo>

//predeclaration of PyObject from object.h
using PyObject = struct _object;

namespace pythonapi{

    //to indicate an error caused by the attempt to use an invalid (ilwis) object
    class InvalidObject : public std::exception{
        private:
            std::string _what;
        public:
            InvalidObject(const std::string& what );
            const char* what() const throw() override;
    };

    //to indicate an error during module initialization
    class ImportError : public std::exception{
        private:
            std::string _what;
        public:
            ImportError(const std::string& what );
            const char* what() const throw() override;
    };

    //to indicate an error during operating system interaction (like IO error)
    class OSError : public std::exception{
        private:
            std::string _what;
        public:
            OSError(const std::string& what );
            const char* what() const throw() override;
    };

    //to indicate that this ilwis functionality is not yet implemented
    class NotImplementedError : public std::exception{
        private:
            std::string _what;
        public:
            NotImplementedError(const std::string& what );
            const char* what() const throw() override;
    };

    //to indicate next() == it.end() the Python way during for(each) loops
    class StopIteration : public std::exception{
        public:
            StopIteration() = default;
            const char* what() const throw() override {return "StopIteration";}
    };

    //can retrieve Ilwis::ErrorObject::message() or std::exception::what()
    std::string get_err_message(std::exception& e);
    //true if e is an Ilwis::ErrorObject / Ilwis::FeatureCreationError or a subclass of it,
    //for translate_Exception_type
    bool isIlwisErrorObject(const std::exception& e);
    bool isIlwisFeatureCreationError(const std::exception& e);

}

#endif // PYTHONAPI_ERROR_H
