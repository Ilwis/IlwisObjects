#ifndef PYTHONAPI_COVERAGE_H
#define PYTHONAPI_COVERAGE_H

#include "pythonapi_ilwisobject.h"
#include "pythonapi_coordinatesystem.h"


using PyObject = struct _object;

namespace Ilwis {
    class Coverage;
    using ICoverage = IlwisData<Coverage>;
}

namespace pythonapi{
    class Domain;
    class ColumnDefinition;
    class Coverage : public IlwisObject{
        public:
            enum AttributeType{atCOVERAGE, atINDEX};
        protected:
            Coverage();
            Coverage(const Ilwis::ICoverage& coverage);
        public:
            ~Coverage() override = default;
            CoordinateSystem coordinateSystem();
            pythonapi::Envelope envelope();
            void setEnvelope(const pythonapi::Envelope& env);
    };

}

#endif // PYTHONAPI_COVERAGE_H
