#include <QString>
#include <string>
#include "../../core/kernel.h"
#include "ilwistypes.h"
#include "ilwis.h"
#include "pythonapi_extension.h"


namespace pythonapi {

    // Under Qt this created a QCoreApplication when there was none (the module loaded by a plain
    // Python) and only then initialized ILWIS; inside an ILWIS host the kernel already existed.
    // The QtWrapper has no application object; initIlwis does nothing when the context already
    // exists, so it is simply called.
    std::string _initIlwisObjects(const char * ilwisDir){
        return Ilwis::initIlwis(Ilwis::rmCOMMANDLINE|Ilwis::rmNOUI, ilwisDir);
    }

    void _exitIlwisObjects() {
    }

    // Under Qt these (dis)connected IssueLogger::updateIssues to a QObject that passed each issue
    // to pythonapi::log(), which does nothing (its body is commented out). The QtWrapper has no
    // signals, so they are kept as no-ops for the Python API.
    void disconnectIssueLogger(){
    }

    void connectIssueLogger(){
    }

    std::string _ilwistype2string(const quint64 &type)
    {
        QString tps =  Ilwis::TypeHelper::type2name(type);
        if ( tps == sUNDEF){
            tps = Ilwis::TypeHelper::type2names(type);
        }
        return tps.toStdString();
    }



}
