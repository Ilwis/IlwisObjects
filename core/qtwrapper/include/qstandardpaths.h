#pragma once
// IWYU pragma: private, include <QStandardPaths>

#include "qglobal.h"
#include "qstring.h"

// The part of Qt 5.12's QStandardPaths used by IlwisObjects: writableLocation() for the
// application's data, config and cache folders, with Qt's rules per platform:
//
//   location               Windows                              Unix (XDG)
//   CacheLocation          %LOCALAPPDATA%/<app>/cache           $XDG_CACHE_HOME or ~/.cache, + /<app>
//   DataLocation,          %LOCALAPPDATA%/<app>                 $XDG_DATA_HOME or ~/.local/share, + /<app>
//    AppLocalDataLocation
//   AppDataLocation        %APPDATA%/<app> (roaming)            as DataLocation
//   ConfigLocation         %LOCALAPPDATA%/<app>                 $XDG_CONFIG_HOME or ~/.config (no app)
//   AppConfigLocation      %LOCALAPPDATA%/<app>                 $XDG_CONFIG_HOME or ~/.config, + /<app>
//   GenericDataLocation    %LOCALAPPDATA%                       $XDG_DATA_HOME or ~/.local/share
//   GenericConfigLocation  %LOCALAPPDATA%                       $XDG_CONFIG_HOME or ~/.config
//   GenericCacheLocation   %LOCALAPPDATA%/cache                 $XDG_CACHE_HOME or ~/.cache
//
// <app> is the application name as Qt takes it when a QCoreApplication exists and no name is
// set (IlwisObjects sets none): on Windows the executable's base name ("ilwisclient" for
// ilwisclient.exe), elsewhere the name the program was started with; there is no organization
// name. Paths use '/' separators; the folders are not created. Other locations (Desktop,
// Documents, ...) give an empty string. Differences from Qt: no test mode, and no
// "LocalAppDataLow" folders for low-integrity processes on Windows.
class KERNELSHARED_EXPORT QStandardPaths
{
public:
    // Qt's values.
    enum StandardLocation {
        DesktopLocation,
        DocumentsLocation,
        FontsLocation,
        ApplicationsLocation,
        MusicLocation,
        MoviesLocation,
        PicturesLocation,
        TempLocation,
        HomeLocation,
        DataLocation,
        CacheLocation,
        GenericDataLocation,
        RuntimeLocation,
        ConfigLocation,
        DownloadLocation,
        GenericCacheLocation,
        GenericConfigLocation,
        AppDataLocation,
        AppConfigLocation,
        AppLocalDataLocation = DataLocation
    };

    static QString writableLocation(StandardLocation type);

    QStandardPaths() = delete;
};
