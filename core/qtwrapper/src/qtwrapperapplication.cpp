#include "qtwrapperapplication.h"
#include "qfilesystem_p.h"
#include "qlocal8bit_p.h"

#include <string>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <climits>
#include <cstdlib>
#include <unistd.h>
#endif

namespace qtwrapper {

namespace {

// QCoreApplication::applicationFilePath, in Qt's internal form ('/' separators).
std::u16string applicationFilePath()
{
#ifdef _WIN32
    // qAppFileName: GetModuleFileName, with a buffer grown until the name fits
    std::wstring space;
    DWORD v = 0;
    std::size_t size = 1;
    do {
        size += MAX_PATH;
        space.resize(size);
        v = GetModuleFileNameW(nullptr, &space[0], static_cast<DWORD>(space.size()));
    } while (v >= space.size());
    space.resize(v);
    std::u16string name(space.begin(), space.end());
    return fs::fromNativeSeparators(std::move(name)); // QFileInfo(...).filePath()
#else
    // QFileInfo("/proc/<pid>/exe").canonicalFilePath()
    char resolved[PATH_MAX];
    if (!::realpath("/proc/self/exe", resolved))
        return std::u16string();
    // QFile::decodeName: the local 8-bit encoding (UTF-8)
    return local8BitToUtf16(resolved, std::char_traits<char>::length(resolved));
#endif
}

} // namespace

QString applicationDirPath()
{
    // QFileInfo(applicationFilePath()).path(), cached
    static const QString dirPath = [] {
        QString result;
        const std::u16string file = applicationFilePath();
        if (!file.empty()) {
            for (char16_t c : fs::path(file))
                result += c;
        }
        return result;
    }();
    return dirPath;
}

qint64 applicationPid()
{
#ifdef _WIN32
    return static_cast<qint64>(GetCurrentProcessId());
#else
    return static_cast<qint64>(::getpid());
#endif
}

} // namespace qtwrapper
