#include "qfilesystem_p.h"
#include "qlocal8bit_p.h"
#include "qstring_p.h"
#include "qunicode_p.h"

#include <algorithm>
#include <cstring>
#include <vector>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <io.h>
#else
#include <cerrno>
#include <climits>
#include <dirent.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace qtwrapper {
namespace fs {

namespace {

constexpr std::size_t npos = std::u16string::npos;

bool startsWith(const std::u16string &s, const char16_t *prefix)
{
    return s.compare(0, std::char_traits<char16_t>::length(prefix), prefix) == 0;
}

#ifdef _WIN32
bool isAsciiLetter(char16_t c)
{
    return (c >= u'a' && c <= u'z') || (c >= u'A' && c <= u'Z');
}

std::u16string fromWide(const std::wstring &s)
{
    return std::u16string(s.begin(), s.end());
}

std::wstring toWide(const std::u16string &s)
{
    return std::wstring(s.begin(), s.end());
}

// qfilesystemengine_win.cpp getFindData: FindFirstFile on the path itself (not for drives).
bool getFindData(std::wstring path, WIN32_FIND_DATAW &findData)
{
    while (!path.empty() && path.back() == L'\\')
        path.pop_back();
    if (path.empty() || path.back() == L':')
        return false;
    const HANDLE find = FindFirstFileW(path.c_str(), &findData);
    if (find == INVALID_HANDLE_VALUE)
        return false;
    FindClose(find);
    return true;
}
#endif

// qdir.cpp rootLength
int rootLength(const std::u16string &name, bool allowUncPaths)
{
    const int len = static_cast<int>(name.size());
    if (allowUncPaths && startsWith(name, u"//")) {
        // the server name of "//server/path" is part of the prefix
        const std::size_t nextSlash = name.find(u'/', 2);
        return nextSlash != npos ? static_cast<int>(nextSlash) + 1 : len;
    }
#ifdef _WIN32
    if (len >= 2 && name[1] == u':')
        return len > 2 && name[2] == u'/' ? 3 : 2; // a drive letter
#endif
    return name[0] == u'/' ? 1 : 0;
}

// qdir.cpp qt_normalizePathSegments (not for remote URL paths): resolves "." and "..", and
// removes duplicate slashes, keeping a trailing one.
std::u16string normalizePathSegments(const std::u16string &name, bool allowUncPaths)
{
    const int len = static_cast<int>(name.size());
    if (len == 0)
        return name;

    int i = len - 1;
    std::vector<char16_t> outVector(static_cast<std::size_t>(len));
    int used = len;
    char16_t *out = outVector.data();
    const char16_t *p = name.data();
    const char16_t *const prefix = p;
    int up = 0;

    const int prefixLength = rootLength(name, allowUncPaths);
    p += prefixLength;
    i -= prefixLength;

    // replicate a trailing slash
    if (i > 0 && p[i] == u'/') {
        out[--used] = u'/';
        --i;
    }

    while (i >= 0) {
        if (p[i] == u'/') {
            --i;
            continue;
        }
        // remove the current directory
        if (p[i] == u'.' && (i == 0 || p[i - 1] == u'/')) {
            --i;
            continue;
        }
        // detect the parent directory
        if (i >= 1 && p[i] == u'.' && p[i - 1] == u'.' && (i < 2 || p[i - 2] == u'/')) {
            ++up;
            i -= i >= 2 ? 3 : 2;
            continue;
        }
        // prepend a slash before copying when not empty
        if (!up && used != len && out[used] != u'/')
            out[--used] = u'/';
        // skip or copy the segment
        while (i >= 0) {
            if (p[i] == u'/') {
                --i;
                break;
            }
            if (!up)
                out[--used] = p[i];
            --i;
        }
        if (up)
            --up;
    }

    // add the remaining ".."
    while (up) {
        if (used != len && out[used] != u'/')
            out[--used] = u'/';
        out[--used] = u'.';
        out[--used] = u'.';
        --up;
    }

    const bool isEmpty = used == len;
    if (prefixLength) {
        if (!isEmpty && out[used] == u'/')
            ++used; // only slashes followed the prefix
        for (int k = prefixLength - 1; k >= 0; --k)
            out[--used] = prefix[k];
    } else if (isEmpty || out[used] == u'/') {
        out[--used] = u'.'; // e.g. "foo/.." or "./"
    }

    if (used == 0)
        return name;
    return std::u16string(out + used, out + len);
}

} // namespace

std::u16string fromNativeSeparators(std::u16string path)
{
#ifdef _WIN32
    std::replace(path.begin(), path.end(), u'\\', u'/');
#endif
    return path;
}

NativePath nativeFilePath(const std::u16string &path)
{
#ifdef _WIN32
    // QFSFileEnginePrivate::longFileName
    std::wstring native = toWide(path);
    std::replace(native.begin(), native.end(), L'/', L'\\');
    if (native.compare(0, 4, L"\\\\.\\") == 0 || native.compare(0, 4, L"\\\\?\\") == 0)
        return native;
    const DWORD needed = GetFullPathNameW(native.c_str(), 0, nullptr, nullptr);
    if (needed == 0)
        return native;
    std::wstring absolute(needed, L'\0');
    absolute.resize(GetFullPathNameW(native.c_str(), needed, &absolute[0], nullptr));
    if (absolute.compare(0, 2, L"\\\\") == 0)
        return L"\\\\?\\UNC\\" + absolute.substr(2);
    return L"\\\\?\\" + absolute;
#else
    return utf16ToUtf8(path); // QFile::encodeName: the local 8-bit encoding, UTF-8
#endif
}

bool isRelative(const std::u16string &path)
{
#ifdef _WIN32
    return path.empty() || (path[0] != u'/' && !(path.size() >= 2 && path[1] == u':'));
#else
    return !isAbsolute(path);
#endif
}

bool isAbsolute(const std::u16string &path)
{
#ifdef _WIN32
    return (path.size() >= 3 && isAsciiLetter(path[0]) && path[1] == u':' && path[2] == u'/')
        || (path.size() >= 2 && path[0] == u'/' && path[1] == u'/');
#else
    return !path.empty() && path[0] == u'/';
#endif
}

// QFileSystemEntry::isRootPath: "/"; on Windows also a drive root ("c:/") and a bare UNC server
// ("//server", "//server/"; not "//server/share", as in Qt).
bool isRoot(const std::u16string &path)
{
    if (path == u"/")
        return true;
#ifdef _WIN32
    if (path.size() == 3 && isAsciiLetter(path[0]) && path[1] == u':' && path[2] == u'/')
        return true;
    if (path.size() >= 2 && path[0] == u'/' && path[1] == u'/') {
        const std::size_t idx = path.find(u'/', 2);
        if (idx == std::u16string::npos || idx + 1 == path.size())
            return true;
        // Qt: the rest after that separator, trimmed, is empty.
        for (std::size_t i = idx + 1; i < path.size(); ++i) {
            if (!isSpaceChar(path[i]))
                return false;
        }
        return true;
    }
#endif
    return false;
}

// QFileSystemEntry::isClean: no "." or ".." segments, no "//", not ending in "." or "..".
bool isClean(const std::u16string &path)
{
    int dots = 0;
    bool dotok = true;
    bool slashok = true;
    for (char16_t c : path) {
        if (c == u'/') {
            if (dots == 1 || dots == 2)
                return false;
            if (!slashok)
                return false;
            dots = 0;
            dotok = true;
            slashok = false;
        } else if (dotok) {
            slashok = true;
            if (c == u'.') {
                ++dots;
                if (dots > 2)
                    dotok = false;
            } else {
                dots = 0;
                dotok = false;
            }
        }
    }
    return dots != 1 && dots != 2;
}

std::u16string fileName(const std::u16string &path)
{
    const std::size_t lastSeparator = path.rfind(u'/');
#ifdef _WIN32
    if (lastSeparator == npos && path.size() >= 2 && path[1] == u':')
        return path.substr(2); // "C:file"
#endif
    return lastSeparator == npos ? path : path.substr(lastSeparator + 1);
}

std::u16string path(const std::u16string &path)
{
    const std::size_t lastSeparator = path.rfind(u'/');
    if (lastSeparator == npos) {
#ifdef _WIN32
        if (path.size() >= 2 && path[1] == u':')
            return path.substr(0, 2);
#endif
        return u".";
    }
    if (lastSeparator == 0)
        return u"/";
#ifdef _WIN32
    if (lastSeparator == 2 && path[1] == u':')
        return path.substr(0, 3); // "C:/"
#endif
    return path.substr(0, lastSeparator);
}

// The file name up to its first '.' (so ".bashrc" has an empty base name).
std::u16string baseName(const std::u16string &path)
{
    const std::u16string name = fileName(path);
    return name.substr(0, name.find(u'.'));
}

std::u16string currentPath()
{
#ifdef _WIN32
    const DWORD size = GetCurrentDirectoryW(0, nullptr);
    std::wstring buffer(size, L'\0');
    buffer.resize(GetCurrentDirectoryW(size, &buffer[0]));
    std::u16string result = fromNativeSeparators(fromWide(buffer));
    if (startsWith(result, u"//?/UNC/"))
        result.erase(2, 6);
    else if (startsWith(result, u"//?/"))
        result.erase(0, 4);
    if (result.size() >= 2 && result[1] == u':')
        result[0] = static_cast<char16_t>(qtwrapper::toUpper(result[0])); // uppercase drive letter
    return result;
#else
    std::vector<char> buffer(PATH_MAX + 1);
    if (!::getcwd(buffer.data(), buffer.size()))
        return std::u16string();
    return utf8ToUtf16(reinterpret_cast<const unsigned char *>(buffer.data()), std::strlen(buffer.data()));
#endif
}

// qdir.cpp qt_cleanPath
std::u16string cleanPath(const std::u16string &path)
{
    if (path.empty())
        return path;
    std::u16string name = path;
#ifdef _WIN32
    if (startsWith(name, u"\\\\?\\"))
        name.erase(0, 4);
    std::replace(name.begin(), name.end(), u'\\', u'/');
    const bool allowUncPaths = true;
#else
    const bool allowUncPaths = false;
#endif
    std::u16string ret = normalizePathSegments(name, allowUncPaths);

    // strip the last slash, except for root directories
    if (ret.size() > 1 && ret.back() == u'/') {
#ifdef _WIN32
        if (!(ret.size() == 3 && ret[1] == u':'))
#endif
            ret.pop_back();
    }
    return ret;
}

std::u16string absoluteName(const std::u16string &entry)
{
#ifdef _WIN32
    std::u16string ret;
    if (!isRelative(entry)) {
        if (isAbsolute(entry) && isClean(entry)) {
            ret = entry;
        } else {
            // QFileSystemEngine::nativeAbsoluteFilePath (GetFullPathName also resolves "." and "..")
            const std::wstring native = toWide(entry);
            const DWORD needed = GetFullPathNameW(native.c_str(), 0, nullptr, nullptr);
            if (needed != 0) {
                std::wstring absolute(needed, L'\0');
                absolute.resize(GetFullPathNameW(native.c_str(), needed, &absolute[0], nullptr));
                ret = fromNativeSeparators(fromWide(absolute));
            }
            // GetFullPathName strips trailing spaces; keep one so that the name stays invalid
            if (!entry.empty() && entry.back() == u' ')
                ret.push_back(u' ');
        }
    } else {
        ret = cleanPath(currentPath() + u'/' + entry);
    }
    if (!ret.empty() && ret[0] != u'/')
        ret[0] = static_cast<char16_t>(qtwrapper::toUpper(ret[0])); // uppercase drive letter
    return ret;
#else
    if (isAbsolute(entry) && isClean(entry))
        return entry;
    std::u16string result;
    if (entry.empty() || entry[0] != u'/')
        result = currentPath();
    if (!entry.empty() && entry != u".") {
        if (!result.empty() && result.back() != u'/')
            result.push_back(u'/');
        result += entry;
    }
    if (result == u"/")
        return result;
    const bool isDir = !result.empty() && result.back() == u'/';
    std::u16string cleaned = cleanPath(result);
    if (isDir)
        cleaned.push_back(u'/');
    return cleaned;
#endif
}

MetaData metaData(const std::u16string &path)
{
    MetaData data;
    if (path.empty())
        return data;
    const NativePath native = nativeFilePath(path);
#ifdef _WIN32
    const bool isDriveRoot = path.size() == 3 && isAsciiLetter(path[0]) && path[1] == u':' && path[2] == u'/';
    const UINT oldMode = SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOOPENFILEERRORBOX);
    WIN32_FILE_ATTRIBUTE_DATA info{};
    info.dwFileAttributes = INVALID_FILE_ATTRIBUTES;
    if (!GetFileAttributesExW(native.c_str(), GetFileExInfoStandard, &info)) {
        info.dwFileAttributes = INVALID_FILE_ATTRIBUTES;
        const DWORD error = GetLastError();
        if (error == ERROR_ACCESS_DENIED || error == ERROR_SHARING_VIOLATION) {
            // tryFindFallback: FindFirstFile still works for e.g. locked system files
            WIN32_FIND_DATAW findData;
            if (getFindData(native, findData)) {
                info.dwFileAttributes = findData.dwFileAttributes;
                info.ftLastWriteTime = findData.ftLastWriteTime;
                info.ftCreationTime = findData.ftCreationTime;
                info.nFileSizeHigh = findData.nFileSizeHigh;
                info.nFileSizeLow = findData.nFileSizeLow;
            }
        } else if (isDriveRoot) {
            // tryDriveUNCFallback: a drive that exists
            const DWORD drives = GetLogicalDrives();
            const int bit = static_cast<int>(qtwrapper::toUpper(path[0]) - u'A');
            if (bit >= 0 && bit < 26 && (drives & (1u << bit)))
                info.dwFileAttributes = FILE_ATTRIBUTE_DIRECTORY | FILE_ATTRIBUTE_SYSTEM;
        }
    }
    SetErrorMode(oldMode);
    const DWORD attributes = info.dwFileAttributes;
    if (attributes == INVALID_FILE_ATTRIBUTES)
        return data;

    data.exists = true;
    data.isDir = (attributes & FILE_ATTRIBUTE_DIRECTORY) != 0;
    data.isFile = !data.isDir;
    data.isHidden = !isDriveRoot && (attributes & FILE_ATTRIBUTE_HIDDEN);
    data.size = data.isDir ? 0 : (static_cast<long long>(info.nFileSizeHigh) << 32 | info.nFileSizeLow);
    const long long ticks = static_cast<long long>(info.ftLastWriteTime.dwHighDateTime) << 32
                            | info.ftLastWriteTime.dwLowDateTime;
    data.modificationTime = ticks ? (ticks - 116444736000000000LL) / 10000 : 0; // 100 ns since 1601
    const long long created = static_cast<long long>(info.ftCreationTime.dwHighDateTime) << 32
                              | info.ftCreationTime.dwLowDateTime;
    data.creationTime = created ? (created - 116444736000000000LL) / 10000 : 0;
    // Symbolic links: NTFS symlinks (not junctions), and ".lnk" shortcut files as in Qt.
    if (attributes & FILE_ATTRIBUTE_REPARSE_POINT) {
        WIN32_FIND_DATAW findData;
        data.isSymLink = getFindData(native, findData) && findData.dwReserved0 == IO_REPARSE_TAG_SYMLINK;
    }
    if (!data.isDir && path.size() >= 4 && path.compare(path.size() - 4, 4, u".lnk") == 0)
        data.isSymLink = true;
    // Without NTFS permission lookup (Qt's default): access checks, executables by extension.
    data.isReadable = ::_waccess(native.c_str(), 4) == 0;
    data.isWritable = ::_waccess(native.c_str(), 2) == 0;
    std::u16string ext = path.size() >= 4 ? path.substr(path.size() - 4) : path;
    for (char16_t &c : ext)
        c = static_cast<char16_t>(qtwrapper::toLower(c));
    data.isExecutable = data.isDir || ext == u".exe" || ext == u".com" || ext == u".bat" || ext == u".pif"
                        || ext == u".cmd";
#else
    struct stat st;
    if (::lstat(native.c_str(), &st) != 0)
        return data;
    if (S_ISLNK(st.st_mode)) {
        data.isSymLink = true;
        if (::stat(native.c_str(), &st) != 0)
            return data; // a broken symbolic link
    }
    data.exists = true;
    data.isFile = S_ISREG(st.st_mode);
    data.isDir = S_ISDIR(st.st_mode);
    data.size = static_cast<long long>(st.st_size);
#ifdef __APPLE__
    data.modificationTime = static_cast<long long>(st.st_mtimespec.tv_sec) * 1000 + st.st_mtimespec.tv_nsec / 1000000;
    data.creationTime = static_cast<long long>(st.st_ctimespec.tv_sec) * 1000 + st.st_ctimespec.tv_nsec / 1000000;
#else
    data.modificationTime = static_cast<long long>(st.st_mtim.tv_sec) * 1000 + st.st_mtim.tv_nsec / 1000000;
    data.creationTime = static_cast<long long>(st.st_ctim.tv_sec) * 1000 + st.st_ctim.tv_nsec / 1000000;
#endif
    const std::u16string name = fileName(path);
    data.isHidden = !name.empty() && name[0] == u'.';
    data.isReadable = ::access(native.c_str(), R_OK) == 0;
    data.isWritable = ::access(native.c_str(), W_OK) == 0;
    data.isExecutable = ::access(native.c_str(), X_OK) == 0;
#endif
    return data;
}

std::vector<std::u16string> directoryEntries(const std::u16string &dirPath)
{
    std::vector<std::u16string> names;
#ifdef _WIN32
    // QFileSystemIterator: FindFirstFileEx on "<dir>\*"
    std::wstring pattern = nativeFilePath(dirPath);
    if (pattern.empty() || pattern.back() != L'\\')
        pattern.push_back(L'\\');
    pattern.push_back(L'*');
    WIN32_FIND_DATAW findData;
    const HANDLE find = FindFirstFileExW(pattern.c_str(), FindExInfoBasic, &findData, FindExSearchNameMatch,
                                         nullptr, FIND_FIRST_EX_LARGE_FETCH);
    if (find == INVALID_HANDLE_VALUE)
        return names;
    do {
        names.push_back(fromWide(findData.cFileName));
    } while (FindNextFileW(find, &findData));
    FindClose(find);
#else
    DIR *dir = ::opendir(nativeFilePath(dirPath).c_str());
    if (!dir)
        return names;
    while (const dirent *entry = ::readdir(dir))
        names.push_back(utf8ToUtf16(reinterpret_cast<const unsigned char *>(entry->d_name), std::strlen(entry->d_name)));
    ::closedir(dir);
#endif
    return names;
}

namespace {

#ifdef _WIN32
// qfilesystemengine_win.cpp mkDir
bool mkDir(const std::u16string &path, DWORD *lastError = nullptr)
{
    const bool result = CreateDirectoryW(nativeFilePath(path).c_str(), nullptr) != 0;
    if (lastError)
        *lastError = result ? 0 : GetLastError();
    return result;
}

// qfilesystemengine_win.cpp createDirectoryWithParents, on '/'-separated names.
bool createDirectoryWithParents(const std::u16string &name, bool shouldMkdirFirst = true)
{
    // do not try to mkdir a UNC root ("//server/share") or a drive name ("C:")
    if (name.compare(0, 2, u"//") == 0 && std::count(name.begin(), name.end(), u'/') <= 3)
        return false;
    if (name.size() == 2 && name[1] == u':')
        return false;

    if (shouldMkdirFirst && mkDir(name))
        return true;

    const std::size_t slash = name.rfind(u'/');
    if (slash == std::u16string::npos || slash < 1)
        return false;
    if (!createDirectoryWithParents(name.substr(0, slash)))
        return false;

    // try again
    if (mkDir(name))
        return true;
    const MetaData data = metaData(name);
    return data.exists && data.isDir;
}
#else
bool isDirNative(const std::string &nativeName)
{
    struct stat st;
    return ::stat(nativeName.c_str(), &st) == 0 && (st.st_mode & S_IFMT) == S_IFDIR;
}

// qfilesystemengine_unix.cpp createDirectoryWithParents
bool createDirectoryWithParents(const std::string &nativeName, bool shouldMkdirFirst = true)
{
    if (shouldMkdirFirst && ::mkdir(nativeName.c_str(), 0777) == 0)
        return true;
    if (errno == EEXIST)
        return isDirNative(nativeName);
    if (errno != ENOENT)
        return false;

    // mkdir failed because the parent doesn't exist, so try to create it
    const std::size_t slash = nativeName.rfind('/');
    if (slash == std::string::npos || slash < 1)
        return false;
    if (!createDirectoryWithParents(nativeName.substr(0, slash)))
        return false;

    // try again
    if (::mkdir(nativeName.c_str(), 0777) == 0)
        return true;
    return errno == EEXIST && isDirNative(nativeName);
}
#endif

} // namespace

bool createDirectory(const std::u16string &path, bool createParents)
{
    if (path.empty())
        return false;
#ifdef _WIN32
    const std::u16string dirName = cleanPath(path);
    DWORD lastError = 0;
    if (mkDir(dirName, &lastError))
        return true;
    // mkpath returns true if the directory already exists, mkdir false
    if (!createParents)
        return false;
    if (lastError == ERROR_ALREADY_EXISTS) {
        const MetaData data = metaData(dirName);
        return data.exists && data.isDir;
    }
    return createDirectoryWithParents(dirName, false);
#else
    std::u16string dirName = path;
    // Darwin doesn't support trailing '/'s, so they are removed everywhere
    while (dirName.size() > 1 && dirName.back() == u'/')
        dirName.pop_back();
    const std::string nativeName = nativeFilePath(dirName);
    if (::mkdir(nativeName.c_str(), 0777) == 0)
        return true;
    if (!createParents)
        return false;
    return createDirectoryWithParents(nativeName, false);
#endif
}

} // namespace fs
} // namespace qtwrapper
