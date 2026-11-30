#pragma once
// IWYU pragma: private, include <QUrl>

#include "qglobal.h"
#include "qflags.h"
#include "qlist.h"
#include "qstring.h"
#include "qstringlist.h"

#include <cstddef>
#include <string>
#include <vector>

struct QUrlParser;
class QUrlQuery;

// Drop-in replacement for the subset of Qt 5.12's QUrl used by IlwisObjects. Parsing follows
// Qt's TolerantMode and the components are stored, like in Qt, in their "pretty decoded" form.
// Deviation: non-ASCII host names are lower-cased but not IDNA-normalized (no nameprep/punycode).
class KERNELSHARED_EXPORT QUrl
{
public:
    // The parts toString() and adjusted() can leave out or change, with Qt's values (Qt's other
    // formatting options, such as PreferLocalFile, NormalizePathSegments or the component
    // encodings, are not provided).
    enum UrlFormattingOption {
        None = 0x0,
        RemoveScheme = 0x1,
        RemovePassword = 0x2,
        RemoveUserInfo = RemovePassword | 0x4,
        RemovePort = 0x8,
        RemoveAuthority = RemoveUserInfo | RemovePort | 0x10,
        RemovePath = 0x20,
        RemoveQuery = 0x40,
        RemoveFragment = 0x80,
        StripTrailingSlash = 0x400,
        RemoveFilename = 0x800
    };
    Q_DECLARE_FLAGS(FormattingOptions, UrlFormattingOption)

    QUrl() = default;
    QUrl(const QUrl &other) = default;
    QUrl(QUrl &&other) noexcept = default;
    // Parsed in Qt's TolerantMode, so this never fails outright; check isValid().
    QUrl(const QString &url);

    QUrl &operator=(const QUrl &other) = default;
    QUrl &operator=(QUrl &&other) noexcept = default;
    QUrl &operator=(const QString &url);

    // As in Qt: all components equal (for a local file the host-present flag is ignored).
    bool operator==(const QUrl &url) const;
    bool operator!=(const QUrl &url) const { return !(*this == url); }
    // As in Qt, so that a QUrl can be a std::set / std::map key: an empty URL first, then by
    // scheme, user name, password, host, port, path, query and fragment (a missing query or
    // fragment before an empty one), each compared by UTF-16 code units.
    bool operator<(const QUrl &url) const;

    // False for an empty URL and for URLs with errors (e.g. a bad port or host).
    bool isValid() const;
    // True if the URL has no data (as a default-constructed QUrl).
    bool isEmpty() const;
    // True if the URL has no scheme (a relative reference, RFC 3986 4.2).
    bool isRelative() const;
    // True if the scheme is "file" (on Windows also "webdavs").
    bool isLocalFile() const;
    // The whole URL (Qt's PrettyDecoded form), without the parts options removes; empty if the URL
    // is not valid. As in Qt, a local file with an absolute path keeps its "//" when the scheme
    // or authority is removed ("file:///d:/x" with RemoveScheme gives "///d:/x").
    QString toString(FormattingOptions options = None) const;
    // Same as toString(options).
    QString url(FormattingOptions options = None) const;
    // A copy with the parts options removes taken out (RemoveFilename keeps the path up to and
    // including its last '/'; StripTrailingSlash removes trailing slashes, keeping a lone "/").
    // An invalid URL gives an empty URL.
    QUrl adjusted(FormattingOptions options) const;

    // The scheme, in lower case ("file", "http", ...); empty if there is none.
    QString scheme() const;
    // The host (Qt's default FullyDecoded form); an IPv6 address without its brackets. Empty if
    // there is none.
    QString host() const;
    // The port, or defaultPort if the URL has none.
    int port(int defaultPort = -1) const;

    // True if the URL has a query, even an empty one ("http://x/?").
    bool hasQuery() const;
    // Sets the query (Qt's TolerantMode); an empty string removes it. Difference from Qt: the
    // wrapper's QString has no null/empty distinction, so setQuery("") also removes the query
    // where Qt keeps a lone '?'.
    void setQuery(const QString &query);
    // Sets the query to query.toString(); an empty QUrlQuery removes it (as in Qt).
    void setQuery(const QUrlQuery &query);

    // True if the URL has a fragment, even an empty one ("http://x/#").
    bool hasFragment() const;
    // The fragment, in Qt's default PrettyDecoded form.
    QString fragment() const;

    // The path, fully decoded (Qt's default for path()).
    QString path() const;
    // The part of path() after the last '/'.
    QString fileName() const;
    // The local file path for a local file URL ("//host/path" if it has a host); empty otherwise.
    QString toLocalFile() const;

    // A "file" URL for a local path; on Windows backslashes are accepted and "C:/..." and
    // "//server/share/..." are handled as in Qt. An empty path gives an empty URL.
    static QUrl fromLocalFile(const QString &localFile);
    // Stands in for fromPercentEncoding(const QByteArray &): each "%XX" (two hex digits) becomes
    // that byte, and the bytes are read as UTF-8, as in Qt. A '%' without two hex digits stays.
    // Difference from Qt: the text ends at a zero byte (as the wrapper's QString(QByteArray)).
    static QString fromPercentEncoding(const std::vector<std::byte> &input);
    static QStringList toStringList(const QList<QUrl> &urls);

private:
    friend struct QUrlParser;
    friend class QUrlQuery;
    friend KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QUrl &url);

    // toString(options), PrettyDecoded or (encoded) FullyEncoded.
    std::u16string format(FormattingOptions options, bool encoded) const;

    static QString toQString(std::u16string s);

    std::u16string m_scheme;
    std::u16string m_userName;
    std::u16string m_password;
    std::u16string m_host;
    std::u16string m_path;
    std::u16string m_query;
    std::u16string m_fragment;
    int m_port = -1;
    unsigned char m_sections = 0; // QUrlPrivate::sectionIsPresent
    bool m_localFile = false;
    bool m_error = false;
};

Q_DECLARE_OPERATORS_FOR_FLAGS(QUrl::FormattingOptions)

// As in Qt: written as the QByteArray url.toEncoded() (the fully percent-encoded URL; empty
// (null) for an invalid URL) and read back by parsing it. Difference from Qt: a non-ASCII host
// name is not written in its ACE ("xn--") form.
KERNELSHARED_EXPORT QDataStream &operator<<(QDataStream &out, const QUrl &url);
KERNELSHARED_EXPORT QDataStream &operator>>(QDataStream &in, QUrl &url);
