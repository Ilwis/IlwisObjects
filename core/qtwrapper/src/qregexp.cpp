#include "qregexp.h"

#include <pcre2.h>

struct QRegExp::Private
{
    pcre2_code_16 *code = nullptr;

    Private() = default;
    Private(const Private &) = delete;
    Private &operator=(const Private &) = delete;
    ~Private() { pcre2_code_free_16(code); }
};

namespace {

// Qt's wc2rx: a wildcard pattern as a regular expression. With escaping (WildcardUnix) a
// backslash escapes the next character.
std::u16string wildcardToRegExp(const std::u16string &wc, bool enableEscaping)
{
    const std::size_t wclen = wc.size();
    std::u16string rx;
    std::size_t i = 0;
    bool isEscaping = false; // the previous character is '\'
    // Qt reads one past the end here (the terminating null).
    auto at = [&](std::size_t k) { return k < wclen ? wc[k] : u'\0'; };

    while (i < wclen) {
        const char16_t c = wc[i++];
        switch (c) {
        case u'\\':
            if (enableEscaping) {
                if (isEscaping)
                    rx += u"\\\\";
                if (i == wclen)
                    rx += u"\\\\";
            } else {
                rx += u"\\\\";
            }
            isEscaping = true;
            break;
        case u'*':
            if (isEscaping) {
                rx += u"\\*";
                isEscaping = false;
            } else {
                rx += u".*";
            }
            break;
        case u'?':
            if (isEscaping) {
                rx += u"\\?";
                isEscaping = false;
            } else {
                rx += u'.';
            }
            break;
        case u'$':
        case u'(':
        case u')':
        case u'+':
        case u'.':
        case u'^':
        case u'{':
        case u'|':
        case u'}':
            if (isEscaping) {
                isEscaping = false;
                rx += u"\\\\";
            }
            rx += u'\\';
            rx += c;
            break;
        case u'[':
            if (isEscaping) {
                isEscaping = false;
                rx += u"\\[";
            } else {
                rx += c;
                if (at(i) == u'^')
                    rx += wc[i++];
                if (i < wclen) {
                    if (wc[i] == u']')
                        rx += wc[i++];
                    while (i < wclen && wc[i] != u']') {
                        if (wc[i] == u'\\')
                            rx += u'\\';
                        rx += wc[i++];
                    }
                }
            }
            break;
        case u']':
            if (isEscaping) {
                isEscaping = false;
                rx += u"\\";
            }
            rx += c;
            break;
        default:
            if (isEscaping) {
                isEscaping = false;
                rx += u"\\\\";
            }
            rx += c;
        }
    }
    return rx;
}

// QRegExp::escape.
std::u16string escapeFixedString(const std::u16string &str)
{
    std::u16string quoted;
    for (char16_t c : str) {
        switch (c) {
        case u'$': case u'(': case u')': case u'*': case u'+': case u'.': case u'?':
        case u'[': case u'\\': case u']': case u'^': case u'{': case u'|': case u'}':
            quoted += u'\\';
            break;
        default:
            break;
        }
        quoted += c;
    }
    return quoted;
}

std::u16string toU16(const QString &s)
{
    return std::u16string(reinterpret_cast<const char16_t *>(s.begin()),
                          reinterpret_cast<const char16_t *>(s.end()));
}

QString fromU16(const std::u16string &s, std::size_t start, std::size_t length)
{
    // QString has no public UTF-16 constructor; build it from its parts.
    QString result;
    for (std::size_t i = 0; i < length; ++i)
        result += QChar(s[start + i]);
    return result;
}

} // namespace

QRegExp::QRegExp(const QString &pattern, Qt::CaseSensitivity cs, PatternSyntax syntax)
    : patternText(pattern), caseSensitivity(cs), patternSyntax(syntax)
{
    compile();
}

void QRegExp::setPatternSyntax(PatternSyntax syntax)
{
    patternSyntax = syntax;
    compile();
}

void QRegExp::compile()
{
    std::u16string rx = toU16(patternText);
    if (patternSyntax == Wildcard || patternSyntax == WildcardUnix)
        rx = wildcardToRegExp(rx, patternSyntax == WildcardUnix);
    else if (patternSyntax == FixedString)
        rx = escapeFixedString(rx);

    // QRegExp works on UTF-16 code units, so unpaired surrogates in the subject must not make
    // matching fail (PCRE2_MATCH_INVALID_UTF).
    uint32_t options = PCRE2_UTF | PCRE2_UCP | PCRE2_MATCH_INVALID_UTF | PCRE2_DOTALL |
                       PCRE2_DOLLAR_ENDONLY;
    if (caseSensitivity == Qt::CaseInsensitive)
        options |= PCRE2_CASELESS;
    int errorCode = 0;
    PCRE2_SIZE errorOffset = 0;
    auto p = std::make_shared<Private>();
    p->code = pcre2_compile_16(reinterpret_cast<PCRE2_SPTR16>(rx.data()), rx.size(), options,
                               &errorCode, &errorOffset, nullptr);
    d = std::move(p);
    captured.clear();
}

int QRegExp::match(const std::u16string &subject, long long offset, std::size_t &length, bool anchored,
                   std::vector<QString> *captures) const
{
    length = 0;
    if (captures)
        captures->clear();
    if (!d->code || offset < 0 || offset > static_cast<long long>(subject.size()))
        return -1;
    pcre2_match_data_16 *matchData = pcre2_match_data_create_from_pattern_16(d->code, nullptr);
    const int result = pcre2_match_16(d->code, reinterpret_cast<PCRE2_SPTR16>(subject.data()),
                                      subject.size(), static_cast<PCRE2_SIZE>(offset),
                                      anchored ? PCRE2_ANCHORED : 0, matchData, nullptr);
    int position = -1;
    if (result >= 0) {
        const PCRE2_SIZE *ovector = pcre2_get_ovector_pointer_16(matchData);
        position = static_cast<int>(ovector[0]);
        length = ovector[1] - ovector[0];
        if (captures) {
            uint32_t groups = 0;
            pcre2_pattern_info_16(d->code, PCRE2_INFO_CAPTURECOUNT, &groups);
            for (uint32_t g = 0; g <= groups; ++g) {
                // Groups past the match's highest one, and groups that took no part, are unset.
                const bool set = g < static_cast<uint32_t>(result) && ovector[2 * g] != PCRE2_UNSET;
                captures->push_back(set ? fromU16(subject, ovector[2 * g], ovector[2 * g + 1] - ovector[2 * g])
                                        : QString());
            }
        }
    }
    pcre2_match_data_free_16(matchData);
    return position;
}

int QRegExp::lastMatch(const std::u16string &subject, long long offset) const
{
    if (offset < 0)
        offset += static_cast<long long>(subject.size());
    if (offset < 0 || offset > static_cast<long long>(subject.size()))
        return -1;
    std::size_t length = 0;
    for (; offset >= 0; --offset) {
        if (match(subject, offset, length, true) == offset)
            return static_cast<int>(offset);
    }
    return -1;
}

int QRegExp::indexIn(const QString &str) const
{
    std::size_t length = 0;
    return match(toU16(str), 0, length, false, &captured);
}

QString QRegExp::cap(int nth) const
{
    if (nth < 0 || nth >= static_cast<int>(captured.size()))
        return QString();
    return captured[static_cast<std::size_t>(nth)];
}
