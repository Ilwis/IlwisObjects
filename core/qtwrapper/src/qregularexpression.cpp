#include "qregularexpression.h"

#include <pcre2.h>

#include <cstdlib>

namespace {

// As Qt: QT_ENABLE_REGEXP_JIT=0 or =1 overrides; otherwise the JIT is on, except in debug builds.
bool isJitEnabled()
{
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4996) // getenv
#endif
    const char *env = std::getenv("QT_ENABLE_REGEXP_JIT");
#ifdef _MSC_VER
#pragma warning(pop)
#endif
    if (env && *env) {
        char *end = nullptr;
        const long value = std::strtol(env, &end, 10);
        return end == env || *end != '\0' ? true : value != 0;
    }
#ifdef NDEBUG
    return true;
#else
    return false;
#endif
}

// As Qt: matching starts on PCRE2's default 32 KB JIT stack; when that runs out, the thread gets
// its own stack that grows up to 512 KB and the match is retried.
struct JitStack
{
    pcre2_jit_stack_16 *stack = pcre2_jit_stack_create_16(32 * 1024, 512 * 1024, nullptr);
    ~JitStack() { pcre2_jit_stack_free_16(stack); }
};

thread_local std::unique_ptr<JitStack> threadJitStack;

pcre2_jit_stack_16 *jitStackCallback(void *)
{
    return threadJitStack ? threadJitStack->stack : nullptr;
}

int safeMatch(const pcre2_code_16 *code, PCRE2_SPTR16 subject, PCRE2_SIZE length,
              pcre2_match_data_16 *matchData, pcre2_match_context_16 *matchContext,
              PCRE2_SIZE offset = 0, uint32_t options = 0)
{
    int result = pcre2_match_16(code, subject, length, offset, options, matchData, matchContext);
    if (result == PCRE2_ERROR_JIT_STACKLIMIT && !threadJitStack) {
        threadJitStack = std::make_unique<JitStack>();
        result = pcre2_match_16(code, subject, length, offset, options, matchData, matchContext);
    }
    return result;
}

// As Qt's QRegularExpressionPrivate::usingCrLfNewlines.
bool usesCrLfNewlines(const pcre2_code_16 *code)
{
    uint32_t newline = 0;
    pcre2_pattern_info_16(code, PCRE2_INFO_NEWLINE, &newline);
    return newline == PCRE2_NEWLINE_CRLF || newline == PCRE2_NEWLINE_ANY ||
           newline == PCRE2_NEWLINE_ANYCRLF;
}

} // namespace

struct QRegularExpression::Private
{
    QString pattern;
    pcre2_code_16 *code = nullptr;
    int errorCode = 0;
    PCRE2_SIZE errorOffset = 0;

    Private() = default;
    Private(const Private &) = delete;
    Private &operator=(const Private &) = delete;
    ~Private() { pcre2_code_free_16(code); }
};

QRegularExpression::QRegularExpression()
    : QRegularExpression(QString())
{
}

QRegularExpression::QRegularExpression(const QString &pattern)
{
    static const bool jitEnabled = isJitEnabled();

    auto p = std::make_shared<Private>();
    p->pattern = pattern;
    p->code = pcre2_compile_16(reinterpret_cast<PCRE2_SPTR16>(pattern.begin()),
                               static_cast<PCRE2_SIZE>(pattern.end() - pattern.begin()),
                               PCRE2_UTF, &p->errorCode, &p->errorOffset, nullptr);
    if (p->code && jitEnabled)
        pcre2_jit_compile_16(p->code, PCRE2_JIT_COMPLETE | PCRE2_JIT_PARTIAL_SOFT | PCRE2_JIT_PARTIAL_HARD);
    d = std::move(p);
}

QString QRegularExpression::pattern() const
{
    return d->pattern;
}

bool QRegularExpression::isValid() const
{
    return d->code != nullptr;
}

bool QRegularExpression::matchesIn(const std::u16string &subject) const
{
    pcre2_match_context_16 *matchContext = pcre2_match_context_create_16(nullptr);
    pcre2_jit_stack_assign_16(matchContext, &jitStackCallback, nullptr);
    pcre2_match_data_16 *matchData = pcre2_match_data_create_from_pattern_16(d->code, nullptr);

    const int result = safeMatch(d->code, reinterpret_cast<PCRE2_SPTR16>(subject.data()),
                                 subject.size(), matchData, matchContext);

    pcre2_match_data_free_16(matchData);
    pcre2_match_context_free_16(matchContext);
    return result >= 0;
}

// Qt's QRegularExpressionPrivate::doMatch as used by QRegularExpressionMatchIterator (normal
// match, no options): after a non-empty match an ordinary match from offset; after an empty one
// first an anchored non-empty match at offset, then an ordinary match one position further (over
// a CRLF when the pattern uses CRLF newlines, over a surrogate pair).
bool QRegularExpression::matchFrom(const std::u16string &subject, std::size_t offset,
                                   bool previousWasEmpty, std::size_t &start, std::size_t &end) const
{
    if (!d->code || offset > subject.size())
        return false;

    pcre2_match_context_16 *matchContext = pcre2_match_context_create_16(nullptr);
    pcre2_jit_stack_assign_16(matchContext, &jitStackCallback, nullptr);
    pcre2_match_data_16 *matchData = pcre2_match_data_create_from_pattern_16(d->code, nullptr);

    const auto text = reinterpret_cast<PCRE2_SPTR16>(subject.data());
    const PCRE2_SIZE length = subject.size();
    int result;
    if (!previousWasEmpty) {
        result = safeMatch(d->code, text, length, matchData, matchContext, offset);
    } else {
        result = safeMatch(d->code, text, length, matchData, matchContext, offset,
                           PCRE2_NOTEMPTY_ATSTART | PCRE2_ANCHORED);
        if (result == PCRE2_ERROR_NOMATCH) {
            ++offset;
            if (usesCrLfNewlines(d->code) && offset < length && subject[offset - 1] == u'\r' &&
                subject[offset] == u'\n')
                ++offset;
            else if (offset < length && subject[offset] >= 0xDC00 && subject[offset] <= 0xDFFF)
                ++offset; // low surrogate
            result = safeMatch(d->code, text, length, matchData, matchContext, offset);
        }
    }

    if (result > 0) {
        const PCRE2_SIZE *ovector = pcre2_get_ovector_pointer_16(matchData);
        start = ovector[0];
        end = ovector[1];
    }
    pcre2_match_data_free_16(matchData);
    pcre2_match_context_free_16(matchContext);
    return result > 0;
}
