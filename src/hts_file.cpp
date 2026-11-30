#include "../include/hts_file.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

#include <sys/stat.h>

#include <htslib/bgzf.h>
#include <htslib/thread_pool.h>

using namespace std;

namespace {

size_t find_line_end(const string& text, size_t from) {
    const size_t newline = string_view(text).substr(from).rfind('\n');
    return newline == string_view::npos ? 0 : from + newline + 1;
}

void drop_crlf(string& text, size_t from) {
    size_t out = text.find("\r\n", from);
    if (out == string::npos) return;
    for (size_t in = out; in < text.size(); ++in) {
        if (text[in] != '\r' || in + 1 == text.size() || text[in + 1] != '\n') text[out++] = text[in];
    }
    text.resize(out);
}

}

bool attach_bgzf_pool(BGZF* fp, uint32_t threads)
{
    if (threads <= 1 || !fp->is_compressed || fp->is_gzip) {
        return false;
    }
    static hts_tpool* pool = hts_tpool_init(static_cast<int>(std::min(threads, HTS_MAX_THREADS)));
    if (pool == nullptr || bgzf_thread_pool(fp, pool, fp->is_write ? 256 : 0) < 0) {
        throw runtime_error("failed to start the htslib thread pool.");
    }
    return true;
}

bool is_regular_file(const string& name) {
    struct stat info;
    return stat(name.c_str(), &info) == 0 && S_ISREG(info.st_mode);
}

InputFile::InputFile(const string& fileName, uint32_t threads) : fileName_(fileName) {
    fp_ = bgzf_open(fileName_.c_str(), "r");
    if (fp_ == nullptr) {
        throw runtime_error("'" + fileName_ + "': No such file or directory.");
    }
    try {
        threaded_ = is_regular_file(fileName_) && attach_bgzf_pool(fp_, threads);
    } catch (...) {
        bgzf_close(fp_);
        throw;
    }
}

InputFile::~InputFile()
{
    bgzf_close(fp_);
}

ssize_t InputFile::read(void* buffer, size_t size)
{
    ssize_t bytes = bgzf_read(fp_, buffer, size);
    if (bytes < 0 && threaded_) {
        reopen_single_threaded();
        bytes = bgzf_read(fp_, buffer, size);
    }
    if (bytes < 0) {
        throw runtime_error("'" + fileName_ + "' -> read error (damaged or truncated gzip file).");
    }
    if (bytes == 0 && fp_->no_eof_block) {
        throw runtime_error("'" + fileName_ + "' -> truncated BGZF file (EOF marker missing).");
    }
    returned_ += bytes;
    return bytes;
}

void InputFile::reopen_single_threaded()
{
    bgzf_close(fp_);
    threaded_ = false;
    fp_ = bgzf_open(fileName_.c_str(), "r");
    if (fp_ == nullptr) {
        throw runtime_error("'" + fileName_ + "': No such file or directory.");
    }
    vector<char> skipped(1 << 16);
    for (uint64_t left = returned_; left > 0; ) {
        const ssize_t bytes = bgzf_read(fp_, skipped.data(), min<uint64_t>(left, skipped.size()));
        if (bytes <= 0) {
            throw runtime_error("'" + fileName_ + "' -> read error (damaged or truncated gzip file).");
        }
        left -= bytes;
    }
}

TextFile::TextFile(const string& fileName, uint32_t threads) : fileName_(fileName), threads_(threads), file_(fileName, threads) {}

bool TextFile::read_chunk(string& chunk) {
    static constexpr size_t chunkSize = 256 << 10;

    size_t end = 0;
    while (end == 0 && !eof_) {
        const size_t from = pending_.size();
        pending_.resize(from + chunkSize);
        const ssize_t bytes = file_.read(&pending_[from], chunkSize);
        pending_.resize(from + bytes);
        const size_t scan = from > 0 ? from - 1 : 0;
        drop_crlf(pending_, scan);
        eof_ = bytes == 0;
        end = eof_ ? pending_.size() : find_line_end(pending_, scan);
    }

    chunk.swap(pending_);
    pending_.assign(chunk, end, string::npos);
    chunk.resize(end);
    return !chunk.empty();
}

vector<string_view> TextFile::split_lines(const string& chunk) {
    vector<string_view> lines;
    for (size_t pos = 0, end; pos < chunk.size(); pos = end + 1) {
        end = min(chunk.find('\n', pos), chunk.size());
        if (end > pos) lines.emplace_back(chunk.data() + pos, end - pos);
    }
    return lines;
}

vector<string> read_lines(const string& fileName) {
    TextFile file(fileName, 1);
    vector<string> lines;
    string chunk;
    while (file.read_chunk(chunk)) {
        for (const string_view line : TextFile::split_lines(chunk)) lines.emplace_back(line);
    }
    return lines;
}
