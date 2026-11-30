#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <sys/types.h>
#include <vector>

struct BGZF;

inline constexpr uint32_t HTS_MAX_THREADS = 32;  // BGZF (de)compression threads: more rarely speed up reading or writing

bool attach_bgzf_pool(BGZF* fp, uint32_t threads);

bool is_regular_file(const std::string& name);

class InputFile
{
public:
    InputFile(const std::string& fileName, uint32_t threads);

    ~InputFile();

    InputFile(const InputFile&) = delete;
    InputFile& operator=(const InputFile&) = delete;

    ssize_t read(void* buffer, size_t size);

private:
    void reopen_single_threaded();

    std::string fileName_;
    BGZF* fp_;
    bool threaded_;
    uint64_t returned_ = 0;
};

inline ssize_t read_input(InputFile* file, void* buffer, size_t size) { return file->read(buffer, size); }

class TextFile
{
public:
    TextFile(const std::string& fileName, uint32_t threads);

    bool read_chunk(std::string& chunk);

    static std::vector<std::string_view> split_lines(const std::string& chunk);

protected:
    std::string fileName_;
    uint32_t threads_;

private:
    InputFile file_;
    std::string pending_;
    bool eof_ = false;
};

std::vector<std::string> read_lines(const std::string& fileName);
