#include "../include/fastaq_convert.hpp"

#include <string>
#include <string_view>

#include "../include/hts_file.hpp"
#include "../include/save.hpp"

FastaConvert::FastaConvert(const std::string& fastaFilename, const std::string& outputFilename, uint32_t threads)
    : fastaFilename_(fastaFilename), outputFilename_(outputFilename), threads_(threads) {}

void FastaConvert::convert() {
    TextFile fasta(fastaFilename_, threads_);
    SAVE output(outputFilename_, threads_);
    std::string chunk;
    std::string text;
    bool wroteLine = false;
    bool endsWithHeader = false;
    while (fasta.read_chunk(chunk)) {
        for (const std::string_view line : TextFile::split_lines(chunk)) {
            if (line.find('>') != std::string_view::npos) {
                if (wroteLine) text += '\n';
                text += line;
                text += '\n';
                endsWithHeader = true;
            } else {
                text += line;
                endsWithHeader = false;
            }
            wroteLine = true;
            if (text.size() >= (1 << 20)) {
                output.write(text);
                text.clear();
            }
        }
    }
    if (wroteLine && !endsWithHeader) text += '\n';
    output.write(text);
}
