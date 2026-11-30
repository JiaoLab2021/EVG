#include "../include/vcf_win.hpp"

#include <regex>
#include <stdexcept>

#include "../include/logger.hpp"

using namespace std;

// Store the window settings, input files, output name, mode and thread count.
VCFWin::VCFWin(
    const uint32_t& windowSize,
    const uint32_t& stepSize,
    const string& chrLenFilename,
    const string& vcfFilename,
    const string& waysFilename,
    const string& outputFileName,
    const string& mode,
    uint32_t threads
) : windowSize_(windowSize), stepSize_(stepSize), chrLenFilename_(chrLenFilename), vcfFilename_(vcfFilename), waysFilename_(waysFilename), outputFileName_(outputFileName), mode_(mode), threads_(threads) {}

// Read the chromosome lengths (plain or gzip); throw if the file is missing or a line has fewer than two fields.
void VCFWin::load_chromosome_lengths()
{
    log_stream() << "Count the number and names of chromosomes.\n";

    static const std::regex spaceReg("\\s+");
    for (const string& line : read_lines(chrLenFilename_)) {
        std::vector<std::string> lineList(std::sregex_token_iterator(line.begin(), line.end(), spaceReg, -1), std::sregex_token_iterator());

        if (lineList.size() < 2) {
            throw runtime_error("Format error '" + chrLenFilename_ + "': chrName\tchrLen");
        }

        chrLenMap_[lineList[0]] = stoul(lineList[1]);
    }
}

// Build the windows of every chromosome, cut at its end: one per whole step, then one more at the next step (or after the last window).
void VCFWin::build_windows()
{
    log_stream() << "Building step index.\n";

    for (const auto& [chrName, chrLen] : chrLenMap_) {
        vector<uint32_t>& starts = winStartMap_[chrName];
        vector<uint32_t>& ends = winEndMap_[chrName];
        const uint64_t steps = chrLen / stepSize_;
        for (uint64_t i = 0; i < steps; i++) {
            starts.push_back(i * stepSize_ + 1);
            ends.push_back(min<uint64_t>(i * stepSize_ + windowSize_, chrLen));
        }
        const uint64_t start = max<uint64_t>(ends.empty() ? 1 : ends.back() + uint64_t(1), steps * stepSize_ + 1);
        if (start <= chrLen) {
            starts.push_back(start);
            ends.push_back(min<uint64_t>(start + windowSize_ - 1, chrLen));
        }
    }
}

// Read the sample groups (plain or gzip); without -g the samples of the VCF form group 0 (count_window_variants).
void VCFWin::load_groups()
{
    if (waysFilename_.empty()) return;
    log_stream() << "Building group index.\n";

    static const std::regex spaceReg("\\s+");
    for (const string& line : read_lines(waysFilename_)) {
        std::vector<std::string> lineList(std::sregex_token_iterator(line.begin(), line.end(), spaceReg, -1), std::sregex_token_iterator());

        if (lineList.size() < 2) {
            lineList = split(line, " ");
        }

        if (lineList.size() < 2) {
            throw runtime_error("Format error '" + waysFilename_ + "': way\tgroup");
        }

        waysGroupMap_[lineList[0]] = lineList[1];
    }
}

// Add the length and group of every non-reference sample genotype to each window that contains the variant start.
void VCFWin::count_window_variants()
{
    VCFINFOSTRUCT INFOSTRUCTTMP;
    VCFOPEN VCFOPENCLASS(vcfFilename_, threads_);

    vector<string> waysVector;

    while(VCFOPENCLASS.read(INFOSTRUCTTMP)) {
        if (INFOSTRUCTTMP.line.rfind("#CHROM", 0) == 0) {
            waysVector = INFOSTRUCTTMP.lineVec;
            if (waysFilename_.empty()) {
                for (size_t i = 9; i < waysVector.size(); i++) waysGroupMap_[waysVector[i]] = "0";
            }
            continue;
        }

        if (INFOSTRUCTTMP.line.find("#") != string::npos) {
            continue;
        }

        if (waysVector.size() < 1) {
            throw runtime_error("missing the comment line: #CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  CW01    CW02......");
        }

        // ------ Windows [first, last) containing POS (starts and ends both ascend) ------
        static const vector<uint32_t> none;
        const string& chromosome = INFOSTRUCTTMP.CHROM;
        const bool known = winStartMap_.count(chromosome) > 0;
        const vector<uint32_t>& starts = known ? winStartMap_.at(chromosome) : none;
        const vector<uint32_t>& ends = known ? winEndMap_.at(chromosome) : none;
        const size_t first = lower_bound(ends.begin(), ends.end(), INFOSTRUCTTMP.POS) - ends.begin();
        const size_t last = upper_bound(starts.begin(), starts.end(), INFOSTRUCTTMP.POS) - starts.begin();

        for (size_t i = 9; i < INFOSTRUCTTMP.lineVec.size(); i++) {
            const vector<int> gtVec = get_gt(INFOSTRUCTTMP.lineVec, i);
            if (all_of(gtVec.begin(), gtVec.end(), [](int gt) { return gt == 0; })) {
                continue;
            }

            if (!known) {
                throw runtime_error("'" + chromosome + "' is not in '" + chrLenFilename_ + "'.");
            }

            const auto groupIter = waysGroupMap_.find(waysVector[i]);
            const string group = groupIter == waysGroupMap_.end() ? "0" : groupIter->second;
            for (size_t k = first; k < last; k++) {
                chrWinStartLenMap_[chromosome][starts[k]].push_back(min(ends[k], INFOSTRUCTTMP.END) - INFOSTRUCTTMP.POS + 1);
                chrWinStartGroupMap_[chromosome][starts[k]].push_back(group);
            }
        }
    }
}

// Write the per-window sum, average and per-group fractions.
void VCFWin::save_result()
{
    int waysNumber = waysGroupMap_.size();

    map<string, int> groupNumMap;
    for (auto rit = waysGroupMap_.begin(); rit != waysGroupMap_.end(); ++rit) {
        string group = rit->second;
        groupNumMap[group]++;
    }

    SAVE outFile(outputFileName_, threads_);

    string ouTxt = "#waysNumber: " + to_string(waysNumber) + "\n";
    ouTxt += "#chr\tLocation\t" + mode_ + "\taverage";
    for (auto iter1 : groupNumMap) {
        ouTxt += "\t" + iter1.first;
    }
    ouTxt += "\n";

    long double sumValue;
    long double averageValue;

    for (const auto& [chromosome, winStartVec] : winStartMap_) {
        int idxTmp = 0;

        for (const auto& winStart : winStartVec) {
            uint32_t winEnd = winEndMap_[chromosome][idxTmp];
            map<uint32_t, vector<uint32_t> >::iterator findIter1 = chrWinStartLenMap_[chromosome].find(winStart);
            if (findIter1 != chrWinStartLenMap_[chromosome].end()) {
                if (mode_ == "length") {
                    sumValue = accumulate(findIter1->second.begin(), findIter1->second.end(), 0.0L);
                    averageValue = sumValue/(winEnd-winStart+1);
                } else {
                    sumValue = findIter1->second.size();
                    averageValue = sumValue/waysNumber;
                }

                ouTxt += chromosome + "\t" + to_string(winStart) + "-" + to_string(winEnd) + "\t" + to_string(sumValue) + "\t" + to_string(averageValue);

                for (auto iter3 : groupNumMap) {
                    string group = iter3.first;
                    int groupNum = iter3.second;
                    int number = count(chrWinStartGroupMap_[chromosome][winStart].begin(), chrWinStartGroupMap_[chromosome][winStart].end(), group);
                    ouTxt += "\t" + to_string(number/(float)groupNum);
                }
            } else {
                ouTxt += chromosome + "\t" + to_string(winStart) + "-" + to_string(winEnd) + "\t0\t0";

                for (auto iter3 : groupNumMap) {
                    ouTxt += "\t0";
                }
            }
            ouTxt += "\n";
            idxTmp++;
        }
    }
    outFile.save(ouTxt);
}

// Return the genotype of one sample (0 = last column) as integers; missing or unseparated genotypes become {0, 0}.
vector<int> VCFWin::get_gt(
    const vector<string> & lineVec,
    int sampleIdx
)
{
    vector <int> gtVec;

    int formatIndex = 8;

    vector<string> formatVec = split(lineVec[formatIndex], ":");

    uint32_t gtIndex = distance(formatVec.begin(), find(formatVec.begin(), formatVec.end(), "GT"));

    if (gtIndex == formatVec.size()) {
        warning_stream() << "no [GT] information in FORMAT -> " << lineVec[0] << ":" << lineVec[1] << endl;
        gtVec = {0, 0};
    } else {
        string gt;

        if (sampleIdx == 0) {
            gt = VCFOPEN::sample_gt(lineVec, lineVec.size() - 1, gtIndex);
        } else {
            gt = VCFOPEN::sample_gt(lineVec, sampleIdx, gtIndex);
        }

        string splitStr;
        if (gt.find("/") != string::npos) {
            splitStr = "/";
        } else if (gt.find("|") != string::npos) {
            splitStr = "|";
        } else {
            gtVec = {0, 0};
            return gtVec;
        }

        for (auto it : split(gt, splitStr)) {
            if (it == ".") {
                gtVec = {0, 0};
                return gtVec;
            }
            gtVec.push_back(stoi(it));
        }
    }

    return gtVec;
}
