#include "../include/vcf_merge.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <functional>
#include <future>
#include <set>
#include <stdexcept>
#include <utility>

#include "../include/logger.hpp"
#include "../include/task_pool.hpp"
#include "../include/vcf_sort.hpp"

using namespace std;

// Store the input files, sample name, mode, output name, matching settings and thread count.
VCFMerge::VCFMerge(
    const string& trueVcf,
    const vector<pair<string, string> >& inputVec,
    const string& sampleName,
    const string& mode,
    const string& outputFileName,
    const MatchOptions& match,
    uint32_t threads
) : trueVcf_(trueVcf), inputVec_(inputVec), sampleName_(sampleName), match_(match), threads_(threads), mMode(mode), mOutputFileName(outputFileName) {}

// Index the population VCF (output header, samples, positions, allele lengths, genotypes) and check its order in the same pass.
Outcome<baseVcfStruct> VCFMerge::build_basefile_index() const {
    baseVcfStruct index;

    log_stream() << "Building index: '" << trueVcf_ << "'" << endl;

    SortedIndexPass pass(trueVcf_);
    try {
        VCFINFOSTRUCT INFOSTRUCTTMP;
        VCFOPEN VCFOPENCLASS(trueVcf_, threads_);

        while(VCFOPENCLASS.read(INFOSTRUCTTMP)) {
            if (INFOSTRUCTTMP.line.find("#") != string::npos) {
                pass.index([&] { index_base_header(INFOSTRUCTTMP, index); });
            } else {
                pass.check_order(INFOSTRUCTTMP);
                pass.index([&] { index_base_record(INFOSTRUCTTMP, index); });
            }
        }
    } catch (...) {
        return pass.fail<baseVcfStruct>(current_exception());
    }

    // ------ Change start of every ALT of the records kept (the last at each POS), sorted ------
    pass.index([&] {
        for (const auto& [chromosome, infoMap] : index.BaseInfoTupMap) {
            vector<tuple<uint32_t, uint32_t, int> >& alleleStartVec = index.alleleStartMap[chromosome];
            for (const auto& [pos, info] : infoMap) {
                const vector<Allele> alleleVec = make_alleles(pos, get<0>(info));
                for (size_t m = 0; m < alleleVec.size(); m++) {
                    if (alleleVec[m].kind != 'N') alleleStartVec.emplace_back(alleleVec[m].start, pos, static_cast<int>(m + 1));
                }
            }
            sort(alleleStartVec.begin(), alleleStartVec.end());
        }
    });

    return pass.finish(std::move(index));
}

// Add a header line of the population VCF to the output header (its FORMAT lines replaced by the merge fields); #CHROM also gives the sample names and the column count.
void VCFMerge::index_base_header(const VCFINFOSTRUCT & INFOSTRUCTTMP, baseVcfStruct & index) const {
    if (INFOSTRUCTTMP.line.rfind("#CHROM", 0) == 0) {
        const vector<string>& lineVec = INFOSTRUCTTMP.lineVec;
        if (lineVec.size() < 8) throw runtime_error("the #CHROM line has fewer than 8 columns -> " + INFOSTRUCTTMP.line);
        index.headInfo += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
        index.headInfo += "##FORMAT=<ID=SO,Number=1,Type=String,Description=\"Software\">\n";
        index.headInfo += "##FORMAT=<ID=DP,Number=1,Type=Float,Description=\"Total filtered read depth used for genotyping.\">\n";
        index.headInfo += "##FORMAT=<ID=ADP,Number=1,Type=Float,Description=\"Average depth\">\n";
        index.headInfo += "##FORMAT=<ID=NDP,Number=1,Type=Float,Description=\"Depth after z-score normalization\">\n";

        index.headInfo += join(vector<string>(lineVec.begin(), lineVec.begin() + 8), "\t") + "\tFORMAT\t" + sampleName_ + "\n";
        index.sampleNameVec.assign(lineVec.begin() + min<size_t>(9, lineVec.size()), lineVec.end());
        index.columnNum = lineVec.size();
    } else if (INFOSTRUCTTMP.line.rfind("##FORMAT=", 0) != 0) {
        index.headInfo += INFOSTRUCTTMP.line + "\n";
    }
}

// Index one population record: its site columns and the genotypes of all samples (a later record at the same POS replaces it).
void VCFMerge::index_base_record(const VCFINFOSTRUCT & INFOSTRUCTTMP, baseVcfStruct & index) const {
    if (INFOSTRUCTTMP.lineVec.size() != index.columnNum) {
        throw runtime_error("the population record has another number of columns than the header -> " + INFOSTRUCTTMP.CHROM + " " + to_string(INFOSTRUCTTMP.POS));
    }

    vector<string> gtVec = this->get_gt_all(INFOSTRUCTTMP.lineVec);

    vector<string> informationsVecTmp{&INFOSTRUCTTMP.lineVec[0], &INFOSTRUCTTMP.lineVec[0]+8};
    informationsVecTmp.push_back("GT:SO:DP:ADP:NDP");

    index.BaseInfoTupMap[INFOSTRUCTTMP.CHROM][INFOSTRUCTTMP.POS] = make_tuple(join(informationsVecTmp, "\t"), gtVec);
}

// Return the genotypes of all samples with '|' separators; missing or unknown genotypes become 0|0.
vector<string> VCFMerge::get_gt_all(
    const vector<string> & lineVec
) const {
    vector<string> gtVec;

    vector<string> formatVec = split(lineVec[8], ":");

    uint32_t gtIndex = distance(formatVec.begin(), find(formatVec.begin(), formatVec.end(), "GT"));

    if (gtIndex == formatVec.size()) {
        warning_stream() << "No [GT] information in FORMAT, replace with 0|0 -> " << lineVec[0] << ":" << lineVec[1] << endl;
        for (size_t i = 9; i < lineVec.size(); i++) {
            gtVec.push_back("0|0");
        }
    } else {
        for (size_t i = 9; i < lineVec.size(); i++) {
            string gt = VCFOPEN::sample_gt(lineVec, i, gtIndex);

            string splitStr;
            if (gt.find("/") != string::npos) {
                splitStr = "/";
            } else if (gt.find("|") != string::npos) {
                splitStr = "|";
            } else {
                warning_stream() << "Genotype does not contain '/' or '|', replace with 0|0 -> " << lineVec[0] << ":" << lineVec[1] << endl;
                gtVec.push_back("0|0");
                continue;
            }

            if (gt == ".|." || gt == "./." || gt == "0|0" || gt == "0/0") {
                gtVec.push_back("0|0");
                continue;
            }

            replace(gt.begin(), gt.end(), '/', '|');
            gtVec.push_back(gt);
        }
    }

    return gtVec;
}

// Index the population VCF here while up to threads - 1 tool VCFs are indexed as tasks (-t 1: one by one after it); merge each tool in input order, then release it.
void VCFMerge::run_index_merge()
{
    const size_t maxTasks = threads_ > 1 ? threads_ - 1 : 1;
    deque<pair<size_t, future<Outcome<softwareVcfStruct> > > > tasks;  // tool index tasks in input order (each slot exists before its task)
    size_t nextTool = 0;
    map<string, string> softwareFileMap;  // map<software, file> of the merged tools

    // Start tool index tasks up to the budget.
    auto start_tools = [&] {
        while (nextTool < inputVec_.size() && tasks.size() < maxTasks) {
            const size_t i = nextTool++;
            tasks.emplace_back(i, future<Outcome<softwareVcfStruct> >());
            tasks.back().second = start_task(threads_, [this, i] {
                return build_softwarefile_index(inputVec_[i].second, inputVec_[i].first);
            });
        }
    };

    try {
        if (threads_ > 1) start_tools();

        mergeVcfStruct_ = std::move(build_basefile_index().get());

        // ------ Commit in tool order: messages, then the index or the error, then the merge ------
        while (true) {
            start_tools();
            if (tasks.empty()) break;

            const size_t i = tasks.front().first;
            softwareVcfStruct softvcfStructure = std::move(tasks.front().second.get().get());
            tasks.pop_front();

            const auto [fileIter, added] = softwareFileMap.emplace(softvcfStructure.software, inputVec_[i].second);
            if (!added) {
                throw runtime_error("'" + fileIter->second + "' and '" + inputVec_[i].second + "' are both '" + softvcfStructure.software
                    + "'; give them different names with -i NAME=FILE.");
            }

            mergeVcfStruct_.depthMap[softvcfStructure.software] = softvcfStructure.depthStats;

            merge_tool_calls(softvcfStructure);

            softwareNum_++;

            if (softvcfStructure.software == "Paragraph") {
                paragraphInputBool_ = true;
            }
        }
    } catch (...) {
        for (auto& task : tasks) {
            if (task.second.valid()) task.second.wait();
        }
        throw;
    }
}

// Index the software name, PASS non-reference calls, sample column and depth statistics of one tool VCF, checking its order (a pool task).
Outcome<softwareVcfStruct> VCFMerge::build_softwarefile_index(
    const string & vcfFileName,
    const string & software
) const
{
    softwareVcfStruct softvcfStructure;

    softvcfStructure.software = software;

    SortedIndexPass pass(vcfFileName);
    try {
        log_stream() << "Building index: '" << vcfFileName << "'" << endl;

        VCFINFOSTRUCT INFOSTRUCTTMP;
        VCFOPEN VCFOPENCLASS(vcfFileName);

        while(VCFOPENCLASS.read(INFOSTRUCTTMP)) {
            if (INFOSTRUCTTMP.line.find("#") != string::npos) {
                pass.index([&] { index_software_header(INFOSTRUCTTMP, softvcfStructure); });
            } else {
                pass.check_order(INFOSTRUCTTMP);
                pass.index([&] { index_software_record(INFOSTRUCTTMP, softvcfStructure); });
            }
        }
    } catch (...) {
        return pass.fail<softwareVcfStruct>(current_exception());
    }

    // ------ Header check and depth statistics (not after an index error) ------
    pass.index([&] {
        if (softvcfStructure.sampleIdx == 0) throw runtime_error("no #CHROM line with '" + sampleName_ + "' in '" + vcfFileName + "'");
        if (softvcfStructure.emptyNum > 0) {
            warning_stream() << "'" << vcfFileName << "': skipped " << softvcfStructure.emptyNum << " records whose genotype has no ALT." << endl;
        }
        softvcfStructure.depthStats = cal_var_sd(softvcfStructure.depthVec);
    });

    return pass.finish(std::move(softvcfStructure));
}

// Identify the tool from the header (Paragraph and varigraph first: they copy the population header) and find the sample's column.
void VCFMerge::index_software_header(const VCFINFOSTRUCT & INFOSTRUCTTMP, softwareVcfStruct & softvcfStructure) const {
    static const vector<pair<string, string> > signatureVec = {
        {"##INFO=<ID=GRMPY_ID,", "Paragraph"}, {"##FORMAT=<ID=CAK,", "varigraph"}, {"##BayesTyperOptions", "BayesTyper"},
        {"##source=Graphtyper", "GraphTyper2"}, {"##FORMAT=<ID=KC,", "PanGenie"}, {"##INFO=<ID=AT,", "vg"}
    };
    for (const auto& [signature, tool] : signatureVec) {
        if (tool == softvcfStructure.headerTool) break;  // a signature of higher priority was seen
        if (INFOSTRUCTTMP.line.compare(0, signature.size(), signature) == 0) {
            softvcfStructure.headerTool = tool;
            break;
        }
    }

    if (INFOSTRUCTTMP.line.rfind("#CHROM", 0) == 0) {
        if (softvcfStructure.software.empty()) {
            if (softvcfStructure.headerTool.empty()) {
                throw runtime_error("cannot identify the tool from the header; name it with -i NAME=FILE.");
            }
            softvcfStructure.software = softvcfStructure.headerTool;
        }

        uint32_t sampleIdx = distance(INFOSTRUCTTMP.lineVec.begin(), find(INFOSTRUCTTMP.lineVec.begin()+9, INFOSTRUCTTMP.lineVec.end(), sampleName_));

        if (sampleIdx == INFOSTRUCTTMP.lineVec.size()) {
            throw runtime_error("'" + sampleName_ + "' is not in the output file of '"
                + softvcfStructure.software + "' -> " + INFOSTRUCTTMP.line);
        }

        softvcfStructure.sampleIdx = sampleIdx;
    }
}

// Index one tool call: its depth always counts for the statistics; PASS, non-reference calls also get position, genotype, depth and alleles.
void VCFMerge::index_software_record(const VCFINFOSTRUCT & INFOSTRUCTTMP, softwareVcfStruct & softvcfStructure) const {
    const uint32_t sampleIdx = softvcfStructure.sampleIdx;
    if (sampleIdx == 0) {
        throw runtime_error("'" + sampleName_ + "' is not in the output file of '" + softvcfStructure.software + "'");
    }
    if (sampleIdx >= INFOSTRUCTTMP.lineVec.size()) {
        throw runtime_error("The sample column is missing -> " + INFOSTRUCTTMP.CHROM + " " + to_string(INFOSTRUCTTMP.POS));
    }

    const float depth = get_depth(
        INFOSTRUCTTMP.lineVec,
        sampleIdx
    );
    softvcfStructure.depthVec.push_back(depth);

    vector<int> gtVec = get_gt_sample(
        INFOSTRUCTTMP.lineVec,
        sampleIdx
    );

    if (any_of(gtVec.begin(), gtVec.end(), [&](int gt) { return gt < 0 || static_cast<size_t>(gt) > INFOSTRUCTTMP.ALTVec.size(); })) {
        throw runtime_error("number of genotyping and ALT sequences do not match -> " + INFOSTRUCTTMP.CHROM + " " + to_string(INFOSTRUCTTMP.POS));
    }

    if (none_of(gtVec.begin(), gtVec.end(), [](int gt) { return gt > 0; })) {
        softvcfStructure.emptyNum++;
        return;
    }

    if (INFOSTRUCTTMP.FILTER != "PASS") {
        return;
    }

    softvcfStructure.posMap[INFOSTRUCTTMP.CHROM].push_back(INFOSTRUCTTMP.POS);
    softvcfStructure.gtVecMap[INFOSTRUCTTMP.CHROM].push_back(gtVec);
    softvcfStructure.callDepthMap[INFOSTRUCTTMP.CHROM].push_back(depth);

    // ------ VCF columns for matching: REF, the called ALTs (the others left empty) and INFO if one is symbolic ------
    string& alleleText = softvcfStructure.alleleTextMap[INFOSTRUCTTMP.CHROM];
    alleleText += "\t\t\t" + INFOSTRUCTTMP.REF;
    bool symbolic = false;
    for (size_t a = 0; a < INFOSTRUCTTMP.ALTVec.size(); a++) {
        alleleText += a == 0 ? '\t' : ',';
        if (find(gtVec.begin(), gtVec.end(), static_cast<int>(a + 1)) != gtVec.end()) {
            alleleText += INFOSTRUCTTMP.ALTVec[a];
            symbolic = symbolic || INFOSTRUCTTMP.ALTVec[a].find_first_of("<[]") != string::npos;
        }
    }
    alleleText += "\t\t\t" + (symbolic ? INFOSTRUCTTMP.INFO : string());
    softvcfStructure.alleleEndMap[INFOSTRUCTTMP.CHROM].push_back(alleleText.size());
}

// Return the sample's total depth from FORMAT DP, MAC (BayesTyper), KC (PanGenie) or CAK (varigraph); missing, -1 or unreadable values count as 0.
float VCFMerge::get_depth(
    const vector<string> & informationsVec,
    const uint32_t & sampleIdx
) const {
    const vector<string> formatVec = split(informationsVec[8], ":");
    size_t depthIndex = formatVec.size();
    for (const char* key : {"DP", "MAC", "KC", "CAK"}) {
        depthIndex = find(formatVec.begin(), formatVec.end(), key) - formatVec.begin();
        if (depthIndex < formatVec.size()) break;
    }
    if (depthIndex == formatVec.size()) {
        warning_stream() << "no [DP,MAC,KC,CAK] information in FORMAT -> " << informationsVec[0] << ":" << informationsVec[1] << endl;
        return 0;
    }

    const vector<string> sampleVec = split(informationsVec[sampleIdx], ":");
    if (depthIndex >= sampleVec.size()) {
        warning_stream() << "no [DP,MAC,KC,CAK] information in column " << sampleIdx << " -> " << informationsVec[sampleIdx] << endl;
        return 0;
    }

    float total = 0;
    for (const string& value : split(sampleVec[depthIndex], ",")) {
        size_t used = 0;
        float depth = 0;
        try {
            depth = stof(value, &used);
        } catch (const std::exception&) {
            used = 0;
        }
        if (used != value.size() || !isfinite(depth)) {
            if (value != ".") warning_stream() << "unreadable depth, counted as 0 -> " << value << endl;
            continue;
        }
        if (depth > 0) total += depth;
    }
    return total;
}

// Return the genotype of one sample (0 = last column) as integers; missing or unparsable genotypes become {0, 0}.
vector<int> VCFMerge::get_gt_sample(
    const vector<string> & informationsVec,
    uint32_t sampleIdx
) const {
    vector<int> gtVec;

    vector<string> formatVec = split(informationsVec[8], ":");

    uint32_t gtIndex = distance(formatVec.begin(), find(formatVec.begin(), formatVec.end(), "GT"));

    if (gtIndex == formatVec.size()) {
        warning_stream() << "No [GT] information in FORMAT, replace with 0|0 -> " << informationsVec[0] << ":" << informationsVec[1] << endl;
        gtVec = {0, 0};
    } else {
        string gt = VCFOPEN::sample_gt(informationsVec, sampleIdx, gtIndex);
        if (gt == ".") return {0, 0};

        string splitStr;
        if (gt.find("/") != string::npos) {
            splitStr = "/";
        }  else if (gt.find("|") != string::npos) {
            splitStr = "|";
        }  else {
            warning_stream() << "Genotype does not contain '/' or '|', replace with 0|0 -> " << informationsVec[0] << ":" << informationsVec[1] << endl;
            gtVec = {0, 0};
            return gtVec;
        }

        auto splitResult = split(gt, splitStr);
        for (auto it : splitResult) {
            if (it == ".") {
                gtVec = {0, 0};
                return gtVec;
            }
            size_t used = 0;
            int allele = 0;
            try {
                allele = stoi(it, &used);
            } catch (const std::exception&) {
                used = 0;
            }
            if (used == 0 || used != it.size()) {
                warning_stream() << "unreadable genotype, replaced with {0,0} -> " << informationsVec[0] << ":" << informationsVec[1] << " " << it << endl;
                gtVec = {0, 0};
                return gtVec;
            }
            gtVec.push_back(allele);
        }
    }

    return gtVec;
}

namespace {

// Return a different population ALT for each called ALT (best total score, then distances; one record before several), or empty.
vector<AllelePair> place_call(const vector<AllelePair>& pairVec, size_t alleleNum) {
    auto better = [](const AllelePair* x, const AllelePair* y) {
        return make_tuple(x->score, -int64_t(x->distance), -int64_t(x->posDistance)) > make_tuple(y->score, -int64_t(y->distance), -int64_t(y->posDistance));
    };
    vector<AllelePair> bestVec;
    tuple<double, int64_t, int64_t> bestKey(0.0, 0, 0);  // (total score, -change distance, -POS distance): larger is better

    // ------ Depth-first search over the called ALTs, each limited to its alleleNum best matches (enough for distinct ALTs) ------
    auto search = [&](vector<vector<const AllelePair*> > choiceVec) {
        if (any_of(choiceVec.begin(), choiceVec.end(), [](const auto& choices) { return choices.empty(); })) return;
        for (auto& choices : choiceVec) {
            stable_sort(choices.begin(), choices.end(), better);
            if (choices.size() > alleleNum) choices.resize(alleleNum);
        }
        vector<const AllelePair*> chosenVec(alleleNum);
        function<void(size_t)> choose = [&](size_t c) {
            if (c == alleleNum) {
                tuple<double, int64_t, int64_t> key(0.0, 0, 0);
                for (const AllelePair* chosen : chosenVec) {
                    key = make_tuple(get<0>(key) + chosen->score, get<1>(key) - chosen->distance, get<2>(key) - chosen->posDistance);
                }
                if (bestVec.empty() || key > bestKey) {
                    bestKey = key;
                    bestVec.clear();
                    for (const AllelePair* chosen : chosenVec) bestVec.push_back(*chosen);
                }
                return;
            }
            for (const AllelePair* choice : choiceVec[c]) {
                const bool taken = any_of(chosenVec.begin(), chosenVec.begin() + c, [&](const AllelePair* chosen) {
                    return chosen->pos == choice->pos && chosen->alt == choice->alt;
                });
                if (taken) continue;
                chosenVec[c] = choice;
                choose(c + 1);
            }
        };
        choose(0);
    };

    // ------ One record first, then all records ------
    map<uint32_t, vector<vector<const AllelePair*> > > recordChoiceMap;  // map<POS, matches of each called ALT>
    vector<vector<const AllelePair*> > allChoiceVec(alleleNum);
    for (const AllelePair& allelePair : pairVec) {
        auto& choiceVec = recordChoiceMap[allelePair.pos];
        choiceVec.resize(alleleNum);
        choiceVec[allelePair.call].push_back(&allelePair);
        allChoiceVec[allelePair.call].push_back(&allelePair);
    }
    for (const auto& [pos, choiceVec] : recordChoiceMap) search(choiceVec);
    if (bestVec.empty()) search(allChoiceVec);
    return bestVec;
}

}

// Merge one tool: place each call on population ALTs (pair_call_alleles, place_call); a population site keeps the tool's better call.
void VCFMerge::merge_tool_calls(
    softwareVcfStruct & softvcfStructure
) {
    const string& software = softvcfStructure.software;

    log_stream() << "Merging: " << software << ".\n";

    for (const auto& [chromosome, posVec] : softvcfStructure.posMap) {
        if (mergeVcfStruct_.alleleStartMap.find(chromosome) == mergeVcfStruct_.alleleStartMap.end()) {
            throw runtime_error("chromosome is not present in '" + trueVcf_ + "' -> " + chromosome);
        }
        auto& siteMap = mergeVcfStruct_.siteCallMap[chromosome];
        const vector<vector<int> >& gtVecVec = softvcfStructure.gtVecMap[chromosome];
        const vector<float>& depthVec = softvcfStructure.callDepthMap[chromosome];
        const string& alleleText = softvcfStructure.alleleTextMap[chromosome];
        const vector<size_t>& alleleEndVec = softvcfStructure.alleleEndMap[chromosome];

        for (size_t i = 0; i < posVec.size(); i++) {
            const vector<int>& gtVec = gtVecVec[i];

            // ------ Distinct called ALTs (* and ALT = REF are no change) ------
            const size_t textStart = i == 0 ? 0 : alleleEndVec[i - 1];
            vector<Allele> alleleVec = make_alleles(posVec[i], string_view(alleleText.data() + textStart, alleleEndVec[i] - textStart));
            vector<pair<int, Allele> > callAlleleVec;  // (ALT index, allele)
            for (const int gt : set<int>(gtVec.begin(), gtVec.end())) {
                if (gt > 0 && alleleVec[gt - 1].kind != 'N') callAlleleVec.emplace_back(gt, std::move(alleleVec[gt - 1]));
            }
            if (callAlleleVec.empty()) continue;

            // ------ One call per population record: its allele on each haplotype (others 0) and the call's depth ------
            map<uint32_t, SiteCall> siteCallByPos;
            vector<AllelePair> placedVec = place_call(pair_call_alleles(chromosome, callAlleleVec, true), callAlleleVec.size());
            if (placedVec.empty()) placedVec = place_call(pair_call_alleles(chromosome, callAlleleVec, false), callAlleleVec.size());
            for (const AllelePair& placed : placedVec) {
                SiteCall& siteCall = siteCallByPos[placed.pos];
                if (siteCall.gtVec.empty()) {
                    siteCall.gtVec.assign(gtVec.size(), 0);
                    siteCall.depth = depthVec[i];
                }
                for (size_t j = 0; j < gtVec.size(); j++) {
                    if (gtVec[j] == callAlleleVec[placed.call].first) siteCall.gtVec[j] = placed.alt;
                }
                const size_t placedHere = count_if(placedVec.begin(), placedVec.end(), [&](const AllelePair& p) { return p.pos == placed.pos; });
                siteCall.score += placed.score / placedHere;
                siteCall.distance += placed.distance;
                siteCall.size = max(siteCall.size, callAlleleVec[placed.call].second.size);
            }

            // ------ The better call keeps a site: higher mean score, then smaller distance, then larger size, then the earlier call ------
            for (auto& [pos, siteCall] : siteCallByPos) {
                const auto [slotIter, added] = siteMap[pos].try_emplace(software, siteCall);
                const SiteCall& kept = slotIter->second;
                if (!added && make_tuple(siteCall.score, -int64_t(siteCall.distance), siteCall.size) > make_tuple(kept.score, -int64_t(kept.distance), kept.size)) {
                    slotIter->second = std::move(siteCall);
                }
            }
        }
    }
}

// Return the match_alleles pairs of called and population ALTs within the windows (sameChangeOnly: records with every called change).
vector<AllelePair> VCFMerge::pair_call_alleles(
    const string & chromosome,
    const vector<pair<int, Allele> > & callAlleleVec,
    bool sameChangeOnly
) const {
    const auto& baseInfoMap = mergeVcfStruct_.BaseInfoTupMap.at(chromosome);
    const vector<tuple<uint32_t, uint32_t, int> >& alleleStartVec = mergeVcfStruct_.alleleStartMap.at(chromosome);
    map<uint32_t, vector<Allele> > baseAlleleMap;  // map<POS, ALTs of the population record>, parsed once
    vector<AllelePair> pairVec;

    for (size_t c = 0; c < callAlleleVec.size(); c++) {
        const Allele& callAllele = callAlleleVec[c].second;
        const uint64_t window = callAllele.window(match_);
        auto startIter = lower_bound(alleleStartVec.begin(), alleleStartVec.end(),
            make_tuple(static_cast<uint32_t>(callAllele.start > window ? callAllele.start - window : 0), 0u, 0));
        for (; startIter != alleleStartVec.end() && get<0>(*startIter) <= callAllele.start + window; ++startIter) {
            const auto& [baseStart, basePos, m] = *startIter;
            auto [baseIter, added] = baseAlleleMap.try_emplace(basePos);
            if (added) baseIter->second = make_alleles(basePos, get<0>(baseInfoMap.at(basePos)));
            const Allele& baseAllele = baseIter->second[m - 1];

            const bool sameChange = !baseAllele.symbolic && baseAllele.start == callAllele.start
                && baseAllele.changed_ref() == callAllele.changed_ref() && baseAllele.changed_alt() == callAllele.changed_alt();
            if (sameChangeOnly && !sameChange) continue;
            const double score = match_alleles(baseAllele, callAllele, match_);
            if (score <= 0 || (sameChangeOnly && score < MAX_MATCH_SCORE)) continue;
            const uint32_t callPos = callAllele.pos + 1;
            pairVec.push_back({basePos, m, c, score, max(baseStart, callAllele.start) - min(baseStart, callAllele.start),
                max(basePos, callPos) - min(basePos, callPos)});
        }
    }

    // ------ sameChangeOnly: keep the records having the same change for every called ALT ------
    if (sameChangeOnly) {
        map<uint32_t, set<size_t> > callsByPos;  // map<population POS, called ALTs with the same change there>
        for (const AllelePair& allelePair : pairVec) callsByPos[allelePair.pos].insert(allelePair.call);
        pairVec.erase(remove_if(pairVec.begin(), pairVec.end(), [&](const AllelePair& allelePair) {
            return callsByPos[allelePair.pos].size() < callAlleleVec.size();
        }), pairVec.end());
    }
    return pairVec;
}

// Choose the tool whose genotype is kept at a site; return an empty string to drop the site.
string VCFMerge::filter_rule(
    const vector<vector<int> > & gtAllVec,
    const vector<string> & softwareVec,
    const vector<float> & depthNorVec,
    uint32_t pos,
    const string & vcfInfo
) const {
    if (mMode == "all" && softwareNum_ >= 2 && softwareVec.size() < 2) {
        return "";
    }

    // ------ Depth closest to the tool mean, most frequent genotype (unphased: alleles compared in any order; first tool on a tie) ------
    float selectDepth = 10000.0;
    size_t selectDepthIdx = 0;
    for (size_t i = 0; i < depthNorVec.size(); i++) {
        if (abs(depthNorVec[i]) < selectDepth) {
            selectDepth = abs(depthNorVec[i]);
            selectDepthIdx = i;
        }
    }

    vector<vector<int> > sortedGtVec = gtAllVec;
    for (vector<int>& gtVec : sortedGtVec) {
        sort(gtVec.begin(), gtVec.end());
    }
    size_t bestIdx = 0;
    int gtFrequency = 0;
    for (size_t i = 0; i < sortedGtVec.size(); i++) {
        const int frequency = count(sortedGtVec.begin(), sortedGtVec.end(), sortedGtVec[i]);
        if (frequency > gtFrequency) {
            gtFrequency = frequency;
            bestIdx = i;
        }
    }

    // ------ Selection rule by mode and variant size (size class from the last tool in name order) ------
    if (mMode == "specific") return gtFrequency < 2 ? softwareVec[selectDepthIdx] : softwareVec[bestIdx];
    if (softwareNum_ == 1) return softwareVec[bestIdx];
    if (llabs(largest_length_change(make_alleles(pos, vcfInfo), gtAllVec.back())) < SV_SIZE) {
        if (softwareNum_ == 2 && paragraphInputBool_) return softwareVec[selectDepthIdx];
        return gtFrequency < 2 ? "" : softwareVec[bestIdx];
    }
    return gtFrequency < 2 ? softwareVec[selectDepthIdx] : softwareVec[bestIdx];
}

// Pick one genotype per population site; in mode all also find the population sample most similar to this one and return false if none shares a genotype.
bool VCFMerge::vcf_merge_filter(bool secondBool)
{
    log_stream() << "Filtering.\n";

    uint64_t allPassNum = 0;
    map<uint32_t, uint64_t> sampleIdxNumMap;

    if (secondBool) {
        map<string, map<int, string > >().swap(outChrStartInfoMap_);
    }

    // ------ One genotype per site ------
    for (const auto& [chromosome, posSiteCallMap] : mergeVcfStruct_.siteCallMap) {
        for (const auto& [pos, softwareCallMap] : posSiteCallMap) {
            string informations;
            vector<string> gtVec;
            tie(informations, gtVec) = mergeVcfStruct_.BaseInfoTupMap[chromosome][pos];

            if (secondBool && gtVec[mostSimilarSampleIdx_] == "0|0") {  // get_gt_all writes reference and missing genotypes as 0|0
                continue;
            }

            vector<vector<int> > gtAllVec;
            vector<string> softwareVec;
            vector<float> depthSumVec;
            vector<float> depthNorVec;

            for (const auto& [software, Info] : softwareCallMap) {
                float meanDepth;
                float sd;
                if (mergeVcfStruct_.depthMap.find(software) != mergeVcfStruct_.depthMap.end()) {
                    meanDepth = get<0>(mergeVcfStruct_.depthMap[software]);
                    sd = get<2>(mergeVcfStruct_.depthMap[software]);
                } else {
                    throw runtime_error("no coverage information -> " + software);
                }
                depthSumVec.push_back(Info.depth);

                float depthNor = (Info.depth - meanDepth) / (float)sd;
                gtAllVec.push_back(Info.gtVec);
                softwareVec.push_back(software);
                depthNorVec.push_back(depthNor);
            }

            string selectSoftware = filter_rule(
                gtAllVec,
                softwareVec,
                depthNorVec,
                pos,
                informations
            );

            if (selectSoftware.empty()) {
                continue;
            }

            int softwareIdx = distance(softwareVec.begin(), find(softwareVec.begin(), softwareVec.end(), selectSoftware));
            vector<int> selectGtVec = gtAllVec[softwareIdx];
            sort(selectGtVec.begin(), selectGtVec.end());  // unphased output: alleles in ascending order
            float selectDepthSumVec = depthSumVec[softwareIdx];
            float selectDepthNor = depthNorVec[softwareIdx];

            string selectGt = join(selectGtVec, "/");
            string selectGtTmp = selectGt;
            auto format_depth = [](float value) {  // 5 characters, or the whole integer part; '.' if undefined (depth SD 0)
                if (std::isnan(value)) return string(".");
                const string text = to_string(value);
                return text.substr(0, max<size_t>(5, text.find('.')));
            };
            selectGt += ":" + selectSoftware
                    + ":" + format_depth(selectDepthSumVec)
                    + ":" + format_depth(get<0>(mergeVcfStruct_.depthMap[selectSoftware]))
                    + ":" + format_depth(selectDepthNor);
            outChrStartInfoMap_[chromosome][pos] = informations + "\t" + selectGt;

            if (mMode == "all") {
                allPassNum++;
                uint32_t sampleIdx = 0;
                replace(selectGtTmp.begin(), selectGtTmp.end(), '/', '|');
                const vector<string> selectAlleleVec = split(selectGtTmp, "|");  // ascending
                auto numeric_less = [](const string& x, const string& y) { return x.size() != y.size() ? x.size() < y.size() : x < y; };
                for (const auto& gtTmp : gtVec) {
                    if (gtTmp == "0|0") {
                        sampleIdx++;
                        continue;
                    }
                    // ------ The population genotype holds the selected alleles in any order ------
                    bool sameAlleles = gtTmp == selectGtTmp;
                    if (!sameAlleles && gtTmp.size() == selectGtTmp.size()) {
                        vector<string> alleleVec = split(gtTmp, "|");
                        sort(alleleVec.begin(), alleleVec.end(), numeric_less);
                        sameAlleles = alleleVec == selectAlleleVec;
                    }
                    if (sameAlleles) {
                        auto& emplacedValue = sampleIdxNumMap.emplace(sampleIdx, 0).first->second;
                        emplacedValue++;
                    }
                    sampleIdx++;
                }
            }
        }
    }

    // ------ Population sample sharing the most selected genotypes ------
    if (mMode == "all") {
        if (sampleIdxNumMap.empty()) {
            warning_stream() << "no population sample shares a selected genotype; the high-confidence VCF is not written." << endl;
            return false;
        }
        uint64_t maxValue = sampleIdxNumMap.begin()->second;
        uint32_t maxKey = sampleIdxNumMap.begin()->first;
        for (auto it = sampleIdxNumMap.begin(); it != sampleIdxNumMap.end(); ++it) {
            if (it->second > maxValue) {
                maxValue = it->second;
                maxKey = it->first;
            }
        }
        diagnostic_stream() << fixed << setprecision(2);
        log_stream() << "The sample most similar to the '" << sampleName_ << "' is: '" << mergeVcfStruct_.sampleNameVec[maxKey] << "(" << maxValue / (float)allPassNum << ")'" << endl;
        if (!mOutputFileName.empty()) {
            log_stream() << "If you firmly believe that '" << sampleName_ << "' and '" << mergeVcfStruct_.sampleNameVec[maxKey] << "' belong to closely related varieties, then you can utilize the upcoming high-confidence VCF file." << endl;
        }
        diagnostic_stream() << defaultfloat << setprecision(6);
        mostSimilarSampleIdx_ = maxKey;
    }
    return true;
}

// Return the mean, variance and standard deviation of the depths.
tuple<float, float, float> VCFMerge::cal_var_sd(const vector<float>& data) const
{
    float sum = std::accumulate(std::begin(data), std::end(data), 0.0);
    float mean = sum / data.size();

    float variance = 0.0;
    std::for_each(std::begin(data), std::end(data), [&](const float d) {
        variance += pow(d-mean, 2);
    });
    variance /= data.size();

    float std_deviation = sqrt(variance);

    return make_tuple(mean, variance, std_deviation);
}

// Write the header and the selected records to the output file or stdout.
void VCFMerge::result_save(
)
{
    log_stream() << "Wrote genotyped variants to '" << mOutputFileName << "'\n";

    SAVE SAVEClass(mOutputFileName, threads_);

    stringstream outStream;
    static const int32_t CACHE_SIZE = 1024 * 1024 * 10;
    outStream.str().reserve(CACHE_SIZE);

    outStream << mergeVcfStruct_.headInfo;

    for (const auto& [_, StartInfoMap] : outChrStartInfoMap_) {
        for (const auto& [_, info] : StartInfoMap) {
            outStream << info + "\n";

            if (outStream.tellp() >= CACHE_SIZE) {
                string outTxt = outStream.str();
                SAVEClass.save(outTxt);
                outStream.str(string());
                outStream.clear();
            }
        }
    }

    if (outStream.tellp() > 0) {
        string outTxt = outStream.str();
        SAVEClass.save(outTxt);
        outStream.str(string());
        outStream.clear();
    }
}

// Split a path into its directory (with the trailing '/') and file name.
void VCFMerge::extract_directory_FileName(const std::string& path, std::string& directory, std::string& fileName) {
    size_t lastSlashPos = path.find_last_of('/');

    if (lastSlashPos != std::string::npos) {
        directory = path.substr(0, lastSlashPos + 1);

        fileName = path.substr(lastSlashPos + 1);
    } else {
        directory = "";
        fileName = path;
    }
}
