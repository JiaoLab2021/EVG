#include "../include/vcf_recall.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <exception>
#include <fstream>
#include <functional>
#include <future>
#include <limits>
#include <memory>
#include <set>
#include <stdexcept>
#include <unordered_map>

#include "../include/logger.hpp"
#include "../include/save.hpp"
#include "../include/strip_split_join.hpp"
#include "../include/task_pool.hpp"
#include "../include/vcf_sort.hpp"

using namespace std;

// Store the inputs, the mode, the thread count, the length bins and the ROC field (column 7 for INFO, 8 for FORMAT).
VCFRecall::VCFRecall(
    const string& trueVCFFileName,
    const string& evaluateFileName,
    const string& mode,
    const string& rocKey,
    const string& rocType,
    const MatchOptions& match,
    uint32_t threads
) : trueVCFFileName_(trueVCFFileName), evaluateFileName_(evaluateFileName), mode_(mode), rocKey_(rocKey), rocType_(rocType), match_(match), threads_(threads)
{
    lengthVec_.push_back("-999999/-10000");
    lengthVec_.push_back("-9999/-5000");
    lengthVec_.push_back("-4999/-2500");
    lengthVec_.push_back("-2499/-1000");
    lengthVec_.push_back("-999/-500");
    lengthVec_.push_back("-499/-400");
    lengthVec_.push_back("-399/-300");
    lengthVec_.push_back("-299/-200");
    lengthVec_.push_back("-199/-100");
    lengthVec_.push_back("-99/-50");
    lengthVec_.push_back("-49/-20");
    lengthVec_.push_back("-19/-1");
    lengthVec_.push_back("0/0");
    lengthVec_.push_back("1/19");
    lengthVec_.push_back("20/49");
    lengthVec_.push_back("50/99");
    lengthVec_.push_back("100/199");
    lengthVec_.push_back("200/299");
    lengthVec_.push_back("300/399");
    lengthVec_.push_back("400/499");
    lengthVec_.push_back("500/999");
    lengthVec_.push_back("1000/2499");
    lengthVec_.push_back("2500/4999");
    lengthVec_.push_back("5000/9999");
    lengthVec_.push_back("10000/999999");

    rocColNum_ = 0;
    if (!rocKey_.empty())
    {
        const size_t dot = rocKey_.find('.');
        rocKeyVec_ = dot == string::npos ? vector<string>{rocKey_} : vector<string>{rocKey_.substr(0, dot), rocKey_.substr(dot + 1)};

        if (rocKeyVec_[0] == "INFO")
        {
            rocColNum_ = 7;
        }
        else if (rocKeyVec_[0] == "FORMAT")
        {
            rocColNum_ = 8;
        }
    }
}

// Read the truth VCF, then the VCF to evaluate, checking their order; keep truth records and PASS calls with a changing ALT, per chromosome.
void VCFRecall::build_indexes()
{
    log_stream() << "Building index ...\n";

    unordered_map<string, size_t> chromosomeIdxMap;  // map<chromosome, index in chromosomes_>
    for (const bool isCall : {false, true}) {
        const string& fileName = isCall ? evaluateFileName_ : trueVCFFileName_;
        size_t filteredNum = 0;  // calls that are not PASS
        size_t unchangedNum = 0;  // records without a changing ALT in the genotype
        SortedIndexPass pass(fileName);
        try {
            VCFINFOSTRUCT INFOSTRUCTTMP;
            VCFOPEN VCFOPENCLASS(fileName, threads_);

            while (VCFOPENCLASS.read(INFOSTRUCTTMP)) {
                if (INFOSTRUCTTMP.line.find("#") != string::npos) {
                    continue;
                }

                pass.check_order(INFOSTRUCTTMP);
                pass.index([&] {
                    // ------ PASS (calls) and a called ALT that changes something (not *, not REF in any case) ------
                    if (isCall && INFOSTRUCTTMP.FILTER != "PASS") {
                        filteredNum++;
                        return;
                    }

                    vector<int> gtVec = get_gt(
                        INFOSTRUCTTMP.lineVec
                    );
                    const vector<Allele> alleleVec = make_alleles(INFOSTRUCTTMP.POS, INFOSTRUCTTMP.line);
                    if (any_of(gtVec.begin(), gtVec.end(), [&](int gt) { return gt < 0 || static_cast<size_t>(gt) > alleleVec.size(); })) {
                        throw runtime_error("number of genotyping and ALT sequences do not match -> " + INFOSTRUCTTMP.CHROM + " " + to_string(INFOSTRUCTTMP.POS));
                    }
                    if (none_of(gtVec.begin(), gtVec.end(), [&](int gt) { return gt > 0 && alleleVec[gt - 1].kind != 'N'; })) {
                        unchangedNum++;
                        return;
                    }

                    // ------ Length bin, ROC score and the kept columns ------
                    RecallRecord record{
                        INFOSTRUCTTMP.POS,
                        largest_length_change(alleleVec, gtVec),
                        isCall ? get_roc(INFOSTRUCTTMP) : 0.0f,
                        std::move(gtVec),
                        string()
                    };
                    const vector<string>& lineVec = INFOSTRUCTTMP.lineVec;
                    if (lineVec.size() > 10) {
                        record.line = join(vector<string>(lineVec.begin(), lineVec.begin() + 9), "\t") + "\t" + lineVec.back();
                    } else {
                        record.line = std::move(INFOSTRUCTTMP.line);
                    }

                    const auto [chromosomeIter, added] = chromosomeIdxMap.emplace(INFOSTRUCTTMP.CHROM, chromosomes_.size());
                    if (added) {
                        chromosomes_.push_back({INFOSTRUCTTMP.CHROM, {}, {}});
                    }
                    RecallChromosome& chromosome = chromosomes_[chromosomeIter->second];
                    (isCall ? chromosome.calls : chromosome.truths).push_back(std::move(record));
                });
            }
        } catch (...) {
            pass.fail<bool>(current_exception()).get();
        }

        pass.finish(true).get();
        if (filteredNum > 0 || unchangedNum > 0) {
            warning_stream() << "'" << fileName << "': skipped " << filteredNum << " records not PASS and " << unchangedNum
                << " records whose genotype is all '0', '.', '*' or REF." << endl;
        }
    }
}

// Rewrite gramtools output with diploid genotypes from COV into convert.<name> and evaluate that file instead.
void VCFRecall::convert_gramtools()
{
    string outInformations;

    check_vcf_sort(evaluateFileName_);

    vector<string> prefixVec = split(evaluateFileName_, "/");
    string outFileName = "convert." + prefixVec.back();
    SAVE SaveClass(outFileName, threads_);

    VCFINFOSTRUCT INFOSTRUCTTMP;
    VCFOPEN VCFOPENCLASS(evaluateFileName_, threads_);
    while(VCFOPENCLASS.read(INFOSTRUCTTMP)) {
        if (INFOSTRUCTTMP.line.find("#") != string::npos) {
            SaveClass.save(INFOSTRUCTTMP.line);
        }

        vector<string> gtVector = split(INFOSTRUCTTMP.lineVec.back(), ":");
        vector<string> formatVector = split(INFOSTRUCTTMP.FORMAT, ":");
        string gt;
        if (gtVector.size() > 0) {
            gt = gtVector[0];
        } else {
            gt = "0";
        }

        vector<string>::iterator covItera = find(formatVector.begin(), formatVector.end(), "COV");
        int covIndex = 0;
        if (covItera != formatVector.end()) {
            covIndex = distance(formatVector.begin(), covItera);
        } else {
            outInformations += INFOSTRUCTTMP.line + "\n";
            continue;
        }

        for (size_t i = 0; i < INFOSTRUCTTMP.lineVec.size()-1; i++) {
            if (i == 6) {
                outInformations += "PASS\t";
            } else {
                outInformations += INFOSTRUCTTMP.lineVec[i] + "\t";
            }
        }

        string siteCoverage = gtVector[covIndex];

        if (gt == "0") {
            outInformations += "\t0/0";
        } else {
            if (siteCoverage.find("0,") < siteCoverage.length()) {
                outInformations += "\t1/1";
            } else {
                outInformations += "\t0/1";
            }
        }

        for (size_t i = 1; i < gtVector.size(); i++) {
            outInformations += ":" + gtVector[i];
        }

        outInformations += "\n";

        if (outInformations.size() > bufferSize_) {
            SaveClass.save(outInformations);

            outInformations.clear();
        }
    }

    SaveClass.save(outInformations);

    evaluateFileName_ = outFileName;
}

// Evaluate the chromosomes as pool tasks (at most --threads at a time) and write their reports in chromosome order.
void VCFRecall::evaluate_calls()
{
    log_stream() << "Evaluating the genotype results ..." << endl;

    // ------ Report files, in the order of RecallResult::reportTexts (recall.true only with -m recall) ------
    static const array<string, 5> reportNames = {
        "recall.true.vcf.gz", "genotype.true.vcf.gz", "genotype.err.vcf.gz", "miscall.vcf.gz", "failcall.vcf.gz"
    };
    array<unique_ptr<SAVE>, 5> reportFiles;
    for (size_t i = mode_ == "recall" ? 0 : 1; i < reportNames.size(); i++) {
        reportFiles[i] = make_unique<SAVE>(reportNames[i], threads_);
    }

    deque<pair<size_t, future<RecallResult> > > tasks;  // chromosome tasks in chromosome order (each slot exists before its task)
    size_t nextChromosome = 0;
    try {
        while (true) {
            while (nextChromosome < chromosomes_.size() && tasks.size() < threads_) {
                const size_t i = nextChromosome++;
                tasks.emplace_back(i, future<RecallResult>());
                tasks.back().second = start_task(threads_, [this, i] { return evaluate_chromosome(chromosomes_[i]); });
            }
            if (tasks.empty()) break;

            // ------ Commit in chromosome order: reports, then lengths and ROC entries ------
            const size_t i = tasks.front().first;
            RecallResult result = tasks.front().second.get();
            tasks.pop_front();

            if (chromosomes_[i].truths.empty()) {
                warning_stream() << "'" << chromosomes_[i].name << "' is not in the true set.\n";
            }
            for (size_t r = 0; r < reportFiles.size(); r++) {
                if (reportFiles[r]) reportFiles[r]->save(result.reportTexts[r]);
            }

            total_.allLengths.insert(total_.allLengths.end(), result.allLengths.begin(), result.allLengths.end());
            total_.recallLengths.insert(total_.recallLengths.end(), result.recallLengths.begin(), result.recallLengths.end());
            total_.genotypeLengths.insert(total_.genotypeLengths.end(), result.genotypeLengths.begin(), result.genotypeLengths.end());
            total_.misCallLengths.insert(total_.misCallLengths.end(), result.misCallLengths.begin(), result.misCallLengths.end());
            for (const auto& [score, lengths] : result.rocCallMap) {
                total_.rocCallMap[score].insert(total_.rocCallMap[score].end(), lengths.begin(), lengths.end());
            }
            for (const auto& [score, lengths] : result.rocRecallMap) {
                total_.rocRecallMap[score].insert(total_.rocRecallMap[score].end(), lengths.begin(), lengths.end());
            }
            for (const auto& [score, lengths] : result.rocTruthMap) {
                total_.rocTruthMap[score].insert(total_.rocTruthMap[score].end(), lengths.begin(), lengths.end());
            }
        }
    } catch (...) {
        for (auto& task : tasks) {
            if (task.second.valid()) task.second.wait();
        }
        throw;
    }

    for (auto& file : reportFiles) {
        delete file.release();  // close here, so a write error is thrown (a unique_ptr destructor cannot throw)
    }
}

// Match the records of one chromosome and return its report text, lengths and ROC entries (a pool task: no I/O).
RecallResult VCFRecall::evaluate_chromosome(
    const RecallChromosome & chromosome
) const {
    RecallResult result;
    auto& [recallText, genotypeTrueText, genotypeErrText, misCallText, failCallText] = result.reportTexts;

    const auto [truthStatusVec, callStatusVec, callTruthsVec] = match_calls(chromosome.truths, chromosome.calls);
    const MatchStatus trueStatus = rocType_ == "recall" ? MATCHED : GENOTYPE_CORRECT;  // -r: what counts as true in the ROC tables

    // ------ Truth records: length bins, failcall, ROC entry at the score of their calls (-r recall: the highest, genotype: the lowest) ------
    const bool lowestScore = trueStatus == GENOTYPE_CORRECT;
    vector<float> truthScoreVec(chromosome.truths.size(), lowestScore ? numeric_limits<float>::infinity() : -numeric_limits<float>::infinity());
    for (size_t c = 0; c < chromosome.calls.size(); c++) {
        for (const uint32_t t : callTruthsVec[c]) {
            const float score = chromosome.calls[c].score;
            truthScoreVec[t] = lowestScore ? min(truthScoreVec[t], score) : max(truthScoreVec[t], score);
        }
    }
    for (size_t t = 0; t < chromosome.truths.size(); t++) {
        const RecallRecord& truth = chromosome.truths[t];
        result.allLengths.push_back(truth.svLength);
        if (truthStatusVec[t] == UNMATCHED) {
            failCallText += truth.line + "\n";
            continue;
        }
        result.recallLengths.push_back(truth.svLength);
        if (truthStatusVec[t] == GENOTYPE_CORRECT) {
            result.genotypeLengths.push_back(truth.svLength);
        }
        if (truthStatusVec[t] >= trueStatus) {
            result.rocTruthMap[truthScoreVec[t]].push_back(truth.svLength);
        }
    }

    // ------ Call records: ROC entry, then miscall or the call followed by each matched truth record ------
    for (size_t c = 0; c < chromosome.calls.size(); c++) {
        const RecallRecord& call = chromosome.calls[c];
        const MatchStatus status = callStatusVec[c];

        result.rocCallMap[call.score].push_back(call.svLength);
        if (status >= trueStatus) {
            result.rocRecallMap[call.score].push_back(call.svLength);
        }

        const string callText = to_string(call.svLength) + "\t" + call.line + "\n";
        if (status == UNMATCHED) {
            result.misCallLengths.push_back(call.svLength);
            misCallText += "call_length\t" + callText;
            continue;
        }

        string truthText;
        for (const uint32_t t : callTruthsVec[c]) {
            truthText += "true_length\t" + to_string(chromosome.truths[t].svLength) + "\t" + chromosome.truths[t].line + "\n";
        }
        if (mode_ == "recall") {
            recallText += "recall_length\t" + callText + truthText;
        }
        if (status == GENOTYPE_CORRECT) {
            genotypeTrueText += "recall_length\t" + callText + truthText;
        } else {
            genotypeErrText += "call_length\t" + callText + truthText;
        }
    }

    return result;
}

// Match the called alleles of one chromosome one to one, best pairs first; return each truth and call record's status and each call's truth records.
tuple<vector<MatchStatus>, vector<MatchStatus>, vector<vector<uint32_t> > > VCFRecall::match_calls(
    const vector<RecallRecord> & truths,
    const vector<RecallRecord> & calls
) const {
    // ------ Called alleles: distinct ALTs of the genotype that change something, with their copy numbers ------
    vector<uint32_t> truthLeftVec(truths.size(), 0);  // alleles of each record not yet matched with the same copy number
    vector<uint32_t> callLeftVec(calls.size(), 0);
    auto collect_alleles = [](const vector<RecallRecord>& records, vector<uint32_t>& leftVec) {
        vector<tuple<uint32_t, uint32_t, Allele> > alleleVec;  // (record, copies, allele) by record, then ALT index
        for (uint32_t r = 0; r < records.size(); r++) {
            vector<Allele> recordAlleleVec = make_alleles(records[r].pos, records[r].line);
            const vector<int>& gtVec = records[r].gtVec;
            for (const int gt : set<int>(gtVec.begin(), gtVec.end())) {
                if (gt == 0 || recordAlleleVec[gt - 1].kind == 'N') continue;
                alleleVec.emplace_back(r, count(gtVec.begin(), gtVec.end(), gt), std::move(recordAlleleVec[gt - 1]));
                leftVec[r]++;
            }
        }
        return alleleVec;
    };
    const auto truthAlleleVec = collect_alleles(truths, truthLeftVec);
    const auto callAlleleVec = collect_alleles(calls, callLeftVec);

    // ------ Candidate pairs: truth alleles whose change starts near the call allele's (genotype and gramtools: records at its POS only) ------
    vector<pair<uint32_t, uint32_t> > truthKeyVec;  // (change start, truth allele), sorted
    for (uint32_t t = 0; t < truthAlleleVec.size(); t++) {
        truthKeyVec.emplace_back(get<2>(truthAlleleVec[t]).start, t);
    }
    sort(truthKeyVec.begin(), truthKeyVec.end());

    vector<tuple<double, uint32_t, uint32_t, uint32_t, uint32_t> > pairVec;  // (-score, start distance, end distance, truth allele, call allele)
    for (uint32_t c = 0; c < callAlleleVec.size(); c++) {
        const auto& [callRecord, callCopies, callAllele] = callAlleleVec[c];
        const uint64_t window = callAllele.window(match_);
        auto keyIter = lower_bound(truthKeyVec.begin(), truthKeyVec.end(), make_pair(static_cast<uint32_t>(callAllele.start > window ? callAllele.start - window : 0), 0u));
        for (; keyIter != truthKeyVec.end() && keyIter->first <= callAllele.start + window; ++keyIter) {
            const auto& [truthRecord, truthCopies, truthAllele] = truthAlleleVec[keyIter->second];
            if (mode_ != "recall" && truths[truthRecord].pos != calls[callRecord].pos) continue;
            const double score = match_alleles(truthAllele, callAllele, match_);
            if (score > 0) {
                pairVec.emplace_back(-score, max(truthAllele.start, callAllele.start) - min(truthAllele.start, callAllele.start),
                    max(truthAllele.end, callAllele.end) - min(truthAllele.end, callAllele.end), keyIter->second, c);
            }
        }
    }
    sort(pairVec.begin(), pairVec.end());  // best score, then nearest start and end, then truth and call order

    // ------ Greedy: take a pair when both alleles are still free ------
    vector<MatchStatus> truthStatusVec(truths.size(), UNMATCHED);
    vector<MatchStatus> callStatusVec(calls.size(), UNMATCHED);
    vector<vector<uint32_t> > callTruthsVec(calls.size());
    vector<vector<uint32_t> > truthCallsVec(truths.size());
    vector<bool> truthUsedVec(truthAlleleVec.size(), false);
    vector<bool> callUsedVec(callAlleleVec.size(), false);
    for (const auto& [negScore, startDistance, endDistance, t, c] : pairVec) {
        if (truthUsedVec[t] || callUsedVec[c]) continue;
        truthUsedVec[t] = callUsedVec[c] = true;

        const auto& [truthRecord, truthCopies, truthAllele] = truthAlleleVec[t];
        const auto& [callRecord, callCopies, callAllele] = callAlleleVec[c];
        truthStatusVec[truthRecord] = max(truthStatusVec[truthRecord], MATCHED);
        callStatusVec[callRecord] = max(callStatusVec[callRecord], MATCHED);
        if (truthCopies == callCopies) {
            truthLeftVec[truthRecord]--;
            callLeftVec[callRecord]--;
        }
        callTruthsVec[callRecord].push_back(truthRecord);
        truthCallsVec[truthRecord].push_back(callRecord);
    }

    // ------ Genotype correct: every allele of the record and of the records it matched paired with the same copy number ------
    auto settle = [](vector<MatchStatus>& statusVec, const vector<uint32_t>& leftVec, const vector<vector<uint32_t> >& otherVec, const vector<uint32_t>& otherLeftVec) {
        for (size_t r = 0; r < statusVec.size(); r++) {
            if (statusVec[r] == MATCHED && leftVec[r] == 0
                && all_of(otherVec[r].begin(), otherVec[r].end(), [&](uint32_t o) { return otherLeftVec[o] == 0; })) {
                statusVec[r] = GENOTYPE_CORRECT;
            }
        }
    };
    settle(truthStatusVec, truthLeftVec, truthCallsVec, callLeftVec);
    settle(callStatusVec, callLeftVec, callTruthsVec, truthLeftVec);
    for (auto& truthIdxVec : callTruthsVec) {
        sort(truthIdxVec.begin(), truthIdxVec.end());
        truthIdxVec.erase(unique(truthIdxVec.begin(), truthIdxVec.end()), truthIdxVec.end());
    }

    return {truthStatusVec, callStatusVec, callTruthsVec};
}

// Return the genotype of one sample (0 = last column) as integers; '.' counts as 0, unparsable genotypes become {0, 0}.
vector<int> VCFRecall::get_gt(
    const vector<string> & lineVec,
    int sampleIdx
) const {
    vector <int> gtVec;

    vector<string> formatVec = split(lineVec[8], ":");

    uint32_t gtIndex = distance(formatVec.begin(), find(formatVec.begin(), formatVec.end(), "GT"));

    if (gtIndex == formatVec.size()) {
        warning_stream() << "No [GT] information in FORMAT, replace with 0|0 -> " << lineVec[0] << ":" << lineVec[1] << endl;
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
            warning_stream() << "Genotype does not contain '\\' or '|', replace with 0|0 -> " << lineVec[0] << ":" << lineVec[1] << endl;
            gtVec = {0, 0};
            return gtVec;
        }

        auto splitResult = split(gt, splitStr);
        for (auto it : splitResult) {
            if (it == ".") {
                it = "0";
            }
            size_t used = 0;
            int allele = 0;
            try {
                allele = stoi(it, &used);
            } catch (const std::exception&) {
                used = 0;
            }
            if (used == 0 || used != it.size()) {
                warning_stream() << "unreadable genotype, replaced with {0,0} -> " << lineVec[0] << ":" << lineVec[1] << " " << it << endl;
                gtVec = {0, 0};
                return gtVec;
            }
            gtVec.push_back(allele);
        }
    }

    return gtVec;
}

// Return the ROC score of a record from the -s field (0 without -s); throw if the field is missing or not a finite number.
float VCFRecall::get_roc(
    const VCFINFOSTRUCT& INFOSTRUCTTMP
)
{
    if (rocKeyVec_.size() < 2) {
        return 0.0;
    }

    // ------ The value: the sample column at the FORMAT key, or the INFO entry "<key>=" ------
    string value;
    bool found = false;
    if (rocColNum_ == 8) {
        const vector<string> keyVec = split(INFOSTRUCTTMP.FORMAT, ":");
        const vector<string> sampleVec = split(INFOSTRUCTTMP.lineVec.back(), ":");
        const size_t rocIndex = find(keyVec.begin(), keyVec.end(), rocKeyVec_[1]) - keyVec.begin();
        found = rocIndex < keyVec.size();
        if (found && rocIndex >= sampleVec.size()) {
            throw runtime_error(rocKeyVec_[1] + " not in the sample column -> " + INFOSTRUCTTMP.line);
        }
        if (found) value = sampleVec[rocIndex];
    } else {
        const string prefix = rocKeyVec_[1] + "=";
        for (const string& entry : split(INFOSTRUCTTMP.INFO, ";")) {
            if (entry.compare(0, prefix.size(), prefix) == 0) {
                value = entry.substr(prefix.size());
                found = true;
                break;
            }
        }
    }
    if (!found) {
        throw runtime_error(rocKeyVec_[1] + " not in " + rocKeyVec_[0] + " column -> " + INFOSTRUCTTMP.line);
    }

    size_t used = 0;
    float score = 0;
    try {
        score = stof(value, &used);
    } catch (const std::exception&) {
        used = 0;
    }
    if (used == 0 || used != value.size() || !isfinite(score)) {
        throw runtime_error(rocKeyVec_[0] + "." + rocKeyVec_[1] + " is not a finite number -> " + INFOSTRUCTTMP.line);
    }
    return score;
}

// Count the lengths falling into each length bin.
vector<int64_t> VCFRecall::count_num(
    const vector<int64_t> & length_list
) {
    vector<int64_t> out_length;
    for (size_t i = 0; i < lengthVec_.size(); i++) {
        int64_t x1 = std::stoll(split(lengthVec_[i], "/")[0]);
        int64_t x2 = std::stoll(split(lengthVec_[i], "/")[1]);

        vector<int64_t>::size_type result = count_if(length_list.begin(), length_list.end(), f_mod_r(x1, x2));

        out_length.push_back(result);
    }
    return out_length;
}

// Write vcf_evulate.out (overwritten): truth counts (all, recall, genotype_recall) and call misses in total, per length bin and for SVs.
void VCFRecall::save_summary()
{
    ofstream outFile("vcf_evulate.out", ios::out);

    // Write one block of counts.
    auto save_block = [&outFile](const string& title, int64_t genotype_recall, int64_t recall, int64_t mis_call, int64_t all) {
        outFile << title << ":\n"
                << "genotype_recall:" << genotype_recall
                << "\nmisgenotype_call:" << recall - genotype_recall
                << "\nrecall:" << recall
                << "\nmis_call:" << mis_call
                << "\ncall:" << recall + mis_call
                << "\nfail_call:" << all - recall
                << "\nall:" << all
                << "\n\n";
    };

    int64_t genotype_recall = total_.genotypeLengths.size();
    int64_t recall = total_.recallLengths.size();
    int64_t mis_call = total_.misCallLengths.size();
    int64_t all = total_.allLengths.size();
    save_block("snp+indel+sv", genotype_recall, recall, mis_call, all);

    // ------ Length bins; the SV counts leave out -49/-20 to 20/49 ------
    const vector<int64_t> genotypeNumVec = count_num(total_.genotypeLengths);
    const vector<int64_t> recallNumVec = count_num(total_.recallLengths);
    const vector<int64_t> misCallNumVec = count_num(total_.misCallLengths);
    const vector<int64_t> allNumVec = count_num(total_.allLengths);

    outFile << "length/length: genotype_recall/misgenotype_call/recall/mis_call/call/fail_call/all\n";

    for (size_t i = 0; i < lengthVec_.size(); i++) {
        outFile << lengthVec_[i] << ": "
                << genotypeNumVec[i] << "/"
                << recallNumVec[i] - genotypeNumVec[i] << "/"
                << recallNumVec[i] << "/"
                << misCallNumVec[i] << "/"
                << recallNumVec[i] + misCallNumVec[i] << "/"
                << allNumVec[i] - recallNumVec[i] << "/"
                << allNumVec[i] << endl;

        if (10 <= i && i <= 14) {
            genotype_recall -= genotypeNumVec[i];
            recall -= recallNumVec[i];
            mis_call -= misCallNumVec[i];
            all -= allNumVec[i];
        }
    }

    outFile << "\n";
    save_block("sv", genotype_recall, recall, mis_call, all);

    outFile.close();
    if (!outFile) throw runtime_error("Cannot write 'vcf_evulate.out'.");
}

// Write the cumulative ROC tables (all, SNP, indel, deletion, insertion) from the highest call score down: recall from truth records, precision from calls.
void VCFRecall::write_roc_tables()
{
    const int64_t svSize = SV_SIZE;
    const vector<pair<string, function<bool(int64_t)> > > tableVec = {
        {"weight.all.table", [](int64_t) { return true; }},
        {"weight.snp.table", [](int64_t length) { return length == 0; }},
        {"weight.indel.table", [svSize](int64_t length) { return length > -svSize && length < svSize && length != 0; }},
        {"weight.del.table", [svSize](int64_t length) { return length <= -svSize; }},
        {"weight.ins.table", [svSize](int64_t length) { return length >= svSize; }}
    };
    auto count_class = [](const map<float, vector<int64_t> >& rocMap, float score, const function<bool(int64_t)>& inClass) {
        const auto iter = rocMap.find(score);
        return iter == rocMap.end() ? int64_t(0) : int64_t(count_if(iter->second.begin(), iter->second.end(), inClass));
    };

    for (const auto& [fileName, inClass] : tableVec) {
        string outRoc = rocType_ + "." + rocKey_ + "\tTrue positives\tFalse positives\tTrue negatives\tFalse negatives\trecall\tprecision\tF-score\n";
        const int64_t allTruePositives = count_if(total_.allLengths.begin(), total_.allLengths.end(), inClass);
        int64_t truePositives = 0;  // truth records matched by a call at or above the score
        int64_t callTruePositives = 0;  // such calls
        int64_t falsePositives = 0;
        const int64_t trueNegatives = 0;

        for (auto iter = total_.rocCallMap.rbegin(); iter != total_.rocCallMap.rend(); ++iter) {
            const int64_t callNum = count_class(total_.rocCallMap, iter->first, inClass);
            const int64_t callTrueNum = count_class(total_.rocRecallMap, iter->first, inClass);
            const int64_t truthTrueNum = count_class(total_.rocTruthMap, iter->first, inClass);
            truePositives += truthTrueNum;
            callTruePositives += callTrueNum;
            falsePositives += callNum - callTrueNum;
            if (callNum == 0 && truthTrueNum == 0) continue;

            const int64_t falseNegatives = allTruePositives - truePositives;
            const float recall = allTruePositives > 0 ? (float)truePositives / allTruePositives : 0;
            const float precision = callTruePositives + falsePositives > 0 ? (float)callTruePositives / (callTruePositives + falsePositives) : 0;
            const float Fscore = recall + precision > 0 ? 2 * recall * precision / (recall + precision) : 0;

            outRoc += to_string(iter->first) + "\t"
                    + to_string(truePositives) + "\t"
                    + to_string(falsePositives) + "\t"
                    + to_string(trueNegatives) + "\t"
                    + to_string(falseNegatives) + "\t"
                    + to_string(recall) + "\t"
                    + to_string(precision) + "\t"
                    + to_string(Fscore) + "\n";
        }

        ofstream outFile(fileName, ios::out);
        outFile << outRoc;
        outFile.close();
        if (!outFile) throw runtime_error("Cannot write '" + fileName + "'.");
    }
}
