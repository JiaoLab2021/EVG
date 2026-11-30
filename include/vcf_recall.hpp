#pragma once

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <vector>

#include "allele_match.hpp"
#include "vcf_open.hpp"

using namespace std;

// Match status of a truth or call record.
enum MatchStatus : uint8_t { UNMATCHED, MATCHED, GENOTYPE_CORRECT };

// A truth or call record kept for matching.
struct RecallRecord
{
    uint32_t pos;  // POS
    int64_t svLength;  // length change of the largest called allele (length bins)
    float score;  // ROC score (calls)
    vector<int> gtVec;  // genotype of the evaluated (last) sample
    string line;  // columns 1-9 and the evaluated sample column
};

// The truth and call records of one chromosome, each in input order.
struct RecallChromosome
{
    string name;
    vector<RecallRecord> truths;
    vector<RecallRecord> calls;
};

// What chromosomes add to the reports, vcf_evulate.out and the ROC tables: one chromosome, or the total (without report text).
struct RecallResult
{
    array<string, 5> reportTexts;  // recall.true, genotype.true, genotype.err, miscall, failcall
    vector<int64_t> allLengths;  // every truth record
    vector<int64_t> recallLengths;  // truth records with a matched allele
    vector<int64_t> genotypeLengths;  // genotype-correct truth records
    vector<int64_t> misCallLengths;  // call records without a matched allele
    map<float, vector<int64_t> > rocCallMap;  // map<score, vector<length> > of all calls
    map<float, vector<int64_t> > rocRecallMap;  // map<score, vector<length> > of the calls counted as true (-r)
    map<float, vector<int64_t> > rocTruthMap;  // map<score of its calls (-r recall: best, genotype: lowest), vector<length> > of the truth records counted as true (-r)
};

// True if a length lies in [d1, d2].
class f_mod_r
{
private:
    int64_t dv1;
    int64_t dv2;

public:
    f_mod_r(int64_t d1 = 1, int64_t d2 = 2) : dv1(d1), dv2(d2) {}

    bool operator() (int64_t x) {return  dv1 <= x && x <= dv2;}
};

// Compare the calls of a genotyped VCF with a truth VCF and write evaluation tables.
class VCFRecall
{
private:
    string trueVCFFileName_;
    string evaluateFileName_;
    string mode_;  // -m: recall, genotype or gramtools
    string rocKey_;
    string rocType_;
    MatchOptions match_;
    uint32_t threads_;

    int rocColNum_;
    vector<string> rocKeyVec_;

    vector<string> lengthVec_;

    static const int32_t bufferSize_ = 10 * 1024 * 1024;

    vector<RecallChromosome> chromosomes_;  // in first-seen order: truth, then call-only chromosomes
    RecallResult total_;  // sum over the chromosomes

    RecallResult evaluate_chromosome(
        const RecallChromosome & chromosome
    ) const;

    tuple<vector<MatchStatus>, vector<MatchStatus>, vector<vector<uint32_t> > > match_calls(
        const vector<RecallRecord> & truths,
        const vector<RecallRecord> & calls
    ) const;

    vector<int> get_gt(
        const vector<string> & informationsVec,
        int sampleIdx = 0
    ) const;

    float get_roc(
        const VCFINFOSTRUCT& INFOSTRUCTTMP
    );

    vector<int64_t> count_num(
        const vector<int64_t> & length_list
    );

public:
    VCFRecall(
        const string& trueVCFFileName,
        const string& evaluateFileName,
        const string& mode,
        const string& rocKey,
        const string& rocType,
        const MatchOptions& match,
        uint32_t threads
    );

    void convert_gramtools();

    void build_indexes();

    void evaluate_calls();

    void save_summary();

    void write_roc_tables();
};
