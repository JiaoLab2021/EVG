#pragma once

#include <cmath>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "allele_match.hpp"
#include "save.hpp"
#include "strip_split_join.hpp"
#include "vcf_open.hpp"

using namespace std;

// One called ALT of a tool matched to an ALT of a population record.
struct AllelePair {
    uint32_t pos;  // POS of the population record
    int alt;  // population ALT index (1-based)
    size_t call;  // index of the called ALT
    double score;  // match_alleles score
    uint32_t distance;  // distance of the two change starts
    uint32_t posDistance;  // distance of the two record POS
};

// One tool's call placed at a population site.
struct SiteCall {
    float depth = 0;  // total depth of the call
    vector<int> gtVec;  // population allele of each haplotype
    double score = 0;  // mean match score of the alleles placed here
    uint64_t distance = 0;  // summed distance of their change starts
    uint32_t size = 0;  // largest length change of the alleles placed here
};

// Index of the population VCF and the placed tool calls.
struct baseVcfStruct {
    string headInfo;

    map<string, vector<tuple<uint32_t, uint32_t, int> > > alleleStartMap;  // map<chromosome, sorted vector<(change start, POS, ALT index)> >

    vector<string> sampleNameVec;
    size_t columnNum = 0;  // columns of the #CHROM line

    unordered_map<string, unordered_map<uint32_t, tuple<string, vector<string> > > > BaseInfoTupMap;  // map<chromosome, map<POS, tuple<vcfInfo, vector<gt> > > >

    map<string, map<uint32_t, map<string, SiteCall> > > siteCallMap;  // map<chromosome, map<POS, map<software, call> > >

    map<string, tuple<float, float, float>> depthMap;  // map<software, tuple<mean, variance, sd> >
};

// Index of the calls of one tool, per chromosome.
struct softwareVcfStruct {
    string software;  // the NAME of -i NAME=FILE, else headerTool
    string headerTool;  // tool identified from the header ("" if none)

    map<string, vector<uint32_t> > posMap;  // map<chromosome, vector<POS> >
    map<string, vector<vector<int> > > gtVecMap;  // map<chromosome, vector<vector<genotype> > >
    map<string, vector<float> > callDepthMap;  // map<chromosome, vector<total depth> >
    map<string, string> alleleTextMap;  // map<chromosome, VCF columns 1-8 of every call with only REF, the called ALTs and a symbolic call's INFO>
    map<string, vector<size_t> > alleleEndMap;  // map<chromosome, vector<end of each call's text in alleleTextMap> >

    vector<float> depthVec;  // total depth of every record (depth statistics)

    int sampleIdx = 0;  // column of the sample in the tool VCF
    size_t emptyNum = 0;  // records whose genotype has no ALT
    tuple<float, float, float> depthStats;  // tuple<mean, variance, sd> of depthVec
};

// Merge the calls of several genome graph tools for one sample on the sites of the population VCF.
class VCFMerge
{
private:
    string trueVcf_;

    vector<pair<string, string> > inputVec_;  // (NAME or "", FILE) of the tool VCFs in command-line order

    string sampleName_;

    MatchOptions match_;

    uint32_t threads_;

    size_t softwareNum_ = 0;
    bool paragraphInputBool_ = false;

    map<string, map<int, string > > outChrStartInfoMap_;  // map<chromosome, map<POS, vcfInfo> >

    baseVcfStruct mergeVcfStruct_;

    uint32_t mostSimilarSampleIdx_ = 0;

    Outcome<baseVcfStruct> build_basefile_index() const;

    void index_base_header(const VCFINFOSTRUCT & INFOSTRUCTTMP, baseVcfStruct & index) const;

    void index_base_record(const VCFINFOSTRUCT & INFOSTRUCTTMP, baseVcfStruct & index) const;

    vector<string> get_gt_all(
        const vector<string> & lineVec
    ) const;

    Outcome<softwareVcfStruct> build_softwarefile_index(
        const string & vcfFileName,
        const string & software
    ) const;

    void index_software_header(const VCFINFOSTRUCT & INFOSTRUCTTMP, softwareVcfStruct & softvcfStructure) const;

    void index_software_record(const VCFINFOSTRUCT & INFOSTRUCTTMP, softwareVcfStruct & softvcfStructure) const;

    float get_depth(const vector<string> & informationsVec, const uint32_t& sampleIdx) const;

    vector<int> get_gt_sample(const vector<string> & informationsVec, uint32_t sampleIdx) const;

    void merge_tool_calls(
        softwareVcfStruct & softvcfStructure
    );

    vector<AllelePair> pair_call_alleles(
        const string & chromosome,
        const vector<pair<int, Allele> > & callAlleleVec,
        bool sameChangeOnly
    ) const;

    string filter_rule(
        const vector<vector<int> > & gtAllVec,
        const vector<string> & softwareVec,
        const vector<float> & depthNorVec,
        uint32_t pos,
        const string & vcfInfo
    ) const;

    tuple<float, float, float> cal_var_sd(const vector<float>& data) const;
public:
    string mMode;
    string mOutputFileName;

    VCFMerge(
        const string& trueVcf,
        const vector<pair<string, string> >& inputVec,
        const string& sampleName,
        const string& mode,
        const string& outputFileName,
        const MatchOptions& match,
        uint32_t threads
    );

    void run_index_merge();

    bool vcf_merge_filter(bool secondBool = false);

    void result_save();

    void extract_directory_FileName(const std::string& path, std::string& directory, std::string& fileName);
};
