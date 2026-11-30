#include "../include/vcf_open.hpp"

#include <functional>
#include <stdexcept>

#include "../include/logger.hpp"
#include "../include/vcf_sort.hpp"

using namespace std;

namespace {

// Split a GT value into its allele tokens at every '/' and '|'.
vector<string> split_alleles(const string & gtTxt) {
    vector<string> alleles;
    string allele;
    for (const char c : gtTxt) {
        if (c == '/' || c == '|') {
            alleles.push_back(allele);
            allele.clear();
        } else {
            allele += c;
        }
    }
    alleles.push_back(allele);
    return alleles;
}

// Return true if every allele of a GT value is '.' (any ploidy).
bool is_missing_gt(const string & gtTxt) {
    for (const auto& allele : split_alleles(gtTxt)) {
        if (allele != ".") {
            return false;
        }
    }
    return true;
}

}

// Open a plain, gzip or BGZF VCF file; throw if it cannot be opened.
VCFFile::VCFFile(
    const string & vcfFileName,
    uint32_t threads
) : TextFile(vcfFileName, threads) {}

// Fill INFOSTRUCTTMP from one record line, reusing its strings: lines containing '#' keep only line and lineVec; other lines need at least 9 columns.
void VCFFile::parse_record(
    string_view line,
    VCFINFOSTRUCT & INFOSTRUCTTMP
) const {
    if (line.find('#') != string_view::npos) {
        INFOSTRUCTTMP.clear();
        INFOSTRUCTTMP.line.assign(line.data(), line.size());
        split(INFOSTRUCTTMP.line, "\t", INFOSTRUCTTMP.lineVec);
        return;
    }

    INFOSTRUCTTMP.line.assign(line.data(), line.size());
    split(INFOSTRUCTTMP.line, "\t", INFOSTRUCTTMP.lineVec);

    if (INFOSTRUCTTMP.lineVec.size() < 9) {
        throw runtime_error("'" + fileName_ + "' -> The number of vcf columns is less than 9.\n" + INFOSTRUCTTMP.line);
    }

    INFOSTRUCTTMP.CHROM = INFOSTRUCTTMP.lineVec[0];
    INFOSTRUCTTMP.POS = stoul(INFOSTRUCTTMP.lineVec[1]);
    INFOSTRUCTTMP.ID = INFOSTRUCTTMP.lineVec[2];
    INFOSTRUCTTMP.REF = INFOSTRUCTTMP.lineVec[3];
    INFOSTRUCTTMP.ALT = INFOSTRUCTTMP.lineVec[4];
    split(INFOSTRUCTTMP.ALT, ",", INFOSTRUCTTMP.ALTVec);

    if (isdigit(INFOSTRUCTTMP.lineVec[5][0])) {
        INFOSTRUCTTMP.QUAL = stod(INFOSTRUCTTMP.lineVec[5]);
    } else {
        INFOSTRUCTTMP.QUAL = 0.0;
    }

    INFOSTRUCTTMP.FILTER = INFOSTRUCTTMP.lineVec[6];
    INFOSTRUCTTMP.INFO = INFOSTRUCTTMP.lineVec[7];
    INFOSTRUCTTMP.FORMAT = INFOSTRUCTTMP.lineVec[8];

    INFOSTRUCTTMP.LEN = INFOSTRUCTTMP.REF.size();
    INFOSTRUCTTMP.END = INFOSTRUCTTMP.POS + INFOSTRUCTTMP.LEN - 1;
}

// Classify a record as SNP, InDel, Inversion, Duplication, Deletion, Insertion or Other from its allele lengths.
string VCFFile::get_TYPE(
    const uint32_t & refLen,
    const vector<string> & ALTVec
) {
    uint32_t qryLen = 0;
    for (const auto& it1 : ALTVec) {
        uint32_t qryLenTmp = it1.size();
        qryLen = max(qryLen, qryLenTmp);
    }

    int32_t svLen = qryLen - refLen;
    double lengthRatio = qryLen / float(refLen);

    if (svLen == 0 && refLen == 1 && qryLen == 1) {
        return "SNP";
    } else if (svLen <= 49 && svLen >= -49 && refLen <= 49 && qryLen <= 49) {
        return "InDel";
    } else if (svLen >= -2 && svLen <= 2 && refLen > 49 && qryLen > 49) {
        return "Inversion";
    } else if (lengthRatio >= 1.8 && lengthRatio <= 2.2 && refLen > 49 && qryLen > 49) {
        return "Duplication";
    } else if (svLen < 0) {
        return "Deletion";
    } else if (svLen > 0) {
        return "Insertion";
    } else {
        return "Other";
    }
}

// Return the genotype alleles of every sample ('.' read as '0') and the number of missing samples (all alleles '.', or no GT field).
tuple<unordered_map<int, vector<string> >, uint32_t> VCFFile::get_gt(
    const vector<string> & lineTmpVec
) {
    unordered_map<int, vector<string> > GTVecMap;
    uint32_t misSampleNum = 0;

    vector<string> formatVec = split(lineTmpVec[8], ":");

    uint32_t gtIndex = distance(formatVec.begin(), find(formatVec.begin(), formatVec.end(), "GT"));

    if (gtIndex == formatVec.size()) {
        warning_stream() << "no [GT] information in FORMAT -> " << lineTmpVec[0] << ":" << lineTmpVec[1] << endl;
        for (size_t i = 9; i < lineTmpVec.size(); i++) {
            GTVecMap[i - 9] = {"0", "0"};
            misSampleNum++;
        }
    } else {
        string GTString;

        for (size_t i = 9; i < lineTmpVec.size(); i++) {
            GTString = sample_gt(lineTmpVec, i, gtIndex);

            if (is_missing_gt(GTString)) {
                misSampleNum++;
            }

            vector<string> GTVec = gt_split(GTString);
            GTVecMap[i - 9] = GTVec;
        }
    }

    return tuple(GTVecMap, misSampleNum);
}

// Split a genotype into alleles, replacing '.' with '0'; throw if it is not a number or separated by '/' or '|'.
vector<string> VCFFile::gt_split(
    string & gtTxt
) {
    vector<string> gtVecTmp;

    std::replace(gtTxt.begin(), gtTxt.end(), '.', '0');

    if (gtTxt.find("/") != string::npos) {
        gtVecTmp = split(gtTxt, "/");
    } else if (gtTxt.find("|") != string::npos) {
        gtVecTmp = split(gtTxt, "|");
    } else {
        try {
            warning_stream() << "sample has only one genotype, attempting to correct to diploid -> " << gtTxt << endl;
            stoul(gtTxt);
            gtVecTmp.push_back(gtTxt);
        } catch (const std::logic_error&) {  // invalid_argument or out_of_range
            throw runtime_error("GT is not separated by '/' or '|' -> " + gtTxt);
        }
    }

    return gtVecTmp;
}

// Return the GT value (field gtIndex) of a sample column; throw if the column is missing or has fewer fields.
string VCFFile::sample_gt(
    const vector<string> & lineVec,
    size_t column,
    uint32_t gtIndex
) {
    if (column >= lineVec.size()) {
        throw runtime_error("The sample column is missing -> " + lineVec[0] + " " + lineVec[1]);
    }
    vector<string> fields = split(lineVec[column], ":");
    if (gtIndex >= fields.size()) {
        throw runtime_error("The sample column has no genotype (GT) field -> " + lineVec[0] + " " + lineVec[1] + " " + lineVec[column]);
    }
    return std::move(fields[gtIndex]);
}

// Return the minor allele frequency among called alleles (second-largest allele count / called alleles, 0 with one allele) and the missing rate (missing samples / samples).
tuple<double, double> VCFFile::calculate(
    const vector<string> & lineVec,
    uint32_t misSampleNum
) {
    double MAFTMP = 0;
    double MISSRATETMP;

    uint32_t sampleNum = lineVec.size() - 9;

    vector<string> formatVec = split(lineVec[8], ":");
    uint32_t gtIndex = distance(formatVec.begin(), find(formatVec.begin(), formatVec.end(), "GT"));

    map<string, uint32_t> alleleCountMap;
    uint32_t calledAlleleNum = 0;
    if (gtIndex < formatVec.size()) {
        for (size_t i = 9; i < lineVec.size(); i++) {
            for (const auto& allele : split_alleles(sample_gt(lineVec, i, gtIndex))) {
                if (allele == ".") {
                    continue;
                }
                alleleCountMap[allele]++;
                calledAlleleNum++;
            }
        }
    }

    vector<uint32_t> alleleCountVec;
    for (const auto& it1 : alleleCountMap) {
        alleleCountVec.push_back(it1.second);
    }
    sort(alleleCountVec.begin(), alleleCountVec.end(), greater<uint32_t>());

    if (alleleCountVec.size() > 1) {
        MAFTMP = alleleCountVec[1]/(double)calledAlleleNum;
    }

    MISSRATETMP = misSampleNum/(double)sampleNum;

    return make_tuple(MAFTMP, MISSRATETMP);
}

// Throw if the records of a VCF file are not sorted by position within each chromosome (the order rule of SortedIndexPass).
void check_vcf_sort(const string & inputVcf)
{
    SortedIndexPass pass(inputVcf);
    try {
        VCFINFOSTRUCT INFOSTRUCTTMP;
        VCFOPEN VCFOPENCLASS(inputVcf);

        while (VCFOPENCLASS.read(INFOSTRUCTTMP)) {
            if (INFOSTRUCTTMP.line.find("#") != string::npos) {
                continue;
            }
            pass.check_order(INFOSTRUCTTMP);
        }
    } catch (...) {
        pass.fail<bool>(current_exception()).get();
    }
    pass.finish(true).get();
}
