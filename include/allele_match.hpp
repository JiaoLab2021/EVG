#pragma once

#include <algorithm>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

inline constexpr uint32_t SV_SIZE = 50;  // smallest SV: shorter alleles must give the same sequence
inline constexpr double MAX_MATCH_SCORE = 3.0;  // match_alleles of the same variant: identity + size ratio + overlap
inline constexpr uint32_t SIMILARITY_SCALE = 10000;  // MatchOptions similarities are in 1/10000

// Allele matching settings (merge/recall -H; the defaults follow truvari).
struct MatchOptions {
    uint32_t smallDistance = 10;  // small alleles: largest distance of the change starts
    uint32_t svDistance = 200;  // SVs: largest distance of the starts and of the ends
    uint32_t sizeSimilarity = 7000;  // SVs: smallest size ratio
    uint32_t seqSimilarity = 7000;  // SVs: smallest sequence identity of each side (REF, ALT)
    uint32_t maxSeqLength = 50000;  // SV sides longer than this are compared by size only
};

// One ALT allele of a VCF record and its change: the record's REF and ALT without their common suffix, then common prefix.
struct Allele {
    uint32_t pos = 0;  // 0-based start of the record's REF
    std::string ref;  // record REF (upper case)
    std::string alt;  // record ALT (upper case); for a symbolic ALT the tag
    uint32_t start = 0;  // 0-based position of the first changed REF base
    uint32_t end = 0;  // one past the last changed REF base
    uint32_t size = 0;  // length change; equal lengths: changed REF bases
    char kind = 'N';  // 'S' SNP, 'I' longer ALT, 'D' longer REF, 'B' equal lengths (MNP, inversion), 'N' no change (ALT = REF or *)
    bool symbolic = false;  // <INS>, <DEL>, <DUP>, <INV> or a breakend: kind from the tag, size from SVSIZE= (make_alleles: or SVLEN/END), no sequence

    std::string_view changed_ref() const { return std::string_view(ref).substr(start - pos, end - start); }
    std::string_view changed_alt() const { return std::string_view(alt).substr(start - pos, alt.size() + end - start - ref.size()); }
    uint32_t window(const MatchOptions& o) const {  // start distance searched: small unless the allele can also match an SV
        const bool small = !symbolic && uint64_t(SIMILARITY_SCALE) * size < uint64_t(SV_SIZE) * o.sizeSimilarity;
        return small ? o.smallDistance : std::max(o.smallDistance, o.svDistance);
    }
};

Allele make_allele(uint32_t pos, std::string_view ref, std::string_view alt);

std::vector<Allele> make_alleles(uint32_t pos, std::string_view line);

double match_alleles(const Allele& a, const Allele& b, const MatchOptions& o);

int64_t largest_length_change(const std::vector<Allele>& alleleVec, const std::vector<int>& gtVec);
