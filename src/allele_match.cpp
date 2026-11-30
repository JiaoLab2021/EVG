#include "../include/allele_match.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstdlib>
#include <vector>

using namespace std;

namespace {

uint32_t banded_distance(string_view a, string_view b, uint32_t band) {
    const uint32_t outside = band + 1;
    vector<uint32_t> prev(b.size() + 2, outside);
    vector<uint32_t> cur(b.size() + 2, outside);
    for (size_t j = 0; j <= min<size_t>(b.size(), band); j++) prev[j] = j;
    for (size_t i = 1; i <= a.size(); i++) {
        const size_t lo = i > band ? i - band : 0;
        const size_t hi = min<size_t>(b.size(), i + band);
        uint32_t rowMin = outside;
        if (lo > 0) cur[lo - 1] = outside;
        for (size_t j = lo; j <= hi; j++) {
            uint32_t value = j == 0 ? i : min(prev[j - 1] + (a[i - 1] != b[j - 1]), cur[j - 1] + 1);
            value = min({value, prev[j] + 1, outside});
            cur[j] = value;
            rowMin = min(rowMin, value);
        }
        cur[hi + 1] = outside;
        if (rowMin == outside) return outside;
        swap(prev, cur);
    }
    return prev[b.size()];
}

uint32_t myers_distance(string_view a, string_view b) {
    // ------ Rows of a holding each byte, per 64-row block ------
    const size_t blocks = (a.size() + 63) / 64;
    vector<uint64_t> peq(256 * blocks, 0);
    for (size_t i = 0; i < a.size(); i++) {
        peq[static_cast<unsigned char>(a[i]) * blocks + i / 64] |= 1ULL << (i % 64);
    }

    // ------ One column per byte of b: vertical deltas of each block, horizontal delta carried to the next block ------
    vector<uint64_t> pv(blocks, ~0ULL);
    vector<uint64_t> mv(blocks, 0);
    const uint64_t lastRow = 1ULL << ((a.size() - 1) % 64);
    int64_t score = a.size();
    for (const char base : b) {
        const uint64_t* eqVec = &peq[static_cast<unsigned char>(base) * blocks];
        int carry = 1;
        for (size_t k = 0; k < blocks; k++) {
            uint64_t eq = eqVec[k];
            const uint64_t xv = eq | mv[k];
            if (carry < 0) eq |= 1;
            const uint64_t xh = (((eq & pv[k]) + pv[k]) ^ pv[k]) | eq;
            uint64_t ph = mv[k] | ~(xh | pv[k]);
            uint64_t mh = pv[k] & xh;
            const uint64_t top = k + 1 == blocks ? lastRow : 1ULL << 63;
            const int out = (ph & top) ? 1 : (mh & top) ? -1 : 0;
            ph <<= 1;
            mh <<= 1;
            if (carry < 0) {
                mh |= 1;
            } else if (carry > 0) {
                ph |= 1;
            }
            pv[k] = mh | ~(xv | ph);
            mv[k] = ph & xv;
            carry = out;
        }
        score += carry;
    }
    return static_cast<uint32_t>(score);
}

uint32_t edit_distance(string_view a, string_view b, uint32_t limit) {
    while (!a.empty() && !b.empty() && a.front() == b.front()) {
        a.remove_prefix(1);
        b.remove_prefix(1);
    }
    while (!a.empty() && !b.empty() && a.back() == b.back()) {
        a.remove_suffix(1);
        b.remove_suffix(1);
    }
    const uint32_t lengthDiff = a.size() > b.size() ? a.size() - b.size() : b.size() - a.size();
    if (lengthDiff > limit) return limit + 1;
    if (a.empty() || b.empty()) return lengthDiff;

    // ------ Similar sequences: band doubled up to the limit while all bands tried cost less than Myers (about a band of length / 64) ------
    const uint32_t myersBand = max<size_t>(a.size(), b.size()) / 64;
    for (uint32_t band = max(lengthDiff, 1u); 4 * band < myersBand && band <= limit; band = 2 * band) {
        const uint32_t distance = banded_distance(a, b, min(band, limit));
        if (distance <= min(band, limit)) return distance;
        if (band >= limit) return limit + 1;
    }
    return min(a.size() <= b.size() ? myers_distance(a, b) : myers_distance(b, a), limit + 1);
}

bool same_haplotype(const Allele& a, const Allele& b) {
    const uint32_t endA = a.pos + a.ref.size();
    const uint32_t endB = b.pos + b.ref.size();
    if (max(a.pos, b.pos) > min(endA, endB)) return false;  // bases between the records are unknown
    string joined = a.ref;
    if (b.pos < a.pos) joined.insert(0, b.ref, 0, a.pos - b.pos);
    if (endB > endA) joined.append(b.ref, b.ref.size() - (endB - endA), endB - endA);
    const uint32_t lo = min(a.pos, b.pos);
    if (joined.compare(b.pos - lo, b.ref.size(), b.ref) != 0) return false;  // the two REFs disagree
    return joined.substr(0, a.pos - lo) + a.alt + joined.substr(endA - lo) == joined.substr(0, b.pos - lo) + b.alt + joined.substr(endB - lo);
}

double reciprocal_overlap(const Allele& a, const Allele& b) {
    auto span = [](const Allele& allele) {
        int64_t start = allele.start;
        int64_t end = allele.end;
        if (allele.kind == 'I') {
            start -= allele.size / 2;
            end += allele.size / 2;
        }
        return make_pair(start, max(end, start + 1));
    };
    const auto [startA, endA] = span(a);
    const auto [startB, endB] = span(b);
    const int64_t overlap = min(endA, endB) - max(startA, startB);
    return overlap > 0 ? static_cast<double>(overlap) / max(endA - startA, endB - startB) : 0.0;
}

}

Allele make_allele(uint32_t pos, string_view ref, string_view alt) {
    Allele allele;
    allele.pos = pos - 1;
    allele.ref.assign(ref);
    allele.alt.assign(alt);
    transform(allele.ref.begin(), allele.ref.end(), allele.ref.begin(), ::toupper);
    transform(allele.alt.begin(), allele.alt.end(), allele.alt.begin(), ::toupper);
    allele.start = allele.end = allele.pos;

    if (alt == "*") return allele;

    // ------ Symbolic: kind from the tag, size from SVSIZE= (as graphvcf convert and GraphTyper2 write it) ------
    if (alt.find_first_of("<[]") != string_view::npos) {
        allele.symbolic = true;
        const size_t sizePos = alt.find("SVSIZE=");
        allele.size = sizePos == string_view::npos ? 0 : strtoul(alt.data() + sizePos + 7, nullptr, 10);
        if (alt.rfind("<INS", 0) == 0 || alt.rfind("<DUP", 0) == 0) {
            allele.kind = 'I';
        } else if (alt.rfind("<DEL", 0) == 0) {
            allele.kind = 'D';
        } else {
            allele.kind = 'B';
        }
        allele.start = allele.pos + 1;
        allele.end = allele.start + (allele.kind == 'I' ? 0 : allele.size);
        return allele;
    }

    // ------ Change: REF and ALT without the common suffix, then the common prefix ------
    const size_t shorter = min(allele.ref.size(), allele.alt.size());
    size_t suffix = 0;
    while (suffix < shorter && allele.ref[allele.ref.size() - 1 - suffix] == allele.alt[allele.alt.size() - 1 - suffix]) suffix++;
    size_t prefix = 0;
    while (prefix < shorter - suffix && allele.ref[prefix] == allele.alt[prefix]) prefix++;
    const uint32_t refLen = allele.ref.size() - prefix - suffix;
    const uint32_t altLen = allele.alt.size() - prefix - suffix;
    allele.start = allele.pos + prefix;
    allele.end = allele.start + refLen;
    if (refLen == 0 && altLen == 0) return allele;
    if (altLen != refLen) {
        allele.kind = altLen > refLen ? 'I' : 'D';
    } else {
        allele.kind = refLen == 1 ? 'S' : 'B';
    }
    allele.size = altLen != refLen ? max(altLen, refLen) - min(altLen, refLen) : refLen;
    return allele;
}

vector<Allele> make_alleles(uint32_t pos, string_view line) {
    vector<string_view> columnVec;  // the first 8 columns
    for (size_t first = 0; columnVec.size() < 8 && first <= line.size(); ) {
        const size_t tab = min(line.find('\t', first), line.size());
        columnVec.push_back(line.substr(first, tab - first));
        first = tab + 1;
    }
    columnVec.resize(8);

    // ------ Comma-separated values of an INFO key ------
    auto info_values = [&](string_view key) {
        vector<string_view> valueVec;
        const string_view info = columnVec[7];
        for (size_t first = 0; first < info.size(); ) {
            const size_t semicolon = min(info.find(';', first), info.size());
            const string_view entry = info.substr(first, semicolon - first);
            if (entry.size() > key.size() && entry.compare(0, key.size(), key) == 0 && entry[key.size()] == '=') {
                for (size_t from = key.size() + 1; from <= entry.size(); ) {
                    const size_t comma = min(entry.find(',', from), entry.size());
                    valueVec.push_back(entry.substr(from, comma - from));
                    from = comma + 1;
                }
                break;
            }
            first = semicolon + 1;
        }
        return valueVec;
    };
    auto to_integer = [](string_view text) {
        int64_t value = 0;
        from_chars(text.data(), text.data() + text.size(), value);
        return value;
    };

    vector<Allele> alleleVec;
    const string_view alts = columnVec[4];
    for (size_t first = 0; first <= alts.size(); ) {
        const size_t comma = min(alts.find(',', first), alts.size());
        alleleVec.push_back(make_allele(pos, columnVec[3], alts.substr(first, comma - first)));
        first = comma + 1;
    }

    // ------ Symbolic ALTs without SVSIZE=: size from SVLEN (one per ALT or one for all), else END ------
    vector<string_view> svlenVec;
    vector<string_view> endVec;
    for (size_t m = 0; m < alleleVec.size(); m++) {
        Allele& allele = alleleVec[m];
        if (!allele.symbolic || allele.size > 0) continue;
        if (svlenVec.empty() && endVec.empty()) {
            svlenVec = info_values("SVLEN");
            endVec = info_values("END");
        }
        int64_t size = 0;
        if (!svlenVec.empty()) {
            size = llabs(to_integer(svlenVec[m < svlenVec.size() ? m : 0]));
        } else if (!endVec.empty()) {
            size = to_integer(endVec[0]) - int64_t(pos);
        }
        if (size <= 0 || size > UINT32_MAX) continue;
        allele.size = size;
        allele.end = allele.start + (allele.kind == 'I' ? 0 : allele.size);
    }
    return alleleVec;
}

double match_alleles(const Allele& a, const Allele& b, const MatchOptions& o) {
    if (a.kind == 'N' || b.kind == 'N') return 0;
    if (a.pos == b.pos && a.ref == b.ref && a.alt == b.alt && a.size == b.size) return MAX_MATCH_SCORE;  // the same record (symbolic: and size)

    // ------ Small: the same sequence over the REF of both records ------
    if (a.size < SV_SIZE && b.size < SV_SIZE && !a.symbolic && !b.symbolic) {
        return same_haplotype(a, b) ? MAX_MATCH_SCORE : 0;
    }

    // ------ SV: one kind, start and end within svDistance, size ratio >= sizeSimilarity ------
    if (a.kind != b.kind) return 0;
    if (llabs(int64_t(a.start) - b.start) > o.svDistance || llabs(int64_t(a.end) - b.end) > o.svDistance) return 0;
    const uint64_t minSize = min(a.size, b.size);
    const uint64_t maxSize = max(a.size, b.size);
    if (minSize == 0 || SIMILARITY_SCALE * minSize < o.sizeSimilarity * maxSize) return 0;

    // ------ Identity: 1 if the records give the same sequence, else >= seqSimilarity on each side (REF, ALT) of SV length (0 if none is compared) ------
    const bool spansMeet = max(a.pos, b.pos) <= min<uint64_t>(a.pos + a.ref.size(), b.pos + b.ref.size());
    double identity = 0.0;
    if (!a.symbolic && !b.symbolic && spansMeet && same_haplotype(a, b)) {
        identity = 1.0;
    } else if (!a.symbolic && !b.symbolic) {
        const string_view sidesA[] = {a.changed_ref(), a.changed_alt()};
        const string_view sidesB[] = {b.changed_ref(), b.changed_alt()};
        bool compared = false;
        identity = 1.0;
        for (int side = 0; side < 2; side++) {
            const string_view x = sidesA[side];
            const string_view y = sidesB[side];
            const size_t longer = max(x.size(), y.size());
            if (longer < SV_SIZE || longer > o.maxSeqLength) continue;
            const uint32_t limit = (SIMILARITY_SCALE - o.seqSimilarity) * longer / SIMILARITY_SCALE;
            uint32_t distance = edit_distance(x, y, limit);
            // ------ Plain insertion or deletion shifted along a repeat beyond both REFs: each sequence rotated by the shift ------
            if (distance > 0 && !spansMeet && !x.empty() && !y.empty() && sidesA[1 - side].empty() && sidesB[1 - side].empty()) {
                const int64_t shift = int64_t(b.start) - int64_t(a.start);
                auto rotate = [](string_view sequence, int64_t by) {
                    const int64_t length = sequence.size();
                    const size_t first = ((by % length) + length) % length;
                    return string(sequence.substr(first)) + string(sequence.substr(0, first));
                };
                distance = min({distance, edit_distance(rotate(x, shift), y, limit), edit_distance(x, rotate(y, -shift), limit)});
            }
            if (distance > limit) return 0;
            identity = min(identity, 1.0 - static_cast<double>(distance) / longer);
            compared = true;
        }
        if (!compared) identity = 0.0;
    }
    return identity + static_cast<double>(minSize) / maxSize + reciprocal_overlap(a, b);
}

int64_t largest_length_change(const vector<Allele>& alleleVec, const vector<int>& gtVec) {
    int64_t lengthChange = 0;
    int bestGt = 0;
    for (const int gt : gtVec) {
        if (gt <= 0 || static_cast<size_t>(gt) > alleleVec.size() || alleleVec[gt - 1].kind == 'N') continue;
        const Allele& allele = alleleVec[gt - 1];
        const int64_t change = allele.kind == 'I' ? int64_t(allele.size) : allele.kind == 'D' ? -int64_t(allele.size) : 0;
        if (bestGt == 0 || llabs(change) > llabs(lengthChange) || (llabs(change) == llabs(lengthChange) && gt < bestGt)) {
            lengthChange = change;
            bestGt = gt;
        }
    }
    return lengthChange;
}
