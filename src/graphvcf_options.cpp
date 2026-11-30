#include "../include/graphvcf_options.hpp"

#include <algorithm>
#include <cctype>
#include <climits>
#include <cmath>
#include <getopt.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../include/HelpPrinter.hpp"
#include "../include/ProgramMetadata.hpp"
#include "../include/logger.hpp"

using namespace std;

namespace graphvcf {

void print_help(const char* executable) {
    diagnostic_stream() << "Usage: " << executable << " <command> [options]\n\n";
    diagnostic_stream() << "Convert, merge, evaluate and summarise VCF files for genome graph genotyping.\n\n";
    diagnostic_stream() << "Version: " << program::version << '\n';
    diagnostic_stream() << "Date: " << program::build_date << '\n';
    diagnostic_stream() << "Author: " << program::author << '\n';
    diagnostic_stream() << "Contact: " << program::email << "\n\n";

    HelpPrinter help;
    help.section("Commands");
    help.line("convert", "", "prepare a VCF for the genome graph tools");
    help.line("merge", "", "merge the genotypes of one sample from several tools");
    help.line("recall", "", "evaluate genotypes against a truth VCF");
    help.line("split", "", "split a VCF by variant type or by SNPs/indels near SVs");
    help.line("breakpoint", "", "shift variant start positions");
    help.line("count", "", "count alleles by type and length");
    help.line("filter", "", "filter SNPs by allele frequency and missing rate");
    help.line("delly2vcf", "", "add REF and ALT sequences to a DELLY VCF");
    help.line("win", "", "count variants in sliding windows");
    help.blank();
    help.section("General options");
    help.line("-h, --help", "", "show this help");
    help.line("--version", "", "show the program version");
    help.print(diagnostic_stream());
}

namespace {

string option_name(const struct option* long_options, int code) {
    if (code < 128 && isalpha(code)) return string("-") + static_cast<char>(code);
    for (const struct option* entry = long_options; entry->name != nullptr; ++entry) {
        if (entry->val == code) return string("--") + entry->name;
    }
    return string(1, static_cast<char>(code));
}

uint32_t parse_uint(const char* text, uint32_t minValue, uint32_t maxValue) {
    const string value(text);
    if (value.empty() || value.find_first_not_of("0123456789") != string::npos) throw invalid_argument(value);
    const unsigned long number = stoul(value);
    if (number < minValue || number > maxValue) throw out_of_range(value);
    return static_cast<uint32_t>(number);
}

uint32_t parse_threads(const char* text) { return parse_uint(text, 1, INT_MAX); }

uint32_t parse_similarity(const char* text) {
    size_t used = 0;
    const double value = stod(text, &used);
    if (text[used] != '\0' || !(value >= 0 && value <= 1)) throw out_of_range(text);
    return static_cast<uint32_t>(lround(value * SIMILARITY_SCALE));
}

void add_threads_help(HelpPrinter& help, const string& option = "-t, --threads") {
    help.line(option, "INT", "number of threads [" + to_string(GraphvcfConfig().threads) + "]");
}

// ------ Allele matching options of merge and recall (shown by -H) ------
enum : int { MATCH_SMALL_DIST = 256, MATCH_SV_DIST, MATCH_SV_SIZE, MATCH_SV_SEQ, MATCH_SV_SEQ_MAX };

vector<struct option> with_match_options(vector<struct option> options) {
    options.insert(options.end(), {
        {"small-dist", required_argument, 0, MATCH_SMALL_DIST},
        {"sv-dist", required_argument, 0, MATCH_SV_DIST},
        {"sv-size", required_argument, 0, MATCH_SV_SIZE},
        {"sv-seq", required_argument, 0, MATCH_SV_SEQ},
        {"sv-seq-max", required_argument, 0, MATCH_SV_SEQ_MAX},
        {0, 0, 0, 0}
    });
    return options;
}

void parse_match_option(int c, const char* text, MatchOptions& match) {
    switch (c) {
    case MATCH_SMALL_DIST: match.smallDistance = parse_uint(text, 0, UINT32_MAX); break;
    case MATCH_SV_DIST: match.svDistance = parse_uint(text, 0, UINT32_MAX); break;
    case MATCH_SV_SIZE: match.sizeSimilarity = parse_similarity(text); break;
    case MATCH_SV_SEQ: match.seqSimilarity = parse_similarity(text); break;
    case MATCH_SV_SEQ_MAX: match.maxSeqLength = parse_uint(text, 0, UINT32_MAX); break;
    }
}

void add_match_help(HelpPrinter& help) {
    const MatchOptions d;
    auto fraction = [](uint32_t similarity) { ostringstream text; text << double(similarity) / SIMILARITY_SCALE; return text.str(); };
    help.section("Allele matching");
    help.line("--small-dist", "INT", "max distance between small variants [" + to_string(d.smallDistance) + "]");
    help.line("--sv-dist", "INT", "max breakpoint distance between SVs [" + to_string(d.svDistance) + "]");
    help.line("--sv-size", "FLOAT", "min SV size similarity [" + fraction(d.sizeSimilarity) + "]");
    help.line("--sv-seq", "FLOAT", "min SV sequence similarity [" + fraction(d.seqSimilarity) + "]");
    help.line("--sv-seq-max", "INT", "no sequence check for SVs longer than INT [" + to_string(d.maxSeqLength) + "]");
    help.blank();
}

void help_convert(const char* executable) {
    const ConvertOptions defaults;
    ostringstream maf, geno;
    maf << defaults.maf;
    geno << defaults.missing_rate;

    diagnostic_stream() << "Usage: " << executable << " convert -r FILE -v FILE [options]\n\n";
    diagnostic_stream() << "prepare a VCF for the genome graph tools (also writes ./CHROMOSOME.NAME)\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-r, --reference", "FILE", "reference FASTA");
    help.line("-v, --vcf", "FILE", "input VCF");
    help.line("-o, --out", "FILE", "output VCF [" + defaults.output_file + "]");
    help.blank();
    help.section("Filtering");
    help.line("-l, --length", "INT", "skip variants starting before INT (> 1000: off) [" + to_string(defaults.read_length) + "]");
    help.line("--maf", "FLOAT", "min SNP minor allele frequency (needs --geno < 1) [" + maf.str() + "]");
    help.line("--geno", "FLOAT", "max SNP missing rate (needs --maf > 0) [" + geno.str() + "]");
    help.blank();
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.print(diagnostic_stream());
}

void help_merge(const char* executable, bool all = false) {
    const MergeOptions defaults;

    diagnostic_stream() << "Usage: " << executable << " merge -v FILE -i [NAME=]FILE ... -n STR [options]\n\n";
    diagnostic_stream() << "merge the genotypes of one sample from several tools\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-v, --vcf", "FILE", "population VCF used for genotyping");
    help.line("-i, --input", "[NAME=]FILE", "genotyped VCFs, one per tool [NAME from the header]");
    help.line("-n, --name", "STR", "sample name");
    help.line("-o, --out", "FILE", "output VCF (-m all also writes high-confidence h.<out>) [" + (defaults.output_file.empty() ? string("stdout") : defaults.output_file) + "]");
    help.blank();
    help.section("Merging");
    help.line("-m, --mode", "STR", "all (population -v) or specific (sample-specific -v) [" + defaults.mode + "]");
    help.blank();
    if (all) add_match_help(help);
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.line("-H", "", "show all options");
    help.print(diagnostic_stream());
}

void help_recall(const char* executable, bool all = false) {
    const RecallOptions defaults;

    diagnostic_stream() << "Usage: " << executable << " recall -t FILE -e FILE [options]\n\n";
    diagnostic_stream() << "evaluate genotypes against a truth VCF\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-t, --vcf1", "FILE", "truth VCF");
    help.line("-e, --vcf2", "FILE", "VCF to evaluate (results go to the current directory)");
    help.blank();
    help.section("Evaluation");
    help.line("-m, --model", "STR", "recall, genotype (same POS only) or gramtools [" + defaults.model + "]");
    help.line("-s, --score-field", "STR", "ROC score: FORMAT.<name> or INFO.<name> [" + (defaults.score_field.empty() ? string("none") : defaults.score_field) + "]");
    help.line("-r, --roc", "STR", "ROC true calls: recall (matched) or genotype [" + defaults.roc_type + "]");
    help.blank();
    if (all) add_match_help(help);
    help.section("General options");
    add_threads_help(help, "--threads");
    help.line("-h, --help", "", "show this help");
    help.line("-H", "", "show all options");
    help.print(diagnostic_stream());
}

void help_split(const char* executable) {
    const SplitOptions defaults;

    diagnostic_stream() << "Usage: " << executable << " split -v FILE [options]\n\n";
    diagnostic_stream() << "split a VCF by variant type or by SNPs/indels near SVs\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-v, --vcf", "FILE", "input VCF");
    help.line("-V, --basevcf", "FILE", "VCF with the SNPs/indels for -m number [-v]");
    help.line("-p, --prefix", "STR", "output prefix [" + defaults.prefix + "]");
    help.blank();
    help.section("Splitting");
    help.line("-m, --mode", "STR", "type or number (SNPs/indels near each SV) [" + defaults.mode + "]");
    help.line("-l, --length", "INT", "distance from SV breakpoints for -m number [" + to_string(defaults.length) + "]");
    help.line("-f, --filter", "", "PASS records only; size from the called ALT");
    help.blank();
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.print(diagnostic_stream());
}

void help_breakpoint(const char* executable) {
    const BreakpointOptions defaults;

    diagnostic_stream() << "Usage: " << executable << " breakpoint -v FILE [options]\n\n";
    diagnostic_stream() << "shift variant start positions\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-v, --vcf", "FILE", "input VCF");
    help.line("-p, --prefix", "STR", "output prefix [" + defaults.prefix + "]");
    help.blank();
    help.section("Breakpoints");
    help.line("-s, --size", "INT", "bases to move POS left [" + to_string(defaults.error_size) + "]");
    help.blank();
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.print(diagnostic_stream());
}

void help_count(const char* executable) {
    diagnostic_stream() << "Usage: " << executable << " count -v FILE [options]\n\n";
    diagnostic_stream() << "count alleles by type and length\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-v, --vcf", "FILE", "input VCF (tables go to stdout)");
    help.blank();
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.print(diagnostic_stream());
}

void help_filter(const char* executable) {
    const FilterOptions defaults;
    ostringstream maf, geno;
    maf << defaults.maf;
    geno << defaults.missing_rate;

    diagnostic_stream() << "Usage: " << executable << " filter -v FILE [options]\n\n";
    diagnostic_stream() << "filter SNPs by allele frequency and missing rate\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-v, --vcf", "FILE", "input VCF");
    help.line("-o, --out", "FILE", "output VCF [" + (defaults.output_file.empty() ? string("stdout") : defaults.output_file) + "]");
    help.blank();
    help.section("Filtering");
    help.line("--maf", "FLOAT", "min SNP minor allele frequency [" + maf.str() + "]");
    help.line("--geno", "FLOAT", "max SNP missing rate [" + geno.str() + "]");
    help.blank();
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.print(diagnostic_stream());
}

void help_delly2vcf(const char* executable) {
    diagnostic_stream() << "Usage: " << executable << " delly2vcf -r FILE -v FILE [options]\n\n";
    diagnostic_stream() << "add REF and ALT sequences to a DELLY VCF\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-r, --reference", "FILE", "reference FASTA");
    help.line("-v, --vcf", "FILE", "DELLY VCF");
    help.line("-o, --out", "FILE", "output VCF [<-v prefix>.convert.vcf]");
    help.blank();
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.print(diagnostic_stream());
}

void help_win(const char* executable) {
    const WinOptions defaults;

    diagnostic_stream() << "Usage: " << executable << " win -v FILE -l FILE [options]\n\n";
    diagnostic_stream() << "count variants in sliding windows\n\n";

    HelpPrinter help;
    help.section("Input/output");
    help.line("-v, --vcf", "FILE", "multi-sample VCF");
    help.line("-l, --length", "FILE", "chromosome lengths: 'chromosome length' per line");
    help.line("-g, --group", "FILE", "sample groups: 'sample group' per line [one group]");
    help.line("-o, --out", "FILE", "output table [" + (defaults.output_file.empty() ? string("stdout") : defaults.output_file) + "]");
    help.blank();
    help.section("Windows");
    help.line("-w, --windowSize", "INT", "window size [" + to_string(defaults.window_size) + "]");
    help.line("-s, --stepSize", "INT", "step size [" + to_string(defaults.step_size) + "]");
    help.line("-m, --mode", "STR", "number or length (REF bp) of non-reference genotypes [" + defaults.mode + "]");
    help.blank();
    help.section("General options");
    add_threads_help(help);
    help.line("-h, --help", "", "show this help");
    help.print(diagnostic_stream());
}

ParseResult parse_convert(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Convert;
    ConvertOptions& options = result.config.convert;

    static const struct option long_options[] = {
        {"reference", required_argument, 0, 'r'},
        {"vcf", required_argument, 0, 'v'},

        {"length", required_argument, 0, 'l'},
        {"maf", required_argument, 0, '1'},
        {"geno", required_argument, 0, '2'},
        {"out", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int c;
    while ((c = getopt_long(argc, argv, "r:v:l:1:2:o:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'r':
                options.reference_file = optarg;
                break;
            case 'v':
                options.vcf_file = optarg;
                break;
            case 'l':
                options.read_length = stoi(optarg);
                break;
            case '1':
                options.maf = stod(optarg);
                if (!(options.maf >= 0 && options.maf <= 1)) throw std::out_of_range("maf");
                break;
            case '2':
                options.missing_rate = stod(optarg);
                if (!(options.missing_rate >= 0 && options.missing_rate <= 1)) throw std::out_of_range("geno");
                break;
            case 'o':
                options.output_file = optarg;
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
                help_convert(argv[0]);
                return result;
            case '?':
                help_convert(argv[0]);
                result.status = 1;
                return result;
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options, c) << ". Invalid value '" << optarg << "'.\n\n";
            help_convert(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (argc <= 2) {
        help_convert(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.reference_file.empty() || options.vcf_file.empty()) {
        error_stream() << "Parameter error: -r and -v are required.\n\n";
        help_convert(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_merge(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Merge;
    MergeOptions& options = result.config.merge;

    static const vector<struct option> long_options = with_match_options({
        {"vcf", required_argument, 0, 'v'},
        {"input", required_argument, 0, 'i'},
        {"name", required_argument, 0, 'n'},
        {"mode", required_argument, 0, 'm'},
        {"out", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'}
    });

    vector<string> inputVec;
    int c;
    while ((c = getopt_long(argc, argv, "v:i:n:m:o:t:hH", long_options.data(), nullptr)) != -1) {
        try {
            switch (c) {
            case 'v':
                options.vcf_file = optarg;
                break;
            case 'i':
                inputVec.push_back(optarg);
                while (optind < argc && argv[optind][0] != '-') {
                    inputVec.push_back(argv[optind++]);
                }
                break;
            case 'n':
                options.sample_name = optarg;
                break;
            case 'm':
                options.mode = optarg;
                break;
            case 'o':
                options.output_file = optarg;
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
            case 'H':
                help_merge(argv[0], c == 'H');
                return result;
            case '?':
                help_merge(argv[0]);
                result.status = 1;
                return result;
            default:
                parse_match_option(c, optarg, options.match);
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options.data(), c) << ". Invalid value '" << optarg << "'.\n\n";
            help_merge(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (argc <= 2) {
        help_merge(argv[0]);
        result.status = 1;
        return result;
    }

    if (optind + 1 < argc) {
        error_stream() << "Parameter error: unexpected argument '" << argv[optind + 1] << "'.\n\n";
        help_merge(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.vcf_file.empty()) {
        error_stream() << "Parameter error: -v is required.\n\n";
        help_merge(argv[0]);
        result.status = 1;
        return result;
    }

    // ------ NAME=FILE: NAME is the text before the first '=' when no '/' comes before it; it goes into FORMAT/SO ------
    for (const string& input : inputVec) {
        const size_t pos = input.find('=');
        const bool named = pos != string::npos && input.find('/') > pos;
        const string name = named ? input.substr(0, pos) : "";
        const string file = named ? input.substr(pos + 1) : input;
        const bool badName = named && (name.empty() || any_of(name.begin(), name.end(), [](unsigned char c) {
            return isspace(c) || c == ':' || c == ',' || c == '#';
        }));
        if (file.empty() || badName) {
            error_stream() << "Parameter error: -i. Invalid value '" << input << "'.\n\n";
            help_merge(argv[0]);
            result.status = 1;
            return result;
        }
        options.inputs.emplace_back(name, file);
    }

    if (options.mode != "specific" && options.mode != "all") {
        error_stream() << "Parameter error: -m. Use all or specific.\n\n";
        help_merge(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.sample_name.size() == 0) {
        error_stream() << "Parameter error: -n is required.\n\n";
        help_merge(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_recall(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Recall;
    RecallOptions& options = result.config.recall;

    static const vector<struct option> long_options = with_match_options({
        {"vcf1", required_argument, 0, 't'},
        {"vcf2", required_argument, 0, 'e'},
        {"model", required_argument, 0, 'm'},
        {"score-field", required_argument, 0, 's'},
        {"roc", required_argument, 0, 'r'},
        {"threads", required_argument, 0, '1'},
        {"help", no_argument, 0, 'h'}
    });

    int c;
    while ((c = getopt_long(argc, argv, "t:e:m:s:r:hH", long_options.data(), nullptr)) != -1) {
        try {
            switch (c) {
            case 't':
                options.truth_file = optarg;
                break;
            case 'e':
                options.evaluate_file = optarg;
                break;
            case 'm':
                options.model = optarg;
                break;
            case 's':
                options.score_field = optarg;
                break;
            case 'r':
                options.roc_type = optarg;
                break;
            case '1':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
            case 'H':
                help_recall(argv[0], c == 'H');
                return result;
            case '?':
                help_recall(argv[0]);
                result.status = 1;
                return result;
            default:
                parse_match_option(c, optarg, options.match);
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options.data(), c) << ". Invalid value '" << optarg << "'.\n\n";
            help_recall(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (options.truth_file.empty() || options.evaluate_file.empty()) {
        error_stream() << "Parameter error: -t and -e are required.\n\n";
        help_recall(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.roc_type != "recall" && options.roc_type != "genotype") {
        error_stream() << "Parameter error: -r. Use recall or genotype.\n\n";
        help_recall(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.model != "recall" && options.model != "genotype" && options.model != "gramtools") {
        error_stream() << "Parameter error: -m. Use recall, genotype or gramtools.\n\n";
        help_recall(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_split(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Split;
    SplitOptions& options = result.config.split;

    static const struct option long_options[] = {
        {"vcf", required_argument, 0, 'v'},

        {"mode", required_argument, 0, 'm'},
        {"length", required_argument, 0, 'l'},
        {"basevcf", required_argument, 0, 'V'},
        {"prefix", required_argument, 0, 'p'},
        {"filter", no_argument, 0, 'f'},

        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int c;
    while ((c = getopt_long(argc, argv, "v:m:l:V:p:ft:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'v':
                options.vcf_file = optarg;
                break;
            case 'm':
                options.mode = optarg;
                break;
            case 'l':
                options.length = parse_uint(optarg, 0, INT_MAX);
                break;
            case 'V':
                options.base_vcf_file = optarg;
                break;
            case 'p':
                options.prefix = optarg;
                break;
            case 'f':
                options.filter = true;
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
                help_split(argv[0]);
                return result;
            case '?':
                help_split(argv[0]);
                result.status = 1;
                return result;
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options, c) << ". Invalid value '" << optarg << "'.\n\n";
            help_split(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (options.vcf_file.empty()) {
        error_stream() << "Parameter error: -v is required.\n\n";
        help_split(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.mode != "type" && options.mode != "number") {
        error_stream() << "Parameter error: -m. Use type or number.\n\n";
        help_split(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_breakpoint(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Breakpoint;
    BreakpointOptions& options = result.config.breakpoint;

    static const struct option long_options[] = {
        {"vcf", required_argument, 0, 'v'},

        {"prefix", required_argument, 0, 'p'},
        {"size", required_argument, 0, 's'},

        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int c;
    while ((c = getopt_long(argc, argv, "v:p:s:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'v':
                options.vcf_file = optarg;
                break;
            case 'p':
                options.prefix = optarg;
                break;
            case 's':
                options.error_size = stol(optarg);
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
                help_breakpoint(argv[0]);
                return result;
            case '?':
                help_breakpoint(argv[0]);
                result.status = 1;
                return result;
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options, c) << ". Invalid value '" << optarg << "'.\n\n";
            help_breakpoint(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (options.vcf_file.empty()) {
        error_stream() << "Parameter error: -v is required.\n\n";
        help_breakpoint(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_count(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Count;
    CountOptions& options = result.config.count;

    static const struct option long_options[] = {
        {"vcf", required_argument, 0, 'v'},

        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int c;
    while ((c = getopt_long(argc, argv, "v:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'v':
                options.vcf_file = optarg;
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
                help_count(argv[0]);
                return result;
            case '?':
                help_count(argv[0]);
                result.status = 1;
                return result;
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options, c) << ". Invalid value '" << optarg << "'.\n\n";
            help_count(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (options.vcf_file.empty()) {
        error_stream() << "Parameter error: -v is required.\n\n";
        help_count(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_filter(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Filter;
    FilterOptions& options = result.config.filter;

    static const struct option long_options[] = {
        {"vcf", required_argument, 0, 'v'},

        {"maf", required_argument, 0, '1'},
        {"geno", required_argument, 0, '2'},
        {"out", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int c;
    while ((c = getopt_long(argc, argv, "v:1:2:o:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'v':
                options.vcf_file = optarg;
                break;
            case '1':
                options.maf = stod(optarg);
                if (!(options.maf >= 0 && options.maf <= 1)) throw std::out_of_range("maf");
                break;
            case '2':
                options.missing_rate = stod(optarg);
                if (!(options.missing_rate >= 0 && options.missing_rate <= 1)) throw std::out_of_range("geno");
                break;
            case 'o':
                options.output_file = optarg;
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
                help_filter(argv[0]);
                return result;
            case '?':
                help_filter(argv[0]);
                result.status = 1;
                return result;
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options, c) << ". Invalid value '" << optarg << "'.\n\n";
            help_filter(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (options.vcf_file.empty()) {
        error_stream() << "Parameter error: -v is required.\n\n";
        help_filter(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_delly2vcf(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Delly2vcf;
    Delly2vcfOptions& options = result.config.delly2vcf;

    static const struct option long_options[] =
    {
        {"vcf", required_argument, 0, 'v'},
        {"reference", required_argument, 0, 'r'},
        {"out", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int c;
    while ((c = getopt_long(argc, argv, "v:r:o:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'v':
                options.vcf_file = optarg;
                break;
            case 'r':
                options.reference_file = optarg;
                break;
            case 'o':
                options.output_file = optarg;
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
                help_delly2vcf(argv[0]);
                return result;
            case '?':
                help_delly2vcf(argv[0]);
                result.status = 1;
                return result;
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options, c) << ". Invalid value '" << optarg << "'.\n\n";
            help_delly2vcf(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (argc <= 2)
    {
        help_delly2vcf(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.reference_file.empty() || options.vcf_file.empty()) {
        error_stream() << "Parameter error: -r and -v are required.\n\n";
        help_delly2vcf(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

ParseResult parse_win(int argc, char** argv) {
    ParseResult result;
    result.config.command = Command::Win;
    WinOptions& options = result.config.win;

    static const struct option long_options[] = {
        {"vcf", required_argument, 0, 'v'},
        {"length", required_argument, 0, 'l'},
        {"group", required_argument, 0, 'g'},
        {"out", required_argument, 0, 'o'},

        {"windowSize", required_argument, 0, 'w'},
        {"stepSize", required_argument, 0, 's'},
        {"mode", required_argument, 0, 'm'},
        {"threads", required_argument, 0, 't'},
        {"help", no_argument, 0, 'h'},
        {0, 0, 0, 0}
    };

    int c;
    while ((c = getopt_long(argc, argv, "v:l:g:o:w:s:m:t:h", long_options, nullptr)) != -1) {
        try {
            switch (c) {
            case 'v':
                options.vcf_file = optarg;
                break;
            case 'l':
                options.length_file = optarg;
                break;
            case 'g':
                options.group_file = optarg;
                break;
            case 'o':
                options.output_file = optarg;
                break;
            case 'w':
                options.window_size = parse_uint(optarg, 1, UINT32_MAX);
                break;
            case 's':
                options.step_size = parse_uint(optarg, 1, UINT32_MAX);
                break;
            case 'm':
                options.mode = optarg;
                break;
            case 't':
                result.config.threads = parse_threads(optarg);
                break;
            case 'h':
                help_win(argv[0]);
                return result;
            case '?':
                help_win(argv[0]);
                result.status = 1;
                return result;
            }
        } catch (const std::logic_error&) {
            error_stream() << "Parameter error: " << option_name(long_options, c) << ". Invalid value '" << optarg << "'.\n\n";
            help_win(argv[0]);
            result.status = 1;
            return result;
        }
    }

    if (argc <= 2) {
        help_win(argv[0]);
        result.status = 1;
        return result;
    }

    if (options.vcf_file.empty() || options.length_file.empty()) {
        error_stream() << "Parameter error: -v and -l are required.\n\n";
        help_win(argv[0]);
        result.status = 1;
        return result;
    }

    result.run = true;
    return result;
}

}

ParseResult parse_command(int argc, char** argv) {
    const string command = argv[1];
    if (command == "convert") return parse_convert(argc, argv);
    if (command == "merge") return parse_merge(argc, argv);
    if (command == "recall") return parse_recall(argc, argv);
    if (command == "split") return parse_split(argc, argv);
    if (command == "breakpoint") return parse_breakpoint(argc, argv);
    if (command == "count") return parse_count(argc, argv);
    if (command == "filter") return parse_filter(argc, argv);
    if (command == "delly2vcf") return parse_delly2vcf(argc, argv);
    if (command == "win") return parse_win(argc, argv);

    error_stream() << command << ": command not found\n\n";
    print_help(argv[0]);
    ParseResult result;
    result.status = 1;
    return result;
}

}
