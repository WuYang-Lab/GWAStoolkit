#include "workflow.hpp"

#include "FormatEngine.hpp"
#include "StatFunc.hpp"
#include "linereader.hpp"
#include "log.hpp"
#include "util.hpp"
#include "writer.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

enum class Delimiter {
    TAB,
    COMMA,
    WHITESPACE
};

enum class InitialReason : uint8_t {
    PASS = 0,
    SHORT_ROW,
    INVALID_OR,
    NO_SE_SOURCE,
    INVALID_BETA_SOURCE,
    INVALID_SE_SOURCE,
    INVALID_FREQ_SOURCE,
    INVALID_N_SOURCE,
    INVALID_CHR,
    INVALID_POS,
    INVALID_A1,
    INVALID_A2,
    SAME_ALLELES,
    COUNT
};

enum class AnnotationStatus : uint8_t {
    NOT_RUN = 0,
    NO_CHRPOS,
    ALLELE_MISMATCH,
    INVALID_RSID,
    MATCHED
};

enum class FinalReason : uint8_t {
    PASS = 0,
    STD_EFFECT_FAILED,
    RSID_NO_CHRPOS,
    RSID_ALLELE_MISMATCH,
    RSID_INVALID,
    MISSING_SNP,
    INVALID_A1,
    INVALID_A2,
    SAME_ALLELES,
    INVALID_FREQ,
    MAF_FILTER,
    INVALID_BETA,
    INVALID_SE,
    INVALID_P,
    INVALID_N,
    DUPLICATE_SNP,
    COUNT
};

struct Columns {
    int snp = -1;
    int chr = -1;
    int pos = -1;
    int a1 = -1;
    int a2 = -1;
    int p = -1;
    int freq = -1;
    int beta = -1;
    int se = -1;
    int n = -1;
    int odds_ratio = -1;
    int cases = -1;
    int controls = -1;
};

struct WorkflowData {
    std::vector<std::string> header;
    std::vector<std::string> lines;
    Delimiter delimiter = Delimiter::TAB;
    Columns cols;

    std::vector<uint8_t> initial_keep;
    std::vector<InitialReason> initial_reason;
    std::vector<uint8_t> final_keep;
    std::vector<FinalReason> final_reason;

    std::vector<std::string> beta_value;
    std::vector<std::string> se_value;
    std::vector<std::string> n_value;
    std::vector<std::string> snp_value;
    std::vector<double> n_effective;
    std::vector<uint8_t> std_ok;
    std::vector<AnnotationStatus> annotation;
};

struct InitialCounts {
    std::vector<uint64_t> by_reason;
    uint64_t passed = 0;

    InitialCounts() : by_reason(static_cast<size_t>(InitialReason::COUNT), 0) {}
};

struct FinalCounts {
    std::vector<uint64_t> by_reason;
    uint64_t passed = 0;

    FinalCounts() : by_reason(static_cast<size_t>(FinalReason::COUNT), 0) {}
};

static inline std::string_view trim_view(std::string_view value) {
    while (!value.empty()) {
        const char c = value.front();
        if (c != ' ' && c != '\t' && c != '\r' && c != '\n') break;
        value.remove_prefix(1);
    }
    while (!value.empty()) {
        const char c = value.back();
        if (c != ' ' && c != '\t' && c != '\r' && c != '\n') break;
        value.remove_suffix(1);
    }
    return value;
}

static inline char ascii_upper(char c) {
    if (c >= 'a' && c <= 'z') return static_cast<char>(c - 'a' + 'A');
    return c;
}

static bool equals_ci(std::string_view left, std::string_view right) {
    left = trim_view(left);
    right = trim_view(right);
    if (left.size() != right.size()) return false;
    for (size_t i = 0; i < left.size(); ++i) {
        if (ascii_upper(left[i]) != ascii_upper(right[i])) return false;
    }
    return true;
}

static bool is_missing_text(std::string_view value) {
    value = trim_view(value);
    if (value.empty() || value == ".") return true;
    return equals_ci(value, "NA") || equals_ci(value, "N/A") ||
           equals_ci(value, "NULL") || equals_ci(value, "NAN");
}

static bool parse_finite_double(std::string_view value, double& out) {
    value = trim_view(value);
    if (value.empty()) return false;

    std::string buffer(value);
    errno = 0;
    char* end = nullptr;
    out = std::strtod(buffer.c_str(), &end);
    if (end == buffer.c_str() || *end != '\0' || errno == ERANGE) return false;
    return std::isfinite(out);
}

static bool parse_positive_i64(std::string_view value, int64_t& out) {
    value = trim_view(value);
    if (value.empty()) return false;

    std::string buffer(value);
    errno = 0;
    char* end = nullptr;
    long long parsed = std::strtoll(buffer.c_str(), &end, 10);
    if (end == buffer.c_str() || *end != '\0' || errno == ERANGE || parsed <= 0) return false;
    out = static_cast<int64_t>(parsed);
    return true;
}

static std::string format_double(double value) {
    std::ostringstream out;
    out << std::setprecision(17) << value;
    return out.str();
}

static Delimiter detect_delimiter(std::string_view header) {
    if (header.find('\t') != std::string_view::npos) return Delimiter::TAB;
    if (header.find(',') != std::string_view::npos) return Delimiter::COMMA;
    return Delimiter::WHITESPACE;
}

static void split_views(
    std::string_view line,
    Delimiter delimiter,
    std::vector<std::string_view>& out
) {
    out.clear();

    if (delimiter == Delimiter::WHITESPACE) {
        size_t i = 0;
        while (i < line.size()) {
            while (i < line.size() && (line[i] == ' ' || line[i] == '\t' || line[i] == '\r')) ++i;
            if (i == line.size()) break;
            size_t j = i;
            while (j < line.size() && line[j] != ' ' && line[j] != '\t' && line[j] != '\r') ++j;
            out.emplace_back(line.data() + i, j - i);
            i = j;
        }
        return;
    }

    const char separator = delimiter == Delimiter::TAB ? '\t' : ',';
    size_t start = 0;
    for (size_t i = 0; i <= line.size(); ++i) {
        if (i == line.size() || line[i] == separator) {
            out.emplace_back(line.data() + start, i - start);
            start = i + 1;
        }
    }
}

static std::vector<std::string> split_strings(std::string_view line, Delimiter delimiter) {
    std::vector<std::string_view> views;
    split_views(line, delimiter, views);
    std::vector<std::string> out;
    out.reserve(views.size());
    for (std::string_view view : views) out.emplace_back(trim_view(view));
    return out;
}

static std::vector<std::string> split_strings_preserve(std::string_view line, Delimiter delimiter) {
    std::vector<std::string_view> views;
    split_views(line, delimiter, views);
    std::vector<std::string> out;
    out.reserve(views.size());
    for (std::string_view view : views) out.emplace_back(trim_view(view));
    return out;
}

static std::string join_tabs(const std::vector<std::string>& fields) {
    std::string out;
    size_t reserve = fields.empty() ? 0 : fields.size() - 1;
    for (const std::string& field : fields) reserve += field.size();
    out.reserve(reserve);
    for (size_t i = 0; i < fields.size(); ++i) {
        if (i) out.push_back('\t');
        out += fields[i];
    }
    return out;
}

static int find_column(const std::vector<std::string>& header, const std::string& requested) {
    for (size_t i = 0; i < header.size(); ++i) {
        if (header[i] == requested) return static_cast<int>(i);
    }
    int found = -1;
    for (size_t i = 0; i < header.size(); ++i) {
        if (!equals_ci(header[i], requested)) continue;
        if (found >= 0) {
            throw std::runtime_error("Ambiguous case-insensitive column mapping for [" + requested + "].");
        }
        found = static_cast<int>(i);
    }
    return found;
}

static void require_column(int index, const std::string& name, const std::string& purpose) {
    if (index < 0) {
        throw std::runtime_error("GWAS missing required column [" + name + "] for " + purpose + ".");
    }
}

static std::string_view field_at(const std::vector<std::string_view>& fields, int index) {
    if (index < 0 || static_cast<size_t>(index) >= fields.size()) return {};
    return trim_view(fields[static_cast<size_t>(index)]);
}

static bool valid_frequency(std::string_view value, double& parsed) {
    return parse_finite_double(value, parsed) && parsed > 0.0 && parsed < 1.0;
}

static bool valid_se(std::string_view value, double& parsed) {
    return parse_finite_double(value, parsed) && parsed > 0.0 && parsed < 900.0;
}

static bool valid_p(std::string_view value, double& parsed) {
    return parse_finite_double(value, parsed) && parsed >= 0.0 && parsed <= 1.0;
}

static bool valid_p_for_se(std::string_view value, double& parsed) {
    return parse_finite_double(value, parsed) && parsed > 0.0 && parsed <= 1.0;
}

static bool valid_positive(std::string_view value, double& parsed) {
    return parse_finite_double(value, parsed) && parsed > 0.0;
}

static uint64_t make_position_key(int chromosome, int64_t position) {
    return (uint64_t(static_cast<uint32_t>(chromosome)) << 32) |
           uint64_t(static_cast<uint32_t>(position));
}

static bool allele_pair_matches(
    std::string_view gwas_a1,
    std::string_view gwas_a2,
    std::string_view db_a1,
    std::string_view db_a2,
    bool& reversed
) {
    reversed = false;
    if (equals_ci(gwas_a1, db_a1) && equals_ci(gwas_a2, db_a2)) return true;
    if (equals_ci(gwas_a1, db_a2) && equals_ci(gwas_a2, db_a1)) {
        reversed = true;
        return true;
    }
    return false;
}

static bool is_annotation_initial_reason(InitialReason reason) {
    return reason == InitialReason::INVALID_CHR || reason == InitialReason::INVALID_POS ||
           reason == InitialReason::INVALID_A1 || reason == InitialReason::INVALID_A2 ||
           reason == InitialReason::SAME_ALLELES;
}

static std::string unmatched_output_name(const std::string& output) {
    if (ends_with(output, ".gz")) {
        return output.substr(0, output.size() - 3) + ".unmatch.gz";
    }
    return output + ".unmatch";
}

static std::string initial_reason_name(InitialReason reason) {
    switch (reason) {
        case InitialReason::SHORT_ROW: return "short/malformed row";
        case InitialReason::INVALID_OR: return "invalid OR";
        case InitialReason::NO_SE_SOURCE: return "no valid SE/P source";
        case InitialReason::INVALID_BETA_SOURCE: return "invalid beta source";
        case InitialReason::INVALID_SE_SOURCE: return "invalid SE source";
        case InitialReason::INVALID_FREQ_SOURCE: return "invalid freq source";
        case InitialReason::INVALID_N_SOURCE: return "invalid N source";
        case InitialReason::INVALID_CHR: return "invalid CHR";
        case InitialReason::INVALID_POS: return "invalid POS";
        case InitialReason::INVALID_A1: return "invalid A1";
        case InitialReason::INVALID_A2: return "invalid A2";
        case InitialReason::SAME_ALLELES: return "identical A1/A2";
        default: return "pass";
    }
}

static std::string final_reason_name(FinalReason reason) {
    switch (reason) {
        case FinalReason::STD_EFFECT_FAILED: return "std-effect failed";
        case FinalReason::RSID_NO_CHRPOS: return "rsID no CHR:POS match";
        case FinalReason::RSID_ALLELE_MISMATCH: return "rsID allele mismatch";
        case FinalReason::RSID_INVALID: return "invalid annotated rsID";
        case FinalReason::MISSING_SNP: return "missing SNP";
        case FinalReason::INVALID_A1: return "invalid A1";
        case FinalReason::INVALID_A2: return "invalid A2";
        case FinalReason::SAME_ALLELES: return "identical A1/A2";
        case FinalReason::INVALID_FREQ: return "invalid freq";
        case FinalReason::MAF_FILTER: return "MAF filter";
        case FinalReason::INVALID_BETA: return "invalid beta";
        case FinalReason::INVALID_SE: return "invalid SE";
        case FinalReason::INVALID_P: return "invalid P";
        case FinalReason::INVALID_N: return "invalid N";
        case FinalReason::DUPLICATE_SNP: return "duplicate SNP";
        default: return "pass";
    }
}

static std::string_view selected_value(
    const std::vector<std::string_view>& raw_fields,
    int raw_index,
    const std::vector<std::string>& override_values,
    size_t row_index
) {
    if (!override_values.empty() && row_index < override_values.size() && !override_values[row_index].empty()) {
        return trim_view(override_values[row_index]);
    }
    return field_at(raw_fields, raw_index);
}

} // namespace

namespace {

static void apply_rsid_annotation(WorkflowData& data, const Args_GWAStoolkit& args) {
    if (!args.do_rsid_impu) return;

    std::unordered_map<uint64_t, std::vector<size_t>> candidates;
    candidates.reserve(data.lines.size());
    std::vector<std::string_view> fields;

    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.initial_keep[i]) continue;
        split_views(data.lines[i], data.delimiter, fields);
        const int chromosome = canonical_chr_code(std::string(field_at(fields, data.cols.chr)));
        int64_t position = 0;
        parse_positive_i64(field_at(fields, data.cols.pos), position);
        candidates[make_position_key(chromosome, position)].push_back(i);
    }

    LineReader db_reader(args.dbsnp_file);
    std::string line;
    const bool is_bim = ends_with(args.dbsnp_file, ".bim") || ends_with(args.dbsnp_file, ".bim.gz");
    Delimiter db_delimiter = Delimiter::WHITESPACE;
    int db_chr = -1;
    int db_pos = -1;
    int db_a1 = -1;
    int db_a2 = -1;
    int db_rsid = -1;

    if (!is_bim) {
        if (!db_reader.getline(line)) throw std::runtime_error("Empty dbSNP file.");
        db_delimiter = detect_delimiter(line);
        const std::vector<std::string> db_header = split_strings(line, db_delimiter);
        db_chr = find_column(db_header, args.d_chr);
        db_pos = find_column(db_header, args.d_pos);
        db_a1 = find_column(db_header, args.d_A1);
        db_a2 = find_column(db_header, args.d_A2);
        db_rsid = find_column(db_header, args.d_rsid);
        require_column(db_chr, args.d_chr, "dbSNP annotation");
        require_column(db_pos, args.d_pos, "dbSNP annotation");
        require_column(db_a1, args.d_A1, "dbSNP annotation");
        require_column(db_a2, args.d_A2, "dbSNP annotation");
        require_column(db_rsid, args.d_rsid, "dbSNP annotation");
    } else {
        db_chr = 0;
        db_rsid = 1;
        db_pos = 3;
        db_a1 = 4;
        db_a2 = 5;
    }

    uint64_t scanned = 0;
    uint64_t chrpos_hits = 0;
    uint64_t forward = 0;
    uint64_t reverse = 0;
    std::vector<std::string_view> db_fields;
    std::vector<std::string_view> gwas_fields;

    while (db_reader.getline(line)) {
        if (trim_view(line).empty()) continue;
        ++scanned;
        if (is_bim && scanned == 1) db_delimiter = detect_delimiter(line);
        split_views(line, db_delimiter, db_fields);
        const int needed = std::max({db_chr, db_pos, db_a1, db_a2, db_rsid});
        if (needed < 0 || db_fields.size() <= static_cast<size_t>(needed)) continue;

        const int chromosome = canonical_chr_code(std::string(field_at(db_fields, db_chr)));
        int64_t position = 0;
        if (chromosome < 0 || !parse_positive_i64(field_at(db_fields, db_pos), position) ||
            position > static_cast<int64_t>(std::numeric_limits<uint32_t>::max())) {
            continue;
        }

        const auto candidate = candidates.find(make_position_key(chromosome, position));
        if (candidate == candidates.end()) continue;
        ++chrpos_hits;

        const std::string_view reference_a1 = field_at(db_fields, db_a1);
        const std::string_view reference_a2 = field_at(db_fields, db_a2);
        const std::string_view reference_rsid = field_at(db_fields, db_rsid);
        const bool valid_reference_alleles = !is_missing_text(reference_a1) &&
                                             !is_missing_text(reference_a2);

        for (size_t row : candidate->second) {
            if (data.annotation[row] == AnnotationStatus::MATCHED) continue;
            if (data.annotation[row] == AnnotationStatus::NO_CHRPOS) {
                data.annotation[row] = AnnotationStatus::ALLELE_MISMATCH;
            }
            if (!valid_reference_alleles) continue;

            split_views(data.lines[row], data.delimiter, gwas_fields);
            bool reversed = false;
            if (!allele_pair_matches(
                    field_at(gwas_fields, data.cols.a1),
                    field_at(gwas_fields, data.cols.a2),
                    reference_a1,
                    reference_a2,
                    reversed)) {
                continue;
            }

            if (is_missing_text(reference_rsid)) {
                data.annotation[row] = AnnotationStatus::INVALID_RSID;
                continue;
            }

            data.snp_value[row] = std::string(trim_view(reference_rsid));
            data.annotation[row] = AnnotationStatus::MATCHED;
            if (reversed) ++reverse;
            else ++forward;
        }
    }

    uint64_t matched = 0;
    uint64_t no_chrpos = 0;
    uint64_t allele_mismatch = 0;
    uint64_t invalid_rsid = 0;
    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.initial_keep[i]) continue;
        switch (data.annotation[i]) {
            case AnnotationStatus::MATCHED: ++matched; break;
            case AnnotationStatus::NO_CHRPOS: ++no_chrpos; break;
            case AnnotationStatus::ALLELE_MISMATCH: ++allele_mismatch; break;
            case AnnotationStatus::INVALID_RSID: ++invalid_rsid; break;
            default: break;
        }
    }

    LOG_INFO("rsID annotation: matched = " + std::to_string(matched) +
             ", no CHR:POS = " + std::to_string(no_chrpos) +
             ", allele mismatch = " + std::to_string(allele_mismatch) +
             ", invalid rsID = " + std::to_string(invalid_rsid));
    LOG_VERBOSE("rsID database rows scanned = " + std::to_string(scanned) +
                ", CHR:POS hit records = " + std::to_string(chrpos_hits) +
                ", forward matches = " + std::to_string(forward) +
                ", reverse matches = " + std::to_string(reverse));
}

static FinalCounts apply_final_qc(WorkflowData& data, const Args_GWAStoolkit& args) {
    FinalCounts counts;
    const Columns& c = data.cols;
    const bool formatted_output = args.format != "gwas";
    const bool output_requires_p = args.format == "cojo" || args.format == "mrmega";
    const bool check_snp = args.do_rsid_impu || c.snp >= 0 || formatted_output || args.remove_dup_snp;
    const bool check_freq = c.freq >= 0 || formatted_output || args.std_effect;
    const bool check_beta = c.beta >= 0 || args.do_or2beta || args.std_effect || formatted_output;
    const bool check_se = c.se >= 0 || args.do_or2beta || args.std_effect || formatted_output;
    const bool check_p = c.p >= 0 || output_requires_p;
    const bool check_n = c.n >= 0 || args.do_compute_neff || formatted_output;
    const bool allow_missing_or_se = args.format == "gwas" && args.do_or2beta && !args.std_effect;

    LOG_INFO("Final QC:");
    LOG_INFO("  scope: operation results and final " + args.format + " output values");
    if (args.std_effect) LOG_INFO("  rule: standardized beta/SE calculation succeeded");
    if (args.do_rsid_impu) LOG_INFO("  rule: rsID annotation matched CHR/POS and alleles");
    if (check_snp) LOG_INFO("  rule: SNP is not empty, '.', NA, N/A, NULL, or NaN");
    if (formatted_output) LOG_INFO("  rule: A1/A2 are non-missing and different");
    if (check_freq) {
        LOG_INFO("  rule: 0 < freq < 1 and MAF >= " + format_double(args.maf_threshold));
    }
    if (check_beta) LOG_INFO("  rule: beta is finite");
    if (check_se) {
        LOG_INFO(std::string("  rule: 0 < SE < 900") +
                 (allow_missing_or_se ? " when SE is available (NA allowed for OR-only gwas output)" : ""));
    }
    if (check_p) LOG_INFO("  rule: 0 <= P <= 1");
    if (check_n) LOG_INFO("  rule: N is finite and > 0");

    std::vector<std::string_view> fields;
    auto reject = [&](size_t row, FinalReason reason) {
        data.final_keep[row] = 0;
        data.final_reason[row] = reason;
        counts.by_reason[static_cast<size_t>(reason)]++;
    };

    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.initial_keep[i]) continue;
        data.final_keep[i] = 1;
        split_views(data.lines[i], data.delimiter, fields);

        if (args.std_effect && (i >= data.std_ok.size() || !data.std_ok[i])) {
            reject(i, FinalReason::STD_EFFECT_FAILED);
            continue;
        }

        if (args.do_rsid_impu) {
            if (data.annotation[i] == AnnotationStatus::NO_CHRPOS) {
                reject(i, FinalReason::RSID_NO_CHRPOS);
                continue;
            }
            if (data.annotation[i] == AnnotationStatus::ALLELE_MISMATCH) {
                reject(i, FinalReason::RSID_ALLELE_MISMATCH);
                continue;
            }
            if (data.annotation[i] != AnnotationStatus::MATCHED || is_missing_text(data.snp_value[i])) {
                reject(i, FinalReason::RSID_INVALID);
                continue;
            }
        }

        const std::string_view snp = selected_value(fields, c.snp, data.snp_value, i);
        if (check_snp && is_missing_text(snp)) {
            reject(i, FinalReason::MISSING_SNP);
            continue;
        }

        if (formatted_output) {
            const std::string_view a1 = field_at(fields, c.a1);
            const std::string_view a2 = field_at(fields, c.a2);
            if (is_missing_text(a1) || a1 == "0") {
                reject(i, FinalReason::INVALID_A1);
                continue;
            }
            if (is_missing_text(a2) || a2 == "0") {
                reject(i, FinalReason::INVALID_A2);
                continue;
            }
            if (equals_ci(a1, a2)) {
                reject(i, FinalReason::SAME_ALLELES);
                continue;
            }
        }

        double value = 0.0;
        if (check_freq) {
            if (!valid_frequency(field_at(fields, c.freq), value)) {
                reject(i, FinalReason::INVALID_FREQ);
                continue;
            }
            if (value < args.maf_threshold || value > 1.0 - args.maf_threshold) {
                reject(i, FinalReason::MAF_FILTER);
                continue;
            }
        }

        if (check_beta && !parse_finite_double(selected_value(fields, c.beta, data.beta_value, i), value)) {
            reject(i, FinalReason::INVALID_BETA);
            continue;
        }

        if (check_se && !valid_se(selected_value(fields, c.se, data.se_value, i), value)) {
            if (!allow_missing_or_se) {
                reject(i, FinalReason::INVALID_SE);
                continue;
            }
        }

        if (check_p && !valid_p(field_at(fields, c.p), value)) {
            reject(i, FinalReason::INVALID_P);
            continue;
        }

        if (check_n && !valid_positive(selected_value(fields, c.n, data.n_value, i), value)) {
            reject(i, FinalReason::INVALID_N);
            continue;
        }

        counts.passed++;
    }

    LOG_INFO("Final QC result before deduplication: " + std::to_string(counts.passed) +
             " passed, " + std::to_string(
                 std::count(data.initial_keep.begin(), data.initial_keep.end(), uint8_t{1}) - counts.passed) +
             " removed.");
    for (size_t i = 1; i < counts.by_reason.size(); ++i) {
        if (!counts.by_reason[i]) continue;
        LOG_INFO("  removed " + final_reason_name(static_cast<FinalReason>(i)) +
                 ": " + std::to_string(counts.by_reason[i]));
    }
    return counts;
}

static uint64_t remove_final_duplicates(WorkflowData& data, const Args_GWAStoolkit& args) {
    if (!args.remove_dup_snp) return 0;

    struct BestRow {
        double p = std::numeric_limits<double>::infinity();
        size_t row = 0;
    };

    std::unordered_map<std::string, BestRow> best;
    best.reserve(data.lines.size());
    std::vector<std::string_view> fields;
    uint64_t removed = 0;

    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.final_keep[i]) continue;
        split_views(data.lines[i], data.delimiter, fields);
        const std::string snp(selected_value(fields, data.cols.snp, data.snp_value, i));
        double p = std::numeric_limits<double>::infinity();
        if (data.cols.p >= 0) {
            double parsed = 0.0;
            if (valid_p(field_at(fields, data.cols.p), parsed)) p = parsed;
        }

        auto [it, inserted] = best.emplace(snp, BestRow{p, i});
        if (inserted) continue;
        if (p < it->second.p) {
            const size_t old = it->second.row;
            data.final_keep[old] = 0;
            data.final_reason[old] = FinalReason::DUPLICATE_SNP;
            it->second = BestRow{p, i};
        } else {
            data.final_keep[i] = 0;
            data.final_reason[i] = FinalReason::DUPLICATE_SNP;
        }
        ++removed;
    }

    LOG_INFO("Duplicate SNP removal: " + std::to_string(removed) + " removed" +
             (data.cols.p >= 0 ? " (lowest P retained)." : " (first occurrence retained)."));
    return removed;
}

static void replace_or_append(
    std::vector<std::string>& fields,
    int index,
    const std::string& value
) {
    if (index >= 0 && static_cast<size_t>(index) < fields.size()) fields[static_cast<size_t>(index)] = value;
    else fields.push_back(value);
}

static void write_unmatched_rows(const WorkflowData& data, const Args_GWAStoolkit& args) {
    if (!args.do_rsid_impu) return;
    Writer unmatched(unmatched_output_name(args.out_file), "gwas");
    if (!unmatched.good()) throw std::runtime_error("Cannot open rsID unmatched output.");

    uint64_t written = 0;
    for (size_t i = 0; i < data.lines.size(); ++i) {
        const bool invalid_annotation_input = !data.initial_keep[i] &&
                                              is_annotation_initial_reason(data.initial_reason[i]);
        const bool attempted_and_unmatched = data.initial_keep[i] &&
                                             data.annotation[i] != AnnotationStatus::MATCHED;
        if (!invalid_annotation_input && !attempted_and_unmatched) continue;
        unmatched.write_line(data.lines[i]);
        ++written;
    }
    LOG_INFO("rsID unmatched rows written: " + std::to_string(written) +
             " -> " + unmatched_output_name(args.out_file));
}

static void write_final_output(const WorkflowData& data, const Args_GWAStoolkit& args) {
    Writer output(args.out_file, args.format);
    if (!output.good()) throw std::runtime_error("Cannot open output file: " + args.out_file);

    if (args.format == "gwas") {
        std::vector<std::string> output_header = data.header;
        if (args.do_or2beta && data.cols.beta < 0) output_header.push_back(args.col_beta);
        if (args.do_or2beta && data.cols.se < 0) output_header.push_back(args.col_se);
        if (args.do_compute_neff && data.cols.n < 0) output_header.push_back(args.col_n);
        if (args.do_rsid_impu && data.cols.snp < 0) output_header.push_back(args.col_SNP);
        output.write_line(join_tabs(output_header));

        for (size_t i = 0; i < data.lines.size(); ++i) {
            if (!data.final_keep[i]) continue;
            std::vector<std::string> fields = split_strings_preserve(data.lines[i], data.delimiter);
            if (args.do_or2beta || args.std_effect) {
                replace_or_append(fields, data.cols.beta, data.beta_value[i]);
                replace_or_append(fields, data.cols.se, data.se_value[i]);
            }
            if (args.do_compute_neff) replace_or_append(fields, data.cols.n, data.n_value[i]);
            if (args.do_rsid_impu) replace_or_append(fields, data.cols.snp, data.snp_value[i]);
            output.write_line(join_tabs(fields));
        }
        return;
    }

    FormatEngine engine;
    const FormatSpec spec = engine.get_format(args.format);
    output.write_line(join_tabs(spec.cols));
    std::vector<std::string_view> fields;

    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.final_keep[i]) continue;
        split_views(data.lines[i], data.delimiter, fields);
        FormatEngine::RowView row;
        row.SNP = {selected_value(fields, data.cols.snp, data.snp_value, i), true};
        row.A1 = {field_at(fields, data.cols.a1), true};
        row.A2 = {field_at(fields, data.cols.a2), true};
        row.freq = {field_at(fields, data.cols.freq), true};
        row.beta = {selected_value(fields, data.cols.beta, data.beta_value, i), true};
        row.se = {selected_value(fields, data.cols.se, data.se_value, i), true};
        row.p = {field_at(fields, data.cols.p), data.cols.p >= 0};
        row.N = {selected_value(fields, data.cols.n, data.n_value, i), true};
        output.write_line(engine.format_line_fast(spec, row));
    }
}

} // namespace

namespace {

static void resolve_and_validate_columns(WorkflowData& data, const Args_GWAStoolkit& args) {
    Columns& c = data.cols;
    c.snp = find_column(data.header, args.col_SNP);
    c.chr = find_column(data.header, args.g_chr);
    c.pos = find_column(data.header, args.g_pos);
    c.a1 = find_column(data.header, args.g_A1);
    c.a2 = find_column(data.header, args.g_A2);
    c.p = find_column(data.header, args.g_p);
    c.freq = find_column(data.header, args.col_freq);
    c.beta = find_column(data.header, args.col_beta);
    c.se = find_column(data.header, args.col_se);
    c.n = find_column(data.header, args.col_n);
    c.odds_ratio = find_column(data.header, args.col_or);
    if (args.is_column) {
        c.cases = find_column(data.header, args.case_col);
        c.controls = find_column(data.header, args.control_col);
    }

    const bool formatted_output = args.format != "gwas";
    const bool output_requires_p = args.format == "cojo" || args.format == "mrmega";
    const bool input_n_for_std = args.std_effect && !args.is_single && !args.is_column && !args.has_sample_size;

    if (args.do_or2beta) require_column(c.odds_ratio, args.col_or, "OR to beta/SE");
    if (args.do_rsid_impu) {
        require_column(c.chr, args.g_chr, "rsID annotation");
        require_column(c.pos, args.g_pos, "rsID annotation");
        require_column(c.a1, args.g_A1, "rsID annotation");
        require_column(c.a2, args.g_A2, "rsID annotation");
    }
    if (args.std_effect) {
        require_column(c.freq, args.col_freq, "std-effect");
        if (!args.do_or2beta) {
            require_column(c.beta, args.col_beta, "std-effect");
            require_column(c.se, args.col_se, "std-effect");
        } else if (c.se < 0 && c.p < 0) {
            throw std::runtime_error("OR to beta/SE followed by std-effect requires an input SE or P column.");
        }
    }
    if (args.is_column) {
        require_column(c.cases, args.case_col, "sample-size calculation");
        require_column(c.controls, args.control_col, "sample-size calculation");
    }
    if (input_n_for_std) require_column(c.n, args.col_n, "std-effect");

    if (formatted_output) {
        if (!args.do_rsid_impu) require_column(c.snp, args.col_SNP, "final " + args.format + " output");
        require_column(c.a1, args.g_A1, "final " + args.format + " output");
        require_column(c.a2, args.g_A2, "final " + args.format + " output");
        require_column(c.freq, args.col_freq, "final " + args.format + " output");
        if (!args.do_or2beta) {
            require_column(c.beta, args.col_beta, "final " + args.format + " output");
            require_column(c.se, args.col_se, "final " + args.format + " output");
        } else if (c.se < 0 && c.p < 0) {
            throw std::runtime_error("Final " + args.format + " output requires SE, but neither input SE nor P is available.");
        }
        if (output_requires_p) require_column(c.p, args.g_p, "final " + args.format + " output");
        if (!args.do_compute_neff) require_column(c.n, args.col_n, "final " + args.format + " output");
    }

    if (args.remove_dup_snp && !args.do_rsid_impu) {
        require_column(c.snp, args.col_SNP, "duplicate SNP removal");
    }

    LOG_VERBOSE("Resolved columns: SNP=" + std::to_string(c.snp) +
                ", CHR=" + std::to_string(c.chr) +
                ", POS=" + std::to_string(c.pos) +
                ", A1=" + std::to_string(c.a1) +
                ", A2=" + std::to_string(c.a2) +
                ", freq=" + std::to_string(c.freq) +
                ", beta=" + std::to_string(c.beta) +
                ", SE=" + std::to_string(c.se) +
                ", P=" + std::to_string(c.p) +
                ", N=" + std::to_string(c.n));
}

static WorkflowData read_workflow_input(const Args_GWAStoolkit& args) {
    WorkflowData data;
    LineReader reader(args.gwas_file);
    std::string line;
    if (!reader.getline(line)) throw std::runtime_error("Empty GWAS summary file.");

    data.delimiter = detect_delimiter(line);
    data.header = split_strings(line, data.delimiter);
    if (data.header.empty()) throw std::runtime_error("GWAS header is empty.");

    resolve_and_validate_columns(data, args);

    uint64_t blank_lines = 0;
    data.lines.reserve(1 << 20);
    while (reader.getline(line)) {
        if (trim_view(line).empty()) {
            ++blank_lines;
            continue;
        }
        data.lines.push_back(line);
    }

    const size_t n = data.lines.size();
    data.initial_keep.assign(n, 1);
    data.initial_reason.assign(n, InitialReason::PASS);
    data.final_keep.assign(n, 0);
    data.final_reason.assign(n, FinalReason::PASS);

    if (args.do_or2beta || args.std_effect) {
        data.beta_value.resize(n);
        data.se_value.resize(n);
    }
    if (args.do_compute_neff) {
        data.n_value.resize(n);
        data.n_effective.assign(n, std::numeric_limits<double>::quiet_NaN());
    }
    if (args.std_effect) data.std_ok.assign(n, 0);
    if (args.do_rsid_impu) {
        data.snp_value.resize(n);
        data.annotation.assign(n, AnnotationStatus::NO_CHRPOS);
    }

    LOG_INFO("Loaded GWAS rows: " + std::to_string(n) +
             (blank_lines ? " (blank rows skipped: " + std::to_string(blank_lines) + ")" : ""));
    return data;
}

static InitialCounts apply_initial_qc(WorkflowData& data, const Args_GWAStoolkit& args) {
    LOG_INFO("Initial QC:");
    LOG_INFO("  scope: input structure and sources consumed by enabled operations");
    if (args.do_or2beta) LOG_INFO("  OR: finite and > 0");
    if (args.std_effect) {
        LOG_INFO(args.do_or2beta
            ? "  std-effect source: OR-derived beta plus valid SE or 0 < P <= 1"
            : "  std-effect source: finite beta and 0 < SE < 900");
        LOG_INFO("  std-effect frequency: 0 < freq < 1");
    }
    if (args.is_column) {
        LOG_INFO("  sample-size source: per-row case/control values are finite and > 0");
    } else if (args.std_effect && !args.is_single && !args.has_sample_size) {
        LOG_INFO("  sample-size source: input N values are finite and > 0");
    } else if (args.is_single) {
        LOG_INFO("  sample-size source: fixed case/control values validated from flags");
    } else if (args.has_sample_size) {
        LOG_INFO("  sample-size source: fixed N validated from flags");
    }
    if (args.do_rsid_impu) LOG_INFO("  annotation inputs: valid CHR/POS/A1/A2");

    InitialCounts counts;
    std::vector<std::string_view> fields;
    const Columns& c = data.cols;
    const bool final_needs_se = args.format != "gwas";
    const bool require_or_se_path = args.std_effect || final_needs_se;

    auto reject = [&](size_t row, InitialReason reason) {
        data.initial_keep[row] = 0;
        data.initial_reason[row] = reason;
        counts.by_reason[static_cast<size_t>(reason)]++;
    };

    for (size_t i = 0; i < data.lines.size(); ++i) {
        split_views(data.lines[i], data.delimiter, fields);
        if (fields.size() < data.header.size()) {
            reject(i, InitialReason::SHORT_ROW);
            continue;
        }

        if (args.do_or2beta) {
            double odds_ratio = 0.0;
            if (!parse_finite_double(field_at(fields, c.odds_ratio), odds_ratio) || odds_ratio <= 0.0) {
                reject(i, InitialReason::INVALID_OR);
                continue;
            }
            if (require_or_se_path) {
                double value = 0.0;
                const bool has_valid_se = c.se >= 0 && valid_se(field_at(fields, c.se), value);
                const bool has_valid_p = c.p >= 0 && valid_p_for_se(field_at(fields, c.p), value);
                if (!has_valid_se && !has_valid_p) {
                    reject(i, InitialReason::NO_SE_SOURCE);
                    continue;
                }
            }
        }

        if (args.std_effect) {
            double value = 0.0;
            if (!args.do_or2beta && !parse_finite_double(field_at(fields, c.beta), value)) {
                reject(i, InitialReason::INVALID_BETA_SOURCE);
                continue;
            }
            if (!args.do_or2beta && !valid_se(field_at(fields, c.se), value)) {
                reject(i, InitialReason::INVALID_SE_SOURCE);
                continue;
            }
            if (!valid_frequency(field_at(fields, c.freq), value)) {
                reject(i, InitialReason::INVALID_FREQ_SOURCE);
                continue;
            }
        }

        if (args.is_column) {
            double cases = 0.0;
            double controls = 0.0;
            if (!valid_positive(field_at(fields, c.cases), cases) ||
                !valid_positive(field_at(fields, c.controls), controls)) {
                reject(i, InitialReason::INVALID_N_SOURCE);
                continue;
            }
        } else if (args.std_effect && !args.is_single && !args.has_sample_size) {
            double sample_size = 0.0;
            if (!valid_positive(field_at(fields, c.n), sample_size)) {
                reject(i, InitialReason::INVALID_N_SOURCE);
                continue;
            }
        }

        if (args.do_rsid_impu) {
            const std::string_view chr = field_at(fields, c.chr);
            if (canonical_chr_code(std::string(chr)) < 0) {
                reject(i, InitialReason::INVALID_CHR);
                continue;
            }
            int64_t position = 0;
            if (!parse_positive_i64(field_at(fields, c.pos), position) ||
                position > static_cast<int64_t>(std::numeric_limits<uint32_t>::max())) {
                reject(i, InitialReason::INVALID_POS);
                continue;
            }
            const std::string_view a1 = field_at(fields, c.a1);
            const std::string_view a2 = field_at(fields, c.a2);
            if (is_missing_text(a1) || a1 == "0") {
                reject(i, InitialReason::INVALID_A1);
                continue;
            }
            if (is_missing_text(a2) || a2 == "0") {
                reject(i, InitialReason::INVALID_A2);
                continue;
            }
            if (equals_ci(a1, a2)) {
                reject(i, InitialReason::SAME_ALLELES);
                continue;
            }
        }

        counts.passed++;
    }

    LOG_INFO("Initial QC result: " + std::to_string(counts.passed) + " passed, " +
             std::to_string(data.lines.size() - counts.passed) + " removed.");
    for (size_t i = 1; i < counts.by_reason.size(); ++i) {
        if (!counts.by_reason[i]) continue;
        LOG_INFO("  removed " + initial_reason_name(static_cast<InitialReason>(i)) +
                 ": " + std::to_string(counts.by_reason[i]));
    }
    return counts;
}

static void apply_or_to_beta(WorkflowData& data, const Args_GWAStoolkit& args) {
    if (!args.do_or2beta) return;

    uint64_t converted = 0;
    uint64_t se_reused = 0;
    uint64_t se_derived = 0;
    uint64_t se_unavailable = 0;
    std::vector<std::string_view> fields;

    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.initial_keep[i]) continue;
        split_views(data.lines[i], data.delimiter, fields);

        double odds_ratio = 0.0;
        parse_finite_double(field_at(fields, data.cols.odds_ratio), odds_ratio);
        const double beta = std::log(odds_ratio);
        data.beta_value[i] = format_double(beta);
        ++converted;

        double se = 0.0;
        if (data.cols.se >= 0 && valid_se(field_at(fields, data.cols.se), se)) {
            data.se_value[i] = format_double(se);
            ++se_reused;
            continue;
        }

        double p = 0.0;
        if (data.cols.p >= 0 && valid_p_for_se(field_at(fields, data.cols.p), p)) {
            const double z = StatFunc::p2z_two_tailed(p);
            const double derived = z > 0.0 ? std::fabs(beta) / z : std::numeric_limits<double>::quiet_NaN();
            if (std::isfinite(derived) && derived > 0.0 && derived < 900.0) {
                data.se_value[i] = format_double(derived);
                ++se_derived;
                continue;
            }
        }

        data.se_value[i] = "NA";
        ++se_unavailable;
    }

    LOG_INFO("OR to beta/SE: beta generated = " + std::to_string(converted) +
             ", SE reused = " + std::to_string(se_reused) +
             ", SE derived from P = " + std::to_string(se_derived) +
             ", SE unavailable = " + std::to_string(se_unavailable));
}

static double effective_n(double cases, double controls) {
    const double total = cases + controls;
    if (!std::isfinite(total) || total <= 0.0) return std::numeric_limits<double>::quiet_NaN();
    return 4.0 * cases * controls / total;
}

static void apply_sample_size(WorkflowData& data, const Args_GWAStoolkit& args) {
    if (!args.do_compute_neff) return;

    uint64_t generated = 0;
    uint64_t failed = 0;
    std::vector<std::string_view> fields;

    const double fixed_total = args.is_single
        ? static_cast<double>(args.case_n) + static_cast<double>(args.control_n)
        : (args.has_sample_size ? args.sample_size : std::numeric_limits<double>::quiet_NaN());
    const double fixed_effective = args.is_single
        ? effective_n(args.case_n, args.control_n)
        : (args.has_sample_size ? args.sample_size : std::numeric_limits<double>::quiet_NaN());

    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.initial_keep[i]) continue;
        split_views(data.lines[i], data.delimiter, fields);

        double total = fixed_total;
        double neff = fixed_effective;
        if (args.is_column) {
            double cases = 0.0;
            double controls = 0.0;
            valid_positive(field_at(fields, data.cols.cases), cases);
            valid_positive(field_at(fields, data.cols.controls), controls);
            total = cases + controls;
            neff = effective_n(cases, controls);
        } else if (args.std_effect && !args.is_single && !args.has_sample_size) {
            valid_positive(field_at(fields, data.cols.n), total);
            neff = total;
        }

        const double output_n = args.std_effect ? neff : total;
        if (!std::isfinite(output_n) || output_n <= 0.0 ||
            (args.std_effect && (!std::isfinite(neff) || neff <= 0.0))) {
            data.n_value[i] = "NA";
            data.n_effective[i] = std::numeric_limits<double>::quiet_NaN();
            ++failed;
            continue;
        }

        data.n_value[i] = format_double(output_n);
        data.n_effective[i] = neff;
        ++generated;
    }

    LOG_INFO(std::string(args.std_effect ? "Sample size/effective N" : "Sample size") +
             ": generated = " + std::to_string(generated) +
             ", failed = " + std::to_string(failed));
}

static bool standardize_effect(
    double frequency,
    double beta,
    double se,
    double sample_size,
    double& beta_out,
    double& se_out
) {
    if (!(frequency > 0.0 && frequency < 1.0)) return false;
    if (!(se > 0.0 && se < 900.0)) return false;
    if (!std::isfinite(sample_size) || sample_size <= 0.0) return false;

    const double z = beta / se;
    const double denominator = 2.0 * frequency * (1.0 - frequency) * (sample_size + z * z);
    if (!std::isfinite(denominator) || denominator <= 0.0) return false;

    se_out = 1.0 / std::sqrt(denominator);
    beta_out = z * se_out;
    return std::isfinite(beta_out) && std::isfinite(se_out) && se_out > 0.0;
}

static void apply_std_effect(WorkflowData& data, const Args_GWAStoolkit& args) {
    if (!args.std_effect) return;

    uint64_t succeeded = 0;
    uint64_t failed = 0;
    std::vector<std::string_view> fields;

    for (size_t i = 0; i < data.lines.size(); ++i) {
        if (!data.initial_keep[i]) continue;
        split_views(data.lines[i], data.delimiter, fields);

        double frequency = 0.0;
        double beta = 0.0;
        double se = 0.0;
        const std::string_view beta_source = selected_value(fields, data.cols.beta, data.beta_value, i);
        const std::string_view se_source = selected_value(fields, data.cols.se, data.se_value, i);

        const bool inputs_ok = valid_frequency(field_at(fields, data.cols.freq), frequency) &&
                               parse_finite_double(beta_source, beta) &&
                               valid_se(se_source, se) &&
                               i < data.n_effective.size() &&
                               std::isfinite(data.n_effective[i]) && data.n_effective[i] > 0.0;
        double beta_new = 0.0;
        double se_new = 0.0;
        if (inputs_ok && standardize_effect(
                frequency, beta, se, data.n_effective[i], beta_new, se_new)) {
            data.beta_value[i] = format_double(beta_new);
            data.se_value[i] = format_double(se_new);
            data.std_ok[i] = 1;
            ++succeeded;
        } else {
            data.beta_value[i] = "NA";
            data.se_value[i] = "NA";
            data.std_ok[i] = 0;
            ++failed;
        }
    }

    LOG_INFO("Standardized effect: success = " + std::to_string(succeeded) +
             ", failed = " + std::to_string(failed));
}

} // namespace

void run_unified_workflow(const Args_GWAStoolkit& args) {
    WorkflowData data = read_workflow_input(args);
    const InitialCounts initial = apply_initial_qc(data, args);
    if (initial.passed == 0) throw std::runtime_error("No GWAS rows passed Initial QC.");

    if (args.do_or2beta) apply_or_to_beta(data, args);
    if (args.do_compute_neff) apply_sample_size(data, args);
    if (args.std_effect) apply_std_effect(data, args);
    if (args.do_rsid_impu) apply_rsid_annotation(data, args);

    FinalCounts final = apply_final_qc(data, args);
    const uint64_t duplicates = remove_final_duplicates(data, args);
    if (duplicates <= final.passed) final.passed -= duplicates;

    if (args.do_rsid_impu) write_unmatched_rows(data, args);
    write_final_output(data, args);

    LOG_INFO("Workflow summary: raw rows = " + std::to_string(data.lines.size()) +
             ", Initial QC passed = " + std::to_string(initial.passed) +
             ", final rows = " + std::to_string(final.passed));
    if (final.passed == 0) LOG_WARN("No rows remain in the final output.");
}
