#include "or2beta.hpp"

#include "FormatEngine.hpp"
#include "StatFunc.hpp"
#include "gwasQC.hpp"
#include "linereader.hpp"
#include "log.hpp"
#include "util.hpp"
#include "writer.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <string_view>
#include <vector>

using namespace std;

static inline void strip_cr_inplace(std::string &s) {
    if (!s.empty() && s.back() == '\r') {
        s.pop_back();
        return;
    }
    s.erase(std::remove(s.begin(), s.end(), '\r'), s.end());
}

static inline std::string_view trim_ws(std::string_view sv) {
    while (!sv.empty() && (sv.front() == ' ' || sv.front() == '\t')) sv.remove_prefix(1);
    while (!sv.empty() && (sv.back() == ' ' || sv.back() == '\t' || sv.back() == '\r')) sv.remove_suffix(1);
    return sv;
}

static inline int scan_to_stop_col(
    std::string_view line,
    int stop_col,
    const std::vector<int> &col2slot,
    std::string_view *outs,
    int nouts
) {
    (void)nouts;
    size_t start = 0;
    int col = 0;

    for (size_t j = 0; j <= line.size(); ++j) {
        if (j == line.size() || line[j] == '\t') {
            if (col <= stop_col) {
                int slot = col2slot[col];
                if (slot >= 0) {
                    outs[slot] = std::string_view(line.data() + start, j - start);
                }
            }
            ++col;
            start = j + 1;
            if (col - 1 == stop_col) break;
        }
    }
    return col;
}

static inline bool parse_double_strict(std::string_view sv, double &out) {
    sv = trim_ws(sv);
    if (sv.empty()) return false;

    char buf[128];
    if (sv.size() < sizeof(buf)) {
        std::memcpy(buf, sv.data(), sv.size());
        buf[sv.size()] = '\0';

        errno = 0;
        char *end = nullptr;
        out = std::strtod(buf, &end);
        if (end == buf) return false;
        if (*end != '\0') return false;
        if (errno == ERANGE) return false;
        return std::isfinite(out);
    }

    std::string tmp(sv);
    errno = 0;
    char *end = nullptr;
    out = std::strtod(tmp.c_str(), &end);
    if (end == tmp.c_str()) return false;
    if (*end != '\0') return false;
    if (errno == ERANGE) return false;
    return std::isfinite(out);
}

static inline void replace_nth_column_inplace(std::string &line, int col_idx, const std::string &value) {
    if (col_idx < 0) return;

    size_t start = 0;
    for (int c = 0; c < col_idx; ++c) {
        start = line.find('\t', start);
        if (start == std::string::npos) return;
        ++start;
    }

    size_t end = line.find('\t', start);
    if (end == std::string::npos) {
        line.replace(start, line.size() - start, value);
    } else {
        line.replace(start, end - start, value);
    }
}

static inline void append_column_inplace(std::string &line, const std::string &value) {
    if (!line.empty()) line.push_back('\t');
    line += value;
}

static inline void add_stop_col(int idx, int &stop) {
    if (idx >= 0) stop = std::max(stop, idx);
}

void run_or2beta(const Args_Or2Beta& P) {
    LineReader lr(P.gwas_file);
    string line;

    if (!lr.getline(line)) {
        LOG_ERROR("Empty GWAS summary file in or2beta.");
        exit(1);
    }
    strip_cr_inplace(line);
    auto header = split(line);

    int idx_snp = find_col(header, P.col_SNP);
    require(idx_snp >= 0 || (P.format == "gwas" && !P.remove_dup_snp),
            "GWAS missing required column [" + P.col_SNP + "] for or2beta.");

    int idx_A1 = find_col(header, P.g_A1);
    require(idx_A1 >= 0 || P.format == "gwas",
            "GWAS missing required column [" + P.g_A1 + "] for or2beta.");

    int idx_A2 = find_col(header, P.g_A2);
    require(idx_A2 >= 0 || P.format == "gwas",
            "GWAS missing required column [" + P.g_A2 + "] for or2beta.");

    int idx_or = find_col(header, P.col_or);
    require(idx_or >= 0, "GWAS missing required column [" + P.col_or + "] for or2beta.");

    int idx_freq = find_col(header, P.col_freq);
    require(idx_freq >= 0 || P.format == "gwas",
            "GWAS missing required column [" + P.col_freq + "] for or2beta.");

    int idx_beta = find_col(header, P.col_beta);
    int idx_se = find_col(header, P.col_se);
    int idx_p = find_col(header, P.g_p);
    if (idx_se < 0 && idx_p < 0) {
        LOG_WARN("No SE/P column found for or2beta; generated SE will be set to 999.");
    }

    int idx_n = find_col(header, P.col_n);

    std::vector<std::string> lines;
    lines.reserve(1 << 20);
    while (lr.getline(line)) {
        if (line.empty()) continue;
        strip_cr_inplace(line);
        lines.push_back(line);
    }

    size_t n = lines.size();
    LOG_VERBOSE("Loaded " + to_string(n) + " GWAS lines for or2beta.");

    std::vector<bool> keep(n, true);
    bool can_qc = (idx_freq >= 0 || idx_p >= 0 || idx_n >= 0 || idx_se >= 0);
    if (can_qc) {
        LOG_VERBOSE("QC applied in partial-column mode.");
        gwas_basic_qc(lines, header, -1, idx_se, idx_freq, idx_p, idx_n, keep, P.maf_threshold);
    } else {
        LOG_VERBOSE("QC skipped in or2beta: no usable QC columns.");
    }

    if (P.remove_dup_snp) {
        vector<string> snp_vec(n);
        int stop_dup = idx_snp;
        std::vector<int> col2slot_dup(stop_dup + 1, -1);
        col2slot_dup[idx_snp] = 0;

        for (size_t i = 0; i < n; i++) {
            if (!keep[i]) continue;
            std::string_view outs[1] = {};
            int cols = scan_to_stop_col(std::string_view(lines[i]), stop_dup, col2slot_dup, outs, 1);
            if (cols < stop_dup + 1) continue;
            auto v = trim_ws(outs[0]);
            if (!v.empty()) snp_vec[i].assign(v.data(), v.size());
        }
        gwas_remove_dup(lines, header, idx_p, snp_vec, keep);
    }

    FormatEngine FE;
    FormatSpec spec = FE.get_format(P.format);
    Writer fout(P.out_file, P.format);
    if (!fout.good()) {
        LOG_ERROR("Cannot open output file: " + P.out_file);
        exit(1);
    }

    if (P.format == "gwas") {
        string h;
        for (size_t i = 0; i < header.size(); i++) {
            if (i) h += "\t";
            h += header[i];
        }
        if (idx_beta < 0) h += "\t" + P.col_beta;
        if (idx_se < 0) h += "\t" + P.col_se;
        fout.write_line(h);
    } else {
        string h;
        for (size_t i = 0; i < spec.cols.size(); i++) {
            if (i) h += "\t";
            h += spec.cols[i];
        }
        fout.write_line(h);
    }

    int stop = -1;
    add_stop_col(idx_snp, stop);
    add_stop_col(idx_A1, stop);
    add_stop_col(idx_A2, stop);
    add_stop_col(idx_or, stop);
    add_stop_col(idx_freq, stop);
    add_stop_col(idx_se, stop);
    add_stop_col(idx_p, stop);
    add_stop_col(idx_n, stop);

    std::vector<int> col2slot(stop + 1, -1);
    if (idx_snp >= 0) col2slot[idx_snp] = 0;
    if (idx_A1 >= 0) col2slot[idx_A1] = 1;
    if (idx_A2 >= 0) col2slot[idx_A2] = 2;
    if (idx_or >= 0) col2slot[idx_or] = 3;
    if (idx_freq >= 0) col2slot[idx_freq] = 4;
    if (idx_se >= 0) col2slot[idx_se] = 5;
    if (idx_p >= 0) col2slot[idx_p] = 6;
    if (idx_n >= 0) col2slot[idx_n] = 7;

    for (size_t i = 0; i < n; i++) {
        if (!keep[i]) continue;

        const std::string &ln = lines[i];
        std::string_view outs[8] = {};
        int cols = scan_to_stop_col(std::string_view(ln), stop, col2slot, outs, 8);
        if (cols < stop + 1) continue;

        double ORv = NAN;
        if (!parse_double_strict(outs[3], ORv)) continue;
        if (!(ORv > 0.0) || !std::isfinite(ORv)) continue;

        double beta = std::log(ORv);
        double se = NAN;

        if (idx_se >= 0) {
            double sev = NAN;
            if (parse_double_strict(outs[5], sev) && sev > 0.0) {
                se = sev;
            }
        }

        if (!std::isfinite(se)) {
            if (idx_p >= 0) {
                double pval = NAN;
                if (parse_double_strict(outs[6], pval) && pval > 0.0 && pval <= 1.0) {
                    double z = StatFunc::p2z_two_tailed(pval);
                    se = (z > 0 ? std::fabs(beta) / z : 999.0);
                } else {
                    se = 999.0;
                }
            } else {
                se = 999.0;
            }
        }

        std::string beta_str = std::to_string(beta);
        std::string se_str = std::to_string(se);

        if (P.format == "gwas") {
            std::string out = ln;
            if (idx_beta >= 0) replace_nth_column_inplace(out, idx_beta, beta_str);
            else append_column_inplace(out, beta_str);

            if (idx_se >= 0) replace_nth_column_inplace(out, idx_se, se_str);
            else append_column_inplace(out, se_str);

            fout.write_line(out);
            continue;
        }

        auto vSNP = trim_ws(outs[0]);
        if (vSNP.empty()) continue;

        FormatEngine::RowView row;
        row.SNP = {vSNP, true};
        row.A1 = {trim_ws(outs[1]), true};
        row.A2 = {trim_ws(outs[2]), true};
        row.freq = {trim_ws(outs[4]), true};

        if (idx_n >= 0) row.N = {trim_ws(outs[7]), true};
        else row.N = {{}, false};

        if (idx_p >= 0) row.p = {trim_ws(outs[6]), true};
        else row.p = {{}, false};

        row.beta = {std::string_view(beta_str), true};
        row.se = {std::string_view(se_str), true};

        fout.write_line(FE.format_line_fast(spec, row));
    }
}
