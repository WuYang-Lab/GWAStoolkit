#include "computeNeff.hpp"

#include "FormatEngine.hpp"
#include "gwasQC.hpp"
#include "linereader.hpp"
#include "log.hpp"
#include "util.hpp"
#include "writer.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <limits>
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

static inline double calc_neff(double cs, double ct) {
    double s = cs + ct;
    if (s <= 0) return 0.0;
    return 4.0 * cs * ct / s;
}

static inline bool std_effect(
    double freq,
    double beta_old,
    double se_old,
    double Neff,
    double &beta_new,
    double &se_new
) {
    if (freq <= 0.0 || freq >= 1.0) return false;
    if (se_old <= 0.0) return false;
    if (se_old >= 900.0) return false; // 999 is used as a missing-SE sentinel by or2beta.
    if (!std::isfinite(Neff) || Neff <= 0.0) return false;

    double z = beta_old / se_old;
    double denom = 2.0 * freq * (1.0 - freq) * (Neff + z * z);
    if (denom <= 0.0) return false;

    se_new = 1.0 / sqrt(denom);
    beta_new = z * se_new;
    return true;
}

static int find_n_col(const std::vector<std::string>& header, const std::string& requested) {
    int idx = find_col(header, requested);
    if (idx >= 0) return idx;

    for (size_t i = 0; i < header.size(); i++) {
        std::string h = header[i];
        std::transform(h.begin(), h.end(), h.begin(), ::tolower);
        if (h == "n") return static_cast<int>(i);
    }
    return -1;
}

void run_computeNeff(const Args_CalNeff& P) {
    FormatEngine FE;
    FormatSpec spec = FE.get_format(P.format);
    Writer fout(P.out_file, P.format);

    if (!fout.good()) {
        LOG_ERROR("Cannot open output: " + P.out_file);
        exit(1);
    }

    LineReader reader(P.gwas_file);
    std::string line;
    if (!reader.getline(line)) {
        LOG_ERROR("Empty GWAS file: " + P.gwas_file);
        exit(1);
    }
    strip_cr_inplace(line);
    auto header = split(line);

    int idx_snp = find_col(header, P.col_SNP);
    require(idx_snp >= 0 || (P.format == "gwas" && !P.remove_dup_snp),
            "GWAS missing required column [" + P.col_SNP + "] for computeNeff.");

    int idx_A1 = find_col(header, P.g_A1);
    require(idx_A1 >= 0 || P.format == "gwas",
            "GWAS missing required column [" + P.g_A1 + "] for computeNeff.");

    int idx_A2 = find_col(header, P.g_A2);
    require(idx_A2 >= 0 || P.format == "gwas",
            "GWAS missing required column [" + P.g_A2 + "] for computeNeff.");

    int idx_freq = find_col(header, P.col_freq);
    require(idx_freq >= 0 || (!P.std_effect && P.format == "gwas"),
            "GWAS missing required column [" + P.col_freq + "] for computeNeff.");

    int idx_beta = find_col(header, P.col_beta);
    require(idx_beta >= 0 || (!P.std_effect && P.format == "gwas"),
            "GWAS missing required column [" + P.col_beta + "] for computeNeff.");

    int idx_se = find_col(header, P.col_se);
    require(idx_se >= 0 || (!P.std_effect && P.format == "gwas"),
            "GWAS missing required column [" + P.col_se + "] for computeNeff.");

    int idx_p = find_col(header, P.g_p);
    bool final_format_requires_p = (P.format == "cojo" || P.format == "mrmega");
    require(idx_p >= 0 || P.format == "gwas" || !final_format_requires_p,
            "GWAS missing required column [" + P.g_p + "] for computeNeff.");

    int idx_N = find_n_col(header, P.col_n);
    bool has_N = (idx_N >= 0);
    require(!P.std_effect || P.is_single || P.is_column || P.has_sample_size || has_N,
            "--std-effect requires --case/--control, --case-col/--control-col, "
            "a fixed total N from --N/--n, or an input total-N column [" + P.col_n + "].");

    int idx_case = -1;
    int idx_control = -1;
    if (P.is_column) {
        idx_case = find_col(header, P.case_col);
        idx_control = find_col(header, P.control_col);
        require(idx_case >= 0, "Cannot find case column: " + P.case_col);
        require(idx_control >= 0, "Cannot find control column: " + P.control_col);
    }

    double fixed_total_n = std::numeric_limits<double>::quiet_NaN();
    double fixed_scale_n = std::numeric_limits<double>::quiet_NaN();
    if (P.is_single) {
        fixed_total_n = static_cast<double>(P.case_n) + static_cast<double>(P.control_n);
        fixed_scale_n = calc_neff(P.case_n, P.control_n);
        if (!std::isfinite(fixed_total_n) || fixed_total_n <= 0.0 ||
            !std::isfinite(fixed_scale_n) || fixed_scale_n <= 0.0) {
            LOG_ERROR("Invalid fixed case/control: " +
                      std::to_string(P.case_n) + "," + std::to_string(P.control_n));
            exit(1);
        }
        if (P.std_effect) {
            LOG_INFO("Fixed binary effective N = " + std::to_string(fixed_scale_n));
        } else {
            LOG_INFO("Fixed total N = " + std::to_string(fixed_total_n));
        }
    } else if (P.has_sample_size) {
        fixed_total_n = P.sample_size;
        fixed_scale_n = P.sample_size;
        LOG_INFO("Fixed total N = " + std::to_string(fixed_total_n));
    }

    std::vector<std::string> lines;
    lines.reserve(1 << 20);
    while (reader.getline(line)) {
        if (line.empty()) continue;
        strip_cr_inplace(line);
        lines.push_back(line);
    }

    size_t n = lines.size();
    LOG_VERBOSE("Loaded " + to_string(n) + " GWAS lines for computeNeff.");

    std::vector<bool> keep(n, true);
    bool can_qc = (idx_beta >= 0 || idx_se >= 0 || idx_freq >= 0 || idx_p >= 0 || idx_N >= 0);
    if (can_qc) {
        LOG_VERBOSE("QC applied in partial-column mode.");
        gwas_basic_qc(lines, header, idx_beta, idx_se, idx_freq, idx_p, idx_N, keep, P.maf_threshold);
    } else {
        LOG_VERBOSE("QC skipped in computeNeff: no usable QC columns.");
    }

    if (P.remove_dup_snp) {
        std::vector<string> snp_vec(n);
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

    if (P.format == "gwas") {
        string h;
        for (size_t i = 0; i < header.size(); i++) {
            if (i) h += "\t";
            h += header[i];
        }
        if (!has_N) h += "\t" + P.col_n;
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
    add_stop_col(idx_freq, stop);
    add_stop_col(idx_beta, stop);
    add_stop_col(idx_se, stop);
    add_stop_col(idx_p, stop);
    add_stop_col(idx_N, stop);
    add_stop_col(idx_case, stop);
    add_stop_col(idx_control, stop);

    std::vector<int> col2slot(stop + 1, -1);
    if (idx_snp >= 0) col2slot[idx_snp] = 0;
    if (idx_A1 >= 0) col2slot[idx_A1] = 1;
    if (idx_A2 >= 0) col2slot[idx_A2] = 2;
    if (idx_freq >= 0) col2slot[idx_freq] = 3;
    if (idx_beta >= 0) col2slot[idx_beta] = 4;
    if (idx_se >= 0) col2slot[idx_se] = 5;
    if (idx_p >= 0) col2slot[idx_p] = 6;
    if (idx_case >= 0) col2slot[idx_case] = 7;
    if (idx_control >= 0) col2slot[idx_control] = 8;
    if (idx_N >= 0) col2slot[idx_N] = 9;

    bool can_standardize = (P.std_effect && idx_freq >= 0 && idx_beta >= 0 && idx_se >= 0);

    for (size_t i = 0; i < n; i++) {
        if (!keep[i]) continue;

        const std::string &ln = lines[i];
        std::string_view outs[10] = {};
        int cols = 0;
        if (stop >= 0) {
            cols = scan_to_stop_col(std::string_view(ln), stop, col2slot, outs, 10);
            if (cols < stop + 1) continue;
        }

        double output_n = NAN;
        double scale_n = NAN;
        if (P.is_single) {
            output_n = P.std_effect ? fixed_scale_n : fixed_total_n;
            scale_n = fixed_scale_n;
        } else if (P.is_column) {
            double cs = 0.0;
            double ct = 0.0;
            if (!parse_double_strict(outs[7], cs)) continue;
            if (!parse_double_strict(outs[8], ct)) continue;
            double total = cs + ct;
            double eff = calc_neff(cs, ct);
            output_n = P.std_effect ? eff : total;
            scale_n = eff;
        } else if (P.has_sample_size) {
            output_n = P.sample_size;
            scale_n = P.sample_size;
        } else if (P.std_effect && has_N) {
            if (!parse_double_strict(outs[9], output_n)) continue;
            scale_n = output_n;
        }

        if (!std::isfinite(output_n) || output_n <= 0.0) continue;
        if (P.std_effect && (!std::isfinite(scale_n) || scale_n <= 0.0)) continue;
        std::string n_str = std::to_string(output_n);

        double freq_old = 0.0;
        double beta_old = 0.0;
        double se_old = 0.0;
        double beta_new = 0.0;
        double se_new = 0.0;
        bool ok_std = false;

        if (can_standardize &&
            parse_double_strict(outs[3], freq_old) &&
            parse_double_strict(outs[4], beta_old) &&
            parse_double_strict(outs[5], se_old)) {
            ok_std = std_effect(freq_old, beta_old, se_old, scale_n, beta_new, se_new);
        }

        std::string beta_str;
        std::string se_str;
        if (ok_std) {
            beta_str = std::to_string(beta_new);
            se_str = std::to_string(se_new);
        }

        if (P.format == "gwas") {
            std::string out = ln;
            if (ok_std) {
                replace_nth_column_inplace(out, idx_beta, beta_str);
                replace_nth_column_inplace(out, idx_se, se_str);
            }

            if (has_N) replace_nth_column_inplace(out, idx_N, n_str);
            else append_column_inplace(out, n_str);

            fout.write_line(out);
            continue;
        }

        auto vSNP = trim_ws(outs[0]);
        if (vSNP.empty()) continue;

        FormatEngine::RowView row;
        row.SNP = {vSNP, true};
        row.A1 = {trim_ws(outs[1]), true};
        row.A2 = {trim_ws(outs[2]), true};
        row.freq = {trim_ws(outs[3]), true};

        if (ok_std) {
            row.beta = {std::string_view(beta_str), true};
            row.se = {std::string_view(se_str), true};
        } else {
            row.beta = {trim_ws(outs[4]), true};
            row.se = {trim_ws(outs[5]), true};
        }

        row.p = {trim_ws(outs[6]), true};
        row.N = {std::string_view(n_str), true};

        fout.write_line(FE.format_line_fast(spec, row));
    }
}
