//
//  rsidImpu.cpp
//  GWAStoolkit
//  Created by Lulu Shi on 24/11/2025.
//  Copyright © 2025 Lulu Shi. All rights reserved.
//

#include "linereader.hpp"
#include "writer.hpp"  // support .gz format out
#include "log.hpp"
#include "util.hpp"
#include "gwasQC.hpp" // basic QC
#include "FormatEngine.hpp"
#include "rsidImpu.hpp"

#include <algorithm>
#include <cctype>
// #include <charconv>             //  from_chars
#include <cstdint>
#include <climits>
#include <fstream>
#include <iostream>
#include <limits>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <string>

using namespace std;

// =======================================================
// GWAS minimal record for merge
// =======================================================

struct GWASRecord {
    size_t    index;     // original line index
    int       chr;       // chr_code
    int64_t   pos;
    uint32_t  a1_start;
    uint32_t  a1_len;
    uint32_t  a2_start;
    uint32_t  a2_len;
};

// ---------------- small utilities ----------------
static inline void strip_cr_inplace(std::string &s) {
    // [OPT-0]更快：绝大多�?\r在行�?
    if (!s.empty() && s.back() == '\r') { s.pop_back(); return; }
    s.erase(std::remove(s.begin(), s.end(), '\r'), s.end());
}

static inline vector<string> split_tab(const string& s)
{
    // 仅用�?header（极少次数），保留原实现
    vector<string> out;
    size_t start = 0;
    while (true) {
        size_t pos = s.find('\t', start);
        if (pos == string::npos) {
            out.emplace_back(s.substr(start));
            break;
        }
        out.emplace_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

//  预计�?SNP �?span：start,len（避免每条输出重�?find '\t'�?
static inline bool get_col_span(std::string_view line, int col_idx, uint32_t &st, uint32_t &len){
    if (col_idx < 0) return false;

    size_t start = 0;
    for (int c = 0; c < col_idx; ++c){
        size_t p = line.find('\t', start);
        if (p == std::string_view::npos) return false;
        start = p + 1;
    }

    size_t end = line.find('\t', start);
    if (end == std::string_view::npos) end = line.size();

    // �?正确判断：end 不能小于 start
    if (start > line.size() || end < start) return false;

    st  = static_cast<uint32_t>(start);
    len = static_cast<uint32_t>(end - start);
    return true;
}


static inline bool view_to_span(std::string_view full, std::string_view sub, uint32_t &st, uint32_t &len){
    if (sub.empty()) return false;
    const char* b = full.data();
    const char* s = sub.data();
    if (s < b || s > b + full.size()) return false;
    size_t off = static_cast<size_t>(s - b);
    if (off + sub.size() > full.size()) return false;
    if (off > std::numeric_limits<uint32_t>::max() || sub.size() > std::numeric_limits<uint32_t>::max()) return false;
    st = static_cast<uint32_t>(off);
    len = static_cast<uint32_t>(sub.size());
    return true;
}

static inline std::string_view span_view(const std::string& line, uint32_t st, uint32_t len){
    if (st > line.size() || static_cast<size_t>(st) + len > line.size()) return std::string_view{};
    return std::string_view(line.data() + st, len);
}
static inline char low(char c){
    return (char)std::tolower((unsigned char)c);
}

//  parse int64
static inline std::string_view trim_ws(std::string_view sv){
    while (!sv.empty() && (sv.front() == ' ' || sv.front() == '\t')) sv.remove_prefix(1);
    while (!sv.empty() && (sv.back()  == ' ' || sv.back()  == '\t' || sv.back() == '\r')) sv.remove_suffix(1);
    return sv;
}

static inline bool parse_i64(std::string_view sv, int64_t &out) {
    sv = trim_ws(sv);
    if (sv.empty()) return false;

    size_t i = 0;
    bool neg = false;
    if (sv[i] == '+' || sv[i] == '-') {
        neg = (sv[i] == '-');
        ++i;
        if (i == sv.size()) return false;
    }

    int64_t val = 0;
    for (; i < sv.size(); ++i) {
        unsigned char c = (unsigned char)sv[i];
        if (c < '0' || c > '9') return false;
        int digit = int(c - '0');

        // overflow check
        if (val > (LLONG_MAX - digit) / 10) return false;
        val = val * 10 + digit;
    }

    out = neg ? -val : val;
    return true;
}


static inline bool starts_with_ci(std::string_view s, std::string_view p){
    if (s.size() < p.size()) return false;
    for (size_t i=0;i<p.size();++i){
        if (low(s[i]) != low(p[i])) return false;
    }
    return true;
}

static inline bool eq_ci(std::string_view a, std::string_view b){
    if (a.size() != b.size()) return false;
    for (size_t i=0;i<a.size();++i){
        if (low(a[i]) != low(b[i])) return false;
    }
    return true;
}

// 严格整数解析：必须整串都是数字（不允�?"1.11" 这种�?
static int find_col_ci(const std::vector<std::string>& header, const std::string& colname) {
    for (size_t i = 0; i < header.size(); ++i) {
        if (eq_ci(header[i], colname)) return static_cast<int>(i);
    }
    return -1;
}

static inline int allele_pair_match_direction(std::string_view g1, std::string_view g2,
                                              std::string_view d1, std::string_view d2){
    g1 = trim_ws(g1);
    g2 = trim_ws(g2);
    d1 = trim_ws(d1);
    d2 = trim_ws(d2);
    if (g1.empty() || g2.empty() || d1.empty() || d2.empty()) return 0;
    if (eq_ci(g1, d1) && eq_ci(g2, d2)) return 1;
    if (eq_ci(g1, d2) && eq_ci(g2, d1)) return 2;
    return 0;
}

static inline bool allele_pair_match_unordered(std::string_view g1, std::string_view g2,
                                               std::string_view d1, std::string_view d2){
    return allele_pair_match_direction(g1, g2, d1, d2) != 0;
}
static inline bool parse_int_strict(std::string_view sv, int &out) {
    int64_t v = 0;
    if (!parse_i64(sv, v)) return false;
    if (v < INT_MIN || v > INT_MAX) return false;
    out = (int)v;
    return true;
}

//[OPT-1] 用string_view 快�?canonical_chr （避�?string 分配�?
static inline int canonical_chr_code_sv(std::string_view sv) {
    sv = trim_ws(sv);
    if (sv.empty()) return -1;

    // 去掉 CHR 前缀（大小写不敏感）
    if (starts_with_ci(sv, "CHR")) {
        sv.remove_prefix(3);
        sv = trim_ws(sv);
        if (sv.empty()) return -1;
    }

    // RefSeq: NC_000001.11 -> 1; NC_000023.11 -> 23; NC_012920.1 -> 25(MT)
    if (starts_with_ci(sv, "NC_")) {
        sv.remove_prefix(3);
        sv = trim_ws(sv);

        // 至少需�?6 位数�?
        if (sv.size() < 6) return -1;

        std::string_view num6 = sv.substr(0, 6);

        int v = 0;
        // �?必须解析 num6，而不�?sv（sv 里会�?".11"�?
        if (!parse_int_strict(num6, v)) return -1;

        // �?注意：这里不能先限制 v<=25，因�?12920 需要映射到 MT
        if (1 <= v && v <= 22) return v;
        if (v == 23) return 23;
        if (v == 24) return 24;
        if (v == 12920) return 25; // NC_012920.* -> MT
        return -1;
    }

    // 常用别名：M / MT / MTDNA
    if (eq_ci(sv, "X")) return 23;
    if (eq_ci(sv, "Y")) return 24;
    if (eq_ci(sv, "M") || eq_ci(sv, "MT") || eq_ci(sv, "MTDNA")) return 25;

    // 数字染色体（严格�?
    int v = 0;
    if (!parse_int_strict(sv, v)) return -1;
    if (v <= 0 || v > 25) return -1;
    return v;
}

static inline void replace_nth_column_inplace(
    std::string &line,
    int col_idx,
    const std::string &value
){
    size_t start = 0;
    for (int c = 0; c < col_idx; ++c){
        start = line.find('\t', start);
        if (start == std::string::npos) return;
        ++start;
    }

    size_t end = line.find('\t', start);
    if (end == std::string::npos){
        line.replace(start, line.size() - start, value);
    } else {
        line.replace(start, end - start, value);
    }
}


// =======================================================
// [OPT-1] Tab 扫描器：支持“扫到某一列就停”（dbSNP 核心提速）
// =======================================================
struct TabState {
    size_t i = 0;
    int col  = 0;
};

// 扫描�?stop_col（包�?stop_col），遇到目标列则写入对应 view；支持多次调用继续扫描（�?TabState�?
static inline void scan_upto_col(
    std::string_view line,
    int stop_col,
    int cCHR, int cPOS, int cA1, int cA2, int cRS,
    std::string_view& vCHR,
    std::string_view& vPOS,
    std::string_view& vA1,
    std::string_view& vA2,
    std::string_view& vRS,
    TabState& st
){
    size_t start = st.i;
    for (size_t j = st.i; j <= line.size(); ++j){
        if (j == line.size() || line[j] == '\t'){
            std::string_view sv(line.data() + start, j - start);
            int c = st.col;

            if (c == cCHR) vCHR = sv;
            if (c == cPOS) vPOS = sv;
            if (c == cA1)  vA1  = sv;
            if (c == cA2)  vA2  = sv;
            if (c == cRS)  vRS  = sv;

            st.col++;
            start = j + 1;
            
            if (c == stop_col){
                st.i = start;
                return;
            }
        }
    }
    st.i = line.size();
}

// 额外：输出格式化时需要更多列 -> �?7 个目标列
static inline void scan_upto_col7(
    std::string_view line,
    int stop_col,
    int cA1, int cA2, int cFreq, int cBeta, int cSe, int cP, int cN,
    std::string_view& vA1,
    std::string_view& vA2,
    std::string_view& vFreq,
    std::string_view& vBeta,
    std::string_view& vSe,
    std::string_view& vP,
    std::string_view& vN,
    TabState& st
){
    size_t start = st.i;
    for (size_t j = st.i; j <= line.size(); ++j){
        if (j == line.size() || line[j] == '\t') {
            std::string_view sv(line.data() + start, j - start);
            int c = st.col;

            if (c == cA1)   vA1   = sv;
            if (c == cA2)   vA2   = sv;
            if (c == cFreq) vFreq = sv;
            if (c == cBeta) vBeta = sv;
            if (c == cSe)   vSe   = sv;
            if (c == cP)    vP    = sv;
            if (c == cN)    vN    = sv;

            st.col++;
            start = j + 1;

            if (c == stop_col) {
                st.i = start;
                return;
            }
        }
    }
    st.i = line.size();
}

void process_rsidImpu(const Args_RsidImpu& P)
{    
    //================ 1. 读取 GWAS header =================
    LineReader reader(P.gwas_file);
    std::string line;
    if (!reader.getline(line)) {
        LOG_ERROR("Empty GWAS summary file.");
        exit(1);
    }
    strip_cr_inplace(line);

    auto header = split_tab(line);

    // check exist of user-selected SNP col
    int idx_SNP = find_col(header, P.col_SNP);
    if (idx_SNP < 0) idx_SNP = find_col_ci(header, P.col_SNP);
    bool has_SNP = (idx_SNP >= 0);
    
    // find the col, CHR, POS, A1, A2, P
    int gCHR     = find_col(header, P.g_chr); 
    require(gCHR >= 0, "GWAS missing required column [" + P.g_chr + "] for rsidImpu.");
    
    int gPOS     = find_col(header, P.g_pos);
    require(gPOS >= 0, "GWAS missing required column [" + P.g_pos + "] for rsidImpu.");

    int gA1      = find_col(header, P.g_A1);
    require(gA1 >= 0, "GWAS missing required column [" + P.g_A1 + "] for rsidImpu.");

    int gA2 = find_col(header, P.g_A2);
    require(gA2 >= 0, "GWAS missing required column [" + P.g_A2 + "] for rsidImpu.");
    LOG_VERBOSE("rsID GWAS column mapping: CHR=" + P.g_chr + "[" + std::to_string(gCHR) +
             "], POS=" + P.g_pos + "[" + std::to_string(gPOS) +
             "], A1=" + P.g_A1 + "[" + std::to_string(gA1) +
             "], A2=" + P.g_A2 + "[" + std::to_string(gA2) + "]");

    int idx_beta = find_col(header, P.col_beta);
    int idx_se   = find_col(header, P.col_se);
    int idx_freq = find_col(header, P.col_freq);
    int idx_pv   = find_col(header, P.g_p);
    int idx_n    = find_col(header, P.col_n);

    //================ 2. 读入 GWAS 数据�?=================
    std::vector<std::string> gwas_lines;
    gwas_lines.reserve(1 << 20); // 可调：减少扩容次数（不影响逻辑�?

    // �?GWAS 时直接构�?gwas_vec，避免第二次 split
    std::vector<GWASRecord> gwas_vec;
    gwas_vec.reserve(1 << 20);

    // 如果需要覆�?SNP 列，预计算每�?span
    std::vector<std::pair<uint32_t, uint32_t>> snp_span;
    if (P.format == "gwas" && has_SNP) snp_span.reserve(1 << 20);

    uint64_t gwas_invalid_chr = 0;
    uint64_t gwas_invalid_pos = 0;
    uint64_t gwas_unsupported_allele = 0;

    while (reader.getline(line)){
        if (line.empty()) continue;
        strip_cr_inplace(line);

        size_t idx = gwas_lines.size();
        gwas_lines.push_back(line);

        // 预存 SNP 列位�?
        if (P.format == "gwas" && has_SNP) {
            uint32_t st=std::numeric_limits<uint32_t>::max(), len=0;
            bool ok = get_col_span(std::string_view(gwas_lines.back()), idx_SNP, st, len);
            if (!ok) st = std::numeric_limits<uint32_t>::max();
            snp_span.emplace_back(st, len);
        }

        // 快解�?gCHR/gPOS/gA1/gA2 构建 gwas_vec（零拷贝 string_view
        std::string_view lv(gwas_lines.back());
        std::string_view vCHR, vPOS, vA1, vA2, vDummy;
        TabState st{0,0};

        int stop = std::max(std::max(gCHR, gPOS), std::max(gA1, gA2));
        scan_upto_col(lv, stop, gCHR, gPOS, gA1, gA2, -1, vCHR, vPOS, vA1, vA2, vDummy, st);

        int chr = canonical_chr_code_sv(vCHR);
        if (chr < 0) {
            ++gwas_invalid_chr;
            continue;
        }

        int64_t pos = 0;
        if (!parse_i64(trim_ws(vPOS), pos) || pos <= 0) {
            ++gwas_invalid_pos;
            continue;
        }

        std::string_view tA1 = trim_ws(vA1);
        std::string_view tA2 = trim_ws(vA2);
        uint32_t a1_start = 0, a1_len = 0, a2_start = 0, a2_len = 0;
        if (!view_to_span(lv, tA1, a1_start, a1_len) ||
            !view_to_span(lv, tA2, a2_start, a2_len)) {
            ++gwas_unsupported_allele;
            continue;
        }

        GWASRecord rec;
        rec.index    = idx;
        rec.chr      = chr;
        rec.pos      = pos;
        rec.a1_start = a1_start;
        rec.a1_len   = a1_len;
        rec.a2_start = a2_start;
        rec.a2_len   = a2_len;
        gwas_vec.push_back(rec);
    }
    
    size_t n = gwas_lines.size();
    LOG_VERBOSE("Loaded GWAS lines (data): " + std::to_string(n));
    LOG_VERBOSE("GWAS rsID candidate summary: usable CHR/POS/allele rows = " +
             std::to_string(gwas_vec.size()) +
             ", invalid CHR = " + std::to_string(gwas_invalid_chr) +
             ", invalid POS = " + std::to_string(gwas_invalid_pos) +
             ", unsupported allele = " + std::to_string(gwas_unsupported_allele));
    //================ 基础 QC：过滤无�?N/beta/se/freq/P =================
    double maf   = P.maf_threshold;

    bool can_qc =  (idx_beta >= 0 ||
                    idx_se   >= 0 ||
                    idx_freq >= 0 ||
                    idx_pv   >= 0 ||
                    idx_n    >= 0);


    // 内部匹配循环�?uint8_t 更快；但 QC/dup 可能还用 vector<bool> -> 做一次性转�?
    std::vector<bool> keep_qc_bool(n, true);
    std::vector<uint8_t> keep_qc_u8(n, 1);

    if (can_qc) {
        LOG_VERBOSE("QC applied in partial-column mode.");
        gwas_basic_qc(gwas_lines, header, idx_beta, idx_se, idx_freq, idx_pv, idx_n, keep_qc_bool, maf);
        for (size_t i=0; i<n; ++i) keep_qc_u8[i] = keep_qc_bool[i] ? 1 : 0;
    } else {
        LOG_VERBOSE("QC skipped in rsID annotation: no usable QC columns.");
    }

    //================ 构建排序用的 GWASRecord 向量 =================
    // �?chr, pos 排序（稳定排序）
    std::stable_sort(gwas_vec.begin(), gwas_vec.end(),
        [](const GWASRecord& a, const GWASRecord& b){
            if (a.chr != b.chr) return a.chr < b.chr;
            return a.pos < b.pos;
        }
    );

    LOG_VERBOSE("GWAS records sorted by CHR:POS for rsID matching.");

    //================ 准备匹配结果容器 =================
    // vector<uint8_t> 替代 vector<bool>
    std::vector<uint8_t> keep_u8(n, 0); // 是否最终进入主输出
    std::vector<uint8_t> chrpos_seen_u8(n, 0);
    std::vector<std::string> rsid_vec(n); // 匹配到的 rsID

    //================ 单通扫�?dbSNP（Two-pointer merge�?=================
    LineReader dbr(P.dbsnp_file);
    std::string dline;

    bool is_bim = ends_with(P.dbsnp_file, ".bim") || ends_with(P.dbsnp_file, ".bim.gz");

    int dCHR, dPOS, dA1, dA2, dRS;
    std::vector<std::string> dhdr;

    if (!is_bim) {
        // �?header 的一般表格格�?
        if (!dbr.getline(dline)) {
            LOG_ERROR("Empty dbSNP file.");
            exit(1);
        }
        strip_cr_inplace(dline);

        dhdr = split_tab(dline);
        dCHR = find_col(dhdr, P.d_chr);
        dPOS = find_col(dhdr, P.d_pos);
        dA1  = find_col(dhdr, P.d_A1);
        dA2  = find_col(dhdr, P.d_A2);
        dRS  = find_col(dhdr, P.d_rsid);

        if (dCHR<0 || dPOS<0 || dA1<0 || dA2<0 || dRS<0){
            LOG_ERROR("dbSNP header incomplete.");
            exit(1);
        }
    } else {
        // .bim / .bim.gz 格式：CHR RSID CM POS A1 A2
        dCHR = 0; dRS = 1; dPOS = 3; dA1 = 4; dA2 = 5;
    }

    LOG_VERBOSE("rsID dbSNP column mapping: CHR=" + P.d_chr + "[" + std::to_string(dCHR) +
             "], POS=" + P.d_pos + "[" + std::to_string(dPOS) +
             "], REF/A1=" + P.d_A1 + "[" + std::to_string(dA1) +
             "], ALT/A2=" + P.d_A2 + "[" + std::to_string(dA2) +
             "], RSID=" + P.d_rsid + "[" + std::to_string(dRS) + "]");
    LOG_VERBOSE("Build GWAS CHR:POS lookup for rsID matching.");

    struct PosRange {
        size_t begin;
        size_t end;
    };

    const int64_t max_u32_pos = static_cast<int64_t>(std::numeric_limits<uint32_t>::max());
    auto make_pos_key = [](int chr, int64_t pos) -> uint64_t {
        return (uint64_t(static_cast<uint32_t>(chr)) << 32) |
               uint64_t(static_cast<uint32_t>(pos));
    };

    std::unordered_map<uint64_t, PosRange> gwas_pos_ranges;
    gwas_pos_ranges.reserve(gwas_vec.size());

    size_t range_i = 0;
    while (range_i < gwas_vec.size()) {
        size_t range_j = range_i + 1;
        while (range_j < gwas_vec.size() &&
               gwas_vec[range_j].chr == gwas_vec[range_i].chr &&
               gwas_vec[range_j].pos == gwas_vec[range_i].pos) {
            ++range_j;
        }

        if (gwas_vec[range_i].pos > 0 && gwas_vec[range_i].pos <= max_u32_pos) {
            gwas_pos_ranges.emplace(
                make_pos_key(gwas_vec[range_i].chr, gwas_vec[range_i].pos),
                PosRange{range_i, range_j}
            );
        }
        range_i = range_j;
    }

    LOG_VERBOSE("GWAS CHR:POS lookup positions: " + std::to_string(gwas_pos_ranges.size()));
    LOG_VERBOSE("Start dbSNP stream matching by CHR:POS lookup.");

    uint64_t scanned_total = 0;
    uint64_t scanned_valid_chrpos = 0;
    uint64_t db_invalid_chr = 0;
    uint64_t db_invalid_pos = 0;
    uint64_t db_unsupported_allele = 0;
    uint64_t db_chrpos_hit_records = 0;
    uint64_t db_chrpos_miss_records = 0;
    uint64_t allele_forward_matches = 0;
    uint64_t allele_reverse_matches = 0;
    uint64_t allele_mismatch_examples = 0;

    int stop_min = std::max(dCHR, dPOS);
    int stop_all = std::max({dCHR, dPOS, dA1, dA2, dRS});

    while (dbr.getline(dline)){
        if (dline.empty()) continue;
        strip_cr_inplace(dline);
        ++scanned_total;

        std::string_view lv(dline);

        std::string_view vCHR, vPOS, vA1, vA2, vRS;
        TabState st{0,0};

        scan_upto_col(lv, stop_min, dCHR, dPOS, dA1, dA2, dRS, vCHR, vPOS, vA1, vA2, vRS, st);

        int dchr = canonical_chr_code_sv(vCHR);
        if (dchr < 0) {
            ++db_invalid_chr;
            continue;
        }

        int64_t dpos = 0;
        if (!parse_i64(trim_ws(vPOS), dpos) || dpos <= 0 || dpos > max_u32_pos) {
            ++db_invalid_pos;
            continue;
        }

        ++scanned_valid_chrpos;

        auto pos_it = gwas_pos_ranges.find(make_pos_key(dchr, dpos));
        if (pos_it == gwas_pos_ranges.end()) {
            ++db_chrpos_miss_records;
            if (scanned_total % 1000000ULL == 0) {
                LOG_VERBOSE("[dbSNP stream match] scanned " + std::to_string(scanned_total/1000000ULL) + "M lines.");
            }
            continue;
        }

        ++db_chrpos_hit_records;
        const PosRange range = pos_it->second;
        for (size_t gj = range.begin; gj < range.end; ++gj) {
            chrpos_seen_u8[gwas_vec[gj].index] = 1;
        }

        if (stop_all > stop_min){
            scan_upto_col(lv, stop_all, dCHR, dPOS, dA1, dA2, dRS, vCHR, vPOS, vA1, vA2, vRS, st);
        }

        std::string_view dA1 = trim_ws(vA1);
        std::string_view dA2 = trim_ws(vA2);
        if (dA1.empty() || dA2.empty()) {
            ++db_unsupported_allele;
            continue;
        }

        for (size_t gj = range.begin; gj < range.end; ++gj) {
            size_t orig_idx = gwas_vec[gj].index;
            const GWASRecord& grec = gwas_vec[gj];
            std::string_view gA1 = span_view(gwas_lines[orig_idx], grec.a1_start, grec.a1_len);
            std::string_view gA2 = span_view(gwas_lines[orig_idx], grec.a2_start, grec.a2_len);
            int match_dir = allele_pair_match_direction(gA1, gA2, dA1, dA2);
            if (keep_qc_u8[orig_idx] && match_dir != 0) {
                if (!keep_u8[orig_idx]) {
                    if (match_dir == 1) ++allele_forward_matches;
                    else ++allele_reverse_matches;
                }
                keep_u8[orig_idx] = 1;
                rsid_vec[orig_idx].assign(vRS.data(), vRS.size());
            } else if (keep_qc_u8[orig_idx] && !keep_u8[orig_idx] && allele_mismatch_examples < 20) {
                LOG_VERBOSE("rsID allele mismatch example: CHR=" + std::to_string(dchr) +
                         ", POS=" + std::to_string(dpos) +
                         ", GWAS_A1=" + std::string(gA1) +
                         ", GWAS_A2=" + std::string(gA2) +
                         ", dbSNP_A1=" + std::string(dA1) +
                         ", dbSNP_A2=" + std::string(dA2) +
                         ", dbSNP_RSID=" + std::string(vRS));
                ++allele_mismatch_examples;
            }
        }
        if(scanned_total % 1000000ULL == 0){
            LOG_VERBOSE("[dbSNP stream match] scanned " + std::to_string(scanned_total/1000000ULL) + "M lines.");
        }
    }

    LOG_VERBOSE("dbSNP stream matching finished. dbSNP lines scanned: " + std::to_string(scanned_total) +
            ", valid CHR/POS lines: " + std::to_string(scanned_valid_chrpos));
    LOG_VERBOSE("dbSNP rsID candidate summary: CHR/POS hit records = " +
             std::to_string(db_chrpos_hit_records) +
             ", CHR/POS miss records = " + std::to_string(db_chrpos_miss_records) +
             ", invalid CHR = " + std::to_string(db_invalid_chr) +
             ", invalid POS = " + std::to_string(db_invalid_pos) +
             ", unsupported allele = " + std::to_string(db_unsupported_allele));
    LOG_VERBOSE("rsID allele direction summary: forward matches = " +
             std::to_string(allele_forward_matches) +
             ", reverse matches = " + std::to_string(allele_reverse_matches));

    uint64_t qc_pass_rows = 0;
    uint64_t matched_rows = 0;
    uint64_t chrpos_seen_qc_rows = 0;
    uint64_t no_chrpos_qc_rows = 0;
    uint64_t allele_mismatch_qc_rows = 0;
    for (size_t i = 0; i < n; ++i) {
        if (keep_qc_u8[i]) ++qc_pass_rows;
        if (keep_u8[i]) ++matched_rows;
        if (keep_qc_u8[i] && chrpos_seen_u8[i]) ++chrpos_seen_qc_rows;
        if (keep_qc_u8[i] && !chrpos_seen_u8[i]) ++no_chrpos_qc_rows;
        if (keep_qc_u8[i] && chrpos_seen_u8[i] && !keep_u8[i]) ++allele_mismatch_qc_rows;
    }
    LOG_INFO("rsID annotation summary: input rows = " + std::to_string(qc_pass_rows) +
             ", chrpos matched = " + std::to_string(chrpos_seen_qc_rows) +
             ", allele matched = " + std::to_string(matched_rows) +
             ", no chrpos = " + std::to_string(no_chrpos_qc_rows) +
             ", allele mismatch = " + std::to_string(allele_mismatch_qc_rows));

    // Remove duplicated rsIDs after annotation when requested.
    if (P.remove_dup_snp) {
        std::vector<bool> keep_bool(n, false);
        for(size_t i=0; i<n; ++i) keep_bool[i] = (keep_u8[i] != 0);

        gwas_remove_dup(
            gwas_lines,
            header,
            idx_pv,
            rsid_vec,
            keep_bool
        );
        for (size_t i=0;i<n;++i) keep_u8[i] = keep_bool[i] ? 1 : 0;
    }
    
    //================ Writer（自�?txt / gz�?=================
    bool out_is_gz = ends_with(P.out_file, ".gz");

    std::string out_main    = P.out_file;
    std::string base        = P.out_file;
    if (out_is_gz && base.size() > 3) {
        base.erase(base.size() - 3);  // 去掉 ".gz"
    }
    std::string out_unmatch = out_is_gz ? (base + ".unmatch.gz") : (P.out_file + ".unmatch");
    
    Writer fout(out_main, P.format);
    Writer funm(out_unmatch, P.format);

    if (!fout.good() || !funm.good()) {
        LOG_ERROR("Error opening output file.");
        exit(1);
    }
    
    FormatEngine FE;
    FormatSpec spec = FE.get_format(P.format);

    // header
    if (P.format == "gwas") {
        // 原始 header + SNP
        std::string h;
        for (size_t j=0; j<header.size(); j++) {
            if (j) h += "\t";
            h += header[j];
        }
        if (!has_SNP) h += "\t" + P.col_SNP;
        fout.write_line(h);
    } else {
        // 格式�?header
        std::string h;
        for (size_t j=0; j<spec.cols.size(); j++) {
            if (j) h += "\t";
            h += spec.cols[j];
        }
        fout.write_line(h);
    }

    // ================= 9) 输出 =================
    // 不再每行�?unordered_map；使�?FormatEngine fast path

    // 计算扫描 stop_col（只�?format != gwas 时用�?
    int stop_out = gA1;
    stop_out = std::max(stop_out, gA2);
    stop_out = std::max(stop_out, idx_freq);
    stop_out = std::max(stop_out, idx_beta);
    stop_out = std::max(stop_out, idx_se);
    stop_out = std::max(stop_out, idx_pv);
    stop_out = std::max(stop_out, idx_n);
    
    for(size_t i=0; i<n; i++){
        if (!keep_u8[i]){
            funm.write_line(gwas_lines[i]);
            continue;
        }

        if (P.format == "gwas"){
            if (has_SNP) {
                // 直接�?span 替换 SNP 列（避免每次 find tab�?
                if (P.format == "gwas" && has_SNP && i < snp_span.size()) {
                    auto [st, len] = snp_span[i];
                    if (st != std::numeric_limits<uint32_t>::max()) {
                        gwas_lines[i].replace((size_t)st, (size_t)len, rsid_vec[i]);
                    } else {
                        // �?兜底：再算一�?span（防止预计算失败�?
                        uint32_t st2=0, len2=0;
                        if (get_col_span(std::string_view(gwas_lines[i]), idx_SNP, st2, len2)) {
                            gwas_lines[i].replace((size_t)st2, (size_t)len2, rsid_vec[i]);
                        } else {
                            // �?最终兜底：慢一点但不会�?
                            replace_nth_column_inplace(gwas_lines[i], idx_SNP, rsid_vec[i]);
                        }
                    }
                }
                fout.write_line(gwas_lines[i]);
            } else {
                fout.write_line(gwas_lines[i] + "\t" + rsid_vec[i]);
            }
            continue;
        }

        // format != gwas: 快解析需要的�?
        std::string_view lv(gwas_lines[i]);
        std::string_view vA1, vA2, vFreq, vBeta, vSe, vP, vN;
        TabState st{0,0};

        scan_upto_col7(lv, stop_out,
                       gA1, gA2, idx_freq, idx_beta, idx_se, idx_pv, idx_n,
                       vA1, vA2, vFreq, vBeta, vSe, vP, vN, st);

        // 使用 FormatEngine fast path
        FormatEngine::RowView row;
        row.SNP  = {std::string_view(rsid_vec[i]), true};
        row.A1   = {trim_ws(vA1), true};
        row.A2   = {trim_ws(vA2), true};

        row.freq = {trim_ws(vFreq), idx_freq >= 0};
        row.beta = {trim_ws(vBeta), idx_beta >= 0};
        row.se   = {trim_ws(vSe),   idx_se   >= 0};
        row.p    = {trim_ws(vP),    idx_pv   >= 0};
        row.N    = {trim_ws(vN),    idx_n    >= 0};
        
        fout.write_line(FE.format_line_fast(spec, row)); 
    }
}