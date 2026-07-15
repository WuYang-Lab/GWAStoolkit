#include "GWAStoolkit.hpp"

#include "computeNeff.hpp"
#include "convert.hpp"
#include "gadgets.hpp"
#include "log.hpp"
#include "or2beta.hpp"
#include "rsidImpu.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

namespace {

static const set<string> supported_formats = {
    "gwas", "cojo", "popcorn", "mrmega"
};

static const set<string> value_flags = {
    "--gwas-summary", "--out",
    "--SNP", "--chr", "--pos", "--A1", "--A2", "--pval",
    "--freq", "--beta", "--se", "--n", "--N",
    "--format", "--maf", "--threads", "--thread-num", "--log",
    "--dbsnp", "--dbchr", "--dbpos", "--dbA1", "--dbA2", "--dbrsid",
    "--or",
    "--case", "--control", "--case-col", "--control-col"
};

static const set<string> switch_flags = {
    "--remove-dup-snp", "--std-effect", "--keep-temp", "--verbose", "--help", "-h"
};

static const string app_name = "GWAStoolkit";

static void require_arg(bool cond, const string& msg) {
    if (!cond) {
        LOG_ERROR(msg);
        exit(1);
    }
}

static bool is_flag(const string& s) {
    return s.rfind("-", 0) == 0;
}

static void check_format(const string& fmt) {
    if (!supported_formats.count(fmt)) {
        LOG_ERROR("Unsupported format: " + fmt + " (supported: gwas, cojo, popcorn, mrmega)");
        exit(1);
    }
}

static bool parse_positive_double(const string& s, double& out) {
    size_t pos = 0;
    try {
        out = stod(s, &pos);
    } catch (...) {
        return false;
    }
    return pos == s.size() && std::isfinite(out) && out > 0.0;
}

static void parse_n_arg(Args_GWAStoolkit& P, const string& value) {
    double fixed_n = 0.0;
    if (parse_positive_double(value, fixed_n)) {
        P.has_sample_size = true;
        P.sample_size = fixed_n;
    } else {
        P.col_n = value;
    }
}

static void parse_common(Args_GWAStoolkit& P, const map<string,string>& args) {
    require_arg(args.count("--gwas-summary"), "Missing required: --gwas-summary");
    require_arg(args.count("--out"), "Missing required: --out");

    P.gwas_file = args.at("--gwas-summary");
    P.out_file = args.at("--out");

    if (args.count("--SNP")) P.col_SNP = args.at("--SNP");
    if (args.count("--chr")) P.g_chr = args.at("--chr");
    if (args.count("--pos")) P.g_pos = args.at("--pos");
    if (args.count("--A1")) P.g_A1 = args.at("--A1");
    if (args.count("--A2")) P.g_A2 = args.at("--A2");
    if (args.count("--pval")) P.g_p = args.at("--pval");
    if (args.count("--freq")) P.col_freq = args.at("--freq");
    if (args.count("--beta")) P.col_beta = args.at("--beta");
    if (args.count("--se")) P.col_se = args.at("--se");
    if (args.count("--n")) parse_n_arg(P, args.at("--n"));
    if (args.count("--N")) parse_n_arg(P, args.at("--N"));

    if (args.count("--format")) P.format = args.at("--format");
    check_format(P.format);

    if (args.count("--maf")) P.maf_threshold = stod(args.at("--maf"));
    if (args.count("--threads")) P.threads = stoi(args.at("--threads"));
    if (args.count("--thread-num")) P.threads = stoi(args.at("--thread-num"));
    require_arg(P.maf_threshold >= 0.0 && P.maf_threshold <= 0.5,
                "--maf must be between 0 and 0.5.");
    require_arg(P.threads > 0, "--threads must be positive.");

    if (args.count("--log")) {
        P.log_enabled = true;
        P.log_file = args.at("--log");
    }

    P.verbose = args.count("--verbose") > 0;
    P.remove_dup_snp = args.count("--remove-dup-snp") > 0;
    P.keep_temp = args.count("--keep-temp") > 0;
}

static void copy_common(
    const Args_GWAStoolkit& src,
    CommonArgs& dst,
    const string& input,
    const string& output,
    const string& format,
    bool remove_dup
) {
    dst.gwas_file = input;
    dst.out_file = output;
    dst.col_SNP = src.col_SNP;
    dst.g_chr = src.g_chr;
    dst.g_pos = src.g_pos;
    dst.g_A1 = src.g_A1;
    dst.g_A2 = src.g_A2;
    dst.g_p = src.g_p;
    dst.col_freq = src.col_freq;
    dst.col_beta = src.col_beta;
    dst.col_se = src.col_se;
    dst.col_n = src.col_n;
    dst.format = format;
    dst.remove_dup_snp = remove_dup;
    dst.maf_threshold = src.maf_threshold;
    dst.threads = src.threads;
    dst.log_enabled = src.log_enabled;
    dst.verbose = src.verbose;
    dst.log_file = src.log_file;
}

static Args_Or2Beta make_or2beta_args(
    const Args_GWAStoolkit& src,
    const string& input,
    const string& output,
    const string& format,
    bool remove_dup
) {
    Args_Or2Beta dst;
    copy_common(src, dst, input, output, format, remove_dup);
    dst.col_or = src.col_or;
    return dst;
}

static Args_CalNeff make_neff_args(
    const Args_GWAStoolkit& src,
    const string& input,
    const string& output,
    const string& format,
    bool remove_dup
) {
    Args_CalNeff dst;
    copy_common(src, dst, input, output, format, remove_dup);
    dst.is_single = src.is_single;
    dst.is_column = src.is_column;
    dst.has_sample_size = src.has_sample_size;
    dst.std_effect = src.std_effect;
    dst.case_n = src.case_n;
    dst.control_n = src.control_n;
    dst.sample_size = src.sample_size;
    dst.case_col = src.case_col;
    dst.control_col = src.control_col;
    return dst;
}

static Args_RsidImpu make_rsid_args(
    const Args_GWAStoolkit& src,
    const string& input,
    const string& output,
    const string& format,
    bool remove_dup
) {
    Args_RsidImpu dst;
    copy_common(src, dst, input, output, format, remove_dup);
    dst.dbsnp_file = src.dbsnp_file;
    dst.d_chr = src.d_chr;
    dst.d_pos = src.d_pos;
    dst.d_A1 = src.d_A1;
    dst.d_A2 = src.d_A2;
    dst.d_rsid = src.d_rsid;
    return dst;
}

static Args_Convert make_convert_args(
    const Args_GWAStoolkit& src,
    const string& input,
    const string& output,
    const string& format,
    bool remove_dup
) {
    Args_Convert dst;
    copy_common(src, dst, input, output, format, remove_dup);
    return dst;
}

static void configure_threads(int threads) {
#ifdef _OPENMP
    if (threads > 0) {
        omp_set_num_threads(threads);
    }
#else
    (void)threads;
#endif
}

static string format_seconds(long seconds) {
    long h = seconds / 3600;
    long m = (seconds % 3600) / 60;
    long s = seconds % 60;
    return to_string(h) + ":" + to_string(m) + ":" + to_string(s);
}

static bool setup_log_file(int argc, char* argv[]) {
    static ofstream log_ofs;
    for (int i = 1; i < argc; i++) {
        if (string(argv[i]) == "--log" && i + 1 < argc) {
            log_ofs.open(argv[i + 1]);
            if (!log_ofs) {
                LOG_ERROR("ERROR: cannot open log file");
                return false;
            }
            g_log = &log_ofs;
            break;
        }
    }
    return true;
}

static string temp_name(const string& out, const string& stage, size_t index) {
    auto now = chrono::high_resolution_clock::now().time_since_epoch().count();
    ostringstream oss;
    oss << out << ".gwastoolkit." << now << ".step" << index << "." << stage << ".tmp";
    return oss.str();
}

static void remove_temp(const string& path) {
    if (path.empty()) return;
    std::remove(path.c_str());
    std::remove((path + ".unmatch").c_str());
}

static string next_output(
    const Args_GWAStoolkit& P,
    bool is_last,
    const string& stage,
    size_t index
) {
    return is_last ? P.out_file : temp_name(P.out_file, stage, index);
}

static void print_banner() {
    cout << "************************************************\n";
    cout << "* GWAStoolkit                                 *\n";
    cout << "* GWAS summary statistics utility             *\n";
    cout << "* Authors: Loren Shi                           *\n";
    cout << "* MIT License                                  *\n";
    cout << "************************************************\n\n";
}

static string yesno(bool v) {
    return v ? "yes" : "no";
}

static vector<string> pipeline_steps(const Args_GWAStoolkit& P) {
    vector<string> steps;
    if (P.do_or2beta) steps.push_back("OR->beta/se");
    if (P.do_compute_neff) steps.push_back(P.std_effect ? "sample size/std-effect" : "sample size");
    if (P.do_rsid_impu) steps.push_back("rsID");

    bool has_transform = P.do_or2beta || P.do_compute_neff || P.do_rsid_impu;
    if ((P.format != "gwas") || !has_transform) steps.push_back("format");
    return steps;
}

static string join_steps(const vector<string>& steps) {
    string out;
    for (size_t i = 0; i < steps.size(); ++i) {
        if (i) out += " -> ";
        out += steps[i];
    }
    return out.empty() ? "none" : out;
}

static void print_options_summary(const Args_GWAStoolkit& P) {
    LOG_INFO("Options:");
    LOG_INFO("  input    : " + P.gwas_file);
    LOG_INFO("  output   : " + P.out_file);
    LOG_INFO("  format   : " + P.format);
    LOG_INFO("  threads  : " + to_string(P.threads));
    LOG_INFO("  pipeline : " + join_steps(pipeline_steps(P)));
    LOG_VERBOSE("  maf      : " + to_string(P.maf_threshold));
    LOG_VERBOSE("  columns  : SNP=" + P.col_SNP + ", A1=" + P.g_A1 + ", A2=" + P.g_A2 +
                ", beta=" + P.col_beta + ", se=" + P.col_se + ", p=" + P.g_p + ", N=" + P.col_n);
    LOG_VERBOSE("  remove duplicate SNPs: " + yesno(P.remove_dup_snp));
    LOG_VERBOSE("  keep temporary files : " + yesno(P.keep_temp));
    if (P.do_rsid_impu) LOG_VERBOSE("  dbSNP    : " + P.dbsnp_file);
}

} // namespace

void print_help() {
    cerr <<
    "Usage:\n"
    "  GWAStoolkit --gwas-summary FILE --out FILE [flags]\n\n"

    "Operations are selected by flags:\n"
    "  --or COL                       Convert OR to beta/se (SE/P optional; SE=999 if absent)\n"
    "  --case INT --control INT        Add fixed total N (case + control)\n"
    "  --case-col COL --control-col COL\n"
    "                                 Add per-row total N (case + control)\n"
    "  --std-effect                    Standardize beta/se using sample size\n"
    "  --dbsnp FILE                   Annotate/fill rsID using dbSNP or PLINK .bim\n"
    "  --format gwas|cojo|popcorn|mrmega\n"
    "                                 Final output format (default: gwas)\n\n"

    "Execution order:\n"
    "  --or -> N/std-effect flags -> --dbsnp -> final format conversion.\n\n"

    "Required common arguments:\n"
    "  --gwas-summary FILE            Input GWAS summary statistics (txt / gz)\n"
    "  --out FILE                     Output file (txt / gz)\n\n"

    "GWAS columns:\n"
    "  --SNP COL                      SNP column (default: SNP)\n"
    "  --A1 COL --A2 COL              Allele columns (default: A1/A2)\n"
    "  --freq COL                     Allele frequency column (default: freq)\n"
    "  --beta COL                     Beta column to read/write (default: b)\n"
    "  --se COL                       SE column to read/write (default: se)\n"
    "  --pval COL                     P-value column (default: p)\n"
    "  --n COL|N, --N COL|N           Sample size column or fixed total N (default column: N)\n"
    "  --chr COL --pos COL            Required only when --dbsnp is used (default: CHR/POS)\n\n"

    "Column requirements:\n"
    "  Input only needs columns required by the requested flags. Generated fields\n"
    "  (beta/se from --or, N from --N/--n or case/control, SNP from --dbsnp) are validated after the\n"
    "  pipeline when a final non-gwas format is requested.\n\n"

    "Sample-size and --std-effect:\n"
    "  Without --std-effect, --case/--control or --case-col/--control-col writes\n"
    "  total N = case + control and does not change beta/se.\n"
    "  With --std-effect, beta/se are standardized. Binary traits use effective\n"
    "  N = 4 * case * control / (case + control). Continuous traits use total N\n"
    "  from --N/--n as either a fixed number or a column name.\n\n"

    "dbSNP columns for --dbsnp:\n"
    "  --dbchr COL --dbpos COL        dbSNP chromosome/position (default: CHR/POS)\n"
    "  --dbA1 COL --dbA2 COL          dbSNP REF/ALT alleles (default: REF/ALT)\n"
    "  --dbrsid COL                   dbSNP rsID column (default: ID)\n"
    "  rsID matching uses CHR/POS plus exact REF/ALT or ALT/REF allele matching.\n"
    "  It is case-insensitive and does not apply strand-complement matching.\n\n"

    "QC and runtime:\n"
    "  --maf VAL                      MAF threshold (default: 0.01)\n"
    "  --remove-dup-snp               Keep one row per SNP (lowest P when available)\n"
    "  --threads N, --thread-num N    Number of OpenMP threads\n"
    "  --log FILE                     Write log output to FILE\n"
    "  --verbose                      Print column mapping, progress, and mismatch examples\n"
    "  --keep-temp                    Keep intermediate files\n";
}

Args_GWAStoolkit parse_flags(int argc, char* argv[]) {
    map<string,string> args;

    for (int i = 1; i < argc; ) {
        string key = argv[i];

        if (key == "--help" || key == "-h") {
            print_help();
            exit(0);
        }

        if (!value_flags.count(key) && !switch_flags.count(key)) {
            LOG_ERROR("Unknown parameter: " + key);
            exit(1);
        }

        if (switch_flags.count(key)) {
            args[key] = "1";
            ++i;
            continue;
        }

        if (i + 1 >= argc || is_flag(argv[i + 1])) {
            LOG_ERROR("Missing value for " + key);
            exit(1);
        }

        args[key] = argv[i + 1];
        i += 2;
    }

    Args_GWAStoolkit P;
    parse_common(P, args);

    bool has_dbsnp_cols =
        args.count("--dbchr") || args.count("--dbpos") ||
        args.count("--dbA1") || args.count("--dbA2") || args.count("--dbrsid");
    require_arg(!has_dbsnp_cols || args.count("--dbsnp"),
                "dbSNP column flags require --dbsnp.");

    if (args.count("--dbsnp")) {
        P.do_rsid_impu = true;
        P.dbsnp_file = args["--dbsnp"];
        if (args.count("--dbchr")) P.d_chr = args["--dbchr"];
        if (args.count("--dbpos")) P.d_pos = args["--dbpos"];
        if (args.count("--dbA1")) P.d_A1 = args["--dbA1"];
        if (args.count("--dbA2")) P.d_A2 = args["--dbA2"];
        if (args.count("--dbrsid")) P.d_rsid = args["--dbrsid"];
    }

    if (args.count("--or")) {
        P.do_or2beta = true;
        P.col_or = args["--or"];
    }

    bool any_fixed = args.count("--case") || args.count("--control");
    bool fixed = args.count("--case") && args.count("--control");
    bool any_column = args.count("--case-col") || args.count("--control-col");
    bool column = args.count("--case-col") && args.count("--control-col");

    require_arg(!any_fixed || fixed, "Fixed sample-size mode requires both --case and --control.");
    require_arg(!any_column || column, "Per-row sample-size mode requires both --case-col and --control-col.");
    require_arg(!(fixed && column), "Cannot mix --case/--control with --case-col/--control-col.");
    require_arg(!P.has_sample_size || (!fixed && !column),
                "Cannot mix fixed total N from --N/--n with case/control sample-size sources.");

    if (args.count("--std-effect")) {
        P.do_compute_neff = true;
        P.std_effect = true;
    }

    if (P.has_sample_size) {
        P.do_compute_neff = true;
    }

    if (fixed) {
        P.do_compute_neff = true;
        P.is_single = true;
        P.case_n = stoi(args["--case"]);
        P.control_n = stoi(args["--control"]);
        require_arg(P.case_n > 0 && P.control_n > 0, "--case and --control must be positive.");
    }

    if (column) {
        P.do_compute_neff = true;
        P.is_column = true;
        P.case_col = args["--case-col"];
        P.control_col = args["--control-col"];
    }

    return P;
}

void run_gwastoolkit(const Args_GWAStoolkit& P) {
    string input = P.gwas_file;
    string previous_temp;
    size_t step = 0;

    bool has_transform = P.do_or2beta || P.do_compute_neff || P.do_rsid_impu;
    bool needs_final_convert = (P.format != "gwas") || !has_transform;
    size_t total_steps = pipeline_steps(P).size();

    auto finish_step = [&](const string& output) {
        if (!P.keep_temp) remove_temp(previous_temp);
        previous_temp = output == P.out_file ? "" : output;
        input = output;
    };

    auto step_start = [&](const string& name, const string& output) {
        LOG_INFO("Step " + to_string(step) + "/" + to_string(total_steps) + ": " + name);
        LOG_VERBOSE("  input : " + input);
        LOG_VERBOSE("  output: " + output);
        return chrono::steady_clock::now();
    };

    auto step_done = [&](const chrono::steady_clock::time_point& start_time) {
        auto elapsed = chrono::duration_cast<chrono::seconds>(
            chrono::steady_clock::now() - start_time
        ).count();
        LOG_INFO("Step " + to_string(step) + " finished in " + format_seconds(static_cast<long>(elapsed)));
    };

    if (P.do_or2beta) {
        ++step;
        bool is_last = !P.do_compute_neff && !P.do_rsid_impu && !needs_final_convert;
        string output = next_output(P, is_last, "or2beta", step);
        Args_Or2Beta A = make_or2beta_args(P, input, output, is_last ? P.format : "gwas",
                                           is_last && P.remove_dup_snp);
        auto start_time = step_start("OR to beta/se", output);
        run_or2beta(A);
        step_done(start_time);
        finish_step(output);
    }

    if (P.do_compute_neff) {
        ++step;
        bool is_last = !P.do_rsid_impu && !needs_final_convert;
        string output = next_output(P, is_last, "neff", step);
        Args_CalNeff A = make_neff_args(P, input, output, is_last ? P.format : "gwas",
                                        is_last && P.remove_dup_snp);
        auto start_time = step_start(P.std_effect ? "sample size / standardized effect" : "sample size", output);
        run_computeNeff(A);
        step_done(start_time);
        finish_step(output);
    }

    if (P.do_rsid_impu) {
        ++step;
        bool is_last = !needs_final_convert;
        string output = next_output(P, is_last, "rsid", step);
        Args_RsidImpu A = make_rsid_args(P, input, output, is_last ? P.format : "gwas",
                                         is_last && P.remove_dup_snp);
        auto start_time = step_start("rsID annotation", output);
        process_rsidImpu(A);
        step_done(start_time);
        finish_step(output);
    }

    if (needs_final_convert) {
        ++step;
        Args_Convert A = make_convert_args(P, input, P.out_file, P.format, P.remove_dup_snp);
        auto start_time = step_start("format conversion", P.out_file);
        run_convert(A);
        step_done(start_time);
        finish_step(P.out_file);
    }

    if (!P.keep_temp) {
        remove_temp(previous_temp);
    } else if (!previous_temp.empty()) {
        LOG_INFO("Kept temporary file: " + previous_temp);
    }
}

int main(int argc, char* argv[]) {
    print_banner();

    if (argc < 2 || string(argv[1]) == "--help" || string(argv[1]) == "-h") {
        if (argc < 2) cerr << "ERROR: please specify parameters.\n\n";
        print_help();
        return argc < 2 ? 1 : 0;
    }

    g_log_to_console = true;
    if (!setup_log_file(argc, argv)) return 1;

    Gadget::Timer timer;
    timer.setTime();
    LOG_INFO(string("Analysis started: ") + timer.getDate());

    int ret = 0;
    try {
        Args_GWAStoolkit P = parse_flags(argc, argv);
        g_verbose = P.verbose;
        configure_threads(P.threads);
        print_options_summary(P);
        run_gwastoolkit(P);
    } catch (const exception& e) {
        LOG_ERROR(e.what());
        ret = 1;
    } catch (...) {
        LOG_ERROR("Unknown fatal error.");
        ret = 1;
    }

    timer.getTime();
    LOG_INFO(string("Analysis finished: ") + timer.getDate());
    LOG_INFO(string("Total runtime: ") + timer.format(timer.getElapse()));
    return ret;
}
