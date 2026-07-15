#ifndef GWASTOOLKIT_HPP
#define GWASTOOLKIT_HPP

#include <map>
#include <string>
#include <vector>

struct CommonArgs {
    std::string gwas_file;
    std::string out_file;

    std::string col_SNP = "SNP";
    std::string g_chr = "CHR";
    std::string g_pos = "POS";
    std::string g_A1 = "A1";
    std::string g_A2 = "A2";
    std::string g_p = "p";
    std::string col_freq = "freq";
    std::string col_beta = "b";
    std::string col_se = "se";
    std::string col_n = "N";

    std::string format = "gwas";

    bool remove_dup_snp = false;
    double maf_threshold = 0.01;

    int threads = 1;
    bool log_enabled = false;
    bool verbose = false;
    std::string log_file;
};

struct Args_RsidImpu : public CommonArgs {
    std::string dbsnp_file;
    std::string d_chr = "CHR";
    std::string d_pos = "POS";
    std::string d_A1 = "REF";
    std::string d_A2 = "ALT";
    std::string d_rsid = "ID";
};

struct Args_Convert : public CommonArgs {};

struct Args_Or2Beta : public CommonArgs {
    std::string col_or = "OR";
};

struct Args_CalNeff : public CommonArgs {
    bool is_single = false;
    bool is_column = false;
    bool has_sample_size = false;
    bool std_effect = false;

    int case_n = 0;
    int control_n = 0;
    double sample_size = 0.0;

    std::string case_col;
    std::string control_col;
};

struct Args_GWAStoolkit : public CommonArgs {
    bool do_rsid_impu = false;
    bool do_or2beta = false;
    bool do_compute_neff = false;
    bool keep_temp = false;

    std::string dbsnp_file;
    std::string d_chr = "CHR";
    std::string d_pos = "POS";
    std::string d_A1 = "REF";
    std::string d_A2 = "ALT";
    std::string d_rsid = "ID";

    std::string col_or = "OR";

    bool is_single = false;
    bool is_column = false;
    bool has_sample_size = false;
    bool std_effect = false;
    int case_n = 0;
    int control_n = 0;
    double sample_size = 0.0;
    std::string case_col;
    std::string control_col;
};

void print_help();
Args_GWAStoolkit parse_flags(int argc, char* argv[]);
void run_gwastoolkit(const Args_GWAStoolkit& P);

#endif
