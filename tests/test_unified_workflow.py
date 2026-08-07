#!/usr/bin/env python3
"""Integration tests for the flag-driven, single-pass GWAStoolkit workflow."""

from __future__ import annotations

import gzip
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def write(path: Path, text: str) -> None:
    path.write_text(text.strip() + "\n", encoding="utf-8")


def write_gzip(path: Path, text: str) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(text.strip() + "\n")


def run(binary: Path, *args: str) -> subprocess.CompletedProcess[str]:
    completed = subprocess.run(
        [str(binary), *map(str, args)],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    if completed.returncode != 0:
        raise AssertionError(
            f"command failed ({completed.returncode}): {binary} {' '.join(map(str, args))}\n"
            f"{completed.stdout}"
        )
    return completed


def read_table(path: Path) -> tuple[list[str], list[list[str]]]:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            lines = handle.read().strip().splitlines()
    else:
        lines = path.read_text(encoding="utf-8").strip().splitlines()
    return lines[0].split("\t"), [line.split("\t") for line in lines[1:]]


def assert_close(actual: str, expected: float, tolerance: float = 1e-9) -> None:
    value = float(actual)
    if not math.isclose(value, expected, rel_tol=tolerance, abs_tol=tolerance):
        raise AssertionError(f"{value} != {expected}")


def test_full_combination(binary: Path, root: Path) -> None:
    gwas = root / "combo.tsv"
    dbsnp = root / "dbsnp.tsv"
    output = root / "combo.cojo"
    log = root / "combo.log"

    write(
        gwas,
        """
CHR\tPOS\tA1\tA2\tOR\tSE\tP\tfreq\tcases\tcontrols\tSNP\tb\tN
1\t100\tA\tG\t1.2\t0.1\t0.05\t0.20\t100\t300\told1\tNA\tNA
1\t200\tT\tC\t0.8\tNA\t0.01\t0.30\t200\t200\told2\tNA\tNA
1\t300\tA\tC\t0\t0.1\t0.05\t0.20\t100\t100\told3\tNA\tNA
1\t400\tA\tC\t1.1\t0.1\t0.05\t0.20\t0\t100\told4\tNA\tNA
1\t500\tA\tC\t1.1\t0.1\t0.05\t1.20\t100\t100\told5\tNA\tNA
1\t600\tA\tC\t1.1\t0.1\t0.05\t0.20\t100\t100\told6\tNA\tNA
1\t610\tA\tC\t1.1\t0.1\t0.05\t0.20\t100\t100\told7\tNA\tNA
1\t620\tA\tC\t1.1\t0.1\t0.05\t0.20\t100\t100\told8\tNA\tNA
1\t700\tA\tG\t1.1\t0.1\t0.20\t0.20\t100\t100\told9\tNA\tNA
1\t701\tA\tG\t1.1\t0.1\t0.01\t0.20\t100\t100\told10\tNA\tNA
1\t800\tA\tG\t1.1\t0.1\t1.20\t0.20\t100\t100\told11\tNA\tNA
1\t900\tA\tG\t1.1\t0.1\t0.05\t0.005\t100\t100\told12\tNA\tNA
""",
    )
    write(
        dbsnp,
        """
CHR\tPOS\tREF\tALT\tID
1\t100\tA\tG\trs100
1\t200\tC\tT\trs200
1\t300\tA\tC\trs300
1\t400\tA\tC\trs400
1\t500\tA\tC\trs500
1\t610\tG\tT\trs610
1\t620\tA\tC\t.
1\t700\tA\tG\trsdup
1\t701\tA\tG\trsdup
1\t800\tA\tG\trs800
1\t900\tA\tG\trs900
""",
    )

    result = run(
        binary,
        "--gwas-summary", gwas,
        "--out", output,
        "--or", "OR",
        "--case-col", "cases",
        "--control-col", "controls",
        "--std-effect",
        "--dbsnp", dbsnp,
        "--chr", "CHR",
        "--pos", "POS",
        "--A1", "A1",
        "--A2", "A2",
        "--SNP", "SNP",
        "--freq", "freq",
        "--beta", "b",
        "--se", "SE",
        "--pval", "P",
        "--N", "N",
        "--dbchr", "CHR",
        "--dbpos", "POS",
        "--dbA1", "REF",
        "--dbA2", "ALT",
        "--dbrsid", "ID",
        "--format", "cojo",
        "--remove-dup-snp",
        "--log", log,
    )

    header, rows = read_table(output)
    assert header == ["SNP", "A1", "A2", "freq", "b", "se", "p", "N"]
    assert [row[0] for row in rows] == ["rs100", "rs200", "rsdup"]
    assert rows[1][1:3] == ["T", "C"], "reverse annotation must preserve GWAS orientation"
    assert rows[2][6] == "0.01", "duplicate removal must retain the lowest-P row"
    assert_close(rows[0][7], 300.0)
    assert all(float(row[5]) > 0 for row in rows)

    unmatched = output.with_name(output.name + ".unmatch")
    unmatched_lines = unmatched.read_text(encoding="utf-8").strip().splitlines()
    assert len(unmatched_lines) == 3
    assert any("\t600\t" in line for line in unmatched_lines)
    assert any("\t610\t" in line for line in unmatched_lines)
    assert any("\t620\t" in line for line in unmatched_lines)

    assert "Basic QC done" not in result.stdout
    assert "pipeline : Initial QC -> OR->beta/SE -> effective N -> std-effect -> rsID -> Final QC -> deduplicate -> write cojo" in result.stdout
    assert "Initial QC result: 9 passed, 3 removed." in result.stdout
    assert "sample-size source: per-row case/control values are finite and > 0" in result.stdout
    assert "SE derived from P = 1" in result.stdout
    assert "Standardized effect: success = 9, failed = 0" in result.stdout
    assert "Final QC result before deduplication: 4 passed, 5 removed." in result.stdout
    assert "Duplicate SNP removal: 1 removed" in result.stdout
    assert "final rows = 3" in result.stdout


def test_direct_cojo_final_qc(binary: Path, root: Path) -> None:
    gwas = root / "direct.csv"
    output = root / "direct.cojo"
    write(
        gwas,
        """
SNP,A1,A2,freq,b,se,p,N
rs1,A,G,0.20,0.1,0.02,0.05,1000
NA,A,G,0.20,0.1,0.02,0.05,1000
rs3,A,G,0.20,0.1,-1,0.05,1000
rs4,A,G,0.20,0.1,0.02,0.05,0
rs5,A,G,0.20,0.1,0.02,1.2,1000
rs6,A,G,0.005,0.1,0.02,0.05,1000
rs7,A,G,0.20,NA,0.02,0.05,1000
""",
    )
    result = run(
        binary,
        "--gwas-summary", gwas,
        "--out", output,
        "--SNP", "SNP",
        "--A1", "A1",
        "--A2", "A2",
        "--freq", "freq",
        "--beta", "b",
        "--se", "se",
        "--pval", "p",
        "--N", "N",
        "--format", "cojo",
    )
    _, rows = read_table(output)
    assert len(rows) == 1 and rows[0][0] == "rs1"
    assert "Initial QC result: 7 passed, 0 removed." in result.stdout
    assert "Final QC result before deduplication: 1 passed, 6 removed." in result.stdout
    assert "rule: SNP is not empty, '.', NA, N/A, NULL, or NaN" in result.stdout
    assert "rule: 0 < SE < 900" in result.stdout
    assert "rule: 0 <= P <= 1" in result.stdout
    assert "rule: N is finite and > 0" in result.stdout
    assert "removed missing SNP: 1" in result.stdout
    assert "removed invalid SE: 1" in result.stdout
    assert "removed invalid N: 1" in result.stdout
    assert "removed invalid P: 1" in result.stdout
    assert "removed MAF filter: 1" in result.stdout
    assert "removed invalid beta: 1" in result.stdout


def test_or_only_gwas_allows_missing_se(binary: Path, root: Path) -> None:
    gwas = root / "or_only.tsv"
    output = root / "or_only.gwas"
    write(
        gwas,
        """
SNP\tA1\tA2\tOR\tfreq
rs1\tA\tG\t2\t0.2
rs2\tA\tG\t0\t0.2
""",
    )
    result = run(
        binary,
        "--gwas-summary", gwas,
        "--out", output,
        "--or", "OR",
        "--SNP", "SNP",
        "--A1", "A1",
        "--A2", "A2",
        "--freq", "freq",
        "--beta", "b",
        "--se", "se",
        "--format", "gwas",
        "--maf", "0",
    )
    header, rows = read_table(output)
    assert header[-2:] == ["b", "se"]
    assert len(rows) == 1 and rows[0][0] == "rs1"
    assert_close(rows[0][-2], math.log(2.0))
    assert rows[0][-1] == "NA"
    assert "Initial QC result: 1 passed, 1 removed." in result.stdout
    assert "SE unavailable = 1" in result.stdout


def test_rsid_unmatch_excludes_stat_qc_failures(binary: Path, root: Path) -> None:
    gwas = root / "rsid.tsv"
    dbsnp = root / "rsid.db.tsv"
    output = root / "rsid.out"
    write(
        gwas,
        """
CHR\tPOS\tA1\tA2\tP\tfreq\tb\tse\tSNP
1\t10\tA\tG\t0.05\t0.2\t0.1\t0.02\told1
1\t20\tA\tG\tNA\t0.2\t0.1\t0.02\told2
1\t30\tA\tG\t0.05\t0.2\t0.1\t0.02\told3
""",
    )
    write(
        dbsnp,
        """
CHR\tPOS\tREF\tALT\tID
1\t10\tA\tG\trs10
1\t20\tA\tG\trs20
""",
    )
    run(
        binary,
        "--gwas-summary", gwas,
        "--out", output,
        "--dbsnp", dbsnp,
        "--chr", "CHR",
        "--pos", "POS",
        "--A1", "A1",
        "--A2", "A2",
        "--SNP", "SNP",
        "--freq", "freq",
        "--beta", "b",
        "--se", "se",
        "--pval", "P",
        "--format", "gwas",
    )
    _, rows = read_table(output)
    assert len(rows) == 1 and rows[0][-1] == "rs10"
    unmatched = output.with_name(output.name + ".unmatch")
    unmatched_lines = unmatched.read_text(encoding="utf-8").strip().splitlines()
    assert len(unmatched_lines) == 1 and "\t30\t" in unmatched_lines[0]


def test_generated_n_overrides_invalid_input_n(binary: Path, root: Path) -> None:
    gwas = root / "fixed_n.tsv"
    output = root / "fixed_n.cojo"
    write(
        gwas,
        """
SNP\tA1\tA2\tfreq\tb\tse\tp\tN
rs1\tA\tG\t0.2\t0.1\t0.02\t0.05\tNA
""",
    )
    run(
        binary,
        "--gwas-summary", gwas,
        "--out", output,
        "--N", "1000",
        "--SNP", "SNP",
        "--A1", "A1",
        "--A2", "A2",
        "--freq", "freq",
        "--beta", "b",
        "--se", "se",
        "--pval", "p",
        "--format", "cojo",
    )
    _, rows = read_table(output)
    assert len(rows) == 1
    assert_close(rows[0][-1], 1000.0)


def test_gzip_bim_annotation(binary: Path, root: Path) -> None:
    gwas = root / "input.tsv.gz"
    dbsnp = root / "reference.bim.gz"
    output = root / "annotated.tsv.gz"
    write_gzip(
        gwas,
        """
CHR\tPOS\tA1\tA2\tSNP\tfreq\tb\tse\tp\tN
1\t101\tA\tG\told1\t0.2\t0.1\t0.02\t0.05\t1000
1\t102\tC\tT\told2\t0.3\t-0.1\t0.03\t0.01\t1000
""",
    )
    write_gzip(
        dbsnp,
        """
1 rs101 0 101 A G
1 rs102 0 102 T C
""",
    )
    run(
        binary,
        "--gwas-summary", gwas,
        "--out", output,
        "--dbsnp", dbsnp,
        "--chr", "CHR",
        "--pos", "POS",
        "--A1", "A1",
        "--A2", "A2",
        "--SNP", "SNP",
        "--freq", "freq",
        "--beta", "b",
        "--se", "se",
        "--pval", "p",
        "--N", "N",
        "--format", "gwas",
    )
    _, rows = read_table(output)
    assert [row[4] for row in rows] == ["rs101", "rs102"]
    unmatched = output.with_name("annotated.tsv.unmatch.gz")
    with gzip.open(unmatched, "rt", encoding="utf-8") as handle:
        assert handle.read() == ""


def main() -> int:
    binary = Path(sys.argv[1] if len(sys.argv) > 1 else "./GWAStoolkit").resolve()
    if not binary.exists():
        raise SystemExit(f"binary not found: {binary}")
    with tempfile.TemporaryDirectory(prefix="gwastoolkit-test-") as temp:
        root = Path(temp)
        tests = [
            test_full_combination,
            test_direct_cojo_final_qc,
            test_or_only_gwas_allows_missing_se,
            test_rsid_unmatch_excludes_stat_qc_failures,
            test_generated_n_overrides_invalid_input_n,
            test_gzip_bim_annotation,
        ]
        for test in tests:
            case_dir = root / test.__name__
            case_dir.mkdir()
            test(binary, case_dir)
            print(f"PASS {test.__name__}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
