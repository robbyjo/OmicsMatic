"""Verify the R048 IBD scoring workflow from the paper and author code, without executing it."""
from hashlib import sha256
from pathlib import Path
import xml.etree.ElementTree as ET


SCRIPT = "IBD_reNewWave_pub_AJHG.sh"
DOI = "10.1016/j.ajhg.2024.04.009"
SOURCES = {
    "R048.xml": "78af92565097a7e1418799956235c28f67c6412c234515ef388e3f0810bfdaf2",
    SCRIPT: "41bba79681453c0b52a9de3c3ff2ddfc5cc2b780b612fffba01c04fdf605aae5",
}


def _check(ok, detail):
    if not ok:
        raise ValueError("Check the pinned R048 evidence for " + detail)


def audit(refs: Path) -> dict:
    """Check the paper's IBD methods and trace both targets through the revision script."""
    files = {name: (refs / name).read_bytes() for name in SOURCES}
    for name, expected in SOURCES.items():
        _check(sha256(files[name]).hexdigest() == expected, name)
    paper = ET.fromstring(files["R048.xml"])
    _check(DOI in [e.text for e in paper.iter("article-id")], "article DOI")
    paragraphs = [" ".join("".join(p.itertext()).split()) for p in paper.iter("p")]
    _check(any(all(key in p for key in ("856,877", "PRS-CS", "test set", "--score"))
               for p in paragraphs), "IBD score construction")
    _check(any(all(key in p for key in ("(B) Barplot", "1,181/2,896", "1,909/2,764", "(CD)", "(UC)"))
               for p in paragraphs), "Figure 2B test cohorts")

    lines = files[SCRIPT].decode("utf-8").splitlines()

    def at(number, *parts):
        line = lines[number - 1].strip()
        _check(not line.startswith("#") and all(s in line for s in parts), f"{SCRIPT} L{number}")

    # Phenotypes are joined onto BED-order FAM records. The first cohort
    # truncates the old IID at the first underscore before the join.
    at(669, "split($2,a,/_/)", "file1[ a[1] ] = $6")
    at(673, "file1[ $2 ] = $6")
    for i, start in enumerate((670, 674), 1):
        at(start, r'$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"file1[$2]')
        at(start + 1, f"gwas{i}_new/ibd_all_hg19.fam", f"gwas{i}_new/all_found.fam")
    for start, counts in ((1611, ("2,896", "1,181")), (1616, ("2,764", "1,909"))):
        at(start, "count[$6]", "all_found.fam")
        for code, count in enumerate(counts, 1):
            at(start + code, f"{code} {count}")

    # Eight calls through the custom PRS-CS wrapper, plus two direct calls
    # scoring an adjunct subtype's primary model in the other test cohort.
    for disease, cohort, calls in (
        ("cd", "gwas1", (821, 822, 848, 851)),
        ("uc", "gwas2", (824, 825, 849, 852)),
    ):
        for method, number in zip(("mtag", "shaprs", "meta", "primary"), calls):
            at(number, "Concat_BuildPRS_custom", f"gwas3_{disease}_{method}_het",
               cohort + "_new/ibd_all_hg19", cohort + "_new/all_found.fam")
    at(865, "BuildPRS_generic", "gwas3_uc_primary_het_PRSCS_no_dupes", "gwas1_new/all_found.fam", "$newResultsLoc 1")
    at(868, "BuildPRS_generic", "gwas3_cd_primary_het_PRSCS_no_dupes", "gwas2_new/all_found.fam", "$newResultsLoc 1")
    at(1468, "function PRSCS_allChroms_custom")
    at(1489, "k=1", "k<=22", "k++")
    at(1495, "_pst_eff_a1_b0.5_phiauto_chr", "$k")
    at(1193, "function Concat_BuildPRS_custom")
    at(1207, "cat ", "_pst_eff_a1_b0.5_phiauto_chr'*'.txt", ">")
    at(1212, "a[$2]++", "a[$2] <= 1", "print $0", "_PRSCS_no_dupes")
    at(1214, "PRS_rawLoc=", "_PRSCS_no_dupes")
    at(1216, "PRSCS='1'")
    at(1219, "BuildPRS_generic", "$PRS_rawLoc $bfile $famPheno $outLoca $PRSCS")

    at(1110, "function BuildPRS_generic")
    at(1134, '$PRSCS == "1"')
    at(1136, "scoreText='2 4 6'")
    flags = "ignore-dup-ids cols=-scoreavgs,+scoresums"
    at(1142, "--bfile ", "--fam ", "--score ", "$PRS_rawLoc", "$scoreText", flags)
    at(1144, "$plink2 $arguments")
    at(1088, "function Evaluate_PRS")
    at(1094, r'$2"\t"$3"\t"$6', "_3col")
    at(1097, "correlator.R", "_3col")
    return {
        "doi": DOI, "script": SCRIPT, "ibd_construction_snps": 856877,
        "figure_2B_cases_controls": {"CD": [1181, 2896], "UC": [1909, 2764]},
        "phenotype": "L667–675 replace FAM field 6 in target order. L1610–1618 give the cohort counts.",
        "calls": "L821–825 and L848–852 give eight models. L865 and L868 cross-apply primary effects.",
        "weights": ("L1489–1495 cover chromosomes 1–22. L1207–1219 concatenate in shell glob order "
                    "and keep the first row per column 2 ID. Historical locale and file order are unknown."),
        "score": {"line": 1142, "columns": [2, 4, 6], "flags": flags, "engine": "PLINK 2",
                  "duplicate_genotype_ids": "Skip every matching occurrence."},
        "evaluation": "L1093–1097 pass fields 2, 3 and 6 of the six-column .sscore to correlator.R.",
        "limits": ("The SNP count describes construction. Individual overlap, scores, discrimination "
                   "and the exact historical PLINK 2 build remain unverified."),
    }
