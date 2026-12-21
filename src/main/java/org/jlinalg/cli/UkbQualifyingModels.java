/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.field;

/** R047 Supplementary Table S13. Frequency and failure limits are fractions, MTR values are percentiles. */
final class UkbQualifyingModels {
    private UkbQualifyingModels() {}

    private static final String PASS = "PASS";
    private static final String OTHER = "CONSEQUENCE";
    private static final Pattern CHROM = Pattern.compile("[1-9]|1[0-9]|2[0-2]|X");
    private static final Pattern TERM = Pattern.compile("[A-Za-z0-9_]+");
    private static final Pattern COUNT = Pattern.compile("[0-9]+");
    private static final Set<String> PTV = Set.of("exon_loss_variant", "frameshift_variant", "start_lost",
            "stop_gained", "stop_lost", "splice_acceptor_variant", "splice_donor_variant", "gene_fusion",
            "bidirectional_gene_fusion", "rare_amino_acid_variant", "transcript_ablation");
    private static final Set<String> MISSENSE = Set.of("missense_variant_splice_region_variant", "missense_variant");
    private static final Set<String> OTHER_NONSYN = Set.of("conservative_inframe_deletion",
            "conservative_inframe_insertion", "disruptive_inframe_insertion", "disruptive_inframe_deletion",
            "protein_altering_variant");
    private static final List<String> REGIONS = List.of("UTR5.", "UTR3.", "UTR.");
    private static final List<String> MODELS = names();

    private static List<String> names() {
        List<String> result = new ArrayList<>(List.of("CDS.syn", "CDS.ptv", "CDS.ptv5pct", "CDS.UR",
                "CDS.Urmtr", "CDS.raredmg", "CDS.raredmgmtr", "CDS.flexdmg", "CDS.flexnonsynmtr",
                "CDS.ptvraredmg", "CDS.rec"));
        for (String region : REGIONS)
            for (String type : List.of("UR", "Urcadd5", "Flex", "flexcadd5", "Flexindel", "rarecadd5"))
                result.add(region + type);
        result.add("CDS_UTR.ptv_UR");
        result.add("CDS_UTR.ptv_Flex");
        return List.copyOf(result);
    }

    static List<String> models() { return MODELS; }

    private static IOException invalid(CSVRecord row, String key) {
        return new IOException("Check " + key + " at variant row " + row.getRecordNumber());
    }

    private static String read(CSVRecord row, String key) throws IOException {
        if (!row.isMapped(key)) throw invalid(row, key);
        return field(row, key);
    }

    private static BigDecimal metric(CSVRecord row, String key, int upper) throws IOException {
        String text = read(row, key);
        if (text.equals("NA")) return null;
        try {
            BigDecimal x = new BigDecimal(text);
            if (upper >= 0 && (x.signum() < 0 || x.compareTo(BigDecimal.valueOf(upper)) > 0))
                throw invalid(row, key);
            return x;
        } catch (NumberFormatException ex) {
            throw invalid(row, key);
        }
    }

    private static String max(BigDecimal x, BigDecimal limit, String name) {
        return x == null ? "MISSING_" + name : x.compareTo(limit) <= 0 ? PASS : name;
    }

    // Definite exclusions take precedence over unmeasured scores in conjunctions.
    private static String all(String... conditions) {
        String result = PASS;
        for (String test : conditions) {
            if (test.equals(PASS)) continue;
            if (!test.startsWith("MISSING_")) return test;
            if (result.equals(PASS)) result = test;
        }
        return result;
    }

    private static String either(String a, String b) {
        if (a.equals(PASS) || b.equals(PASS)) return PASS;
        if (a.startsWith("MISSING_")) return a;
        if (b.startsWith("MISSING_") || a.equals(OTHER)) return b;
        return a;
    }

    private record Rates(BigDecimal global, BigDecimal popmax, BigDecimal ukb, BigDecimal fail) {
        // Every S13 rate is an exact multiple of 10^-6. A negative cap denotes an unused column.
        String check(int globalMax, int popmaxMax, int ukbMax, int failMax) {
            return all(globalMax < 0 ? PASS : max(global, BigDecimal.valueOf(globalMax, 6), "GNOMAD_GLOBAL"),
                    popmaxMax < 0 ? PASS : max(popmax, BigDecimal.valueOf(popmaxMax, 6), "GNOMAD_POPMAX"),
                    max(ukb, BigDecimal.valueOf(ukbMax, 6), "UKB_MAF"),
                    max(fail, BigDecimal.valueOf(failMax, 6), "QC_FAIL"));
        }
    }

    static Map<String,String> evaluate(CSVRecord row, boolean exemptPtv) throws IOException {
        if (!CHROM.matcher(read(row, "chrom")).matches()) throw invalid(row, "chrom");
        String kind = read(row, "kind");
        if (!Set.of("SNV", "INDEL", "OTHER").contains(kind)) throw invalid(row, "kind");
        String overlap = read(row, "cds_overlap");
        if (!overlap.equals("0") && !overlap.equals("1")) throw invalid(row, "cds_overlap");
        boolean syn = false, ptv = false, missense = false, other = false, five = false, three = false;
        for (String term : read(row, "consequence").split("&", -1)) {
            if (!TERM.matcher(term).matches() || term.equals("NA")) throw invalid(row, "consequence");
            syn |= term.equals("synonymous_variant");
            ptv |= PTV.contains(term);
            missense |= MISSENSE.contains(term);
            other |= OTHER_NONSYN.contains(term);
            five |= term.equals("5_prime_UTR_variant") || term.equals("5_prime_UTR_premature_start_codon_gain_variant");
            three |= term.equals("3_prime_UTR_variant");
        }
        boolean nonsyn = ptv || missense || other;
        var rates = new Rates(metric(row, "gnomad_global", 1), metric(row, "gnomad_popmax", 1),
                metric(row, "ukb_maf", 1), metric(row, "qc_fail", 1));
        String hom = read(row, "gnomad_hom");
        if (!hom.equals("NA") && !COUNT.matcher(hom).matches()) throw invalid(row, "gnomad_hom");
        String homozygotes = hom.equals("NA") ? "MISSING_GNOMAD_HOM" :
                max(new BigDecimal(hom), BigDecimal.TEN, "GNOMAD_HOM");
        var score = metric(row, "revel", 1);
        String revel = score == null ? "MISSING_REVEL" :
                score.compareTo(BigDecimal.valueOf(25, 2)) >= 0 ? PASS : "REVEL";
        String mtr = either(max(metric(row, "mtr_percentile", 100), BigDecimal.valueOf(25), "MTR"),
                max(metric(row, "gene_mtr_percentile", 100), BigDecimal.valueOf(50), "GENE_MTR"));
        var caddScore = metric(row, "cadd", -1);
        String cadd = caddScore == null ? "MISSING_CADD" :
                caddScore.compareTo(BigDecimal.valueOf(5)) > 0 ? PASS : "CADD";

        // The caller must choose how to handle the ambiguous REVEL requirement on truncating variants.
        String damage = ptv && exemptPtv ? PASS : revel;
        var out = new LinkedHashMap<String,String>(48);
        String coding = ptv ? rates.check(-1, 1000, 1000, 100) : OTHER;
        String ultra = nonsyn ? all(rates.check(0, -1, 50, 10), damage) : OTHER;
        String rare = missense ? all(rates.check(50, -1, 250, 50), revel) : OTHER;
        String flex = nonsyn ? rates.check(-1, 1000, 1000, 100) : OTHER;
        out.put("CDS.syn", syn ? rates.check(50, -1, 500, 50) : OTHER);
        out.put("CDS.ptv", coding);
        out.put("CDS.ptv5pct", ptv ? rates.check(-1, 50000, 50000, 5000) : OTHER);
        out.put("CDS.UR", ultra);
        out.put("CDS.Urmtr", all(ultra, mtr));
        out.put("CDS.raredmg", rare);
        out.put("CDS.raredmgmtr", all(rare, mtr));
        out.put("CDS.flexdmg", all(flex, damage));
        out.put("CDS.flexnonsynmtr", all(flex, mtr));
        out.put("CDS.ptvraredmg", either(all(coding, damage),
                missense ? all(rates.check(50, 500, 250, 100), revel) : OTHER));
        out.put("CDS.rec", nonsyn ? all(rates.check(-1, 10000, 10000, 1000), homozygotes) : OTHER);

        String utr = !five && !three ? OTHER : overlap.equals("1") ? "CDS_OVERLAP" : PASS;
        String ultraUtr = utr.equals(PASS) ? rates.check(0, -1, 20, 10) : utr;
        String flexUtr = utr.equals(PASS) ? rates.check(1000, 1000, 1000, 100) : utr;
        String rareUtr = utr.equals(PASS) ? all(rates.check(100, -1, 250, 50), cadd) : utr;
        for (String region : REGIONS) {
            boolean selected = switch (region) {
                case "UTR5." -> five;
                case "UTR3." -> three;
                default -> five || three;
            };
            out.put(region + "UR", selected ? ultraUtr : OTHER);
            out.put(region + "Urcadd5", selected ? all(ultraUtr, cadd) : OTHER);
            out.put(region + "Flex", selected ? flexUtr : OTHER);
            out.put(region + "flexcadd5", selected ? all(flexUtr, cadd) : OTHER);
            out.put(region + "Flexindel", selected ? all(flexUtr, kind.equals("INDEL") ? PASS : "NOT_INDEL") : OTHER);
            out.put(region + "rarecadd5", selected ? rareUtr : OTHER);
        }
        out.put("CDS_UTR.ptv_UR", either(coding, ultraUtr));
        out.put("CDS_UTR.ptv_Flex", either(coding, flexUtr));
        return out;
    }
}
