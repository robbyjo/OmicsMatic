/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.util.*;

/** Study-specific tests on reported SMR and HEIDI results. No model fitting. */
final class SmrDecision {
    private static final BigDecimal ALPHA = new BigDecimal("0.05");
    private static final BigDecimal ONE_PERCENT = new BigDecimal("0.01");
    private static final BigDecimal P107 = new BigDecimal("6.12e-6");
    private static final Set<String> PROFILES = Set.of("p072","p107","p150","p169","p183-single",
            "p183-multi","p189","p203","r030-methods","r030-sensitivity");

    record Row(String id, String family, String probe, String gene, BigDecimal single, BigDecimal multi,
               BigDecimal heidi, Integer snps, Integer tests, BigDecimal adjusted, BigDecimal empirical,
               String[] fields) {}

    record Result(String smr, String heidi, String count, String decision, String reasons,
                  String method, BigDecimal tested, BigDecimal limit) {}

    // Use exact cross-products for ranks and comparisons. Round only the displayed adjusted value.
    private record Ratio(BigDecimal numerator, int rank) {
        boolean lessThan(Ratio other) {
            return numerator.multiply(BigDecimal.valueOf(other.rank))
                    .compareTo(other.numerator.multiply(BigDecimal.valueOf(rank))) < 0;
        }
        BigDecimal display() {
            return numerator.divide(BigDecimal.valueOf(rank), MathContext.DECIMAL128).stripTrailingZeros();
        }
    }

    final String profile;
    final boolean bh;
    final boolean useMulti;
    private final Map<String, Ratio> fdr = new HashMap<>();

    SmrDecision(Map<String,String> flags, boolean summary, boolean hasMulti) throws IOException {
        profile = FollowupSupport.required(flags, "profile").toLowerCase(Locale.ROOT);
        if (!PROFILES.contains(profile)) throw new IOException("Unknown --profile. See smr-screen --help");
        bh = flags.containsKey("fdr");
        if (bh && (!profile.equals("p072") || !"bh".equals(flags.get("fdr"))))
            throw new IOException("Use --fdr bh only for a complete P072 multi-SNP family");
        useMulti = Set.of("p072","p107","p183-multi").contains(profile);
        if (!summary && useMulti && !hasMulti) throw new IOException("Provide multi-SNP results with p_SMR_multi");
        if (flags.containsKey("tests") && (summary || profile.equals("p107") || profile.equals("p189")))
            throw new IOException("--tests is for raw tables requiring multiple-testing correction");
        if (!summary && profile.equals("p203"))
            throw new IOException("P203 needs --summary with separate empirical P values and TESTS");
        if (!summary && profile.equals("p072") && !bh)
            throw new IOException("Supply reported P072 FDR in --summary or use --fdr bh on a complete family");
        if (!summary && !Set.of("p107","p189").contains(profile) && !flags.containsKey("tests"))
            throw new IOException("Supply the original --tests count for this single correction family");
    }

    void prepare(List<Row> rows) throws IOException {
        Set<String> reported = new HashSet<>();
        Map<String,Integer> denominators = new HashMap<>();
        Map<String,List<Row>> families = new LinkedHashMap<>();
        for (Row r : rows) {
            if (r.tests != null) {
                Integer prior = denominators.putIfAbsent(r.family, r.tests);
                if (prior != null && !prior.equals(r.tests))
                    throw new IOException("Conflicting TESTS within family " + r.family);
                if (profile.equals("p107") || profile.equals("p189") || (profile.equals("p072") && !bh))
                    throw new IOException("Remove unused TESTS for " + profile);
            }
            if (r.adjusted != null) reported.add(r.family);
            if (reported.contains(r.family) && denominators.containsKey(r.family))
                throw new IOException("Mixed reported corrections and TESTS within family " + r.family);
            if (r.empirical != null && !profile.equals("p203"))
                throw new IOException("P_EMPIRICAL applies only to P203");
            if (r.adjusted != null && (bh || !(profile.equals("p072") || profile.equals("p169") ||
                    profile.startsWith("r030")) || r.tests != null))
                throw new IOException("Unexpected ADJUSTED or competing corrections at " + r.id);
            if (bh) {
                if (r.multi == null || r.tests == null)
                    throw new IOException("BH needs every P_MULTI and the full family TESTS at " + r.id);
                families.computeIfAbsent(r.family, k -> new ArrayList<>()).add(r);
            }
        }
        for (var group : families.values()) {
            int n = group.size();
            if (n != group.get(0).tests)
                throw new IOException("Incomplete BH family " + group.get(0).family + ". Check TESTS");
            group.sort(Comparator.comparing(Row::multi));
            Ratio best = new Ratio(BigDecimal.ONE, 1);
            for (int i = n; i > 0; i--) {
                Row r = group.get(i - 1);
                Ratio candidate = new Ratio(r.multi.multiply(BigDecimal.valueOf(n)), i);
                if (candidate.lessThan(best)) best = candidate;
                fdr.put(r.id, best);
            }
        }
    }

    private static String state(boolean pass) { return pass ? "PASS" : "FAIL"; }

    Result evaluate(Row r) {
        List<String> reasons = new ArrayList<>();
        BigDecimal p = useMulti ? r.multi : r.single;
        String method;
        BigDecimal limit = ALPHA;
        String missing = useMulti ? "MISSING_P_MULTI" : "MISSING_P_SMR";
        Ratio rank = null;
        if (bh) {
            method = "BH";
            rank = fdr.get(r.id);
            p = rank.display();
        } else if (profile.equals("p072") || r.adjusted != null) {
            method = profile.equals("p072") ? "REPORTED_FDR" : "REPORTED_ADJUSTED";
            p = r.adjusted;
            missing = "MISSING_ADJUSTED";
        } else if (profile.equals("p107")) {
            method = "REPORTED_MULTI_CUTOFF";
            limit = P107;
        } else if (profile.equals("p189")) {
            method = "NOMINAL";
        } else {
            method = "BONFERRONI";
            if (profile.equals("p203")) {
                method = "BONFERRONI_EMPIRICAL";
                p = r.empirical;
                missing = "MISSING_EMPIRICAL";
            }
            if (p == null) reasons.add(missing);
            if (r.tests == null) reasons.add("MISSING_TESTS");
            p = r.tests == null || p == null ? null : p.multiply(BigDecimal.valueOf(r.tests)).min(BigDecimal.ONE);
        }
        if (p == null && reasons.isEmpty()) reasons.add(missing);
        String smr = p == null ? "MISSING" : state(rank == null
                ? p.compareTo(limit) < 0 : rank.lessThan(new Ratio(limit, 1)));
        if (smr.equals("FAIL")) reasons.add("SMR_CUTOFF");
        String heidi = "MISSING";
        if (r.heidi == null) reasons.add("MISSING_HEIDI");
        else {
            BigDecimal h = profile.equals("p107") || profile.startsWith("p183-") ? ONE_PERCENT : ALPHA;
            int cmp = r.heidi.compareTo(h);
            heidi = state(switch (profile) {
                case "p072" -> cmp >= 0;
                case "r030-methods" -> cmp < 0;
                default -> cmp > 0;
            });
            if (heidi.equals("FAIL")) reasons.add(cmp == 0 ? "HEIDI_AT_CUTOFF" : "HEIDI_CUTOFF");
        }
        String count = "UNUSED";
        if (profile.equals("p107")) {
            count = r.snps == null ? "MISSING" : state(r.snps > 3);
            if (!count.equals("PASS")) reasons.add(r.snps == null ? "MISSING_NSNP" : "NSNP_LE_3");
        }
        var states = List.of(smr, heidi, count);
        String decision = states.contains("FAIL") ? "EXCLUDE" : states.contains("MISSING") ? "SKIP" : "INCLUDE";
        return new Result(smr, heidi, count, decision, reasons.isEmpty() ? "PASS" : String.join(",", reasons),
                method, p, limit);
    }

    String caution() {
        return switch (profile) {
            case "p072" -> bh
                    ? "BH is an explicit sensitivity calculation. Check complete, prespecified families and tissue eligibility."
                    : "Use the reported multi-SNP FDR. Check the selected tissues, 44-gene list and source correction.";
            case "p107" -> "Uses the printed 6.12e-6 cutoff. Check brain region, APOE stratum and the reported HEIDI count.";
            case "p150" -> "Verify the original gene count per tissue and cohort. Keep discovery and replication separate.";
            case "p169" -> "Check locus and sample type. Table 5 has conflicting correction labels. Inspect Method before comparing results.";
            case "p183-single", "p183-multi" -> "Check the original test count and instrument-selection settings. Analyze the two SMR modes separately.";
            case "p189" -> "These are nominal SMR and HEIDI checks. Verify agreement with primary MR effect directions separately.";
            case "p203" -> "Supply empirical P values and test counts for each population. Ordinary p_SMR cannot establish an empirical P.";
            default -> "WARNING. R030 Methods specify HEIDI P < 0.05. Table S5 points in the opposite direction. "
                    + "Compare both profiles and verify the correction and LD mapping with the authors before interpretation.";
        };
    }
}
