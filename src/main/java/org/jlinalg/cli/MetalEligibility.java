/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;
import static org.jlinalg.cli.MetalPooling.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Paper-specific selection surrounding the METAL calculation. */
final class MetalEligibility {
    private static final BigDecimal ONE_PERCENT = new BigDecimal("0.01");
    static final String[] HEADER = {"MarkerName","Decision","Reasons","Cohorts","MajorCohorts","MaxCohortMAF",
            "PooledMAF","MAC","AssociationN","TotalN","log10HetP"};
    private static final class Frequency {
        final String id;
        final String alleles;
        BigDecimal max = BigDecimal.ZERO;
        int last = -1, count;

        Frequency(Row row) {
            id = row.id();
            alleles = row.alleles();
        }
    }

    private final String profile;
    private final MetalQcTable table;
    private final Map<String, Frequency> discovery = new LinkedHashMap<>();
    private final Set<Integer> major = new LinkedHashSet<>();
    private int included, skipped, rejected, pre, boundary, singletons;
    private final boolean audit;
    private final long total;

    static MetalEligibility create(Map<String,String> opts, List<Impute5Original.Pin> studies,
                                   boolean stderr, boolean overlap) throws IOException {
        if (!opts.containsKey("qc-profile")) {
            for (String flag : List.of("qc-table","major-studies","total-n","qc-summary"))
                if (opts.containsKey(flag)) throw new IOException("--" + flag + " requires --qc-profile");
            return null;
        }
        return new MetalEligibility(opts, studies, stderr, overlap);
    }

    private MetalEligibility(Map<String,String> opts, List<Impute5Original.Pin> studies,
                             boolean stderr, boolean overlap) throws IOException {
        profile = FollowupSupport.required(opts,"qc-profile").toLowerCase(Locale.ROOT);
        audit = opts.containsKey("qc-summary");
        if (!Set.of("p130-methods","p130-results","p088","p107","p136","p162","r034").contains(profile))
            throw new IOException("Unknown --qc-profile. Choose one of the listed study rules");
        if (!stderr && !profile.equals("r034")) throw new IOException(profile + " requires --scheme stderr");
        if (overlap || opts.containsKey("exclude-singletons-from"))
            throw new IOException("These paper rules use independent pooling and a separate downstream selection");
        if (early() && opts.containsKey("frequency-map"))
            throw new IOException("P130 needs measured cohort frequencies. Remove --frequency-map");
        if (opts.containsKey("total-n") && !profile.equals("p162"))
            throw new IOException("--total-n applies only to p162");
        total = profile.equals("p162") ? MetalQcTable.integer(FollowupSupport.required(opts,"total-n"),"total-n") : 0;
        if (audit) { table = null; return; }
        if (profile.equals("p107")) {
            String[] spec = FollowupSupport.required(opts,"major-studies").split(",",-1);
            if (spec.length != 3) throw new IOException("Supply three --major-studies indices in EADB, FinnGen, UKB order");
            for (String text : spec) {
                int i = PhmTables.positive(text,"major-studies");
                if (i > studies.size() || !major.add(i)) throw new IOException("Choose three distinct valid major studies");
            }
        } else if (opts.containsKey("major-studies")) throw new IOException("--major-studies applies only to p107");
        if (profile.equals("r034") || profile.equals("p107")) {
            if (opts.containsKey("qc-table")) throw new IOException("Remove --qc-table for " + profile);
            table = null;
        } else table = new MetalQcTable(opts,studies,profile,total);
    }

    boolean early() { return profile.startsWith("p130-"); }

    /** Scan before GC. Decide on the marker, retaining every contributing cohort for an admitted marker. */
    void observe(Row row, int study, String line) throws IOException {
        if (!Double.isFinite(row.frequency())) throw new IOException("Supply FREQ for every P130 cohort row");
        var record = discovery.computeIfAbsent(row.id().toUpperCase(Locale.ROOT), key -> new Frequency(row));
        if (!record.id.equals(row.id())) throw new IOException("Marker case collision for " + row.id());
        if (!record.alleles.equals(row.alleles())) throw new IOException("Incompatible alleles for " + row.id());
        if (record.last == study) throw new IOException("Duplicate marker in study " + (study + 1) + " " + row.id());
        record.count++;
        record.last = study;
        // Keep the original decimal. In binary floating point 1 - 0.99 is slightly greater than 0.01.
        int end = line.lastIndexOf('\t');
        var f = MetalQcTable.exact(line.substring(line.lastIndexOf('\t',end-1)+1,end),"FREQ");
        if (f.signum() < 0 || f.compareTo(BigDecimal.ONE) > 0) throw new IOException("FREQ outside [0,1]");
        record.max = record.max.max(f.min(BigDecimal.ONE.subtract(f)));
    }

    private boolean accept(BigDecimal max) {
        int cmp = max.compareTo(ONE_PERCENT);
        return cmp > 0 || (cmp == 0 && profile.equals("p130-results"));
    }

    boolean admitted(Row row) throws IOException {
        Frequency f = discovery.get(row.id().toUpperCase(Locale.ROOT));
        if (f == null || !f.id.equals(row.id()) || !f.alleles.equals(row.alleles()))
            throw new IOException("Cohort marker changed after screening");
        return accept(f.max);
    }

    void before(TableWriter ledger) throws IOException {
        for (var f : discovery.values()) {
            if (f.max.compareTo(ONE_PERCENT) == 0) boundary++;
            if (accept(f.max)) continue;
            pre++;
            table.take(f.id);
            ledger.printRecord(f.id,"EXCLUDE_PRE","NO_QUALIFYING_COHORT_MAF",f.count,NA,f.max,NA,NA,NA,NA,NA);
        }
    }

    private static Object value(Object x) { return x == null ? NA : x; }

    boolean retain(Marker marker, TableWriter ledger) throws IOException {
        var data = table == null ? new MetalQcTable.Values(null,null,null) : table.take(marker.id);
        int present = 0;
        for (int i : major) if (marker.direction[i-1] != '?') present++;
        BigDecimal max = null;
        if (early()) {
            Frequency f = discovery.get(marker.id.toUpperCase(Locale.ROOT));
            if (f.count != marker.cohorts()) throw new IOException("Cohort count changed for " + marker.id);
            max = f.max;
        }
        return evaluate(marker.id,marker.cohorts(),major.isEmpty() ? null : present,max,data,
                marker.cohorts() < 2 ? null : marker.heterogeneityLogP(),ledger);
    }

    boolean evaluate(String id, Integer cohorts, Integer present, BigDecimal max, MetalQcTable.Values data,
                     Double logP, TableWriter ledger) throws IOException {
        var failures = new ArrayList<String>();
        var missing = new ArrayList<String>();
        boolean gated = false;
        boolean singleton = false;
        if (early()) {
            if (max == null) missing.add("MISSING_MAX_MAF");
            else if (!accept(max)) {
                failures.add("NO_QUALIFYING_COHORT_MAF");
                gated = true;
            }
            if (audit && max != null && max.compareTo(ONE_PERCENT)==0) boundary++;
            if (!gated && max != null) {
                if (data.copies()==null) missing.add("MISSING_MAC");
                else if (data.copies().compareTo(BigDecimal.valueOf(20)) < 0) failures.add("MAC_LT_20");
            }
        }
        if (profile.equals("p088") || profile.equals("p136") || profile.equals("p162")) {
            BigDecimal maf = data.frequency();
            if (maf == null) missing.add("MISSING_MAF");
            else if (profile.equals("p136") && maf.compareTo(new BigDecimal("0.001")) < 0) failures.add("MAF_LT_0.001");
            else if (profile.equals("p088") && maf.compareTo(new BigDecimal("0.005")) <= 0) failures.add("MAF_LE_0.005");
            else if (profile.equals("p162") && maf.compareTo(ONE_PERCENT) <= 0) failures.add("MAF_LE_0.01");
        }
        if (profile.equals("p162")) {
            if (data.size() == null) missing.add("MISSING_N");
            else if (data.size() > total) missing.add("N_EXCEEDS_TOTAL");
            else if (data.size() < total - total / 4) failures.add("COVERAGE_LT_75_PERCENT");
        }
        if (profile.equals("r034")) {
            if (cohorts == null) missing.add("MISSING_COHORTS");
            else if (cohorts < 7) failures.add("COHORTS_LT_7");
        }
        if (profile.equals("p107")) {
            if (present == null) missing.add("MISSING_MAJOR_COHORTS");
            else if (present < 2) failures.add("MAJOR_COHORTS_LT_2");
        }
        if (profile.equals("p107") || profile.equals("p136")) {
            if (cohorts == null) missing.add("MISSING_COHORTS");
            else if (cohorts == 1) {
                if (logP != null && logP != 0) throw new IOException("Check singleton heterogeneity for " + id);
                logP = null;
                if (profile.equals("p136")) { singleton = true; singletons++; }
            } else if (logP == null) missing.add("MISSING_HETEROGENEITY");
            else if (logP < (profile.equals("p107") ? Math.log10(5e-8) : -6)) failures.add("HETEROGENEITY");
        }
        String decision;
        if (gated) { pre++; decision = "EXCLUDE_PRE"; }
        else if (!failures.isEmpty()) { rejected++; decision = "EXCLUDE_POST"; }
        else if (!missing.isEmpty()) { skipped++; decision = "SKIP"; }
        else { included++; decision = "INCLUDE"; }
        failures.addAll(missing);
        if (singleton) failures.add("SINGLE_COHORT");
        ledger.printRecord(id,decision,failures.isEmpty() ? "PASS" : String.join(",",failures),
                value(cohorts),value(present),value(max),value(data.frequency()),value(data.copies()),
                value(data.size()),total == 0 ? NA : total,value(logP));
        return decision.equals("INCLUDE");
    }

    void finish(Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (table != null) table.finish(manifest);
        if (!audit && early() && discovery.size() != pre + included + skipped + rejected)
            throw new IOException("Marker inventory changed during screening");
        manifest.put("qc_profile",profile);
        manifest.put("qc_excluded_pre",pre);
        manifest.put("qc_excluded_post",rejected);
        manifest.put("qc_skipped",skipped);
        manifest.put("qc_included",included);
        if (early()) {
            manifest.put("qc_exact_one_percent",boundary);
            warnings.add("P130 Methods use >1% and Results use >=1%. " + boundary
                    + " markers have maximum cohort MAF exactly 1%. Check the selected profile and source precision.");
        }
        if (!major.isEmpty()) {
            manifest.put("qc_major_indices",new ArrayList<>(major));
            warnings.add("P107 counts presence in the three named input tables as passing cohort QC. "
                    + "Confirm EADB TOPMed, FinnGen and UKB order and submit only tested, QC-passing rows.");
        }
        if (profile.equals("r034")) warnings.add("Use one metabolite per run and confirm the weighting scheme. "
                + "The paper does not specify METAL weights for this analysis.");
        if (singletons > 0) warnings.add("WARNING. " + singletons + " P136 markers have one cohort. "
                + "Heterogeneity cannot be tested. See SINGLE_COHORT in eligibility.tsv and check the original direction codes.");
        if (skipped > 0) warnings.add("WARNING. " + skipped + " markers skipped downstream. "
                + "Check eligibility.tsv for missing evidence or inconsistent sample counts. Restore required values and rerun.");
        if (included == 0) warnings.add("WARNING. No downstream markers. Verify study coverage, inputs and thresholds.");
        if (audit) warnings.add("Summary audit only. Check eligibility.tsv. The input rows were screened without refitting.");
        else warnings.add("Use downstream.tsv for selected primary results. Review eligibility.tsv before interpretation. "
                + "Post-pooling exclusions leave primary.tsv and any second-pass GC population unchanged.");
    }
}
