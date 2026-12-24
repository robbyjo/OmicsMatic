/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.StudyRareSupport.Variant;
import static org.jlinalg.cli.PopulationFrequency.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Keep ALT-frequency masks and the shaPRS IBD minor-frequency QC rules separate. */
final class PopulationScreen {
    private final boolean r048;
    private final BigDecimal max;
    private final String relation;
    record Study(Fraction maf, BigDecimal call, BigDecimal diff, BigDecimal control, BigDecimal cases) {}

    PopulationScreen(Map<String,String> o, List<Panel> panels, Map<String,Object> manifest) throws IOException {
        r048 = "r048".equals(o.get("profile"));
        relation = o.get("relation");
        max = o.containsKey("max-af") ? probability(o.get("max-af"),"max-af") : null;
        if (r048) {
            if (max != null || relation != null) throw new IOException("Do not override the fixed r048 thresholds");
            Set<String> labels = new HashSet<>();
            for (Panel p : panels) labels.add(p.name());
            if (!labels.equals(Set.of("NFE","TOPMED","EUR")))
                throw new IOException("Supply NFE for gnomAD NFE, TOPMED for TOPMed global and EUR for 1000 Genomes EUR");
            manifest.put("screen","shaPRS IBD training data before imputation");
        } else if (max != null || relation != null) {
            if (max == null || !("lt".equals(relation) || "le".equals(relation)))
                throw new IOException("Use --max-af P with explicit --relation lt or le");
            manifest.put("relation",relation);
            manifest.put("max_alt_frequency",max.toString());
        }
    }

    private static BigDecimal read(CSVRecord row, String name) throws IOException {
        if (!row.isMapped(name)) throw new IOException("Missing r048 study column " + name);
        String s = AnalysisFileSupport.field(row,name);
        return s.equals(".") || s.equals("NA") ? null : probability(s,name);
    }

    Study study(CSVRecord row, Variant key) throws IOException {
        if (!r048) return null;
        if (!key.autosomal() || key.reference().length()!=1 || key.alternate().length()!=1)
            throw new IOException("Supply biallelic autosomal SNPs for r048. Check " + key);
        var af = read(row,"study_af");
        return new Study(af == null ? null : Fraction.of(af).minor(), read(row,"call_rate"),read(row,"diff_p"),
                read(row,"hwe_control_p"),read(row,"hwe_case_p"));
    }

    // Retain a common denominator through the ratio so equality never depends on rounded output.
    static Fraction discrepancy(Fraction study, Fraction reference) {
        BigDecimal a = study.num().multiply(reference.den());
        BigDecimal b = reference.num().multiply(study.den());
        BigDecimal sum = a.add(b);
        BigDecimal den = study.den().multiply(reference.den()).multiply(BigDecimal.valueOf(2)).subtract(sum);
        if (sum.signum() == 0 || den.signum() == 0) return null;
        return new Fraction(a.subtract(b).pow(2),sum.multiply(den));
    }

    private static final class Decision {
        final List<String> failed = new ArrayList<>();
        final List<String> unknown = new ArrayList<>();

        String status() { return !failed.isEmpty() ? "EXCLUDE" : !unknown.isEmpty() ? "UNRESOLVED" : "PASS"; }

        void minimum(String name, BigDecimal value, String limit) {
            if (value == null) unknown.add(name);
            else if (value.compareTo(new BigDecimal(limit)) < 0) failed.add(name);
        }

        Fraction maf(String population, Hit hit) {
            if (hit.usable() && !hit.multi()) return hit.af().minor();
            unknown.add(population + "_" + (hit.usable() ? "MULTIALLELIC" : hit.status()));
            return null;
        }

        Fraction check(String population, Fraction maf, Hit hit, String limit) {
            Fraction ref = maf(population,hit);
            if (maf == null || ref == null) return null;
            Fraction value = discrepancy(maf,ref);
            if (value == null) unknown.add(population+"_UNDEFINED");
            else if (value.compare(new BigDecimal(limit)) > 0) failed.add(population+"_DIFFERENCE");
            return value;
        }
    }

    private static String display(Fraction n) { return n == null ? "." : n.toString(); }
    private static String reasons(List<String> r) { return r.isEmpty() ? "." : String.join(",",r); }

    void write(Path dir, Map<Variant,Study> variants, Map<String,Map<Variant,Hit>> data,
               Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (!r048 && max == null) return;
        var counts = new TreeMap<String,Integer>();
        int incomplete = 0;
        try (var out = output(dir,"screening.tsv","variant_id","decision","failed","unresolved","study_maf",
                "eur_maf","nfe_difference","topmed_difference")) {
            for (var item : variants.entrySet()) {
                Variant v = item.getKey();
                var d = new Decision();
                Fraction maf = null, eur = null, nfe = null, top = null;
                if (r048) {
                    Study s = item.getValue();
                    maf = s.maf();
                    if (maf == null) d.unknown.add("STUDY_AF");
                    else {
                        if (maf.num().signum() == 0) d.failed.add("MONOMORPHIC");
                        d.minimum("CALL_RATE",s.call(),maf.compare(new BigDecimal(".01")) < 0 ? ".98" : ".95");
                    }
                    d.minimum("DIFF_P",s.diff(),"1e-4");
                    d.minimum("HWE_CONTROL_P",s.control(),"1e-5");
                    d.minimum("HWE_CASE_P",s.cases(),"1e-12");
                    if (Set.of("AT","TA","CG","GC").contains(v.reference()+v.alternate())) {
                        eur = d.maf("EUR",data.get("EUR").get(v));
                        if (eur != null && eur.compare(new BigDecimal(".45")) >= 0) d.failed.add("STRAND_AMBIGUOUS");
                    }
                    nfe = d.check("NFE",maf,data.get("NFE").get(v),".025");
                    top = d.check("TOPMED",maf,data.get("TOPMED").get(v),".125");
                } else {
                    for (var panel : data.entrySet()) {
                        Hit h = panel.getValue().get(v);
                        if (!h.usable()) d.unknown.add(panel.getKey()+"_"+h.status());
                        else {
                            int cmp = h.af().compare(max);
                            if (cmp > 0 || cmp == 0 && relation.equals("lt")) d.failed.add(panel.getKey()+"_AF");
                        }
                    }
                }
                out.printRecord(v.toString(),d.status(),reasons(d.failed),reasons(d.unknown),display(maf),
                        display(eur),display(nfe),display(top));
                counts.merge(d.status(),1,Integer::sum);
                if (!d.unknown.isEmpty()) incomplete++;
            }
        }
        manifest.put("screen_decisions",counts);
        if (incomplete > 0)
            warnings.add("WARNING. " + incomplete + " variants have incomplete checks. Inspect unresolved in screening.tsv. "
                    + "Only PASS rows met every required criterion. Known exclusions remain excluded.");
        if (!counts.containsKey("PASS")) warnings.add("WARNING. No variants passed. Check thresholds, build and coverage.");
        if (r048) warnings.add("NOTICE. R048 uses supplied study QC summaries and the declared reference groups. "
                + "Verify ancestry, panel releases, biallelic coding and original test definitions before use.");
    }
}
