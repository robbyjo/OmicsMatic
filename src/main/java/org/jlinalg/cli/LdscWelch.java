/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.StatisticalTests;

/** P203. Check published enrichment ratios separately from independent-sample tests. */
final class LdscWelch {
    private LdscWelch() {}

    static final String HELP = """
            ldsc-tools inference --profile p203 --input SUMMARY [--replicates FILE] --out NEW
              SUMMARY columns: ID FAMILY GROUP PROP_SNPS PROP_H2 ENRICHMENT
              Replicate columns: FAMILY GROUP REPLICATE ENRICHMENT
              Each FAMILY is a GWAS. Audit one summary per group. An absolute ratio difference
              above 1e-7 flags a conflict. For a two-sided Welch test supply independent values
              for exactly two groups per tested family, at least two each. First group minus second
              in replicate file order. Use distinct replicate IDs within each family.
              Table S9 alone supports ratio checks only. Read audit.tsv, welch.tsv and WARNINGS.md.
            """;
    private static final double TOLERANCE = 1e-7;

    private static final class Family {
        final Map<String,String> audit = new LinkedHashMap<>();
        final Map<String,List<Double>> values = new LinkedHashMap<>();
        final Set<String> ids = new HashSet<>();
        boolean missing;
    }

    private static String id(CSVRecord row, String key) throws IOException {
        return LdscCalibration.identifier(PhmTables.field(row,key));
    }

    private static Double value(CSVRecord row, String key) throws IOException {
        String raw = PhmTables.field(row,key);
        return LdscCalibration.absent(raw) ? null : LdscCalibration.number(raw,key);
    }

    private static void readReplicates(Path input, Map<String,Family> families) throws IOException {
        try (var rows = PhmTables.open(input,"FAMILY","GROUP","REPLICATE","ENRICHMENT")) {
            for (var row : rows) {
                String name = id(row,"FAMILY"), group = id(row,"GROUP"), key = id(row,"REPLICATE");
                Family family = families.get(name);
                if (family == null || !family.audit.containsKey(group))
                    throw new IOException("No summary for replicate group " + name + " / " + group);
                if (!family.ids.add(key))
                    throw new IOException("Repeated REPLICATE " + key + " in " + name + ". Check sample independence");
                var values = family.values.computeIfAbsent(group, k -> new ArrayList<>());
                Double observation = value(row,"ENRICHMENT");
                if (observation == null) family.missing = true;
                else values.add(observation);
            }
        }
    }

    private static String reason(Family family) {
        for (String group : family.values.keySet())
            if (family.audit.get(group).equals("CONFLICT")) return "CONFLICT";
        for (String group : family.values.keySet())
            if (family.audit.get(group).equals("SKIP")) return "INCOMPLETE_AUDIT";
        if (family.missing) return "MISSING_VALUE";
        boolean constant = true;
        for (var sample : family.values.values()) {
            if (sample.size() < 2) return "TOO_FEW_REPLICATES";
            double first = sample.get(0);
            for (double x : sample) if (x != first) constant = false;
        }
        return constant ? "ZERO_VARIANCE" : "OK";
    }

    private static boolean compare(String name, Family family, VariantScoreAnalysis.TableWriter out)
            throws IOException {
        if (family.values.isEmpty()) {
            out.printRecord(name,"NA","NA",0,0,"NA","NA","NA","NA","SKIP","MISSING_REPLICATES");
            return false;
        }
        if (family.values.size() != 2)
            throw new IOException("Supply exactly two GROUPs for comparison in " + name);
        var groups = family.values.keySet().iterator();
        String a = groups.next(), b = groups.next();
        List<Double> x = family.values.get(a), y = family.values.get(b);
        String why = reason(family);
        if (!why.equals("OK")) {
            out.printRecord(name,a,b,x.size(),y.size(),"NA","NA","NA","NA","SKIP",why);
            return false;
        }
        var test = StatisticalTests.studentT(x.stream().mapToDouble(Double::doubleValue).toArray(),
                y.stream().mapToDouble(Double::doubleValue).toArray(),0,false,Alternative.TWO_SIDED,.95);
        double difference = test.estimates().get("difference in means"), df = test.parameters().get("df");
        if (!Double.isFinite(difference) || !Double.isFinite(df) || df <= 0
                || !Double.isFinite(test.statistic()) || !Double.isFinite(test.pValue()))
            throw new IOException("Welch result outside numeric range for " + name);
        out.printRecord(name,a,b,x.size(),y.size(),difference,test.statistic(),df,test.pValue(),"OK","OK");
        return true;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var summary = PhmTables.input(opts,"input");
        var families = new LinkedHashMap<String,Family>();
        var ids = new HashSet<String>();
        int conflicts = 0, missing = 0, completed = 0;
        try (var rows = PhmTables.open(summary.path(),"ID","FAMILY","GROUP","PROP_SNPS","PROP_H2","ENRICHMENT");
             var audit = VariantScoreAnalysis.output(dir,"audit.tsv","ID","FAMILY","GROUP","PROP_SNPS",
                     "PROP_H2","ENRICHMENT","CALCULATED","DELTA","Status","Reason")) {
            for (var row : rows) {
                String key = id(row,"ID"), name = id(row,"FAMILY"), group = id(row,"GROUP");
                if (!ids.add(key)) throw new IOException("Duplicate ID " + key);
                Family family = families.computeIfAbsent(name,k -> new Family());
                Double snps = value(row,"PROP_SNPS"), h2 = value(row,"PROP_H2"), printed = value(row,"ENRICHMENT");
                if (snps != null && (snps <= 0 || snps > 1))
                    throw new IOException("PROP_SNPS must be in (0,1] for " + key);
                Double ratio = snps == null || h2 == null ? null : LdscCalibration.checked(h2/snps,h2 == 0);
                Double delta = ratio == null || printed == null ? null : LdscCalibration.checked(ratio-printed,true);
                String status = "OK", why = "OK";
                if (delta == null) {
                    status = "SKIP";
                    why = "MISSING_VALUE";
                    missing++;
                } else if (Math.abs(delta) > TOLERANCE) {
                    status = "CONFLICT";
                    why = "RATIO_MISMATCH";
                    conflicts++;
                }
                if (family.audit.putIfAbsent(group,status) != null)
                    throw new IOException("Duplicate summary group " + name + " / " + group);
                audit.printRecord(key,name,group,LdscCalibration.cell(snps),LdscCalibration.cell(h2),
                        LdscCalibration.cell(printed),LdscCalibration.cell(ratio),LdscCalibration.cell(delta),status,why);
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply one or more summary rows");
        if (opts.containsKey("replicates")) {
            var replicates = PhmTables.input(opts,"replicates");
            if (Files.isSameFile(summary.path(),replicates.path())) throw new IOException("Use separate replicate data");
            readReplicates(replicates.path(),families);
            replicates.check();
            manifest.put("replicates_sha256",replicates.sha256());
        }
        try (var table = VariantScoreAnalysis.output(dir,"welch.tsv","FAMILY","GROUP_A","GROUP_B","N_A","N_B",
                "DIFFERENCE","T","DF","P","Status","Reason")) {
            for (var item : families.entrySet()) if (compare(item.getKey(),item.getValue(),table)) completed++;
        }
        summary.check();
        if (conflicts > 0) warnings.add("CONFLICT in " + conflicts + " ratio checks. Verify the original "
                + "proportions and reported enrichment in audit.tsv. Do not silently replace the published estimate.");
        if (missing > 0) warnings.add("SKIPPED " + missing + " incomplete ratio checks. Restore the missing values.");
        if (completed < families.size()) warnings.add("SKIPPED " + (families.size()-completed) + " Welch comparisons. "
                + "See Reason in welch.tsv. Resolve conflicts and supply --replicates with at least two independent "
                + "measurements per group, complete values and nonzero combined variance.");
        warnings.add("Confirm independence before interpreting any two-sided Welch P value. SNP counts, standard "
                + "errors of heritability proportions and correlated jackknife estimates cannot replace replicates.");
        manifest.put("input_sha256",summary.sha256());
        manifest.put("ratio_tolerance",TOLERANCE);
        manifest.put("audit_rows",ids.size());
        manifest.put("audit_conflicts",conflicts);
        manifest.put("audit_missing",missing);
        manifest.put("welch_comparisons",completed);
        manifest.put("welch_skipped",families.size()-completed);
    }
}
