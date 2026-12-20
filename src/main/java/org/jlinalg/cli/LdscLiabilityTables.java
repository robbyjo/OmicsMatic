/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.xwas.LdscLiability;
import static org.jlinalg.cli.PhmTables.field;

/** Rescale existing observed-scale estimates, preserving the underlying fit and its provenance. */
final class LdscLiabilityTables {
    static final Set<String> OPTIONS = Set.of("input","prevalence","format","out");
    static final String HELP = """
            ldsc-tools liability --input TABLE.tsv[.gz] --prevalence TRAITS.tsv[.gz] --out NEW
              [--format h2|estimates|pairs]  Native Java conversion of observed h2, genetic covariance and SE.
              TRAITS columns: trait, sample_prev, population_prev. Use case fractions in (0,1), or QT in both
              fields for a quantitative trait. Verify the analysis sample and population assumptions yourself.
              h2 (default): trait,h2,se. estimates: h2 command estimates.tsv with exactly one declared trait.
              pairs: trait1,trait2,h2_1,h2_1_se,h2_2,h2_2_se,gcov,gcov_se as in rg-batch diagnostics.tsv.
              All status values, if present, must be OK. Check the original fit before using converted.tsv.
              SKIP3: restore missing files. FAIL2: fix the indicated input. Retry in a new output directory.
            """;

    private record Trait(String name, String sample, String population, LdscLiability scale) {}
    private final Map<String,Trait> traits;
    private final VariantScoreAnalysis.TableWriter table;
    private long count, outside, zeroSe;

    private LdscLiabilityTables(Map<String,Trait> traits, VariantScoreAnalysis.TableWriter table) {
        this.traits = traits;
        this.table = table;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String format = opts.getOrDefault("format", "h2");
        String[] required = switch (format) {
            case "h2" -> new String[]{"trait","h2","se"};
            case "estimates" -> new String[]{"metric","value"};
            case "pairs" -> new String[]{"trait1","trait2","h2_1","h2_1_se","h2_2","h2_2_se","gcov","gcov_se"};
            default -> throw new IOException("Select --format h2, estimates or pairs");
        };
        var input = PhmTables.input(opts,"input");
        var prevalence = PhmTables.input(opts,"prevalence");
        Map<String,Trait> traits = readTraits(prevalence.path());
        try (var records = PhmTables.open(input.path(), required);
             var output = VariantScoreAnalysis.output(dir,"converted.tsv","source_record","pair",
                     "trait1","trait2","statistic","observed","observed_se","factor","converted","converted_se",
                     "sample_prev1","population_prev1","sample_prev2","population_prev2","flag")) {
            var report = new LdscLiabilityTables(traits, output);
            if (format.equals("estimates")) report.metrics(records);
            else for (var row : records) report.append(row, format.equals("pairs"));
            if (report.count == 0) throw new IOException("Supply at least one observed estimate");
            manifest.put("statistics",report.count);
            manifest.put("out_of_range_h2",report.outside);
            manifest.put("zero_se",report.zeroSe);
            if (report.outside != 0) warnings.add(report.outside + " h2 estimates outside [0,1] on at least one scale. "
                    + "Retained without clipping. Review the flagged fits and both prevalences before interpretation.");
            if (report.zeroSe != 0) warnings.add(report.zeroSe + " standard errors are zero. Check the original jackknife before inference.");
        }
        input.check();
        prevalence.check();
        manifest.put("input_sha256",input.sha256());
        manifest.put("prevalence_sha256",prevalence.sha256());
        manifest.put("format",format);
        manifest.put("assumption","Fixed sample and population prevalences. QT traits remain on their original scale.");
    }

    private static Map<String,Trait> readTraits(Path path) throws IOException {
        var result = new HashMap<String,Trait>();
        try (var input = PhmTables.open(path,"trait","sample_prev","population_prev")) {
            for (var row : input) {
                String name = field(row,"trait");
                String p = field(row,"sample_prev"), k = field(row,"population_prev");
                LdscLiability scale;
                if (p.equals("QT") && k.equals("QT")) scale = LdscLiability.quantitative();
                else {
                    try {
                        scale = LdscLiability.binary(Double.parseDouble(p),Double.parseDouble(k));
                    } catch (IllegalArgumentException ex) {
                        throw new IOException("Check sample_prev and population_prev for " + name
                                + ". Use fractions in (0,1) or QT in both fields. " + ex.getMessage(), ex);
                    }
                }
                if (result.putIfAbsent(name,new Trait(name,p,k,scale)) != null)
                    throw new IOException("Duplicate prevalence trait " + name + ". Supply one declaration per trait");
            }
        }
        if (result.isEmpty()) throw new IOException("Supply at least one trait in --prevalence");
        return result;
    }

    private Trait lookup(String name) throws IOException {
        Trait trait = traits.get(name);
        if (trait == null) throw new IOException("Add the exact trait " + name + " to --prevalence");
        return trait;
    }

    private static void checkStatus(CSVRecord row) throws IOException {
        if (row.isMapped("status") && !field(row,"status").equals("OK"))
            throw new IOException("Non-OK status at record " + row.getRecordNumber()
                    + ". Resolve failed or skipped fits in the source analysis first");
    }

    private static double value(CSVRecord row, String key) throws IOException {
        return PhmTables.number(field(row,key), key + " at record " + row.getRecordNumber());
    }

    private void metrics(CSVParser records) throws IOException {
        if (traits.size() != 1) throw new IOException("Use exactly one trait for a native estimates.tsv");
        var metrics = new HashMap<String,Double>();
        long h2Record = 0;
        for (var row : records) {
            checkStatus(row);
            String key = field(row,"metric");
            if (!key.equals("h2") && !key.equals("h2_se")) continue;
            if (metrics.putIfAbsent(key,value(row,"value")) != null)
                throw new IOException("Duplicate " + key + " metric");
            if (key.equals("h2")) h2Record = row.getRecordNumber();
        }
        if (metrics.size() != 2) throw new IOException("Supply both h2 and h2_se in estimates.tsv");
        write(h2Record,".",traits.values().iterator().next(),null,metrics.get("h2"),metrics.get("h2_se"));
    }

    private void append(CSVRecord row, boolean paired) throws IOException {
        checkStatus(row);
        long i = row.getRecordNumber();
        if (!paired) {
            write(i,".",lookup(field(row,"trait")),null,value(row,"h2"),value(row,"se"));
            return;
        }
        String pair = row.isMapped("pair") ? field(row,"pair") : Long.toString(i);
        var left = lookup(field(row,"trait1"));
        var right = lookup(field(row,"trait2"));
        if (left == right) throw new IOException("Use two distinct traits at record " + i);
        write(i,pair,left,null,value(row,"h2_1"),value(row,"h2_1_se"));
        write(i,pair,right,null,value(row,"h2_2"),value(row,"h2_2_se"));
        write(i,pair,left,right,value(row,"gcov"),value(row,"gcov_se"));
    }

    private void write(long record, String pair, Trait a, Trait b, double observed, double se) throws IOException {
        boolean h2 = b == null;
        LdscLiability.Estimate result;
        try {
            result = h2 ? a.scale.heritability(observed,se) : a.scale.covariance(b.scale,observed,se);
        } catch (IllegalArgumentException ex) {
            throw new IOException("Check " + (h2 ? "h2" : "gcov") + " at record " + record + ". " + ex.getMessage(), ex);
        }
        boolean range = h2 && (observed < 0 || observed > 1 || result.value() < 0 || result.value() > 1);
        if (range) outside++;
        if (se == 0) zeroSe++;
        String flag = range ? "H2_OUTSIDE_RANGE" : "";
        if (se == 0) flag += (range ? "," : "") + "ZERO_SE";
        table.printRecord(record,pair,a.name,h2 ? "." : b.name,h2 ? "h2" : "gcov",observed,se,
                h2 ? a.scale.factor() : a.scale.covarianceFactor(b.scale),result.value(),result.standardError(),
                a.sample,a.population,h2 ? "." : b.sample,h2 ? "." : b.population,flag.isEmpty() ? "." : flag);
        count++;
    }
}
