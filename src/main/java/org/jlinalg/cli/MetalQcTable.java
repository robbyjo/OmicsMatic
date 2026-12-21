/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.util.*;
import static org.jlinalg.cli.MetalNative.decimal;

/** Independent pooled quantities. Inverse-variance weighted Freq1 cannot recover an allele count. */
final class MetalQcTable {
    record Values(BigDecimal frequency, BigDecimal copies, Long size) {}
    private final Map<String, Values> values = new HashMap<>();
    private final Impute5Original.Pin pin;
    final long total;

    MetalQcTable(Map<String,String> opts, List<Impute5Original.Pin> studies, String profile, long total) throws IOException {
        boolean mac = profile.startsWith("p130-");
        boolean coverage = profile.equals("p162");
        this.total = total;
        pin = PhmTables.input(opts,"qc-table");
        for (var study : studies) if (Files.isSameFile(pin.path(), study.path()))
            throw new IOException("Use a separate --qc-table for the pooled quantities");
        String header = mac ? "MARKER\tMAC" : coverage ? "MARKER\tMAF\tN" : "MARKER\tMAF";
        try (var reader = FollowupSupport.textReader(pin.path())) {
            if (!header.equals(reader.readLine())) throw new IOException("Expected tab-separated --qc-table header " + header);
            String line;
            int n = 1;
            while ((line = reader.readLine()) != null) {
                n++;
                String[] row = line.split("\t",-1);
                if (row.length != (coverage ? 3 : 2) || row[0].isBlank() ||
                        row[0].chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                    throw new IOException("Check --qc-table row " + n + " and marker identifier");
                BigDecimal v = missing(row[1]) ? null : exact(row[1], mac ? "MAC" : "MAF");
                if (v != null && (v.signum() < 0 || (!mac && v.compareTo(HALF) > 0)))
                    throw new IOException("Require MAC >= 0 and pooled MAF in [0,0.5] at --qc-table row " + n);
                Long size = coverage && !missing(row[2]) ? integer(row[2],"association N") : null;
                var entry = new Values(mac ? null : v, mac ? v : null, size);
                if (values.put(row[0],entry) != null) throw new IOException("Repeated QC marker " + row[0]);
            }
        }
        pin.check();
    }

    private static final BigDecimal HALF = new BigDecimal("0.5");
    private static boolean missing(String s) { return s.equals("NA") || s.equals("-"); }

    static BigDecimal exact(String value, String label) throws IOException {
        decimal(value,label);
        BigDecimal number = new BigDecimal(value);
        return number.signum()==0 ? BigDecimal.ZERO : number.stripTrailingZeros();
    }

    static long integer(String value, String name) throws IOException {
        if (!value.matches("[0-9]+")) throw new IOException("Supply a positive whole number for " + name);
        long n = Long.parseLong(value);
        if (n < 1) throw new IOException("Supply a positive " + name);
        return n;
    }

    Values take(String id) {
        var record = values.remove(id);
        return record == null ? new Values(null,null,null) : record;
    }

    void finish(Map<String,Object> manifest) throws IOException {
        if (!values.isEmpty()) throw new IOException("Unknown --qc-table marker " + values.keySet().iterator().next()
                + ". Match case and supply only this analysis's marker union");
        pin.check();
        if (!FollowupSupport.hash(pin.path()).equals(pin.sha256())) throw new IOException("QC table changed during analysis");
        pin.check();
        manifest.put("qc_table_sha256",pin.sha256());
        if (total > 0) manifest.put("total_n",total);
    }

    private static final String[] SUMMARY = "MARKER COHORTS MAJOR MAX_MAF MAF MAC N LOG10_HET_P".split(" ");

    private static BigDecimal measure(String s, String name, boolean maf) throws IOException {
        if (missing(s)) return null;
        var v = exact(s,name);
        if (v.signum() < 0 || (maf && v.compareTo(HALF)>0)) throw new IOException("Invalid " + name);
        return v;
    }

    static void audit(Map<String,String> opts, java.nio.file.Path dir,
                      Map<String,Object> manifest, List<String> warnings) throws IOException {
        for (String key : opts.keySet()) {
            if (!Set.of("out","qc-summary","qc-profile","total-n").contains(key))
                throw new IOException("Remove pooling option --" + key + " from the summary audit");
        }
        var policy = MetalEligibility.create(opts,List.of(),true,false);
        var input = PhmTables.input(opts,"qc-summary");
        var ids = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(input.path());
             var ledger = VariantScoreAnalysis.output(dir,"eligibility.tsv",MetalEligibility.HEADER);
             var selected = VariantScoreAnalysis.output(dir,"downstream.tsv",SUMMARY)) {
            if (!String.join("\t",SUMMARY).equals(reader.readLine()))
                throw new IOException("Expected tab-separated header " + String.join(" ",SUMMARY));
            String line;
            while ((line = reader.readLine()) != null) {
                String[] row = line.split("\t",-1);
                if (row.length != SUMMARY.length || row[0].isBlank() ||
                        row[0].chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)) ||
                        !ids.add(row[0].toUpperCase(Locale.ROOT)))
                    throw new IOException("Check summary row " + (ids.size()+2) + " and unique marker IDs");
                Integer n = missing(row[1]) ? null : Math.toIntExact(integer(row[1],"COHORTS"));
                Integer major = missing(row[2]) ? null : Integer.valueOf(row[2]);
                if (major != null && (major < 0 || major > 3 || (n != null && major > n)))
                    throw new IOException("Check MAJOR for " + row[0]);
                var max = measure(row[3],"MAX_MAF",true);
                var values = new Values(measure(row[4],"MAF",true),measure(row[5],"MAC",false),
                        missing(row[6]) ? null : integer(row[6],"N"));
                Double log = missing(row[7]) ? null : decimal(row[7],"LOG10_HET_P");
                if (log != null && log > 0) throw new IOException("Supply nonpositive LOG10_HET_P for " + row[0]);
                if (policy.evaluate(row[0],n,major,max,values,log,ledger)) selected.printRecord((Object[])row);
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one marker for the QC audit");
        input.check();
        if (!FollowupSupport.hash(input.path()).equals(input.sha256())) throw new IOException("Summary file changed");
        input.check();
        manifest.put("input_sha256",input.sha256());
        manifest.put("summary_markers",ids.size());
        if (opts.containsKey("total-n")) manifest.put("total_n",integer(opts.get("total-n"),"total-n"));
        policy.finish(manifest,warnings);
    }
}
