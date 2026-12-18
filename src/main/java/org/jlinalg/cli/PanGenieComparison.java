/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.function.ToDoubleFunction;
import java.util.regex.Pattern;

/** P247 Supplementary Fig. 3. Aggregate the released RTG vcfeval table as in plots/varcall.r. */
final class PanGenieComparison {
    private PanGenieComparison() {}

    private static final String INPUT = "locus\ttool\tsample\ttype\ttotal_base\ttotal_call\tthreshold\tscore"
            + "\ttp_base\tfp\ttp_call\tfn\tprecision\trecall\tf1";
    private static final String OUTPUT = "scope\tlocus\ttool\ttype\tfilt\tthreshold\tn\ttp_base\ttp_call"
            + "\tfp\tfn\tprecision\trecall\tf1\n";
    private static final Map<String,String> HIGH = Map.of("pangenie","10","locityper","1","nygc","0");
    private static final Set<String> TYPES = Set.of("snps","indels","all");
    private static final Pattern NUMBER = Pattern.compile("[0-9]+(?:\\.[0-9]+)?");
    private static final BigDecimal ROUNDING = new BigDecimal("0.01");

    private record Stratum(String tool, String type, String filter) {
        String fields() {
            String threshold = filter.equals("High") ? HIGH.get(tool) : "0";
            return String.join("\t",tool,type,filter,threshold);
        }
    }
    private record Group(Stratum stratum, String locus) {}
    private static final Comparator<Stratum> ORDER = Comparator.comparing(Stratum::tool)
            .thenComparing(Stratum::type).thenComparing(Stratum::filter);

    private static String number(BigDecimal value) {
        return value.stripTrailingZeros().toPlainString();
    }

    private record Metrics(double precision, double recall, double f1) {
        String fields() {
            return number(BigDecimal.valueOf(precision))+"\t"+number(BigDecimal.valueOf(recall))+"\t"
                    +number(BigDecimal.valueOf(f1));
        }
    }

    private static final class Counts {
        private final Set<String> samples = new HashSet<>();
        private BigDecimal tpBase = BigDecimal.ZERO, tpCall = BigDecimal.ZERO;
        private BigDecimal fp = BigDecimal.ZERO, fn = BigDecimal.ZERO;

        void add(String[] f, long line) throws IOException {
            if (!samples.add(f[2])) throw problem(line,"duplicate sample within a locus, tool, type and threshold");
            BigDecimal totalBase = integer(f[4],line), totalCall = integer(f[5],line);
            BigDecimal b = decimal(f[8],line), p = integer(f[9],line), c = integer(f[10],line);
            boolean absent = f[11].isEmpty() || f[11].equals("NA");
            BigDecimal n = absent ? BigDecimal.ZERO : decimal(f[11],line);
            // RTG gives fractional baseline credit. P247 has independently rounded TP and FN
            // values and missing FN. Keep the reported numbers, including the 0.01 discrepancies.
            if (b.compareTo(totalBase)>0 || n.compareTo(totalBase)>0
                    || !absent && b.add(n).subtract(totalBase).abs().compareTo(ROUNDING)>0)
                throw problem(line,"inconsistent baseline counts");
            if (c.add(p).compareTo(totalCall)>0)
                throw problem(line,"more classified calls than total calls");
            tpBase = tpBase.add(b);
            tpCall = tpCall.add(c);
            fp = fp.add(p);
            fn = fn.add(n);
        }

        String fields() {
            return samples.size()+"\t"+number(tpBase)+"\t"+number(tpCall)+"\t"+number(fp)+"\t"+number(fn);
        }

        private static double ratio(BigDecimal match, BigDecimal error) {
            BigDecimal all = match.add(error);
            // P247 assigns a value of one separately to each zero-denominator metric.
            return all.signum()==0 ? 1.0 : match.divide(all,MathContext.DECIMAL128).doubleValue();
        }

        Metrics metrics() {
            double p = ratio(tpCall,fp), r = ratio(tpBase,fn);
            return new Metrics(p,r,p+r>0 ? 2*p*r/(p+r) : 0);
        }
    }

    private static IOException problem(long line, String what) {
        return new IOException("P247 comparison table line "+line+" has "+what);
    }

    private static BigDecimal decimal(String value, long line) throws IOException {
        if (!NUMBER.matcher(value).matches()) throw problem(line,"a missing or invalid nonnegative number");
        return new BigDecimal(value);
    }

    private static BigDecimal integer(String value, long line) throws IOException {
        BigDecimal d = decimal(value,line);
        if (d.stripTrailingZeros().scale()>0) throw problem(line,"a fractional record count");
        return d;
    }

    private static boolean identifier(String id) {
        return !id.isEmpty() && !id.equals(".") && !id.equals("NA")
                && id.chars().noneMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c) || c=='#');
    }

    private static Set<String> selection(Path path) throws IOException {
        Set<String> names = new HashSet<>();
        try (var reader = FollowupSupport.textReader(path)) {
            for (String s; (s=reader.readLine())!=null;) {
                if (!identifier(s) || !names.add(s))
                    throw new IOException("Provide one unique locus name per line, without a header or blank lines");
            }
        }
        if (names.isEmpty()) throw new IOException("Supply a nonempty P247 locus list");
        return names;
    }

    private static Map<Group,Counts> pool(Path source, Set<String> loci) throws IOException {
        var groups = new TreeMap<Group,Counts>(Comparator.comparing(Group::stratum,ORDER).thenComparing(Group::locus));
        try (var reader = FollowupSupport.textReader(source)) {
            boolean header = false;
            long line = 0;
            for (String s; (s=reader.readLine())!=null;) {
                ++line;
                if (s.startsWith("#") || s.isEmpty()) continue;
                if (!header) {
                    if (!s.equals(INPUT)) throw problem(line,"an unexpected header. Supply tab-separated varcall-v0.15.1 data");
                    header = true;
                    continue;
                }
                String[] f = s.split("\t",-1);
                if (f.length!=15 || !identifier(f[0]) || !identifier(f[2]))
                    throw problem(line,"an invalid locus, sample or column count");
                // The full R script removes Locityper leave-one-out before plotting and summarizing.
                if (!loci.contains(f[0]) || f[1].equals("locityper_loo")) continue;
                String high = HIGH.get(f[1]);
                if (high==null || !TYPES.contains(f[3])) throw problem(line,"an unknown tool or variant type");
                String threshold = number(decimal(f[6],line));
                String filter;
                if (threshold.equals(high)) filter = "High";
                else if (threshold.equals("0")) filter = "Any";
                else continue;
                var key = new Group(new Stratum(f[1],f[3],filter),f[0]);
                groups.computeIfAbsent(key,k->new Counts()).add(f,line);
            }
            if (!header) throw new IOException("Missing P247 comparison header");
        }
        return groups;
    }

    private static String statistic(List<Metrics> rows, ToDoubleFunction<Metrics> pick, boolean median) {
        double[] values = rows.stream().mapToDouble(pick).sorted().toArray();
        int n = values.length;
        double value = median ? (values[(n-1)/2]+values[n/2])/2 : java.util.Arrays.stream(values).average().orElseThrow();
        return BigDecimal.valueOf(value).setScale(3,RoundingMode.HALF_EVEN).toPlainString();
    }

    /** n counts samples for locus rows and loci for the two high-quality summary rows. */
    static long summarize(Path source, Path loci, Path tsv) throws IOException {
        var groups = pool(source,selection(loci));
        var summaries = new TreeMap<Stratum,List<Metrics>>(ORDER);
        try (var writer = Files.newBufferedWriter(tsv,StandardOpenOption.CREATE_NEW)) {
            writer.write(OUTPUT);
            for (var entry : groups.entrySet()) {
                Group group = entry.getKey();
                Stratum s = group.stratum();
                Counts counts = entry.getValue();
                Metrics scores = counts.metrics();
                writer.write("locus\t"+group.locus()+"\t"+s.fields()+"\t"+counts.fields()+"\t"+scores.fields()+"\n");
                if (s.filter().equals("High"))
                    summaries.computeIfAbsent(s,k->new ArrayList<>()).add(scores);
            }
            for (var entry : summaries.entrySet()) {
                List<Metrics> rows = entry.getValue();
                for (boolean median : new boolean[]{false,true}) {
                    writer.write((median ? "median" : "mean")+"\t.\t"+entry.getKey().fields()+"\t"+rows.size()
                            +"\tNA\tNA\tNA\tNA\t"+statistic(rows,Metrics::precision,median)
                            +"\t"+statistic(rows,Metrics::recall,median)
                            +"\t"+statistic(rows,Metrics::f1,median)+"\n");
                }
            }
        }
        return groups.size()+2L*summaries.size();
    }
}
