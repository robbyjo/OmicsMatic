/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.*;
import org.jlinalg.sequence.Deseq2IndependentFiltering;
import org.jlinalg.sequence.Deseq2SizeFactors;
import org.jlinalg.sequence.Deseq2Wald.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Results from one unshrunken, fitted Wald coefficient or contrast per feature. */
final class Deseq2WaldCli {
    private Deseq2WaldCli() {}
    private static final String HELP = """
            deseq2-tools wald --input fitted.tsv --out NEW [--format tsv|csv] [--recompute false]
              [--alternative greaterAbs|greaterAbs2014|greaterAbsUPSHOT|greater|less|lessAbs]
              [--lfc-threshold 0] [--filtering true] [--alpha 0.1]
              [--screen padj|pvalue] [--min-abs-lfc NUMBER] [--inclusive false]
            Native Java Wald tests for one full family of unshrunken log2 estimates.
            Supply gene,baseMean,log2FoldChange,lfcSE and optionally stat,pvalue,padj
            from an unthresholded two-sided Wald test. An empty CSV row-name header
            can replace gene. Append tDegreesFreedom for a t test, otherwise normal.
            With four columns all complete fits are tested. Keep all seven columns
            to preserve source p-value exclusions. Use NA for unavailable values.
            Default two-sided tests preserve validated stat and pvalue when supplied.
            Use --recompute true to calculate them again. Other alternatives always compute
            the test from the estimate and SE. All runs recompute adjusted P values.
            For counts use deseq2-tools --request. Do not input LRT or shrunken results.
            --lfc-threshold changes the null hypothesis. --min-abs-lfc only screens
            the output. Check audit.tsv, WARNINGS.md and docs/literature/deseq2-wald.md.
            """;
    private static final String[] COLUMNS = {"gene","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"};
    private static final double NA = Deseq2SizeFactors.MISSING;
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var local = Arrays.stream(args).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                    .toArray(String[]::new);
            if (local.length == 0 || Arrays.equals(local,new String[]{"--help"})) {
                out.print(HELP);
                return 0;
            }
            var o = options(local,Set.of("input","format","alternative","lfc-threshold","filtering",
                    "alpha","screen","min-abs-lfc","inclusive","recompute","out"));
            return VariantScoreAnalysis.execute("deseq2-tools","wald",o,out,err,
                    (dir,manifest,warnings) -> fit(o,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check deseq2-tools wald --help.");
            return 2;
        }
    }

    private record Row(String id, double mean, double effect, double se, double stat, double p,
                       String state) {
        Object[] fields(double adjusted) {
            return new Object[]{id, show(mean), show(effect), show(se), show(stat), show(p), show(adjusted)};
        }
    }

    private record Screen(String column, double alpha, Double minLfc, boolean inclusive) {
        boolean accepts(Row row, double adjusted) {
            double p = column.equals("padj") ? adjusted : row.p;
            double abs = Math.abs(row.effect);
            return (inclusive ? p <= alpha : p < alpha)
                    && (minLfc == null || (inclusive ? abs >= minLfc : abs > minLfc));
        }
    }

    private static void fit(Map<String,String> o, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws IOException {
        String format = o.getOrDefault("format","tsv");
        if (!Set.of("csv","tsv").contains(format)) throw new IOException("Use --format tsv or csv");
        Alternative alternative;
        try {
            alternative = Alternative.valueOf(o.getOrDefault("alternative","greaterAbs"));
        } catch (IllegalArgumentException e) {
            throw new IOException("Choose the exact --alternative name from deseq2-tools wald --help");
        }
        double threshold = number(o,"lfc-threshold",0);
        boolean filtering = PhmTables.flag(o,"filtering",true);
        double alpha = number(o,"alpha",0.1);
        if (!(alpha > 0 && alpha < 1)) throw new IOException("Choose --alpha between zero and one");
        String column = o.getOrDefault("screen","padj");
        if (!Set.of("pvalue","padj").contains(column)) throw new IOException("Use --screen pvalue or padj");
        Double minimum = o.containsKey("min-abs-lfc") ? number(o,"min-abs-lfc",0) : null;
        if (minimum != null && !(Double.isFinite(minimum) && minimum >= 0))
            throw new IOException("Use a nonnegative finite --min-abs-lfc");
        var screen = new Screen(column,alpha,minimum,PhmTables.flag(o,"inclusive",false));
        var input = PhmTables.input(o,"input");
        manifest.put("input_sha256",input.sha256());
        boolean recompute = PhmTables.flag(o,"recompute",false);
        var rows = read(input.path(),format.equals("csv"),alternative,threshold,recompute,manifest,warnings);
        int n = rows.size();
        double[] means = new double[n], p = new double[n];
        for (int i = 0; i < n; i++) {
            means[i] = rows.get(i).mean;
            p[i] = rows.get(i).p;
        }
        double[] adjusted;
        if (filtering) {
            if (103L*n > Deseq2IndependentFiltering.Limits.defaults().familyVisits())
                throw new IOException("Independent filtering exceeds the work budget. Keep the family intact and use the original R workflow");
            var fit = Deseq2IndependentFiltering.filter152(means,p,alpha);
            adjusted = fit.adjusted();
            double[] theta = fit.theta(), cutoffs = fit.cutoffs(), smoothed = fit.smoothed();
            int[] counts = fit.rejections();
            try (var table = output(dir,"filter.tsv","theta","baseMean","rejections","smoothed","selected")) {
                for (int j = 0; j < theta.length; j++)
                    table.printRecord(theta[j],cutoffs[j],counts[j],smoothed[j],j == fit.selectedIndex());
            }
            manifest.put("filter_base_mean",fit.selectedCutoff());
            manifest.put("filter_theta",fit.selectedTheta());
        } else {
            adjusted = Deseq2IndependentFiltering.adjustAtCutoff(means,p,0);
        }
        int kept = 0, filtered = 0;
        var ranked = new ArrayList<Row>();
        var states = new TreeMap<String,Integer>();
        try (var results = output(dir,"results.tsv",COLUMNS);
             var selected = output(dir,"selected.tsv",COLUMNS);
             var audit = output(dir,"audit.tsv","gene","status","independently_filtered","selected")) {
            for (int i = 0; i < n; i++) {
                Row r = rows.get(i);
                Object[] fields = r.fields(adjusted[i]);
                results.printRecord(fields);
                boolean hit = screen.accepts(r,adjusted[i]);
                if (hit) {
                    selected.printRecord(fields);
                    kept++;
                }
                boolean dropped = !Double.isNaN(r.p) && Double.isNaN(adjusted[i]);
                if (dropped) filtered++;
                audit.printRecord(r.id,r.state,dropped,hit);
                states.merge(r.state,1,Integer::sum);
                if (Double.isFinite(r.p) && Double.isFinite(r.stat)) ranked.add(r);
            }
        }
        if (alternative == Alternative.greaterAbs && threshold == 0) {
            // Stable sort, including equality between the two signed zeros.
            ranked.sort((a,b) -> a.stat == b.stat ? 0 : Double.compare(b.stat,a.stat));
            try (var table = output(dir,"wald-ranks.tsv","gene","stat")) {
                for (Row row : ranked) table.printRecord(row.id,row.stat);
            }
        }
        if (ranked.size() < n)
            warnings.add("WARNING. " + (n-ranked.size()) + " rows lack a testable P value. "
                    + "Review audit.tsv and the original fit. Source exclusions were retained.");
        if (filtered > 0)
            warnings.add("WARNING. Independent filtering left " + filtered + " adjusted P values missing. "
                    + "Inspect filter.tsv and audit.tsv before interpreting the results.");
        if (column.equals("pvalue"))
            warnings.add("WARNING. selected.tsv uses raw P values. Use --screen padj for FDR screening.");
        if (alternative == Alternative.greaterAbsUPSHOT)
            warnings.add("WARNING. UPSHOT assumes a unimodal effect distribution around zero within the threshold interval. Check this assumption.");
        manifest.put("engine","java");
        manifest.put("reference","DESeq2 1.52.0 unshrunken Wald results");
        manifest.put("alternative",alternative.name());
        manifest.put("lfc_threshold",threshold);
        manifest.put("adjustment","BH");
        manifest.put("independent_filtering",filtering);
        manifest.put("alpha",alpha);
        manifest.put("screen",column);
        manifest.put("inclusive",screen.inclusive);
        if (minimum != null) manifest.put("min_abs_lfc",minimum);
        manifest.put("rows",n);
        manifest.put("states",states);
        manifest.put("independently_filtered",filtered);
        manifest.put("selected",kept);
        input.check();
    }

    private static List<Row> read(Path path, boolean csv, Alternative alt, double threshold, boolean recompute,
                                  Map<String,Object> manifest, List<String> warnings) throws IOException {
        var format = CSVFormat.DEFAULT.builder().setDelimiter(csv ? ',' : '\t')
                .setIgnoreEmptyLines(false).setIgnoreSurroundingSpaces(false).get();
        var rows = new ArrayList<Row>();
        var ids = new HashSet<String>();
        try (var table = format.parse(textReader(path))) {
            var it = table.iterator();
            if (!it.hasNext()) throw new IOException("Empty Wald input");
            var header = new ArrayList<>(it.next().toList());
            int size = header.size();
            if (csv && header.get(0).isEmpty()) header.set(0,"gene");
            boolean useT = header.get(size-1).equals("tDegreesFreedom");
            if (useT) header.remove(size-1);
            boolean source = header.equals(Arrays.asList(COLUMNS));
            if (!source && !header.equals(Arrays.asList(COLUMNS).subList(0,4)))
                throw new IOException("Use the exact four or seven columns in deseq2-tools wald --help");
            if (!source) warnings.add("WARNING. Coefficients alone cannot identify Cook's exclusions. "
                    + "Use the complete seven-column Wald table to retain source exclusions.");
            manifest.put("source_results",source);
            manifest.put("distribution",useT ? "t" : "normal");
            var test = new Test(alt,threshold,useT);
            var baseline = new Test(Alternative.greaterAbs,0,useT);
            boolean retain = source && !recompute && alt == Alternative.greaterAbs && threshold == 0;
            manifest.put("retained_source_test",retain);
            while (it.hasNext()) {
                CSVRecord row = it.next();
                if (rows.size() >= 1_000_000) throw new IOException("More than one million hypotheses. Do not split a testing family");
                if (row.size() != size) throw new IOException("Wrong column count at row " + row.getRecordNumber());
                String id = row.get(0);
                if (id.isBlank() || !id.strip().equals(id) || id.chars().anyMatch(Character::isISOControl)
                        || id.indexOf('\uFFFD') >= 0 || !ids.add(id))
                    throw new IOException("Supply unique nonblank gene IDs. Check row " + row.getRecordNumber());
                try {
                    rows.add(evaluate(row,id,source,retain,test,baseline));
                } catch (IllegalArgumentException | ArithmeticException e) {
                    throw new IOException("Wald row " + row.getRecordNumber() + ". " + e.getMessage(),e);
                }
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply fitted coefficients for a complete testing family");
        return rows;
    }

    private static Row evaluate(CSVRecord r, String id, boolean source, boolean retain, Test test, Test baseline) {
        double mean = numeric(r.get(1)), x = numeric(r.get(2)), se = numeric(r.get(3));
        double df = test.useT() ? numeric(r.get(r.size()-1)) : Double.POSITIVE_INFINITY;
        double stat = source ? numeric(r.get(4)) : NA;
        double p = source ? probability(r.get(5)) : NA;
        double padj = source ? probability(r.get(6)) : NA;
        if (!(mean >= 0) || se < 0 || df <= 0)
            throw new IllegalArgumentException("Require finite nonnegative baseMean and positive SE and t degrees of freedom for tests");
        if (Double.isNaN(p) && !Double.isNaN(padj))
            throw new IllegalArgumentException("An excluded P value cannot have an adjusted P value");
        // A count replacement which reduced the mean to zero has its own result
        // in DESeq2, applied after Cook's exclusions for every alternative.
        if (source && mean == 0 && x == 0 && se == 0 && stat == 0 && p == 1)
            return new Row(id,mean,0,0,0,1,"ZERO_AFTER_REPLACEMENT");
        if (Double.isNaN(x) || Double.isNaN(se)) {
            if (!Double.isNaN(p) || !Double.isNaN(stat))
                throw new IllegalArgumentException("Incomplete fit with a reported test statistic or P value");
            double missing = Deseq2SizeFactors.isMissing(x) || Deseq2SizeFactors.isMissing(se) ? NA : Double.NaN;
            return new Row(id,mean,x,se,source ? stat : missing,source ? p : missing,
                    mean == 0 ? "ALL_ZERO" : "MISSING_FIT");
        }
        if (mean == 0 || se == 0)
            throw new IllegalArgumentException("Unexpected zero base mean or standard error. Check the original Wald fit");
        if (Double.isNaN(df)) {
            if (!Double.isNaN(p)) throw new IllegalArgumentException("P value with missing t degrees of freedom");
            // The statistic remains defined even when the t tail is unavailable.
            Result raw = new Test(test.alternative(),test.threshold(),false).evaluate(x,se,1);
            if (source && !close(stat,x/se)) throw new IllegalArgumentException("Inconsistent source statistic");
            return new Row(id,mean,x,se,retain ? stat : raw.statistic(),source ? p : df,"MISSING_DF");
        }
        Result result = test.evaluate(x,se,df);
        if (source) {
            Result ref = test.equals(baseline) ? result : baseline.evaluate(x,se,df);
            if (!close(stat,ref.statistic()) || (!Double.isNaN(p) && !closeProbability(p,ref.pvalue())))
                throw new IllegalArgumentException("Supply full-precision unshrunken, unthresholded two-sided Wald results. Check stat, pvalue and distribution");
            if (Double.isNaN(p)) return new Row(id,mean,x,se,retain ? stat : result.statistic(),p,"SOURCE_P_MISSING");
            if (retain) return new Row(id,mean,x,se,stat,p,"TESTED");
        }
        return new Row(id,mean,x,se,result.statistic(),result.pvalue(),"TESTED");
    }

    private static boolean close(double a, double b) {
        return Math.abs(a-b) <= 1e-10*Math.max(1,Math.abs(b));
    }

    private static boolean closeProbability(double a, double b) {
        return Math.abs(a-b) <= 1e-8*Math.max(a,b) + 4*Double.MIN_VALUE;
    }

    private static double probability(String s) {
        double d = numeric(s);
        if (d < 0 || d > 1) throw new IllegalArgumentException("Use P values in [0,1] or NA");
        return d;
    }

    private static double numeric(String s) {
        if (s.equals("NA")) return NA;
        if (s.equals("NaN")) return Double.NaN;
        if (s.length() > 100 || !NUMBER.matcher(s).matches())
            throw new IllegalArgumentException("Use decimal numbers, NA or NaN");
        double d = Double.parseDouble(s);
        if (!Double.isFinite(d)) throw new IllegalArgumentException("Numeric value outside finite range");
        return d;
    }

    private static String show(double value) {
        return Deseq2SizeFactors.isMissing(value) ? "NA" : Double.toString(value);
    }
}
