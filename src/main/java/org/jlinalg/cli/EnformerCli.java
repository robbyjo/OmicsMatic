/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R040 retrospective arithmetic on paired, anonymous summaries only. */
final class EnformerCli {
    private EnformerCli() {}

    private static final String[] BINS = {"ref_1","ref_2","ref_3","ref_4","alt_1","alt_2","alt_3","alt_4"};
    private static final String[] SCORES = {"log2fc"};
    private static final BigDecimal LOWER = new BigDecimal("0.05");
    private static final BigDecimal UPPER = new BigDecimal("0.10");
    private static final String HELP = """
            enformer effects --input bins.tsv[.gz] --out NEW
              Supply only ref_1 ref_2 ref_3 ref_4 alt_1 alt_2 alt_3 alt_4 as TSV columns.
              Each anonymous row supplies two sets of four nonnegative central predictions.
              Computes means, their difference and R040 log2(mean_alt / mean_ref).
            enformer audit --input estimates.tsv[.gz] --out NEW
              Supply only log2fc. Count absolute effects strictly above 0.05 and 0.10.
              Equal values are reported separately. Input tables do not imply a study denominator.
            No model execution. Inspect summary.tsv and analysis-status.json.
            SKIP3 missing input. FAIL2 invalid table. See WARNINGS.md and docs/literature/enformer.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            if (!op.equals("effects") && !op.equals("audit"))
                throw new IllegalArgumentException("Choose effects or audit");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), Set.of("input","out"));
            return VariantScoreAnalysis.execute("enformer",op,options,out,err,(dir,manifest,warnings) ->
                    analyze(op,options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See enformer --help.");
            return 2;
        }
    }

    private static BigDecimal decimal(CSVRecord row, String column, boolean nonnegative) throws IOException {
        String s = field(row,column);
        try {
            BigDecimal value = new BigDecimal(s);
            if (value.signum()==0) return BigDecimal.ZERO;
            double d = value.doubleValue();
            if (Double.isFinite(d) && d!=0 && (!nonnegative || value.signum()>0)) return value;
        } catch (NumberFormatException ex) {
            // Do not echo user-supplied values in the diagnostic.
        }
        throw new IOException("Supply a finite " + (nonnegative ? "nonnegative " : "")
                + "decimal in " + column + " at row " + row.getRecordNumber());
    }

    private static BigDecimal mean(CSVRecord row, int start) throws IOException {
        BigDecimal sum = BigDecimal.ZERO;
        for (int j=start;j<start+4;j++) sum = sum.add(decimal(row,BINS[j],true));
        return sum.divide(BigDecimal.valueOf(4));
    }

    private static double log2Ratio(BigDecimal alt, BigDecimal ref) {
        // Preserve small contrasts and avoid overflow when means have very different scales.
        BigDecimal delta = alt.subtract(ref);
        if (delta.abs().compareTo(ref.min(alt))<=0)
            return Math.log1p(delta.divide(ref,MathContext.DECIMAL128).doubleValue()) / Math.log(2);
        BigDecimal ratio = alt.divide(ref,MathContext.DECIMAL128);
        int exponent = ratio.precision() - ratio.scale() - 1;
        double mantissa = ratio.scaleByPowerOfTen(-exponent).doubleValue();
        return (Math.log(mantissa) + exponent * Math.log(10)) / Math.log(2);
    }

    private static final class Totals {
        long rows, undefined, aboveLower, aboveUpper, equalLower, equalUpper;
        void add(BigDecimal effect) {
            rows++;
            if (effect==null) {
                undefined++;
                return;
            }
            int lower = effect.abs().compareTo(LOWER), upper = effect.abs().compareTo(UPPER);
            if (lower>0) aboveLower++;
            if (upper>0) aboveUpper++;
            if (lower==0) equalLower++;
            if (upper==0) equalUpper++;
        }
    }

    private static void analyze(String op, Map<String,String> options, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        Pin source = input(options,"input");
        boolean effects = op.equals("effects");
        String[] headers = effects ? BINS : SCORES;
        var totals = new Totals();
        try (var rows = open(source.path(),headers);
             var results = effects ? output(dir,"effects.tsv","row","mean_ref","mean_alt",
                     "mean_difference","log2fc","state") : null) {
            if (rows.getHeaderNames().size()!=headers.length)
                throw new IOException("Supply only the specified anonymous numeric columns");
            for (var row : rows) {
                if (!effects) {
                    totals.add(decimal(row,"log2fc",false));
                    continue;
                }
                BigDecimal ref = mean(row,0), alt = mean(row,4);
                String state = ref.signum()==0 ? (alt.signum()==0 ? "both_zero" : "zero_reference")
                        : alt.signum()==0 ? "zero_alternate" : "finite";
                BigDecimal effect = state.equals("finite") ? BigDecimal.valueOf(log2Ratio(alt,ref)) : null;
                totals.add(effect);
                results.printRecord(row.getRecordNumber(),ref,alt,alt.subtract(ref),
                        effect==null ? "NA" : effect,state);
            }
        }
        if (totals.rows==0) throw new IOException("Supply a table with at least one anonymous numerical row");
        if (totals.undefined!=0)
            warnings.add(totals.undefined + " rows have a zero mean. Inspect state in effects.tsv. "
                    + "No pseudocount was added. Only finite log2 fold changes enter the threshold counts.");
        if (totals.equalLower+totals.equalUpper>0)
            warnings.add("Absolute values equal to a cutoff do not exceed it. Check unrounded source values "
                    + "before reconciling counts. The input may represent only a published subset.");
        try (var table = output(dir,"summary.tsv","rows","finite","undefined","abs_gt_0.05","abs_eq_0.05",
                "abs_gt_0.10","abs_eq_0.10")) {
            table.printRecord(totals.rows,totals.rows-totals.undefined,totals.undefined,totals.aboveLower,
                    totals.equalLower,totals.aboveUpper,totals.equalUpper);
        }
        manifest.put("study","R040");
        manifest.put("scope","anonymous numeric summaries only");
        manifest.put("input_sha256",source.sha256());
        manifest.put("thresholds","absolute values strictly above 0.05 and 0.10");
        manifest.put("rows",totals.rows);
        if (effects) manifest.put("estimator","log2(mean_alt / mean_ref), four bins per mean");
        source.check();
    }
}
