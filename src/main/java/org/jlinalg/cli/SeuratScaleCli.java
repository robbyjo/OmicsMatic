/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SeuratScaleInput.Data;
import org.jlinalg.differential.SeuratScaleData;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Linear regression and ScaleData with an auditable design per cell population. */
final class SeuratScaleCli {
    private SeuratScaleCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = options(args, Set.of("expression","matrix","genes","cells","feature-type","features",
                "metadata","regress","factors","split-by","normalize","scale-factor","center","scale",
                "scale-max","use-umi","out"));
        return execute("seurat-groups","scale",opts,out,err,
                (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        double max = "Inf".equals(opts.get("scale-max")) ? Double.POSITIVE_INFINITY : number(opts,"scale-max",10);
        var settings = new SeuratScaleData.Options(bool(opts,"center",true), bool(opts,"scale",true),
                max, bool(opts,"use-umi",false));
        if (settings.useUmi() && !opts.containsKey("regress"))
            throw new IOException("--use-umi true requires --regress");
        if (opts.containsKey("expression") == opts.containsKey("matrix"))
            throw new IOException("Choose --expression or --matrix with --genes and --cells");
        if (opts.containsKey("expression")) {
            for (String name : List.of("genes","cells","feature-type")) if (opts.containsKey(name))
                throw new IOException("Use --" + name + " only with --matrix");
        } else {
            required(opts,"genes");
            required(opts,"cells");
        }
        var pins = new LinkedHashMap<String,Pin>();
        var hashes = new LinkedHashMap<String,String>();
        for (String key : List.of("expression","matrix","genes","cells","metadata","features")) {
            if (!opts.containsKey(key)) continue;
            Pin pin = AnalysisFileSupport.input(opts,key);
            pins.put(key,pin);
            hashes.put(key,pin.sha256());
        }
        manifest.put("input_sha256", hashes);
        manifest.put("engine", "native Java Seurat 5.6 linear ScaleData");
        manifest.put("center", settings.center());
        manifest.put("scale", settings.scale());
        manifest.put("upper_limit", Double.isInfinite(max) ? "Inf" : max);
        manifest.put("shift_log_residuals", settings.useUmi());
        Data data = SeuratScaleInput.read(opts,pins,dir,manifest);
        var design = new SeuratScaleDesign(data.cells(), pins.get("metadata"), opts);
        manifest.put("populations", design.populations.size());
        if (design.populations.size() > 1)
            warnings.add("WARNING. Each split is fitted independently and scattered back by cell ID. "
                    + "Verify split membership in cells.tsv before comparing interleaved cells with a concatenated run.");

        double[][] scaled = new double[data.genes().size()][data.cells().size()];
        int flat = 0, near = 0;
        try (var models = output(dir,"models.tsv","split","cells","terms","rank","residual_df");
             var coefficients = output(dir,"coefficients.tsv","split","gene","variable","level","reference","coefficient");
             var assignments = output(dir,"cells.tsv","cell","split","input_row");
             var stats = output(dir,"statistics.tsv","split","gene","center","divisor","upper_clipped","zero_divisor","near_perfect")) {
            for (String group : design.populations.keySet()) {
                var model = design.model(group, settings);
                int[] rows = model.rows();
                var fit = model.fit();
                models.printRecord(group,rows.length,fit.terms(),fit.rank(),rows.length-fit.rank());
                for (int row : rows) assignments.printRecord(data.cells().get(row),group,row+1);
                if (fit.rank() < fit.terms())
                    warnings.add("WARNING. Rank-deficient design in split " + group + ". Aliased coefficients are NA. "
                            + "Inspect coefficients.tsv and remove redundant variables before interpreting effects.");
                double[] expression = new double[rows.length];
                for (int j = 0; j < data.genes().size(); j++) {
                    String gene = data.genes().get(j);
                    double[] values = data.byGene()[j];
                    for (int i = 0; i < rows.length; i++) expression[i] = values[rows[i]];
                    SeuratScaleData.Result r;
                    try {
                        r = fit.apply(expression);
                    } catch (IllegalArgumentException e) {
                        throw new IOException("Split " + group + ", gene " + gene + ": " + e.getMessage(), e);
                    }
                    for (int i = 0; i < rows.length; i++) {
                        // Splits are disjoint. Reuse the input buffer for the pre-scaling values.
                        values[rows[i]] = r.residuals()[i];
                        scaled[j][rows[i]] = r.scaled()[i];
                    }
                    for (int i = 0; i < model.terms().size(); i++) {
                        var term = model.terms().get(i);
                        double b = r.coefficients()[i];
                        coefficients.printRecord(group,gene,term.field(),term.level(),term.reference(),
                                Double.isNaN(b) ? "NA" : b);
                    }
                    stats.printRecord(group,gene,r.center(),r.divisor(),r.clipped(),r.divisor()==0,r.nearPerfect());
                    if (r.divisor() == 0) flat++;
                    if (r.nearPerfect()) near++;
                }
            }
        }
        if (flat != 0) warnings.add("WARNING. " + flat + " gene and split combinations had a zero divisor. "
                + "Their scaled values are zero. Review statistics.tsv before PCA.");
        if (near != 0) warnings.add("WARNING. " + near + " fits have negligible residuals. Scaling can amplify "
                + "rounding errors. Inspect near_perfect in statistics.tsv and avoid interpreting these patterns.");
        manifest.put("zero_divisors",flat);
        manifest.put("near_perfect_fits",near);
        write(dir,"scaled.tsv",data,scaled);
        write(dir,"residuals.tsv",data,data.byGene());
        for (Pin pin : pins.values()) pin.check();
    }

    private static void write(Path dir, String name, Data data, double[][] matrix) throws IOException {
        var header = new ArrayList<>(List.of("cell"));
        header.addAll(data.genes());
        try (var table = output(dir,name,header.toArray(String[]::new))) {
            Object[] row = new Object[header.size()];
            for (int i = 0; i < data.cells().size(); i++) {
                row[0] = data.cells().get(i);
                for (int j = 0; j < matrix.length; j++) row[j+1] = matrix[j][i];
                table.printRecord(row);
            }
        }
    }
}
