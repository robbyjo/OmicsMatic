/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P147. Use the fitted cross-trait intercept as the environmental correlation proxy. */
final class LtpiCovariance {
    private LtpiCovariance() {}

    private static final String HELP = """
            ltpi covariance --pi TARGET --out NEW --h2 estimates.tsv --rg-dir RG_BATCH
            ltpi covariance --pi TARGET --out NEW --h2 estimates.tsv --pairs PAIRS
            ltpi covariance --pi TARGET --out NEW --s S.tsv --i I.tsv
              Supply trait, h2, scale (liability for binary or observed for standardized quantitative).
              Use ldsc-tools h2-batch estimates.tsv and the complete ldsc-tools rg-batch directory
              with free cross-trait intercepts. Or provide trait1 trait2 rg gcov_intercept as TSV,
              or the LDSC result table with p1 p2 rg gcov_int. Supply each pair exactly once.
              Joint mode reads labelled S and I from genomicsem-tools ldsc. Use unstandardized S.
              Output gencov.tsv and envcov.tsv have the target first. Read spectrum.tsv and WARNINGS.md
              before use. Check overlap and h2 scales. No allele harmonization or smoothing is done.
              SKIP3 restore missing inputs. FAIL2 check labels, pair admission, domains and file formats.
              See docs/literature/ltpi/covariance.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(args, Set.of("h2","pairs","rg-dir","s","i","pi","out"));
            return VariantScoreAnalysis.execute("ltpi","covariance",opts,out,err,(dir,manifest,warnings) -> {
                var data = LtpiCovarianceInput.read(opts,manifest);
                build(data,dir,manifest,warnings);
                for (var pin : data.files()) pin.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See ltpi covariance --help.");
            return 2;
        }
    }

    private static void build(LtpiCovarianceInput data, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        var traits = data.traits();
        int n = traits.size();
        String[] names = traits.stream().map(LtpiCovarianceInput.Trait::id).toArray(String[]::new);
        double[][] g = new double[n][n], e = new double[n][n], total = new double[n][n];
        manifest.put("target", names[0]);
        manifest.put("traits", n);
        manifest.put("pairs", (long)n * (n-1) / 2);
        manifest.put("method", "P147, doi:10.1038/s41588-025-02370-4");
        manifest.put("environmental_proxy", "bivariate genetic covariance intercept");
        manifest.put("smoothing", false);
        warnings.add("Check trait definitions, ancestry, study overlap and confounding. The bivariate LDSC intercept "
                + "is a proxy for environmental correlation in P147. It can reflect overlapping samples and other errors. "
                + "Confirm liability-scale h2 for binary traits and standardized quantitative measurements.");
        if (!data.nativeBatch())
            warnings.add("Confirm every bivariate intercept was freely estimated and every fit admitted. "
                    + "These inputs cannot establish the original constraints or sample alignment.");
        try (var traitsOut = output(dir,"traits.tsv","trait","scale","h2","residual","source_diagonal_intercept");
             var pairs = output(dir,"pairs.tsv","trait1","trait2","rg","gcov_intercept","genetic","environmental","total")) {
            for (int i=0; i<n; i++) {
                double h = traits.get(i).h2();
                if (!(h >= 0 && h <= 1)) throw new IOException("Expected h2 in [0,1] for " + names[i]);
                g[i][i] = h;
                e[i][i] = 1-h;
                total[i][i] = 1;
                if (h == 0 || h == 1)
                    warnings.add("Boundary h2 for " + names[i] + ". Check scale and eligibility before LTPI fitting.");
                traitsOut.printRecord(names[i],traits.get(i).scale(),h,1-h,data.joint() ? data.intercepts()[i][i] : "NA");
            }
            for (int i=0; i<n; i++) {
                for (int j=i+1; j<n; j++) {
                    String key = names[i] + " / " + names[j];
                    double value = data.genetic()[i][j], ce = data.intercepts()[i][j];
                    if (!Double.isFinite(value) || !Double.isFinite(ce))
                        throw new IOException("Missing fitted estimates for " + key + ". Supply every distinct pair");
                    double denom = Math.sqrt(g[i][i]) * Math.sqrt(g[j][j]);
                    if (data.joint() && Math.abs(value) > (denom == 0 ? 0 : denom + 8 * Math.ulp(denom)))
                        throw new IOException("Genetic covariance exceeds its variance bound for " + key);
                    if ((!data.joint() && Math.abs(value)>1) || Math.abs(ce)>1)
                        throw new IOException("Expected rg and bivariate intercept in [-1,1] for " + key
                                + ". Review the estimates and reference panel");
                    g[i][j] = g[j][i] = data.joint() ? value : value * denom;
                    e[i][j] = e[j][i] = ce * Math.sqrt(e[i][i]) * Math.sqrt(e[j][j]);
                    total[i][j] = total[j][i] = g[i][j] + e[i][j];
                    Object rg = data.joint() ? (denom == 0 ? "NA" : value/denom) : value;
                    pairs.printRecord(names[i],names[j],rg,ce,g[i][j],e[i][j],total[i][j]);
                }
            }
        }
        try (var spectrum = output(dir,"spectrum.tsv","matrix","min_eigenvalue","max_eigenvalue","tolerance","status")) {
            write(dir,"gencov",names,g,spectrum,warnings);
            write(dir,"envcov",names,e,spectrum,warnings);
            write(dir,"total",names,total,spectrum,warnings);
        }
    }

    private static void write(Path dir, String name, String[] names, double[][] values,
                              VariantScoreAnalysis.TableWriter spectrum, List<String> warnings) throws IOException {
        double[] eigen = new EigenDecomposition(new Array2DRowRealMatrix(values)).getRealEigenvalues();
        double low = Arrays.stream(eigen).min().orElseThrow(), high = Arrays.stream(eigen).max().orElseThrow();
        if (!Double.isFinite(low) || !Double.isFinite(high)) throw new IOException("Check the spectrum of " + name);
        double tol = 32 * values.length * Math.ulp(Math.max(Math.abs(low),Math.abs(high)));
        String status = low < -tol ? "indefinite" : low <= tol ? "singular-or-near-singular" : "positive-definite";
        spectrum.printRecord(name,low,high,tol,status);
        if (low <= tol) warnings.add("REVIEW. " + name + " is " + status + " (minimum eigenvalue " + low
                + "). Raw entries are unchanged. Inspect trait redundancy and estimation uncertainty before fitting.");
        try (var table = output(dir,name+".tsv",names)) {
            for (var row : values) table.printRecord(Arrays.stream(row).boxed().toArray());
        }
    }
}
