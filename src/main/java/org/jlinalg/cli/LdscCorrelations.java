/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.GeneticCorrelations;
import org.jlinalg.genetics.GeneticCorrelations.Result;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Joint delta-method inference after multivariate LD score regression. */
final class LdscCorrelations {
    private LdscCorrelations() {}

    static final Set<String> OPTIONS = Set.of("covariance", "sampling", "contrasts", "out");
    static final String HELP = """
        ldsc-tools correlations --covariance S.tsv --sampling V.tsv [--contrasts TSV] --out NEW
          Use matched raw matrices from genomicsem-tools ldsc for 2 to 24 traits.
          Estimate all genetic correlations and their joint delta-method covariance.
          Optional TSV columns ID, LEFT, RIGHT. Use A:B and C:D in matrix order.
          Each contrast subtracts RIGHT from LEFT. Tests are two-sided, unadjusted.
          Review WARNINGS.md. Missing files skip (3). Correct invalid matrices or
          labels (2) and retry with fresh output. See docs/literature/ldsc-matrices.md.

        """;

    private record Contrast(String id, int left, int right) {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        var s = GeneticConditionalCli.read(path(opts,"covariance"), null, hashes);
        var traits = s.labels();
        var v = GeneticConditionalCli.read(path(opts,"sampling"), GenomicsemData.pairs(traits), hashes);
        Result result = GeneticCorrelations.fit(s.values(), v.values());
        int n = traits.size(), m = result.pairs().size();
        var names = new ArrayList<String>();
        double[][] r = new double[n][n], cov = new double[m][m];
        for (int i = 0; i < n; i++) r[i][i] = 1;
        for (int i = 0; i < m; i++) {
            var pair = result.pairs().get(i);
            int a = pair.first(), b = pair.second();
            names.add(traits.get(a) + ":" + traits.get(b));
            r[a][b] = r[b][a] = pair.correlation();
            for (int j = 0; j < m; j++) cov[i][j] = result.covariance(i,j);
        }
        var contrasts = readContrasts(opts, names, hashes);
        manifest.put("matrix_inputs_sha256", hashes);
        manifest.put("uncertainty", "joint_delta");
        manifest.put("pairs", names);
        manifest.put("contrasts", contrasts.size());

        int zero = 0, boundary = 0;
        try (var table = output(dir, "correlations.tsv", "pair", "rg", "se", "z", "p", "lower", "upper", "fixed_scale_se", "neg_log10_p")) {
            for (int i = 0; i < m; i++) {
                var e = result.estimate(i);
                if (e.se() == 0) zero++;
                if (Math.abs(e.value()) >= 1 - 1e-12) boundary++;
                table.printRecord(names.get(i), e.value(), e.se(), show(e.z()), show(e.p()),
                        show(e.lower()), show(e.upper()), result.pairs().get(i).fixedScaleSe(), logP(e.z()));
            }
        }
        MultivariateLdscCli.matrix(dir, "R", traits, r);
        MultivariateLdscCli.matrix(dir, "V_rg", names, cov);
        if (!contrasts.isEmpty()) {
            try (var table = output(dir, "differences.tsv", "id", "left", "right",
                    "difference", "se", "z", "p", "lower", "upper", "covariance", "neg_log10_p")) {
                for (var c : contrasts) {
                    var e = result.difference(c.left, c.right);
                    if (e.se() == 0) zero++;
                    table.printRecord(c.id, names.get(c.left), names.get(c.right), e.value(), e.se(),
                            show(e.z()), show(e.p()), show(e.lower()), show(e.upper()), cov[c.left][c.right], logP(e.z()));
                }
            }
        }
        for (var entry : hashes.entrySet())
            if (!entry.getValue().equals(FollowupSupport.hash(Path.of(entry.getKey()))))
                throw new IOException("Input changed during analysis. Restore " + entry.getKey());
        if (zero > 0) warnings.add(zero + " zero or unresolved standard errors. Wald statistics and intervals are NA. Check V and contrast dependence.");
        if (boundary > 0) warnings.add(boundary + " correlations at the boundary. Avoid Wald inference for these pairs or their contrasts.");
        warnings.add("Use matched S and V. Delta-method inference can be unreliable for weak heritability or near a correlation boundary. Inspect the raw estimates. Intervals are unbounded and P values are unadjusted. If P rounds to zero use neg_log10_p.");
        warnings.add("V_rg.tsv covers distinct correlations only. Do not use it as V.tsv or V_Stand.tsv in other commands.");
    }

    private static Path path(Map<String,String> opts, String key) {
        return Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
    }

    private static Object logP(double z) throws IOException {
        if (Double.isNaN(z)) return "NA";
        return z == 0 ? 0.0 : -LdscInference.logTail(z,true) / Math.log(10);
    }

    private static Object show(double x) { return Double.isNaN(x) ? "NA" : x; }

    private static List<Contrast> readContrasts(Map<String,String> opts, List<String> pairs,
                                                Map<String,String> hashes) throws IOException {
        if (!opts.containsKey("contrasts")) return List.of();
        var file = AnalysisFileSupport.Pin.read(path(opts,"contrasts"));
        var results = new ArrayList<Contrast>();
        Set<String> seen = new HashSet<>();
        try (var in = GenomicsemData.reader(file.path())) {
            if (!"ID\tLEFT\tRIGHT".equals(GenomicsemData.line(in,65536)))
                throw new IOException("Use ID, LEFT and RIGHT as three TSV columns");
            for (String line; (line = GenomicsemData.line(in,65536)) != null;) {
                var x = line.split("\t",-1);
                if (x.length != 3 || x[0].isBlank() || !x[0].equals(x[0].strip()) || x[0].contains("\"")
                        || x[0].chars().anyMatch(Character::isISOControl) || !seen.add(x[0]))
                    throw new IOException("Check contrast columns and unique unpadded IDs at line " + (results.size()+2));
                int a = pairs.indexOf(x[1]), b = pairs.indexOf(x[2]);
                if (a < 0 || b < 0 || a == b)
                    throw new IOException("Use two distinct pairs in S order for " + x[0] + ". Check correlations.tsv");
                results.add(new Contrast(x[0],a,b));
            }
        }
        if (results.isEmpty()) throw new IOException("Supply at least one contrast or omit --contrasts");
        file.check();
        hashes.put(file.path().toString(), file.sha256());
        return results;
    }
}
