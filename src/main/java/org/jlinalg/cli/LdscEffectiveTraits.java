/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;

/** Effective number of traits from the supplied pairwise rg matrix (R035 Methods). */
final class LdscEffectiveTraits {
    static final Set<String> OPTIONS = Set.of("matrix", "alpha", "out");
    static final String HELP = """
            ldsc-tools effective-traits --matrix FILE.tsv[.gz] --out NEW [--alpha P]
              Supply a complete symmetric trait correlation matrix with unit diagonal. Header:
              trait<TAB>TraitA<TAB>TraitB...; row IDs match the header traits in any order.
              Reports P_eff = P - sum(max(eigenvalue - 1, 0)), the full spectrum and, when
              requested, alpha/P_eff. Empirically invalid correlations retain their raw spectral
              diagnostics and yield NA for the threshold. See summary.tsv and eigenvalues.tsv.
            """;

    private LdscEffectiveTraits() {}

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var input = PhmTables.input(options, "matrix");
        Double alpha = null;
        if (options.containsKey("alpha")) {
            alpha = PhmTables.number(options.get("alpha"), "alpha");
            if (!(alpha > 0 && alpha <= 1)) throw new IOException("--alpha must be in (0, 1].");
        }
        double[][] values;
        List<String> names;
        try (var table = PhmTables.open(input.path(), "trait")) {
            List<String> header = table.getHeaderNames();
            if (header.size() < 2 || !header.get(0).equals("trait"))
                throw new IOException("The first matrix column must be trait, followed by the trait names.");
            names = List.copyOf(header.subList(1, header.size()));
            var indices = new HashMap<String,Integer>();
            for (int i = 0; i < names.size(); i++) {
                if (names.get(i).isBlank()) throw new IOException("A matrix trait name is blank.");
                indices.put(names.get(i), i);
            }
            values = new double[names.size()][];
            for (var row : table) {
                String name = PhmTables.field(row, "trait");
                Integer index = indices.get(name);
                if (index == null) throw new IOException("Unknown matrix row trait: " + name);
                if (values[index] != null) throw new IOException("Duplicate matrix row trait: " + name);
                double[] cells = new double[names.size()];
                for (int j = 0; j < cells.length; j++) cells[j] = PhmTables.number(row, names.get(j));
                values[index] = cells;
            }
        }
        int n = names.size();
        int outside = 0;
        for (int i = 0; i < n; i++) {
            if (values[i] == null) throw new IOException("Missing matrix row for " + names.get(i));
            if (values[i][i] != 1.0) throw new IOException("Expected diagonal 1 for " + names.get(i));
            for (int j = 0; j < i; j++) {
                if (values[i][j] != values[j][i])
                    throw new IOException("Asymmetric correlation for " + names.get(i) + " and " + names.get(j));
                if (Math.abs(values[i][j]) > 1) outside++;
            }
        }
        var decomposition = new EigenDecomposition(new Array2DRowRealMatrix(values, false));
        double[] eigen = decomposition.getRealEigenvalues();
        Arrays.sort(eigen);
        var excess = new DoubleSummaryStatistics();
        int overOne = 0;
        try (var spectrum = VariantScoreAnalysis.output(out, "eigenvalues.tsv", "rank", "eigenvalue", "excess_over_one")) {
            for (int rank = 1; rank <= n; rank++) {
                double value = eigen[n - rank];
                if (!Double.isFinite(value)) throw new IOException("Nonfinite eigenvalue; check the magnitude of the correlations.");
                double term = Math.max(0.0, value - 1.0);
                excess.accept(term);
                if (value > 1.0) overOne++;
                spectrum.printRecord(rank, value, term);
            }
        }
        double effective = n - excess.getSum();
        if (!Double.isFinite(effective)) throw new IOException("The effective-trait calculation exceeded finite precision.");
        double tolerance = 16.0 * n * Math.ulp(Math.max(1.0, Math.abs(eigen[n - 1])));
        boolean indefinite = eigen[0] < -tolerance;
        String status = outside > 0 ? "OUT_OF_RANGE" : indefinite ? "INDEFINITE" : "VALID";
        if (!status.equals("VALID"))
            warnings.add("The supplied estimates do not form a valid correlation matrix (" + status
                    + "). The raw eigenvalues and formula value are reported for diagnosis. Check the pairwise rg estimates before interpreting effective_traits. The adjusted threshold is unavailable.");
        if (eigen[0] < 0 && !indefinite)
            warnings.add("The smallest eigenvalue is negative within the numerical PSD tolerance; its raw value is retained.");
        Object threshold = alpha != null && status.equals("VALID") ? alpha / effective : "NA";
        try (var summary = VariantScoreAnalysis.output(out, "summary.tsv", "traits", "effective_traits", "eigenvalues_over_one",
                "minimum_eigenvalue", "psd_tolerance", "out_of_range_pairs", "matrix_status", "alpha", "alpha_over_effective_traits")) {
            summary.printRecord(n, effective, overOne, eigen[0], tolerance, outside, status, alpha == null ? "NA" : alpha, threshold);
        }
        input.check();
        manifest.put("matrix_sha256", input.sha256());
        manifest.put("traits_in_column_order", names);
        manifest.put("matrix_status", status);
        if (alpha != null) manifest.put("alpha", alpha);
    }
}
