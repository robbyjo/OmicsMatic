/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Keep coefficient allocations, annotation overlaps and liability-scaled totals distinct. */
final class LdscStratifiedReport {
    private LdscStratifiedReport() {}

    static void reference(Path dir, LdscStratifiedReference ref) throws IOException {
        try (var table = output(dir, "columns.tsv", "annotation", "m", "universe")) {
            for (int i = 0; i < ref.names().size(); i++) table.printRecord(ref.names().get(i), ref.counts()[i],
                    ref.annotations() == null ? "NA" : ref.annotations().universe());
        }
        if (ref.annotations() != null)
            matrix(dir, "products.tsv", ref.names(), ref.annotations().products());
    }

    private static void matrix(Path path, String file, List<String> names, double[][] values) throws IOException {
        var header = new ArrayList<>(List.of("annotation"));
        header.addAll(names);
        try (var table = output(path, file, header.toArray(String[]::new))) {
            for (int i = 0; i < names.size(); i++) {
                Object[] fields = new Object[names.size()+1];
                fields[0] = names.get(i);
                for (int j = 0; j < names.size(); j++) fields[j+1] = values[i][j];
                table.printRecord(fields);
            }
        }
    }

    private static Object value(Double d) { return d == null ? "NA" : d; }

    static void write(Path root, String folder, String id, LdscStratifiedReference ref,
                      LdscStratifiedPanels.Model model, TableWriter estimates, List<String> warnings) throws IOException {
        Path dir = Files.createDirectory(root.resolve(folder));
        var fit = model.fit();
        int k = fit.annotations();
        double[] est = fit.estimates();
        double[][] cov = fit.covariance();
        estimates.printRecord(id, fit.rows(), model.estimate().value(), model.estimate().standardError(),
                est[k], value(fit.interceptStandardError()), fit.meanChiSquare(), fit.lambdaGc(),
                value(fit.ratio()), value(fit.ratioStandardError()), fit.blocks(), model.joined(), model.maximum(),
                model.outside(), fit.totalH2(), fit.totalStandardError(), model.scale(), model.factor(), folder);

        var names = new ArrayList<>(ref.names());
        names.add("intercept");
        matrix(dir, "covariance.tsv", names, cov);
        try (var table = output(dir, "coefficients.tsv", "annotation", "coefficient", "coefficient_se",
                "coefficient_z", "allocation", "allocation_fraction", "allocation_enrichment")) {
            var allocations = fit.allocations();
            var proportions = fit.proportions();
            var enrichments = fit.enrichments();
            for (int j = 0; j < k; j++) {
                double se = Math.sqrt(cov[j][j]);
                table.printRecord(names.get(j), est[j], se, se == 0 ? "NA" : est[j]/se,
                        allocations[j], proportions[j], enrichments[j]);
            }
        }
        if (model.overlap() != null) {
            StratifiedLdscCli.writeOverlap(dir.resolve("overlap.tsv"), ref.names(), model.overlap());
            LdscTauStatistics.write(dir, ref, model, id, warnings);
        }

        var header = new ArrayList<>(List.of("block","start","end"));
        header.addAll(names);
        try (var table = output(dir, "deletes.tsv", header.toArray(String[]::new))) {
            var deletes = fit.deleteValues();
            int[] sep = fit.separators();
            Object[] row = new Object[header.size()];
            for (int b = 0; b < deletes.length; b++) {
                row[0] = b + 1;
                row[1] = sep[b];
                row[2] = sep[b + 1];
                for (int j = 0; j <= k; j++) row[j+3] = deletes[b][j];
                table.printRecord(row);
            }
        }
        if (model.retained() != null) {
            try (var table = output(dir, "snps.tsv", "SNP")) {
                for (String snp : model.retained()) table.printRecord(snp);
            }
        }
        if (fit.rows() < 200000)
            warnings.add(id + ". Fewer than 200000 regression SNPs. Verify reference coverage and precision.");
        if (fit.rows() < model.joined())
            warnings.add(id + ". Excluded " + (model.joined() - fit.rows()) + " markers with chi-square >= "
                    + model.maximum() + ". Review the per-trait cutoff and overlap.");
        if (fit.totalStandardError() == 0)
            warnings.add(id + ". Zero total standard error. Check block estimates before inference.");
        if (model.factor() != 1)
            warnings.add(id + ". Only h2 and se use liability scale. Coefficients, covariance and deletes use observed scale.");
        for (String message : fit.warnings()) {
            if (!message.startsWith("Prepared partitioned") && !message.startsWith("M_j*"))
                warnings.add(id + ". " + message);
        }
    }
}
