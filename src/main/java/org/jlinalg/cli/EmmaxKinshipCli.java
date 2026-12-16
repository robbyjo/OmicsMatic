/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

final class EmmaxKinshipCli {
    private EmmaxKinshipCli() {}

    private static final String HELP = """
            emmax kinship --tped GENOTYPES.tped[.gz] --tfam SAMPLES.tfam[.gz] --out NEW_DIRECTORY
                          [--method bn|ibs] [--missing mean|pairwise] [--chromosomes autosomal|all] [--digits 0..17]
            Native deterministic emmax-kin beta-07Mar2010. Defaults: bn, mean, autosomal, 10 digits.
            Supply PLINK --recode12 --transpose diploid calls (alleles 1 and 2; missing 0 0).
            kinship.tsv is a headerless numeric square matrix, ordered by samples.tsv (FID, IID).
            IBS selects the original -s option. Pairwise missingness selects -h; all chromosomes selects -x.
            The default chromosome filter uses the source's numeric chromosome prefixes. For plant
            chromosome labels such as Chr01, choose all after preparing the intended marker panel.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("tped","tfam","method","missing","chromosomes","digits","out"));
            return VariantScoreAnalysis.execute("EMMAX", "kinship", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See emmax kinship --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Path tped = Path.of(required(opts,"tped")), tfam = Path.of(required(opts,"tfam"));
        var method = switch (opts.getOrDefault("method","bn")) {
            case "bn" -> EmmaxKinship.Method.BN;
            case "ibs" -> EmmaxKinship.Method.IBS;
            default -> throw new IOException("Choose --method bn or ibs");
        };
        boolean pairwise = switch (opts.getOrDefault("missing","mean")) {
            case "mean" -> false;
            case "pairwise" -> true;
            default -> throw new IOException("Choose --missing mean or pairwise");
        };
        boolean autosomal = switch (opts.getOrDefault("chromosomes","autosomal")) {
            case "autosomal" -> true;
            case "all" -> false;
            default -> throw new IOException("Choose --chromosomes autosomal or all");
        };
        int digits = integer(opts, "digits", 10, 0, 17);
        var tpedBefore = Files.readAttributes(tped, BasicFileAttributes.class);
        var tfamBefore = Files.readAttributes(tfam, BasicFileAttributes.class);
        manifest.put("input_sha256", Map.of("tped", hash(tped), "tfam", hash(tfam)));
        manifest.put("source_profile", "EMMAX beta-07Mar2010 emmax-kin deterministic");
        manifest.put("method", method.name());
        manifest.put("missing", pairwise ? "pairwise (-h)" : "source default");
        manifest.put("chromosomes", autosomal ? "source autosomal default" : "all (-x)");
        manifest.put("decimal_places", digits);
        var samples = EmmaxTped.samples(tfam);
        var matrix = new EmmaxKinship(samples.size(), method, pairwise);
        long excluded = 0;
        try (var markers = EmmaxTped.markers(tped, samples.size())) {
            while (markers.next()) {
                if (autosomal && !EmmaxKinship.sourceAutosome(markers.chromosome())) { excluded++; continue; }
                matrix.add(markers.dosages());
            }
        }
        checkUnchanged(tped, tpedBefore);
        checkUnchanged(tfam, tfamBefore);
        manifest.put("samples", samples.size());
        manifest.put("tped_rows", excluded + matrix.markers);
        manifest.put("excluded_chromosome", excluded);
        manifest.put("included_rows", matrix.markers);
        manifest.put("polymorphic_rows", matrix.markers - matrix.uncalled - matrix.monomorphic);
        manifest.put("monomorphic_called_rows", matrix.monomorphic);
        manifest.put("all_missing_rows", matrix.uncalled);
        manifest.put("missing_diploid_calls_included_rows", matrix.missingCalls);
        if (matrix.markers == 0)
            throw new IOException("No included TPED markers. Check the genotype file and chromosome labels. "
                    + "Use --chromosomes all for a prepared nonnumeric chromosome panel");
        try (var ids = Files.newBufferedWriter(dir.resolve("samples.tsv"))) {
            ids.write("FID\tIID\n");
            for (var sample : samples) {
                ids.write(sample.familyId()); ids.write('\t'); ids.write(sample.individualId()); ids.write('\n');
            }
        }
        long undefined = matrix.write(dir.resolve("kinship.tsv"), digits);
        manifest.put("undefined_matrix_cells", undefined);
        if (matrix.markers == matrix.monomorphic + matrix.uncalled)
            warnings.add("No included marker has both alleles observed. Check genotype coding and marker selection "
                    + "before using this matrix in an association analysis.");
        if (undefined > 0)
            warnings.add("The beta estimator returned nan for " + undefined + " matrix cells. "
                    + (pairwise ? "Check sample overlap at the included markers."
                    : "Check all-missing markers and remove them from the input if appropriate.")
                    + " A finite kinship matrix is required for association.");
    }

    private static void checkUnchanged(Path file, BasicFileAttributes before) throws IOException {
        var after = Files.readAttributes(file, BasicFileAttributes.class);
        if (before.size() != after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())
                || !Objects.equals(before.fileKey(),after.fileKey()))
            throw new IOException("Input changed while calculating kinship: " + file);
    }
}
