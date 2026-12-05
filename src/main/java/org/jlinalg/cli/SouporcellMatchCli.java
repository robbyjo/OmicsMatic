/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.AccessDeniedException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** CLI for the ranked cross-experiment donor candidates reported by Souporcell 2.5. */
final class SouporcellMatchCli {
    private static final String HELP = """
            souporcell match --experiment1 RUN_DIR --experiment2 RUN_DIR --shared N --out NEW_DIR
            Provide two original Souporcell run directories with clusters.tsv, ref.mtx, alt.mtx and locus VCFs.
            The name chosen in experiment1 must also exist in experiment2: souporcell_merged_sorted_vcf.vcf.gz
            takes precedence over common_variants_covered.vcf. The --shared value is the expected overlap.
            results/candidates.tsv contains up to 2*N cluster pairs with the smallest loss. Clusters may repeat.
            Loss is the sum of squared differences in reference-allele fraction over loci with depth >=8
            in every observed cluster in both experiments. Lower loss means more similar allele counts.
            """;

    private SouporcellMatchCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String destination = destination(args);
            int[] code = {2};
            transaction(Map.of("out", destination), "souporcell-match", (directory, manifest) -> {
                manifest.put("source_commit", SouporcellMatch.SOURCE_COMMIT);
                manifest.put("implementation", "native-java");
                String note = "";
                try {
                    var opts = options(args, Set.of("experiment1", "experiment2", "shared", "out"));
                    manifest.put("options", opts);
                    var result = calculate(opts, manifest);
                    writeCandidates(directory, result);
                    for (String warning : result.warnings()) err.println("WARNING. " + warning);
                    note = String.join("\n\n", result.warnings());
                    manifest.put("analysis_status", note.isEmpty() ? "completed" : "completed-with-warnings");
                    code[0] = 0;
                } catch (NoSuchFileException | AccessDeniedException problem) {
                    note = "SKIP3. " + problem.getMessage() + " Restore the readable original run directories and retry in a new output directory.";
                    manifest.put("analysis_status", "skipped");
                    code[0] = 3;
                } catch (IOException | IllegalArgumentException | ArithmeticException problem) {
                    note = "FAIL2. " + problem.getMessage() + " Check the run directories and options in souporcell match --help, then use a new output directory.";
                    manifest.put("analysis_status", "failed");
                }
                if (code[0] != 0) {
                    Files.deleteIfExists(directory.resolve("results/candidates.tsv"));
                    Files.deleteIfExists(directory.resolve("results"));
                    err.println(note);
                }
                if (!note.isEmpty()) Files.writeString(directory.resolve("WARNINGS.md"), "# Souporcell donor matching warnings\n\n" + note + "\n");
            });
            if (code[0] == 0) out.println("Wrote Souporcell candidate pairs to " + Path.of(destination, "results", "candidates.tsv"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + " Check --help and choose a new writable output directory.");
            return 2;
        }
    }

    // Discover a single safe diagnostics destination before parsing the scientific options.
    private static String destination(String[] args) {
        String value = null;
        for (int i = 0; i < args.length; i++) {
            if ("--out".equals(args[i])) {
                if (value != null || i + 1 >= args.length || args[i + 1].startsWith("--") || args[i + 1].isBlank())
                    throw new IllegalArgumentException("Supply one --out NEW_DIR.");
                value = args[++i];
            }
        }
        if (value == null) throw new IllegalArgumentException("--out NEW_DIR is required.");
        return value;
    }

    private static SouporcellMatch.Result calculate(Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        Path a = Path.of(required(opts, "experiment1")), b = Path.of(required(opts, "experiment2"));
        int shared = Integer.parseInt(required(opts, "shared"));
        String vcfName = SouporcellMatch.vcfName(a);
        for (Path dir : List.of(a,b)) {
            for (String file : List.of(vcfName, "clusters.tsv", "ref.mtx", "alt.mtx")) {
                Path path = dir.resolve(file);
                if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new NoSuchFileException(path.toString());
            }
        }
        var before = Map.of("experiment1", digests(a,vcfName), "experiment2", digests(b,vcfName));
        manifest.put("input_sha256", before);
        var result = SouporcellMatch.match(a,b,vcfName,shared);
        var after = Map.of("experiment1", digests(a,vcfName), "experiment2", digests(b,vcfName));
        manifest.put("input_sha256_after", after);
        if (!before.equals(after)) throw new IOException("A VCF, clusters.tsv or count matrix changed during the run. Use completed, stable well inputs.");
        manifest.put("vcf_filename", vcfName);
        manifest.put("matched_locus_rows", result.matches());
        manifest.put("depth_eligible_loci", result.covered());
        manifest.put("singlet_rows", List.of(result.firstSinglets(), result.secondSinglets()));
        manifest.put("observed_clusters", List.of(result.firstClusters(), result.secondClusters()));
        return result;
    }

    private static void writeCandidates(Path directory, SouporcellMatch.Result result) throws IOException {
        Path results = Files.createDirectory(directory.resolve("results"));
        try (var writer = Files.newBufferedWriter(results.resolve("candidates.tsv"))) {
            row(writer, new String[]{"experiment1_cluster", "experiment2_cluster", "loss"});
            for (var pair : result.candidates()) {
                row(writer, new String[]{Integer.toString(pair.first()), Integer.toString(pair.second()),
                        result.covered() == 0 ? "0" : Double.toString(pair.loss())});
            }
        }
    }

    private static Map<String,String> digests(Path directory, String vcfName) throws IOException {
        var result = new LinkedHashMap<String,String>();
        for (String name : List.of(vcfName, "clusters.tsv", "ref.mtx", "alt.mtx")) result.put(name, hash(directory.resolve(name)));
        return result;
    }
}
