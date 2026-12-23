/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Lossless BGZF and TBI for sorted human array VCFs, R047 methods paragraph 2269. */
public final class UkbArrayIndexCli {
    private UkbArrayIndexCli() {}

    private static final String HELP = """
            ukb-array-index --input sorted.vcf --out NEW
            Compress a plain UTF-8 VCF (4.1 to 4.3) with BGZF and create a tabix TBI index.
            Use one contiguous block per chromosome with nondecreasing one-based positions.
            Use literal alleles and endpoints at or below 536870912. Supply the final assembly.
            Outputs array.vcf.gz and array.vcf.gz.tbi. Keep the pair together.
            SKIP3. Restore a readable input. FAIL2. Fix the indicated field or file order.
            Review WARNINGS.md and analysis-status.json. Retry in a fresh output directory.
            See docs/literature/catalog-20261220/README.md.

            ukb-array-index --input mapped.vcf_OR_DIRECTORY --sort vcftools [--memory-mb 64] --out NEW
            Sort plain VCF records like vcf-sort -c with LC_ALL=C before compression and indexing.
            For a directory use chr1.vcf through chr22.vcf, chrX.vcf, chrY.vcf or chrM.vcf.
            Inspect sort.tsv, WARNINGS.md and target alleles before comparing genotypes.
            See docs/literature/array-sort.md.
            """;

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "out", "sort", "memory-mb"));
            boolean sort = opts.containsKey("sort");
            if (sort && !"vcftools".equals(opts.get("sort")))
                throw new IllegalArgumentException("Choose --sort vcftools or omit sorting");
            if (!sort && opts.containsKey("memory-mb"))
                throw new IllegalArgumentException("Use --memory-mb with --sort vcftools");
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "ukb-array-index", (folder, manifest) -> {
                String status;
                Path stage = Files.createDirectory(folder.resolve("results"));
                try {
                    Path file = Path.of(required(opts, "input")).toAbsolutePath().normalize();
                    if (sort) {
                        int mb = Integer.parseInt(opts.getOrDefault("memory-mb","64"));
                        long n = ArrayVcfSort.run(file,mb,stage,manifest,warnings);
                        status = n==0 ? "NO_RESULT" : "completed-with-warnings";
                    } else {
                        Path data = stage.resolve("array.vcf.gz");
                        Path index = stage.resolve("array.vcf.gz.tbi");
                        if (!Files.isRegularFile(file) || !Files.isReadable(file))
                            throw new NoSuchFileException("Supply a readable plain VCF at " + file);
                        String before = hash(file);
                        var stats = ArrayVcfIndex.build(file, data, index);
                        if (!before.equals(hash(file))) throw new IOException("Input changed. Use a stable copy");
                        manifest.put("study", "R047");
                        manifest.put("input_sha256", before);
                        manifest.put("bgzf_sha256", hash(data));
                        manifest.put("tbi_sha256", hash(index));
                        manifest.put("records", stats.records());
                        manifest.put("contigs", stats.contigs());
                        status = stats.records() == 0 ? "NO_RESULT" : "completed";
                        if (stats.records() == 0)
                            warnings.add("NO_RESULT. Header only. Verify the input selection before querying the empty index.");
                    }
                } catch (Exception problem) {
                    boolean skip = problem instanceof NoSuchFileException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add((skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + problem.getMessage() + ". "
                            + (skip ? "Restore the plain VCF." : "Check VCF format, order, allele spans and permissions.")
                            + " See ukb-array-index --help and retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var products = Files.list(stage)) {
                        for (Path product : products.toList())
                            Files.move(product,folder.resolve(product.getFileName()));
                    }
                }
                removeTree(stage);
                manifest.put("analysis_status", status);
                Files.writeString(folder.resolve("WARNINGS.md"), "# Array VCF indexing — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                    + ". See ukb-array-index --help and choose a new output directory.");
            return 2;
        }
    }
}
