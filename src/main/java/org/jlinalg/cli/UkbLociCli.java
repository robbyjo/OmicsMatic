/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Single-cohort top hits in R047, supplementary methods, association analysis. */
public final class UkbLociCli {
    private UkbLociCli() {}

    private static final String HELP = """
            ukb-loci --input association.tsv --out NEW
            ukb-loci meta --input association.tsv --out NEW
            ukb-loci reported --input flags.tsv --out NEW
            ukb-loci novelty --input loci.tsv --mapping traits.tsv --efo efo.obo
              --catalog gwas.tsv --catalog-release DATE --opentargets hits.tsv --ot-release VERSION
              --build GRCh38 [--exclude-studies studies.tsv] --out NEW
            See docs/literature/ukb-novelty.md for R047 meta-analysis, ontology matches and prior reports.
            For the original command without a subcommand use these instructions.
            Select R047 single-cohort GWAS top hits per trait and chromosome.
            Tab-separated UTF-8 input (optionally gzip), header trait, chrom, pos, id, p.
            Use positive one-based coordinates and untransformed P values, one cohort per run.
            Select P < 5e-8, suppress neighbours within 500 kb, then merge leads within 1 Mb.
            This procedure differs from the multi-ancestry meta-analysis in the same study.
            Inspect loci.tsv, decisions.tsv and WARNINGS.md before interpreting a result.
            SKIP3. Restore the input table. FAIL2. Check the stated row or option.
            Retry in a new directory. See docs/literature/catalog-20261220/README.md.
            """;

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            if (Set.of("meta","novelty","reported").contains(args[0])) return UkbNovelty.run(args,output,error);
            var opts = options(args, Set.of("input", "out"));
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "ukb-loci", (folder, manifest) -> {
                String status;
                Path results = Files.createDirectory(folder.resolve("results"));
                try {
                    Path file = Path.of(required(opts, "input")).toAbsolutePath().normalize();
                    if (!Files.isRegularFile(file) || !Files.isReadable(file))
                        throw new NoSuchFileException("Supply a readable association table at " + file);
                    String before = hash(file);
                    long rows = UkbTopHits.calculate(file, results, warnings);
                    if (!before.equals(hash(file)))
                        throw new IOException("The association table changed during analysis. Restore a stable copy");
                    manifest.put("input_sha256", before);
                    manifest.put("study", "R047");
                    manifest.put("p_strictly_below", "5e-8");
                    manifest.put("suppression_bp", 500000);
                    manifest.put("merge_bp", 1000000);
                    manifest.put("loci", rows);
                    status = rows == 0 ? "NO_RESULT" : "completed";
                    if (rows == 0 && warnings.stream().noneMatch(w -> w.startsWith("NO_RESULT")))
                        warnings.add(0, "NO_RESULT. No P value below 5e-8. Check trait selection and P value scale.");
                } catch (Exception problem) {
                    boolean skip = problem instanceof NoSuchFileException || problem instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + problem.getMessage() + ". "
                            + (skip ? "Restore a readable association table." : "Check files, identifiers and options.")
                            + " See ukb-loci --help. Retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var stream = Files.list(results)) {
                        for (Path item : stream.toList()) Files.move(item, folder.resolve(item.getFileName()));
                    }
                }
                removeTree(results);
                manifest.put("analysis_status", status);
                Files.writeString(folder.resolve("WARNINGS.md"), "# UK Biobank GWAS loci — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                    + ". See ukb-loci --help and choose a new output directory.");
            return 2;
        }
    }
}
