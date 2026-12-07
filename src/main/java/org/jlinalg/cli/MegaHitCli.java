/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Run the original, release-pinned MEGAHIT assembler and its portable contig utilities. */
final class MegaHitCli {
    private MegaHitCli() {}

    static final String HELP = """
        megahit assemble-original --release 1.1.4|1.2.9 [--reads1 F --reads2 R] [--interleaved FILE]
          [--single FILE] [--libraries TSV] [--threads N --memory X --min-contig-len BP --k-list 21,29,39]
          [--min-count N --presets meta-sensitive|meta-large] [--keep-intermediates true|false]
          [--runtime-dir PREFIX --timeout-seconds N] --out NEW
        Supply one or more local FASTA/FASTQ libraries, uncompressed or gzip/bzip2 compressed.
        The libraries TSV header is type, read1, read2 (tab-separated). Use paired, interleaved, or single.
        The final original assembly is final.contigs.fa. See docs/literature/megahit/ADAPTER.md.
        megahit filter-contigs --inputs LIST [--min-contig-len BP] --release VERSION --out NEW
        megahit finalize --intermediates DIR --final-k N [--min-contig-len BP] --release VERSION --out NEW
        megahit read-stat --inputs LIST --release VERSION --out NEW
        """;

    private static final Set<String> OPTIONS = Set.of("out", "release", "reads1", "reads2", "interleaved", "single",
            "libraries", "threads", "memory", "min-contig-len", "k-list", "min-count", "presets",
            "keep-intermediates", "runtime-dir", "timeout-seconds");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help", "-h", "--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        if (Set.of("filter-contigs", "finalize", "read-stat").contains(args[0]))
            return MegaHitNative.run(args, out, err);
        try {
            if (!args[0].equals("assemble-original")) throw new IOException("Unknown megahit operation " + args[0]);
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            int[] result = {0};
            FollowupSupport.externalTransaction(options, "megahit-assemble-original", (stage, manifest) -> {
                List<String> warnings = new ArrayList<>();
                try {
                    manifest.put("analysis", MegaHitOriginal.assemble(options, stage, warnings));
                } catch (NoSuchFileException missing) {
                    result[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Restore the identified reads or verified release and retry with a new --out.");
                } catch (Exception failed) {
                    result[0] = 2;
                    warnings.add("FAIL2. " + failed.getMessage() + ". Check the input setting and runtime.log, then retry with a new --out.");
                }
                if (result[0] != 0)
                    for (String product : MegaHitOriginal.PRODUCTS) FollowupSupport.removeTree(stage.resolve(product));
                String status = result[0] == 3 ? "skipped" : result[0] == 2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n", warnings) + "\n");
                Files.writeString(stage.resolve("analysis-status.json"), new Gson().toJson(Map.of(
                        "operation", args[0], "release", options.getOrDefault("release", ""),
                        "exit_code", result[0], "status", status)) + "\n");
            });
            Path destination = Path.of(options.get("out"));
            if (Files.isRegularFile(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (result[0] == 0) out.println("Wrote original MEGAHIT assembly to " + destination);
            return result[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See megahit --help.");
            return 2;
        }
    }
}
