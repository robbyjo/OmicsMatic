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
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

final class GsaMixerCli {
    private GsaMixerCli() {}

    static final String HELP = """
            gsa-mixer split --trait1-file GWAS.tsv.gz --chr2use 1-22 --out NEW
            gsa-mixer prepare-ld --bim-file REF@.bim --ld-file REF@.ld --out NEW
            gsa-mixer baseline --trait1-file GWAS@.gz --bim-file REF@.bim --loadlib-file REF@.bin --annot-file ANNOT@.gz --go-file BASE.tsv --out NEW
            gsa-mixer full --trait1-file GWAS@.gz --bim-file REF@.bim --loadlib-file REF@.bin --annot-file ANNOT@.gz --go-file GENES.tsv --go-file-test SETS.tsv --load-params-file BASE.json --out NEW
            gsa-mixer magma --trait1-file GWAS --bfile MERGED_PREFIX --gene-loc GENES --set-annot SETS --magma EXE --out NEW
              PLSA controls: --chr2use 1-22 --seed 1000 --threads 8 --hardprune-r2 0.6 --exclude-ranges MHC
              Optional: --extract SNP_IDS --adam-epoch 3,3 --adam-step 0.064,0.032 --se-samples 100 (full)
              Runtime: --runtime-dir DIR or --python FILE --mixer-py FILE --lib FILE; --timeout-seconds N per stage.
              Use the baseline original/model.json with its adjacent model.snps.csv for the full fit.
              MAGMA uses SNP/P/N by default. Override with --snp-column, --p-column, --n-column and --window-kb.
              See docs/literature/gsa-mixer/ADAPTER.md for original inputs, outputs, SKIP3 and FAIL2.
            """ + GsaMixerNative.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        if (Set.of("partition","report","select").contains(operation)) return GsaMixerNative.run(args,out,err);
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), GsaMixerOriginalInputs.options(operation));
            int[] exit = {0};
            FollowupSupport.externalTransaction(options, "gsa-mixer-" + operation, (stage, manifest) -> {
                var details = new LinkedHashMap<String,Object>();
                var warnings = new ArrayList<String>();
                manifest.put("analysis", details);
                try {
                    GsaMixerOriginal.run(operation, options, stage, details, warnings);
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Restore the named input, reference or runtime, then rerun with a new --out.");
                } catch (Exception failure) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Inspect the stage logs, chromosome order, model and annotation files before rerunning with a new --out.");
                }
                if (exit[0] != 0) {
                    Files.deleteIfExists(stage.resolve("results.tsv"));
                    Path original = stage.resolve("original");
                    if (Files.isDirectory(original)) {
                        Files.move(original, stage.resolve("diagnostic-original"));
                        warnings.add("Original-stage products are retained under diagnostic-original for investigation. No result was admitted.");
                    }
                }
                String status = switch (exit[0]) {
                    case 2 -> "failed";
                    case 3 -> "skipped";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status",status);
                manifest.put("warnings",warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n", warnings) + "\n");
                Files.writeString(stage.resolve("analysis-status.json"), new Gson().toJson(
                        Map.of("operation",operation,"status",status,"exit_code",exit[0])) + "\n");
            });
            Path target = Path.of(options.get("out"));
            if (Files.isRegularFile(target.resolve("WARNINGS.md"))) err.print(Files.readString(target.resolve("WARNINGS.md")));
            if (exit[0] == 0) out.println("Wrote GSA-MiXeR " + operation + " results to " + target);
            return exit[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See gsa-mixer --help.");
            return 2;
        }
    }
}
