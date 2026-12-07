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

final class MixerCli {
    private MixerCli() {}

    static final Set<String> ORIGINAL = Set.of("fit1", "test1", "fit2", "test2");
    static final String HELP = """
            mixer fit1 --trait1-file GWAS --bim-file BIM --ld-file LD --out NEW
            mixer fit2 --trait1-file GWAS1 --trait2-file GWAS2 --trait1-params FIT1.json --trait2-params FIT2.json --bim-file BIM --ld-file LD --out NEW
            mixer test1 --trait1-file GWAS --load-params FIT.json --bim-file BIM --ld-file LD --out NEW
            mixer test2 --trait1-file GWAS1 --trait2-file GWAS2 --load-params FIT.json --bim-file BIM --ld-file LD --out NEW
              [--chr2use 1-22 --extract SNP_IDS --exclude SNP_IDS --threads N --seed N]
              [--runtime-dir DIR --python FILE --mixer-py FILE --lib FILE --timeout-seconds N]
              [--fit-sequence STEP,STEP --kmax N --randprune-n N --randprune-r2 R2 --r2min R2]
            BIM and LD file names can contain @ for a chromosome. Standard GWAS columns: SNP A1 A2 N Z.
            Use original/model.json as the input for subsequent fits, tests and native summaries.
            See docs/literature/mixer/ADAPTER.md for run controls, output validation and warnings.
            """ + MixerNative.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        if (Set.of("architecture","combine","eligibility","overlap","power").contains(operation)) return MixerNative.run(args,out,err);
        try {
            if (!ORIGINAL.contains(operation)) throw new IOException("Unknown MiXeR operation " + operation);
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), MixerOriginalInputs.OPTIONS);
            int[] exit = {0};
            FollowupSupport.externalTransaction(options, "mixer-" + operation, (stage, manifest) -> {
                var analysis = new LinkedHashMap<String,Object>();
                var warnings = new ArrayList<String>();
                manifest.put("analysis", analysis);
                try {
                    MixerOriginal.run(operation, options, stage, analysis, warnings);
                } catch (NoSuchFileException unavailable) {
                    exit[0] = 3;
                    warnings.add("SKIP3. " + unavailable.getMessage() + ". Restore the named reference, input or MiXeR 1.3.0 runtime, then rerun with a new --out.");
                } catch (Exception invalid) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + invalid.getMessage() + ". Verify the trait and model inputs, selected chromosomes and optimizer settings. Inspect runtime.log and any original engine log, then choose a new --out.");
                }
                if (exit[0] != 0) {
                    Files.deleteIfExists(stage.resolve("results.tsv"));
                    Path products = stage.resolve("original");
                    if (Files.isDirectory(products)) {
                        boolean partial;
                        try (var children = Files.list(products)) { partial = children.findAny().isPresent(); }
                        if (partial) {
                            Files.move(products, stage.resolve("diagnostic-original"));
                            warnings.add("Partial original outputs are in diagnostic-original. The analysis produced no admitted model.");
                        } else Files.delete(products);
                    }
                }
                String status = exit[0] == 3 ? "skipped" : exit[0] == 2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n", warnings) + "\n");
                Files.writeString(stage.resolve("analysis-status.json"), new Gson().toJson(Map.of(
                        "operation", operation, "status", status, "exit_code", exit[0])) + "\n");
            });
            Path target = Path.of(options.get("out"));
            if (Files.isRegularFile(target.resolve("WARNINGS.md"))) err.print(Files.readString(target.resolve("WARNINGS.md")));
            if (exit[0] == 0) out.println("Wrote MiXeR " + operation + " results to " + target);
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See mixer --help.");
            return 2;
        }
    }
}
