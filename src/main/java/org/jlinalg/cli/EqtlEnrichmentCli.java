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
import java.util.List;
import java.util.Map;
import java.util.Set;

final class EqtlEnrichmentCli {
    private EqtlEnrichmentCli() {}
    static final String HELP = """
            eqtl-enrichment original --eqtl FILE.tsv.gz --background BED4 --methods METHODS.tsv --predictions TABLE.tsv --out NEW
                Run the original human eQTL interval-overlap enrichment and target-gene recall workflow.
                --source DIR --snakemake FILE --bin-dir DIR --r-library DIR --python FILE
                --partition BED4 --tss BED6 --chrom-sizes TSV --pip NUMBER --pvalue NUMBER
                --distances-kb CSV --steps N --cores N --timeout-seconds N
                See docs/literature/eqtl-enrichment/ADAPTER.md for original inputs, outputs and runtime setup.
            """ + EqtlEnrichmentNative.HELP;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        if (Set.of("prepare","benchmark","metrics").contains(operation)) return EqtlEnrichmentNative.run(args,out,err);
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),EqtlEnrichmentOriginal.options(operation));
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"eqtl-enrichment-"+operation,(dir,manifest) -> {
                var notes = new ArrayList<String>();
                var details = new LinkedHashMap<String,Object>();
                manifest.put("analysis",details);
                try {
                    EqtlEnrichmentOriginal.run(operation,opts,dir,details,notes);
                } catch (NoSuchFileException unavailable) {
                    code[0] = 3;
                    notes.add("SKIP3. "+unavailable.getMessage()+". Restore the named input or install the v1.0 workflow and named runtime dependencies. Rerun with a new --out.");
                } catch (Exception invalid) {
                    code[0] = 2;
                    notes.add("FAIL2. "+invalid.getMessage()+". Check the genome build, method settings, biosample matches and source tables. Inspect runtime.log, then rerun with a new --out.");
                }
                if (code[0]!=0) {
                    Files.deleteIfExists(dir.resolve("original-summary.json"));
                    if (Files.exists(dir.resolve("original"))) Files.move(dir.resolve("original"),dir.resolve("diagnostic-original"));
                }
                String state = switch (code[0]) {
                    case 3 -> "skipped";
                    case 2 -> "failed";
                    default -> notes.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status",state);
                manifest.put("warnings",notes);
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("operation",operation,"status",state,"exit_code",code[0]))+"\n");
                if (!notes.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",notes)+"\n");
            });
            Path dir = Path.of(opts.get("out"));
            if (Files.isRegularFile(dir.resolve("WARNINGS.md"))) err.print(Files.readString(dir.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote eQTLEnrichment "+operation+" results to "+dir);
            return code[0];
        } catch (Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See eqtl-enrichment --help.");
            return 2;
        }
    }
}
