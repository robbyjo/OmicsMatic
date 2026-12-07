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

final class AllelicSeriesCli {
    private AllelicSeriesCli() {}
    static final String HELP = """
            allelic-series original-summary --input TSV [--ld MATRIX.tsv] --out NEW
                Input: id, anno, beta, se and optional maf. LD rows and columns use the same variant IDs.
                --weights CSV --pval-weights CSV --lambda CSV --eps NUMBER
            allelic-series original-genotype --annotations TSV --genotypes TSV --phenotypes TSV [--covariates TSV] --out NEW
                --weights CSV --pval-weights CSV --binary BOOL --apply-int BOOL --score-test BOOL
                --add-intercept BOOL --min-mac N --ptv-anno N --include-skato-all BOOL --include-skato-ptv BOOL --omni-only BOOL
            allelic-series original-sumstats --annotations TSV --genotypes TSV --phenotypes TSV [--covariates TSV] --out NEW
                --binary BOOL --add-intercept BOOL. Produces sumstats.tsv and ld.tsv for either summary command.
            Original analyses: --release 0.1.1.2|0.1.1.5 --r-library DIR --rscript FILE --seed N --timeout-seconds 86400.
            See docs/literature/allelicseries/ADAPTER.md for input orientation, nonfinite tests and recovery actions.
            """ + AllelicSeriesNative.HELP;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        if ("summary".equals(operation)) return AllelicSeriesNative.run(args,out,err);
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),AllelicSeriesOriginal.options(operation));
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"allelic-series-"+operation,(dir,manifest) -> {
                var notes = new ArrayList<String>();
                var details = new LinkedHashMap<String,Object>();
                manifest.put("analysis",details);
                try {
                    AllelicSeriesOriginal.run(operation,opts,dir,details,notes);
                } catch (NoSuchFileException unavailable) {
                    code[0] = 3;
                    notes.add("SKIP3. "+unavailable.getMessage()+". Restore the named input or select an installed, supported R release and package library. Rerun with a new --out.");
                } catch (Exception invalid) {
                    code[0] = 2;
                    notes.add("FAIL2. "+invalid.getMessage()+". Check keyed input axes, allele orientation, phenotype and model settings. Inspect runtime.log, then rerun with a new --out.");
                }
                if (code[0] != 0) {
                    for (String f : List.of("pvalues.tsv","betas.tsv","counts.tsv","sumstats.tsv","ld.tsv"))
                        Files.deleteIfExists(dir.resolve(f));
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
            if (code[0] == 0) out.println("Wrote AllelicSeries "+operation+" results to "+dir);
            return code[0];
        } catch (Exception invalid) {
            err.println("FAIL2. "+invalid.getMessage()+". See allelic-series --help.");
            return 2;
        }
    }
}
