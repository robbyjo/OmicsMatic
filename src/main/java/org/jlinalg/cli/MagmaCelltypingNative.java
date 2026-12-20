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

final class MagmaCelltypingNative {
    private MagmaCelltypingNative() {}

    static final String HELP = """
        magma-celltyping prepare-covariates --gene-map TSV (--specificity TSV | --quantiles TSV --deciles TSV)
          [--bins 40] --out NEW
          Supply a human gene-by-cell-type matrix with first column hgnc_symbol. The mapping columns are hgnc_symbol and entrez.
        magma-celltyping combine-results --magma TSV --ewce TSV --out NEW
          Both inputs contain stage, dataset, region, cell_class, cell_type, factor and fdr (tab-separated).
        """ + MagmaAssociationComparison.HELP;

    static Path input(Map<String,String> options, String name, Map<String,String> hashes) throws IOException {
        Path path = Path.of(FollowupSupport.required(options, name));
        if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
        if (!Files.isRegularFile(path)) throw new IOException("Expected a regular file for --" + name + ": " + path);
        hashes.put(name, FollowupSupport.hash(path));
        return path;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        boolean prepare = args[0].equals("prepare-covariates");
        boolean compare = args[0].equals("compare-associations");
        var allowed = compare ? MagmaAssociationComparison.OPTIONS
                              : prepare ? Set.of("out", "gene-map", "specificity", "quantiles", "deciles", "bins")
                              : Set.of("out", "magma", "ewce");
        int[] code = {0};
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), allowed);
            FollowupSupport.transaction(opts, "magma-celltyping-" + args[0], (stage,manifest) -> {
                var warnings = new ArrayList<String>();
                var hashes = new LinkedHashMap<String,String>();
                try {
                    var audit = compare ? MagmaAssociationComparison.run(opts,stage,hashes,warnings)
                                        : prepare ? MagmaCelltypingCovariates.run(opts,stage,hashes,warnings)
                                        : MagmaCelltypingCombined.run(opts,stage,hashes,warnings);
                    manifest.put("analysis", audit);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. Restore the missing input " + missing.getFile() + " and rerun with a fresh --out.");
                } catch (IOException | IllegalArgumentException invalid) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + invalid.getMessage() + ". Check input identifiers, headers and values and rerun with a fresh --out.");
                }
                if (code[0] != 0) {
                    for (String product : List.of("gene-covariates.tsv","top-decile.sets","combined.tsv","associations.tsv","summary.tsv"))
                        Files.deleteIfExists(stage.resolve(product));
                }
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed"
                        : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                manifest.put("source_sha256", hashes);
                manifest.put("warnings", warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n",warnings) + "\n");
                Files.writeString(stage.resolve("analysis-status.json"),
                        new Gson().toJson(Map.of("operation",args[0],"status",status,"exit_code",code[0])) + "\n");
            });
            Path destination = Path.of(opts.get("out"));
            if (Files.isRegularFile(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote MAGMA.Celltyping " + args[0] + " results to " + destination);
            return code[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See magma-celltyping --help.");
            return 2;
        }
    }
}
