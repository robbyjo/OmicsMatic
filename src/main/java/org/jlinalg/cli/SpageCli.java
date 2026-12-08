/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class SpageCli {
    private SpageCli() {}
    static final String HELP = """
        spage predict --reference RNA.tsv[.gz] --spatial SPATIAL.tsv[.gz] --n-pv N --out NEW [--genes FILE]
            Transfer normalized expression to spatial cells using 50 cosine neighbors. By default,
            predict genes absent from the spatial panel. Explicit targets remain in the alignment
            if measured. Inputs have cell_id then gene names; FILE contains one gene per line.
        spage leave-one-out --reference RNA.tsv[.gz] --spatial SPATIAL.tsv[.gz] --n-pv N --out NEW [--genes FILE]
            Hold out each requested shared gene from both PCA panels and refit. Default: all shared genes.
            Both predictors accept --pca-solver auto|full (default auto, historical sklearn policy),
            and --seed UINT32 (default 0) or --rng-state NUMPY_STATE.json. Raw predictions are preserved.
        spage assemble-clock-input --measured SPATIAL.tsv[.gz] --predictions PREDICTED.tsv[.gz] --genes FILE --out NEW
            Assemble the P009 clock features in the requested order, preferring measured values,
            and set negative values to zero across the assembled matrix.
        """ + SpageEvaluate.HELP + SpageOriginal.HELP;

    static Path input(Map<String,String> options, String key, Map<String,Object> manifest) throws IOException {
        Path path = Path.of(FollowupSupport.required(options, key));
        manifest.put(key + "_sha256", FollowupSupport.hash(path));
        return path;
    }

    static List<String> genes(Path file) throws IOException {
        var names = new LinkedHashSet<String>();
        try (var reader = FollowupSupport.textReader(file)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || !names.add(line)) throw new IOException("Blank or duplicate gene in " + file.getFileName());
            }
        }
        if (names.isEmpty()) throw new IOException("Empty gene list in " + file.getFileName());
        return List.copyOf(names);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {out.print(HELP); return 0;}
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (op.equals("original")) return SpageOriginal.run(op, rest, out, err);
        if (rest.length == 1 && rest[0].equals("--help")) {out.print(HELP); return 0;}
        try {
            Set<String> keys = switch (op) {
                case "predict", "leave-one-out" -> Set.of("reference", "spatial", "n-pv", "out", "genes", "pca-solver", "seed", "rng-state");
                case "evaluate" -> Set.of("measured", "predictions", "out");
                case "assemble-clock-input" -> Set.of("measured", "predictions", "genes", "out");
                default -> throw new IllegalArgumentException("Unknown SpaGE operation " + op);
            };
            var options = FollowupSupport.options(rest, keys);
            return VariantScoreAnalysis.execute("SpaGE", op, options, out, err, (dir, manifest, warnings) -> {
                switch (op) {
                    case "evaluate" -> SpageEvaluate.run(options, dir, manifest, warnings);
                    case "assemble-clock-input" -> SpagePrediction.assemble(options, dir, manifest, warnings);
                    default -> SpagePrediction.predict(op.equals("leave-one-out"), options, dir, manifest, warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See spage --help.");
            return 2;
        }
    }
}
