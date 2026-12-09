/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class AracneApCli {
    private AracneApCli() {}
    private static final String MI_WARNING = "Native published-method MI estimates differ materially from the 2016 ARACNe-AP executable on measured human expression. For release-specific MI scores, edge selection and calibration use infer-original or network-original with your authorized runtime.";
    private static final String HELP = """
            aracne-ap infer --expression FILE --regulators FILE --mi-threshold NATS [--no-dpi] --out NEW
            aracne-ap dpi --edges FILE --out NEW
            aracne-ap infer-original|network-original --help

            Native infer is an independent published-method implementation. Its MI scores and selected edges
            differ from the 2016 ARACNe-AP executable on real human data. For release-specific scores and networks
            use infer-original or network-original with an authorized runtime.
            infer estimates pairwise mutual information on one unresampled, finite, tie-free expression matrix.
            Use the gene header followed by unique sample IDs and a separate list of measured regulators, one per line.
            Enter an absolute MI cutoff in nats. The native filter retains MI strictly above this value.
            DPI uses connected regulator pairs, compares their shared targets and removes strictly weaker arms.
            The DPI tolerance is zero. A tie for weakest MI is retained.
            Both operations write network.tsv with Regulator, Target and MI columns.
            infer-original and network-original use a private installation of the original software.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "--help", "-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        if (Set.of("infer-original", "network-original").contains(operation)) {
            return AracneApOriginal.run(operation, tail, out, err);
        }
        if (!Set.of("infer", "dpi").contains(operation)) {
            err.println("FAIL2. Select infer, dpi, infer-original or network-original. See aracne-ap --help.");
            return 2;
        }
        if (tail.length == 1 && Set.of("help", "--help", "-h").contains(tail[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var values = new ArrayList<>(List.of(tail));
            boolean infer = operation.equals("infer");
            boolean prune = !(infer && values.remove("--no-dpi"));
            var keys = infer ? Set.of("expression", "regulators", "mi-threshold", "out") : Set.of("edges", "out");
            var options = FollowupSupport.options(values.toArray(String[]::new), keys);
            return VariantScoreAnalysis.execute("aracne-ap", operation, options, out, err,
                    (dir, manifest, warnings) -> analyse(infer, prune, options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See aracne-ap --help.");
            return 2;
        }
    }

    static LinkedHashSet<String> regulators(Path path) throws IOException {
        var regulators = new LinkedHashSet<String>();
        try (var reader = FollowupSupport.textReader(path)) {
            String id;
            while ((id = reader.readLine()) != null) {
                if (id.isBlank() || id.contains("\t") || !regulators.add(id)) {
                    throw new IOException("Supply one unique nonempty regulator ID per line without a header.");
                }
            }
        }
        if (regulators.isEmpty()) throw new IOException("Supply at least one measured regulator.");
        return regulators;
    }

    private static void analyse(boolean infer, boolean prune, Map<String, String> opts, Path dir,
                                Map<String, Object> manifest, List<String> warnings) throws IOException {
        var keys = infer ? List.of("expression", "regulators") : List.of("edges");
        for (String key : keys) {
            Path path = Path.of(FollowupSupport.required(opts, key));
            if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " file " + path);
            manifest.put(key + "_sha256", FollowupSupport.hash(path));
        }
        AracneApNetwork graph;
        if (infer) {
            warnings.add(MI_WARNING);
            double cutoff = ViperActivityInput.finite(FollowupSupport.required(opts, "mi-threshold"), "MI threshold");
            if (cutoff < 0) throw new IOException("Use a nonnegative absolute MI threshold in nats.");
            var expression = ViperActivityInput.expression(Path.of(opts.get("expression")));
            if (expression.samples().size() < 2 || expression.genes().size() < 2) {
                throw new IOException("Supply at least two measured genes and two samples.");
            }
            var regulators = regulators(Path.of(opts.get("regulators")));
            graph = AracneApNetwork.infer(expression, regulators, cutoff);
            manifest.put("estimator", "rank-based adaptive quadrants with a compulsory first split");
            manifest.put("rank_direction", "descending");
            manifest.put("regulators", regulators.size());
            manifest.put("genes", expression.genes().size());
            manifest.put("samples", expression.samples().size());
            manifest.put("mi_threshold_nats", cutoff);
            manifest.put("threshold_rule", "MI > cutoff");
            manifest.put("resampling", "none");
        } else {
            graph = AracneApNetwork.read(Path.of(opts.get("edges")));
        }
        manifest.put("candidate_edges", graph.size());
        manifest.put("dpi", prune);
        manifest.put("dpi_tolerance", 0);
        manifest.put("edges_removed", prune ? graph.prune() : 0);
        manifest.put("retained_edges", graph.size());
        if (graph.size() == 0) warnings.add("No edges remain. Check the input edge list or the expression panel, regulator IDs and MI cutoff.");
        graph.write(dir.resolve("network.tsv"));
        for (String key : keys) {
            if (!FollowupSupport.hash(Path.of(opts.get(key))).equals(manifest.get(key + "_sha256"))) {
                throw new IOException("Input changed during analysis: " + key);
            }
        }
    }
}
