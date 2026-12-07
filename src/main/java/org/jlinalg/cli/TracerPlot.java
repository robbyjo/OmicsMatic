/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.awt.Color;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.function.Function;
import org.jlinalg.plot.LegendPosition;
import org.jlinalg.plot.PlotOptions;
import org.jlinalg.plot.PlotTheme;
import org.jlinalg.plot.XYPlotBuilder;

final class TracerPlot {
    static final String HELP = """
        tracer plot (--log FILE[.gz] | --logs FILE_LIST) --parameter COLUMN [--burnin-states N] --out NEW
          Write trace.png and marginal.png with their numerical tables. Each input chain keeps
          its original sampled states. Continuous parameters use Tracer's Gaussian density;
          integer and categorical parameters use observed frequencies. Burn-in follows summarize.
        """;
    private static final Set<String> OPTIONS = Set.of("log","logs","parameter","burnin-states","out");
    private TracerPlot() { }

    static int run(String[] args, PrintStream stdout, PrintStream stderr) {
        if (args.length == 0 || args.length == 1 && Set.of("--help","-h","help").contains(args[0])) {
            stdout.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(args, OPTIONS);
            int[] exit = {0};
            FollowupSupport.externalTransaction(options, "tracer-plot", (stage, manifest) -> {
                try {
                    makePlots(options, stage, manifest);
                } catch (Exception error) {
                    exit[0] = error instanceof NoSuchFileException ? 3 : 2;
                    for (String file : List.of("trace.png","marginal.png","trace.tsv","marginal.tsv"))
                        Files.deleteIfExists(stage.resolve(file));
                    String code = exit[0] == 3 ? "SKIP3" : "FAIL2";
                    Files.writeString(stage.resolve("WARNINGS.md"), "# " + code + "\n\n" + error.getMessage()
                            + "\n\nCheck input paths, the parameter and sampling interval, then retry in a new directory.\n");
                }
                String status = exit[0] == 0 ? "completed" : exit[0] == 3 ? "skipped" : "failed";
                Files.writeString(stage.resolve("analysis-status.json"),
                        new Gson().toJson(Map.of("status", status, "exit_code", exit[0])) + "\n");
            });
            Path dest = Path.of(options.get("out"));
            if (Files.exists(dest.resolve("WARNINGS.md"))) stderr.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (exit[0] == 0) stdout.println("Wrote Tracer plots to " + dest);
            return exit[0];
        } catch (Exception error) {
            stderr.println("FAIL2. " + error.getMessage() + ". See tracer plot --help.");
            return 2;
        }
    }

    private static PlotOptions options(String title, String x, String y) {
        return PlotOptions.builder().size(1200, 520).title(title).xLabel(x).yLabel(y)
                .theme(PlotTheme.MINIMAL).legend(LegendPosition.BOTTOM).lineWidth(1.2f).build();
    }

    private static void makePlots(Map<String,String> opt, Path stage, Map<String,Object> manifest) throws Exception {
        String name = FollowupSupport.required(opt, "parameter");
        List<TracerChain> chains = new ArrayList<>();
        Map<String,String> sources = new LinkedHashMap<>();
        Long burnin = TracerChain.burnin(opt);
        for (Path path : TracerChain.inputs(opt)) {
            TracerChain chain = TracerChain.read(path, burnin);
            if (!chain.names().contains(name)) throw new IOException("Parameter '" + name + "' was absent from " + path);
            chains.add(chain);
            sources.put(path.toString(), chain.sha256);
        }
        TracerChain.Type type = chains.get(0).type(name);
        Map<String,Integer> levels = new LinkedHashMap<>();
        for (TracerChain chain : chains) {
            if (chain.type(name) != type) throw new IOException("Parameter '" + name + "' has different types across chains");
            if (type == TracerChain.Type.CATEGORICAL)
                for (String level : chain.categoryLabels(name)) levels.computeIfAbsent(level, k -> levels.size());
        }
        boolean continuous = type == TracerChain.Type.REAL;
        var trace = new XYPlotBuilder().options(options(name, "MCMC state", name));
        var marginal = new XYPlotBuilder().options(options(name, name, continuous ? "Posterior density" : "Posterior probability"));
        if (!levels.isEmpty()) {
            List<String> labels = List.copyOf(levels.keySet());
            Function<Double,String> ticks = v -> {
                int k = (int) Math.rint(v);
                return Math.abs(v - k) < 1e-7 && k >= 0 && k < labels.size() ? labels.get(k) : "";
            };
            trace.yAxisFormatter(ticks);
            marginal.xAxisFormatter(ticks);
        }
        List<String> warnings = new ArrayList<>();
        int plottedMarginals = 0;
        Color[] palette = PlotOptions.defaults().colors();
        try (BufferedWriter records = Files.newBufferedWriter(stage.resolve("trace.tsv"));
             BufferedWriter ordinates = Files.newBufferedWriter(stage.resolve("marginal.tsv"))) {
            records.write("chain\tstate\tvalue\n");
            ordinates.write("chain\tvalue\tordinate\tkind\n");
            for (int i = 0; i < chains.size(); i++) {
                TracerChain chain = chains.get(i);
                String id = Integer.toString(i + 1);
                String label = id + ". " + chain.path.getFileName();
                long[] states = chain.sampleStates();
                double[] values = chain.values(name);
                List<String> local = chain.categoryLabels(name);
                double[] x = new double[states.length];
                Color color = palette[i % palette.length];
                for (int j = 0; j < states.length; j++) {
                    if (!Double.isFinite(values[j]))
                        throw new IOException("Nonfinite retained value in " + label + " at state " + states[j]);
                    String value = Double.toString(values[j]);
                    if (type == TracerChain.Type.CATEGORICAL) {
                        value = local.get((int) values[j]);
                        values[j] = levels.get(value);
                    }
                    x[j] = states[j];
                    records.write(id + "\t" + states[j] + "\t" + value + "\n");
                }
                if (type == TracerChain.Type.CATEGORICAL || states.length == 1) trace.points(label, x, values, color);
                else trace.line(label, x, values, color);
                if (continuous) {
                    var curve = TracerMarginal.continuous(values);
                    if (curve == null) {
                        warnings.add("Chain " + label + " has no finite positive Gaussian bandwidth. Its raw trace is retained.");
                        continue;
                    }
                    marginal.line(label, curve.x(), curve.density(), color);
                    for (int j = 0; j < curve.x().length; j++)
                        ordinates.write(id + "\t" + curve.x()[j] + "\t" + curve.density()[j] + "\tgaussian_density\n");
                } else {
                    Map<Double,Integer> counts = new TreeMap<>();
                    for (double value : values) counts.merge(value, 1, Integer::sum);
                    double[] bins = new double[counts.size()], mass = new double[counts.size()];
                    int j = 0;
                    List<String> categories = List.copyOf(levels.keySet());
                    for (var e : counts.entrySet()) {
                        bins[j] = e.getKey();
                        mass[j] = (double) e.getValue() / values.length;
                        String v = type == TracerChain.Type.CATEGORICAL ? categories.get(e.getKey().intValue()) : e.getKey().toString();
                        ordinates.write(id + "\t" + v + "\t" + mass[j] + "\tempirical_probability\n");
                        j++;
                    }
                    marginal.points(label, bins, mass, color);
                }
                plottedMarginals++;
            }
        }
        trace.build().save(stage.resolve("trace.png"));
        if (plottedMarginals > 0) marginal.build().save(stage.resolve("marginal.png"));
        if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), "# Tracer plot warnings\n\n" + String.join("\n\n", warnings) + "\n");
        manifest.put("input_chain_sha256", sources);
        manifest.put("parameter", name);
        manifest.put("trace_type", type.name());
        manifest.put("chains", chains.size());
        manifest.put("chains_with_marginals", plottedMarginals);
    }
}
