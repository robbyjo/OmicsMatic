/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.plot.LegendPosition;
import org.jlinalg.plot.PlotOptions;
import org.jlinalg.plot.Plots;
import static org.jlinalg.cli.FollowupSupport.*;

final class PopLdDecayPlot {
    private PopLdDecayPlot() {}
    private record Input(Path path, String label, int sampleSize) {}
    private record Series(String label, String measure, List<PopLdCurve.Point> values) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    poplddecay plot (--input FILE | --list FILE) --out NEW_DIRECTORY
                    --edition 3.26|3.41|3.42      Source profile (default 3.42). 3.26 supports MeanBin.
                    --format stat|plink          Original stat(.gz) or within-chromosome PLINK R2 pairs
                    --method MeanBin|MedianBin|PercentileBin|HW  Default MeanBin
                    --measure r2|dprime|both     Default r2. D′ needs statistics containing that measure.
                    --bin1 BP --bin2 BP --break BP    Defaults 10, 100, 100
                    --percent FRACTION          PercentileBin probability from 0 to 1 (default 0.5)
                    --sample-size N             Hill–Weir model n, as in the original #2SampleSize header
                    --max-kb KB                 Displayed x-axis maximum. All computed rows remain in curves.tsv.
                    --population NAME           Label for a single --input file
                    Supply file-path and population columns in a tab-separated list. A third optional column
                    supplies the group-specific Hill–Weir model n for PLINK pairs. Repeated labels pool files
                    for the same population. Paths in the list are relative to the list file.
                    Outputs: curves.tsv, decay.png, decay.pdf, and models.tsv for a Hill–Weir fit.
                    """);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input","list","out","edition","format","method","measure",
                    "bin1","bin2","break","percent","sample-size","population","max-kb"));
            return VariantScoreAnalysis.execute("PopLDdecay","plot",opts,out,err,(products,manifest,warnings) -> {
                String edition = opts.getOrDefault("edition","3.42"), format = opts.getOrDefault("format","stat");
                String measure = opts.getOrDefault("measure","r2");
                if (!Set.of("3.26","3.41","3.42").contains(edition)) throw new IOException("Choose a supported --edition");
                if (!Set.of("r2","dprime","both").contains(measure)) throw new IOException("Choose r2, dprime or both");
                if (!Set.of("plink","stat").contains(format)) throw new IOException("Choose stat or plink for --format");
                PopLdCurve.Method method = PopLdCurve.Method.valueOf(opts.getOrDefault("method","MeanBin"));
                if (edition.equals("3.26") && method != PopLdCurve.Method.MeanBin)
                    throw new IOException("The 3.26 scripts support MeanBin. Use 3.41 or 3.42 for median, percentile or Hill–Weir");
                double percent = Double.parseDouble(opts.getOrDefault("percent","0.5"));
                if (!Double.isFinite(percent) || percent <= 0 || percent > 1) throw new IOException("Supply 0 < --percent <= 1");
                if (method != PopLdCurve.Method.PercentileBin && opts.containsKey("percent"))
                    throw new IOException("--percent applies to PercentileBin only");
                var config = new PopLdCurve.Options(method,integer(opts,"bin1",10,1,Integer.MAX_VALUE),
                        integer(opts,"bin2",100,1,Integer.MAX_VALUE),integer(opts,"break",100,1,Integer.MAX_VALUE),percent);
                int samples = integer(opts,"sample-size",0,0,Integer.MAX_VALUE);
                var groups = new LinkedHashMap<String,PopLdPlotInput>();
                var hashes = new LinkedHashMap<String,String>();
                if (opts.containsKey("list")) hashes.put(Path.of(opts.get("list")).toAbsolutePath().normalize().toString(),
                                                         hash(Path.of(opts.get("list"))));
                for (Input input : inputs(opts)) {
                    Path path = input.path().toAbsolutePath().normalize();
                    String fingerprint = hash(path);
                    String previous = hashes.putIfAbsent(path.toString(), fingerprint);
                    if (previous != null && !previous.equals(fingerprint)) throw new IOException("Input changed: " + path);
                    int groupSize = input.sampleSize() == 0 ? samples : input.sampleSize();
                    if (samples > 0 && groupSize != samples) throw new IOException("List and --sample-size disagree for " + input.label());
                    var data = groups.computeIfAbsent(input.label(), ignored -> new PopLdPlotInput(config,measure,groupSize,edition));
                    if (data.sampleSize > 0 && groupSize > 0 && data.sampleSize != groupSize)
                        throw new IOException("Inconsistent model sample size for " + input.label());
                    if (data.sampleSize == 0) data.sampleSize = groupSize;
                    data.read(path, format.equals("plink"));
                }
                for (var file : hashes.entrySet()) if (!hash(Path.of(file.getKey())).equals(file.getValue()))
                    throw new IOException("An LD input or its list changed during analysis");
                List<Series> series = new ArrayList<>();
                Map<String,Object> counts = new LinkedHashMap<>();
                for (var group : groups.entrySet()) {
                    PopLdPlotInput data = group.getValue();
                    for (var curve : data.curves.entrySet()) {
                        var values = curve.getValue().points(data.sampleSize);
                        if (values.stream().anyMatch(p -> p.pairs() == 0))
                            warnings.add(group.getKey() + " " + curve.getKey() + " has empty bins. Observed estimates are shown as points.");
                        series.add(new Series(group.getKey(),curve.getKey(),values));
                    }
                    counts.put(group.getKey(), Map.of("input_rows",data.rows,"cross_chromosome_pairs",data.crossChromosome,
                            "missing_plink_r2",data.missing,"model_sample_size",data.sampleSize));
                    if (data.crossChromosome + data.missing > 0) warnings.add(group.getKey() + ": skipped "
                            + data.crossChromosome + " cross-chromosome pairs and " + data.missing + " missing PLINK R² values.");
                }
                write(products, series, groups, method);
                render(products, series, measure, opts.get("max-kb"));
                manifest.put("source_profile",edition);
                manifest.put("method",method.name());
                manifest.put("input_format",format);
                manifest.put("bin_widths_bp", List.of(config.shortBin(),config.longBin()));
                manifest.put("distance_break_bp",config.breakpoint());
                manifest.put("percentile",percent);
                manifest.put("populations",counts);
                manifest.put("input_sha256",hashes);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See poplddecay plot --help.");
            return 2;
        }
    }

    private static List<Input> inputs(Map<String,String> options) throws IOException {
        if (options.containsKey("input") == options.containsKey("list")) throw new IOException("Choose one of --input or --list");
        if (options.containsKey("input"))
            return List.of(new Input(Path.of(required(options,"input")), label(options.getOrDefault("population","Population")), 0));
        if (options.containsKey("population")) throw new IOException("Put each population name in --list");
        Path list = Path.of(required(options,"list")).toAbsolutePath().normalize();
        List<Input> inputs = new ArrayList<>();
        Map<String,Set<Path>> seen = new LinkedHashMap<>();
        try (var reader = textReader(list)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.stripLeading().startsWith("#")) continue;
                String[] fields = line.strip().split(line.indexOf('\t') >= 0 ? "\t" : "\\s+", -1);
                if ((fields.length != 2 && fields.length != 3) || fields[0].isBlank())
                    throw new IOException("Each list row needs a path, a population label, and optionally a model sample size");
                int size = fields.length == 3 ? Integer.parseInt(fields[2]) : 0;
                if (fields.length == 3 && size < 1) throw new IOException("A supplied group sample size must be positive");
                Input item = new Input(list.getParent().resolve(fields[0]).normalize(),label(fields[1]),size);
                if (!seen.computeIfAbsent(item.label(), ignored -> new java.util.HashSet<>()).add(item.path()))
                    throw new IOException("Duplicate file for population " + item.label());
                inputs.add(item);
            }
        }
        if (inputs.isEmpty()) throw new IOException("The population list is empty");
        return inputs;
    }

    private static String label(String s) throws IOException {
        if (s.isBlank() || s.chars().anyMatch(Character::isISOControl)) throw new IOException("Supply a nonempty single-line population label");
        return s;
    }

    private static void write(Path out, List<Series> all, Map<String,PopLdPlotInput> groups,
                              PopLdCurve.Method method) throws IOException {
        try (BufferedWriter writer = Files.newBufferedWriter(out.resolve("curves.tsv"))) {
            writer.write("population\tmeasure\tdistance_bp\testimate\tpairs\n");
            for (Series s : all) for (PopLdCurve.Point p : s.values)
                writer.write(s.label + "\t" + s.measure + "\t" + p.distance() + "\t" + p.value() + "\t" + p.pairs() + "\n");
        }
        if (method == PopLdCurve.Method.HW) {
            try (var w = Files.newBufferedWriter(out.resolve("models.tsv"))) {
                w.write("population\tmeasure\tC_per_bp\tmodel_sample_size\tpairs\titerations\tresidual_sum_squares\n");
                for (Series s : all) {
                    PopLdPlotInput group = groups.get(s.label);
                    PopLdCurve.Fit f = group.curves.get(s.measure).fit;
                    w.write(s.label+"\t"+s.measure+"\t"+f.c()+"\t"+group.sampleSize+"\t"+f.pairs()+"\t"+f.iterations()+"\t"+f.rss()+"\n");
                }
            }
        }
    }

    private static void render(Path out, List<Series> series, String measure, String max) throws IOException {
        String yLabel = switch (measure) { case "r2" -> "R²"; case "dprime" -> "D′"; default -> "R² or D′"; };
        var settings = PlotOptions.builder().size(960,640).title("Linkage disequilibrium decay")
                .xLabel("Distance (kb)").yLabel(yLabel).legend(series.size() > 1 ? LegendPosition.RIGHT : LegendPosition.NONE);
        if (max != null) {
            double bound = Double.parseDouble(max);
            if (!(bound > 0) || !Double.isFinite(bound)) throw new IOException("Supply a finite positive --max-kb");
            settings.xRange(0,bound);
        }
        var chart = Plots.xy().options(settings.build());
        for (Series s : series) {
            var observed = s.values.stream().filter(p -> p.pairs() > 0).toList();
            double[] x = observed.stream().mapToDouble(p -> p.distance()/1000.0).toArray();
            double[] y = observed.stream().mapToDouble(PopLdCurve.Point::value).toArray();
            String name = s.label + (measure.equals("both") ? (s.measure.equals("r2") ? " (R²)" : " (D′)") : "");
            if (x.length == 1 || observed.size() < s.values.size()) chart.points(name,x,y);
            else chart.line(name,x,y);
        }
        var plot = chart.build();
        plot.save(out.resolve("decay.png"));
        plot.save(out.resolve("decay.pdf"));
    }
}
