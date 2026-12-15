/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Executes ggdist 3.3.3 and verifies its statistical layer and PDF before publishing products. */
final class GgdistOriginal {
    static final String HELP = """
            ggdist original --input TABLE --out NEW [--value COLUMN] [--group COLUMN]
              [--stat histogram|eye|swarm] [--scale identity|log10] [--widths 0.66,0.95]
              [--lower N] [--upper N] [--bin-width N] [--side top|both] [--orientation horizontal|vertical]
              [--alpha COLUMN] [--color COLUMN] [--limit-lower N] [--limit-upper N]
              [--plot-width INCHES] [--plot-height INCHES] [--rscript EXECUTABLE] [--ggdist-lib DIRECTORY] [--timeout-seconds N]
            Read TSV, CSV or gzip. Values are clipped before the scale transformation.
            Supply R with ggdist 3.3.3 and ggplot2. Missing inputs or runtime produce SKIP3.
            Outputs are layer.tsv, plot.pdf and runtime.tsv. Histogram/eye results include intervals.tsv.
            Swarm results include dots.tsv and panel.tsv and require beeswarm.
            """;
    private static final Set<String> OPTIONS = Set.of("input","out","value","group","stat","scale","widths",
            "lower","upper","bin-width","side","orientation","alpha","color","plot-width","plot-height","limit-lower","limit-upper","rscript","ggdist-lib","timeout-seconds");

    private GgdistOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("ggdist","original",options,out,err,
                    (dir,manifest,warnings) -> execute(options,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ggdist original --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts, String name, String first, String second) {
        String value = opts.getOrDefault(name,first);
        if (!value.equals(first) && !value.equals(second))
            throw new IllegalArgumentException("--" + name + " expects " + first + " or " + second);
        return value;
    }

    static int widthCount(String specification) {
        Set<Double> widths = new HashSet<>();
        for (String token : specification.split(",",-1)) {
            double width = Double.parseDouble(token.strip());
            if (!Double.isFinite(width) || width <= 0 || width > 1 || !widths.add(width))
                throw new IllegalArgumentException("Supply unique, positive interval widths at most 1");
        }
        return widths.size();
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new NoSuchFileException(input.toString());
        String library = opts.getOrDefault("ggdist-lib",System.getenv().getOrDefault("GGDIST_R_LIBRARY",""));
        if (!library.isBlank()) {
            Path path = Path.of(library).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new NoSuchFileException("Provide an installed ggdist 3.3.3 library with --ggdist-lib");
            library = path.toString();
        }
        String executable = opts.getOrDefault("rscript",System.getenv().getOrDefault("GGDIST_RSCRIPT","Rscript"));
        if (executable.contains("/") || executable.contains("\\")) executable = Path.of(executable).toAbsolutePath().normalize().toString();
        String stat = opts.getOrDefault("stat","histogram");
        if (!Set.of("histogram","eye","swarm").contains(stat))
            throw new IllegalArgumentException("--stat expects histogram, eye or swarm");
        boolean dots = stat.equals("swarm");
        if (dots && opts.containsKey("widths")) throw new IllegalArgumentException("geom_dots has no intervals. Remove --widths");
        if (!dots && List.of("alpha","color").stream().anyMatch(opts::containsKey))
            throw new IllegalArgumentException("--alpha and --color apply to --stat swarm");
        double plotWidth = FollowupSupport.number(opts,"plot-width",7);
        double plotHeight = FollowupSupport.number(opts,"plot-height",5);
        if (plotWidth <= 0 || plotHeight <= 0 || plotWidth > 200 || plotHeight > 200)
            throw new IllegalArgumentException("Plot dimensions must be positive and at most 200 inches");
        double axisLow = opts.containsKey("limit-lower") ? FollowupSupport.number(opts,"limit-lower",0) : Double.NEGATIVE_INFINITY;
        double axisHigh = opts.containsKey("limit-upper") ? FollowupSupport.number(opts,"limit-upper",0) : Double.POSITIVE_INFINITY;
        if (axisLow >= axisHigh) throw new IllegalArgumentException("Axis lower limit must be below the upper limit");
        String widths = opts.getOrDefault("widths","0.66,0.95");
        int nWidths = widthCount(widths);
        if (opts.containsKey("bin-width") && (!stat.equals("histogram") || FollowupSupport.number(opts,"bin-width",1) <= 0))
            throw new IllegalArgumentException("--bin-width requires a positive histogram bin width");
        double low = opts.containsKey("lower") ? FollowupSupport.number(opts,"lower",0) : Double.NEGATIVE_INFINITY;
        double high = opts.containsKey("upper") ? FollowupSupport.number(opts,"upper",0) : Double.POSITIVE_INFINITY;
        if (low > high) throw new IllegalArgumentException("--lower exceeds --upper");

        Path worker = dir.resolve("original.R");
        try (var source = GgdistOriginal.class.getResourceAsStream("/org/jlinalg/cli/ggdist/original.R")) {
            if (source == null) throw new IOException("Reinstall OmicsMatic with the ggdist worker");
            Files.copy(source,worker);
        }
        var command = new ArrayList<>(List.of(executable,"--vanilla",worker.toString(),
                "input",input.toString(),"library",library,"value",opts.getOrDefault("value","value"),
                "group",opts.getOrDefault("group",""),"scale",choice(opts,"scale","identity","log10"),
                "widths",widths,"lower",opts.getOrDefault("lower",""),"upper",opts.getOrDefault("upper",""),
                "stat",stat,"bin",opts.getOrDefault("bin-width",""),
                "alpha",opts.getOrDefault("alpha",""),"colour",opts.getOrDefault("color",""),
                "axis_lower",opts.getOrDefault("limit-lower",""),"axis_upper",opts.getOrDefault("limit-upper",""),
                "plot_width",Double.toString(plotWidth),"plot_height",Double.toString(plotHeight),
                "side",opts.getOrDefault("side",stat.equals("eye") ? "both" : "top"),
                "orientation",choice(opts,"orientation","horizontal","vertical")));
        choice(opts,"side","top","both");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",600,1,86400);
        String digest = FollowupSupport.hash(input);
        Path log = dir.resolve("original.log");
        Process process;
        try {
            process = new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Rscript could not start. Install R and ggdist 3.3.3 or configure --rscript");
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("ggdist timed out. Increase --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
            Files.deleteIfExists(worker);
        }
        String message;
        try (var lines = Files.lines(log)) { message = String.join(" ",lines.limit(30).toList()); }
        if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(message);
        if (process.exitValue() != 0) throw new IOException("Original ggdist failed. " + message);
        Map<String,String> runtime = verifyProducts(dir,dots ? 0 : nWidths);
        if (!message.isBlank()) warnings.add("Original R runtime: " + message);
        if (!digest.equals(FollowupSupport.hash(input))) throw new IOException("The input changed during plotting");
        manifest.put("input_sha256",digest);
        manifest.put("original_runtime",runtime);
        manifest.put("statistic",stat);
    }

    static Map<String,String> verifyProducts(Path dir, int widths) throws IOException {
        Map<String,String> runtime = new LinkedHashMap<>();
        Path record = dir.resolve("runtime.tsv");
        if (!Files.isRegularFile(record)) throw new IOException("Missing original runtime.tsv");
        try (var reader = Files.newBufferedReader(record)) {
            if (!"key\tvalue".equals(reader.readLine())) throw new IOException("Invalid original runtime table header");
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length != 2 || runtime.putIfAbsent(fields[0],fields[1]) != null) throw new IOException("Invalid runtime table row");
            }
        }
        if (!"3.3.3".equals(runtime.get("ggdist"))) throw new IOException("The output does not identify ggdist 3.3.3");
        if (widths == 0) {
            long rows = Long.parseLong(runtime.get("dot_rows"));
            if (rows < 1 || rows != Long.parseLong(runtime.get("observations")) || rows != Long.parseLong(runtime.get("layer_rows")))
                throw new IOException("Incomplete reported swarm counts");
            checkSwarmTable(dir.resolve("dots.tsv"),"group\tx_npc\ty_npc\tposition\tbaseline_npc\tshape\tfontsize_pt\tcolour",rows);
            checkSwarmTable(dir.resolve("panel.tsv"),"width_in\theight_in\txmin\txmax\tymin\tymax\tbinwidth_npc\tbinwidth_scale",1);
            checkSwarmTable(dir.resolve("layer.tsv"),"group\tposition\talpha\tcolour",rows);
            checkPdf(dir);
            return runtime;
        }
        long expected = Math.multiplyExact(Long.parseLong(runtime.get("groups")),widths);
        if (expected < 1 || Long.parseLong(runtime.get("interval_rows")) != expected ||
                Long.parseLong(runtime.get("observations")) < Long.parseLong(runtime.get("groups")))
            throw new IOException("Incomplete reported original group counts");
        Path intervals = dir.resolve("intervals.tsv");
        if (!Files.isRegularFile(intervals)) throw new IOException("Missing intervals.tsv");
        try (var rows = Files.newBufferedReader(intervals)) {
            if (!"group\twidth\tmedian\tlower\tupper".equals(rows.readLine())) throw new IOException("Unexpected interval table header");
            Set<List<String>> seen = new HashSet<>();
            for (String row; (row = rows.readLine()) != null;) {
                String[] f = row.split("\t",-1);
                if (f.length != 5 || f[0].isEmpty() || !seen.add(List.of(f[0],f[1]))) throw new IOException("Invalid or duplicate interval row");
                double width = Double.parseDouble(f[1]), median = Double.parseDouble(f[2]);
                double lower = Double.parseDouble(f[3]), upper = Double.parseDouble(f[4]);
                if (!(width > 0 && width <= 1 && Double.isFinite(lower) && Double.isFinite(upper) && lower <= median && median <= upper))
                    throw new IOException("Invalid ggdist median or interval endpoints");
            }
            if (seen.size() != expected) throw new IOException("Original ggdist interval count differs");
        }
        Path layer = dir.resolve("layer.tsv");
        if (!Files.isRegularFile(layer)) throw new IOException("Missing layer.tsv");
        try (var reader = Files.newBufferedReader(layer)) {
            if (!"group\tdatatype\tposition\tpdf\tcdf\tthickness\twidth\tlower\tupper\tn".equals(reader.readLine()) ||
                    reader.lines().count() != Long.parseLong(runtime.get("layer_rows")) ||
                    Long.parseLong(runtime.get("layer_rows")) <= expected) throw new IOException("Incomplete ggdist layer");
        }
        checkPdf(dir);
        return runtime;
    }

    private static void checkSwarmTable(Path path, String header, long expected) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException("Missing " + path.getFileName());
        try (var reader = Files.newBufferedReader(path)) {
            if (!header.equals(reader.readLine())) throw new IOException("Invalid header in " + path.getFileName());
            int count = header.split("\t").length;
            long rows = 0;
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length != count) throw new IOException("Invalid column count in " + path.getFileName());
                if (header.startsWith("group\tx_npc")) {
                    for (int i = 1; i <= 6; i++) {
                        if (!Double.isFinite(Double.parseDouble(fields[i]))) throw new IOException("Nonfinite swarm coordinate");
                    }
                    if (fields[0].isEmpty() || fields[7].isEmpty() || !fields[5].equals("16"))
                        throw new IOException("Incomplete swarm group, colour or shape");
                } else if (header.startsWith("width_in")) {
                    for (String f : fields) if (!Double.isFinite(Double.parseDouble(f))) throw new IOException("Invalid panel geometry");
                    if (Double.parseDouble(fields[0]) <= 0 || Double.parseDouble(fields[1]) <= 0)
                        throw new IOException("Invalid panel dimensions");
                }
                rows++;
            }
            if (rows != expected) throw new IOException("Incomplete " + path.getFileName());
        }
    }

    private static void checkPdf(Path dir) throws IOException {
        Path pdf = dir.resolve("plot.pdf");
        if (!Files.isRegularFile(pdf) || Files.size(pdf) < 64) throw new IOException("Missing original plot PDF");
        try (var stream = Files.newInputStream(pdf)) {
            if (!new String(stream.readNBytes(5),java.nio.charset.StandardCharsets.US_ASCII).equals("%PDF-"))
                throw new IOException("Invalid original plot PDF");
        }
    }
}
