/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.BigWigMeans;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Public native BigWig query and unstranded LaDDR coverage entry point. */
public final class PyBigWigCli {
    private PyBigWigCli() {}
    private static final String HELP = """
        pybigwig stats --track SIGNAL.bw --bins BED --out NEW.tsv [--mode auto|exact]
        pybigwig windows --track SIGNAL.bw --sizes CHROM.sizes --width 500 --step 50 --out NEW.tsv [--mode auto|exact]
        pybigwig laddr --manifest SAMPLES.tsv --bins BED4 --out NEW.tsv [--median-depth NUMBER]
        BED intervals use zero-based, half-open coordinates. BED and sizes may be gzip compressed.
        stats preserves the input order. windows emits only full windows on the supplied chromosomes.
        auto uses pyBigWig's default zoom selection. exact averages represented bases. Uncovered means are NA.
        The unstranded LaDDR v1.0.0 manifest has a sample<TAB>path header. Relative paths resolve beside it.
        BED4 names end in _relativeStart_relativeEnd. Matrix rows sort by gene and relative midpoint.
        Output is log2(depth-scaled mean + 8). For cohorts above 1,024 samples supply the original median.
        All operations use local files. Choose a new output filename in an existing writable directory.
        """;
    private record Bin(String chromosome, long start, long end) {}
    private record GeneBin(String gene, long midpoint, Bin bin) {}
    private record Sample(String name, Path path, double depth) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        Path temporary = null;
        try {
            if (args.length == 1 && args[0].equals("--help")) { out.print(HELP); return 0; }
            require(args.length >= 3 && args.length % 2 == 1, "Choose stats, windows or laddr. See pybigwig --help.");
            Set<String> allowed = switch (args[0]) {
                case "stats" -> Set.of("--track", "--bins", "--mode", "--out");
                case "windows" -> Set.of("--track", "--sizes", "--width", "--step", "--mode", "--out");
                case "laddr" -> Set.of("--bins", "--manifest", "--median-depth", "--out");
                default -> throw new IOException("Unknown pybigwig operation");
            };
            Map<String,String> options = new HashMap<>();
            for (int i=1; i < args.length; i+=2) {
                require(allowed.contains(args[i]) && !args[i+1].isBlank() && options.putIfAbsent(args[i], args[i+1]) == null,
                    "Unknown, empty or repeated option " + args[i]);
            }
            for (String key : allowed) {
                if (!key.equals("--mode") && !key.equals("--median-depth")) require(options.containsKey(key), "Missing " + key);
            }
            Path target = Path.of(options.get("--out")).toAbsolutePath().normalize();
            require(!Files.exists(target, LinkOption.NOFOLLOW_LINKS), "Output already exists: " + target);
            temporary = Files.createTempFile(target.getParent(), ".pybigwig-", ".tmp");
            long missing;
            try (BufferedWriter writer = Files.newBufferedWriter(temporary, UTF_8)) {
                missing = args[0].equals("laddr") ? matrix(options, writer, err) : means(args[0], options, writer);
            }
            // Atomic no-replace publication, including concurrent invocations targeting the same filename.
            Files.createLink(target, temporary);
            if (missing > 0) err.println("WARNING: " + missing + " uncovered means " +
                (args[0].equals("laddr") ? "received LaDDR's zero before scaling and log2." : "are NA. Check the track and reference coordinates."));
            out.println("Wrote " + target);
            return 0;
        } catch (Exception failure) {
            err.println("ERROR: " + failure.getMessage() + "\nCheck the track, input coordinates, sample manifest and output directory. See pybigwig --help.");
            return 2;
        } finally {
            if (temporary != null) try { Files.deleteIfExists(temporary); }
                catch (IOException failure) { err.println("WARNING: Remove the temporary output " + temporary); }
        }
    }

    private static BufferedReader textFile(Path path) throws IOException {
        InputStream input = Files.newInputStream(path);
        try {
            if (path.toString().endsWith(".gz")) input = new GZIPInputStream(input);
            return new BufferedReader(new InputStreamReader(input, UTF_8.newDecoder()));
        } catch (IOException failure) { input.close(); throw failure; }
    }

    private static Bin bin(String[] fields) throws IOException {
        require(fields.length >= 3, "BED requires chromosome, start and end");
        return new Bin(fields[0], Long.parseLong(fields[1]), Long.parseLong(fields[2]));
    }

    private static long means(String operation, Map<String,String> options, BufferedWriter writer) throws IOException {
        boolean windows = operation.equals("windows");
        String mode = options.getOrDefault("--mode","auto");
        require(mode.equals("auto") || mode.equals("exact"), "Choose --mode auto or exact");
        long width = windows ? Integer.parseInt(options.get("--width")) : 1;
        long step = windows ? Integer.parseInt(options.get("--step")) : 1;
        require(width > 0 && step > 0, "Window width and step must be positive");
        long missing = 0, rows = 0;
        Set<String> seen = new HashSet<>();
        try (var track = new BigWigMeans(Path.of(options.get("--track")));
             var input = textFile(Path.of(options.get(windows ? "--sizes" : "--bins")))) {
            writer.write("chrom\tstart\tend\tmean\n");
            for (String line; (line=input.readLine()) != null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t",-1);
                if (windows) {
                    require(f.length == 2 && seen.add(f[0]), "Expected a unique chromosome and length per sizes row");
                    long size = Long.parseLong(f[1]);
                    require(Objects.equals(track.chromosomes().get(f[0]), size), "Chromosome length/name differs for " + f[0]);
                    for (long start = 0; start + width <= size; start += step) {
                        missing += writeMean(track, new Bin(f[0], start, start + width), mode, writer);
                        rows++;
                    }
                } else {
                    missing += writeMean(track, bin(f), mode, writer);
                    rows++;
                }
            }
        }
        require(rows > 0, "No complete windows or BED intervals to score");
        return missing;
    }

    private static int writeMean(BigWigMeans track, Bin bin, String mode, BufferedWriter writer) throws IOException {
        double mean = track.mean(bin.chromosome, bin.start, bin.end, mode.equals("exact"));
        writer.write(bin.chromosome + "\t" + bin.start + "\t" + bin.end + "\t" + (Double.isNaN(mean) ? "NA" : Double.toString(mean)) + "\n");
        return Double.isNaN(mean) ? 1 : 0;
    }

    private static List<GeneBin> geneBins(Path path) throws IOException {
        List<GeneBin> bins = new ArrayList<>();
        try (var reader = textFile(path)) {
            for (String line; (line=reader.readLine()) != null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                require(f.length >= 4, "LaDDR requires BED4 bin IDs");
                int last = f[3].lastIndexOf('_'), previous = f[3].lastIndexOf('_', last-1);
                require(previous > 0, "LaDDR bin ID requires gene_relativeStart_relativeEnd");
                long start = Integer.parseInt(f[3].substring(previous+1,last)), end = Integer.parseInt(f[3].substring(last+1));
                require(end > start, "Invalid relative bin span " + f[3]);
                bins.add(new GeneBin(f[3].substring(0,previous), start + (end-start)/2, bin(f)));
            }
        }
        bins.sort(Comparator.comparing(GeneBin::gene).thenComparingLong(GeneBin::midpoint));
        for (int i=1; i<bins.size(); i++) {
            GeneBin a = bins.get(i-1), b = bins.get(i);
            require(!a.gene.equals(b.gene) || a.midpoint != b.midpoint, "Repeated LaDDR gene and midpoint");
        }
        require(!bins.isEmpty(), "BED4 contains no bins");
        return bins;
    }

    private static List<Sample> samples(Path manifest) throws IOException {
        var samples = new ArrayList<Sample>();
        Set<String> seen = new HashSet<>();
        try (var reader = textFile(manifest)) {
            require("sample\tpath".equals(reader.readLine()), "Unstranded manifest header must be sample<TAB>path");
            for (String line; (line=reader.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                require(f.length == 2 && !f[0].isBlank() && !f[1].isBlank() && seen.add(f[0]), "Invalid or duplicate manifest sample");
                Path path = manifest.resolveSibling(f[1]);
                try (var track = new BigWigMeans(path)) {
                    double depth = track.headerDepth();
                    require(Double.isFinite(depth) && depth >= 0, "Invalid RNA coverage depth for " + f[0]);
                    samples.add(new Sample(f[0],path,depth));
                }
            }
        }
        require(!samples.isEmpty(), "Manifest contains no samples");
        return samples;
    }

    private static long matrix(Map<String,String> options, BufferedWriter writer, PrintStream err) throws IOException {
        List<Sample> samples = samples(Path.of(options.get("--manifest")).toAbsolutePath());
        List<GeneBin> bins = geneBins(Path.of(options.get("--bins")));
        double median;
        if (options.containsKey("--median-depth")) median = Double.parseDouble(options.get("--median-depth"));
        else {
            require(samples.size() <= 1024, "Supply --median-depth from the original LaDDR setup for cohorts above 1,024");
            double[] depths = samples.stream().mapToDouble(Sample::depth).sorted().toArray();
            median = .5 * depths[(depths.length-1)/2] + .5 * depths[depths.length/2];
        }
        require(Double.isFinite(median) && median > 0, "Median sample depth must be finite and positive");
        require((long)samples.size() * bins.size() <= 25_000_000, "Matrix exceeds 25 million cells. Split BED4 by gene into batches and keep the same sample manifest.");
        double[][] values = new double[samples.size()][bins.size()];
        long missing = 0;
        writer.write("gene_id\tpos");
        for (int s = 0; s < samples.size(); s++) {
            Sample sample = samples.get(s);
            writer.write("\t" + sample.name);
            double scale = sample.depth == 0 ? 1 : sample.depth / median;
            if (sample.depth == 0) err.println("WARNING: Zero depth in " + sample.name + ". LaDDR uses unit scaling. Check this sample.");
            try (var track = new BigWigMeans(sample.path)) {
                require(track.headerDepth() == sample.depth, "Sample depth changed while reading " + sample.name);
                for (int i=0; i<bins.size(); i++) {
                    Bin b = bins.get(i).bin;
                    double mean = track.mean(b.chromosome,b.start,b.end,true);
                    if (Double.isNaN(mean)) { mean=0; missing++; }
                    require(mean >= 0 && Double.isFinite(mean), "Invalid RNA coverage for " + sample.name);
                    values[s][i] = Math.log(mean / scale + 8) / Math.log(2);
                    require(Double.isFinite(values[s][i]), "Nonfinite transformed coverage for " + sample.name);
                }
            }
        }
        writer.write('\n');
        for (int i=0; i<bins.size(); i++) {
            writer.write(bins.get(i).gene + "\t" + bins.get(i).midpoint);
            for (double[] sample : values) writer.write("\t" + sample[i]);
            writer.write('\n');
        }
        return missing;
    }

    private static void require(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }
}
