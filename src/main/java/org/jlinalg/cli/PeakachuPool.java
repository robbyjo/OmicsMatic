/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

final class PeakachuPool {
    static final String HELP = """
            peakachu pool --scores SCORED.bedpe --out NEW [--resolution BP] [--threshold P]
              Pool scored cis pixels with the Peakachu 2.3 anchor and density rules.
              Supply BEDPE coordinates, probability and contact signal in columns 1–8.
              Defaults are 10000 bp and an inclusive probability threshold of 0.9.
              Use the resolution of the input contact map. Output: loops.bedpe.
            """;
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private PeakachuPool() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help", "-h", "--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("scores", "out", "resolution", "threshold"));
            return VariantScoreAnalysis.execute("peakachu", "pool", options, out, err, (dir, meta, warnings) -> {
                Path input = Path.of(FollowupSupport.required(options, "scores"));
                int resolution = FollowupSupport.integer(options, "resolution", 10000, 1, Integer.MAX_VALUE);
                double threshold = Double.parseDouble(options.getOrDefault("threshold", "0.9"));
                if (!Double.isFinite(threshold) || threshold < 0 || threshold > 1)
                    throw new IOException("Choose a finite probability threshold between zero and one");
                String hash = FollowupSupport.hash(input);
                Map<String, Map<PeakachuPooling.Pixel, PeakachuPooling.Score>> chroms = new LinkedHashMap<>();
                long read = 0;
                long duplicate = 0;
                long passing = 0;
                try (var reader = FollowupSupport.textReader(input)) {
                    String line;
                    while ((line = reader.readLine()) != null) {
                        read++;
                        String[] f = SPACE.split(line.strip(), 9);
                        if (f.length < 8 || !f[0].equals(f[3]))
                            throw new IOException("Expected eight cis BEDPE score fields on line " + read);
                        long first = Long.parseLong(f[1]);
                        long second = Long.parseLong(f[4]);
                        if (first < 0 || second < 0 || Long.parseLong(f[2]) <= first || Long.parseLong(f[5]) <= second)
                            throw new IOException("Invalid BEDPE interval on line " + read);
                        long x = first / resolution;
                        long y = second / resolution;
                        if (Math.max(x, y) > Integer.MAX_VALUE - 4)
                            throw new IOException("Bin index exceeds the supported range on line " + read);
                        double probability = Double.parseDouble(f[6]);
                        double signal = Double.parseDouble(f[7]);
                        if (!Double.isFinite(probability) || probability < 0 || probability > 1 || !Double.isFinite(signal))
                            throw new IOException("Invalid probability or contact signal on line " + read);
                        if (probability < threshold) continue;
                        passing++;
                        var bins = chroms.computeIfAbsent(f[0], ignored -> new LinkedHashMap<>());
                        var pixel = new PeakachuPooling.Pixel((int) x, (int) y);
                        if (bins.put(pixel, new PeakachuPooling.Score(probability, signal)) != null) duplicate++;
                    }
                }
                if (!hash.equals(FollowupSupport.hash(input))) throw new IOException("Score input changed during the run");
                long calls = 0;
                try (var writer = Files.newBufferedWriter(dir.resolve("loops.bedpe"), StandardCharsets.UTF_8)) {
                    for (var chromosome : chroms.entrySet()) {
                        var bins = chromosome.getValue();
                        for (var p : PeakachuPooling.pool(bins)) {
                            long start1 = (long) p.x() * resolution;
                            long start2 = (long) p.y() * resolution;
                            var score = bins.get(p);
                            String chrom = chromosome.getKey();
                            writer.write(String.join("\t", chrom, Long.toString(start1), Long.toString(start1 + resolution),
                                    chrom, Long.toString(start2), Long.toString(start2 + resolution),
                                    Double.toString(score.probability()), Double.toString(score.signal())));
                            writer.write('\n');
                            calls++;
                        }
                    }
                }
                meta.put("scores_sha256", hash);
                meta.put("resolution_bp", resolution);
                meta.put("probability_threshold", threshold);
                meta.put("score_rows", read);
                meta.put("passing_rows", passing);
                meta.put("duplicate_passing_bins", duplicate);
                meta.put("pooled_calls", calls);
                if (duplicate > 0) warnings.add("Multiple passing rows mapped to the same pixel. The last passing score and signal were used.");
                if (calls == 0) warnings.add("No loops remained after pooling. Inspect the input resolution, scores, threshold and number of first-pass representatives.");
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See peakachu pool --help.");
            return 2;
        }
    }
}
