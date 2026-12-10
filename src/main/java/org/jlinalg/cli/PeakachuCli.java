/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import io.jhdf.HdfFile;

final class PeakachuCli {
    static final String HELP = """
peakachu score-chromosome --map FILE[::/group] --chromosome chrN --forest MODEL.tsv[.gz] --out NEW
  --weight weight|raw|COLUMN    --resolution BP (defaults to Cooler bin size)
  --lower 6 --upper 300         Distance in bins. --minimum-prob 0.5 retains strictly higher scores.
  Use a symmetric-upper fixed-bin Cooler and a portable binary random forest from export_forest.py.
  Output scores.bedpe contains chromosome intervals, probability and the raw or balanced center signal.
  See docs/literature/peakachu/NATIVE.md for supported input, provenance and no-call diagnostics.
""";
    private static final Set<String> OPTIONS = Set.of("map", "chromosome", "forest", "out", "resolution",
            "weight", "lower", "upper", "minimum-prob");
    private static final Set<String> ORIGINAL = Set.of("score-original","pool-original","depth-original","train-original");

    private PeakachuCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            out.print(PeakachuPool.HELP);
            out.print(PeakachuOriginal.HELP);
            out.print(PeakachuStudyUnion.HELP);
            return 0;
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (args[0].equals("pool")) return PeakachuPool.run(rest, out, err);
        if (args[0].equals("study-union")) return PeakachuStudyUnion.run(rest, out, err);
        if (ORIGINAL.contains(args[0])) return PeakachuOriginal.run(args[0], rest, out, err);
        if (!args[0].equals("score-chromosome")) {
            err.println("FAIL2. Unknown operation. See peakachu --help.");
            return 2;
        }
        if (rest.length == 0 || rest.length == 1 && Set.of("help","-h","--help").contains(rest[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(rest, OPTIONS);
            return VariantScoreAnalysis.execute("peakachu", args[0], opts, out, err,
                    (dir, manifest, warnings) -> score(opts, dir, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See peakachu --help.");
            return 2;
        }
    }

    private static void score(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws Exception {
        String[] uri = FollowupSupport.required(opts, "map").split("::", -1);
        if (uri.length > 2 || uri[0].isBlank() || uri.length == 2 && !uri[1].startsWith("/"))
            throw new IOException("Use --map FILE or FILE::/group");
        Path file = Path.of(uri[0]), forestFile = Path.of(FollowupSupport.required(opts, "forest"));
        var before = Files.readAttributes(file, BasicFileAttributes.class);
        String fileHash = FollowupSupport.hash(file);
        String forestHash = FollowupSupport.hash(forestFile);
        var forest = PeakachuForest.read(forestFile);
        if (!forestHash.equals(FollowupSupport.hash(forestFile))) throw new IOException("Model changed during import");
        var name = FollowupSupport.required(opts, "chromosome");
        String weight = opts.getOrDefault("weight", "weight");
        if (Set.of("KR","VC","VC_SQRT").contains(weight))
            throw new IOException("This Cooler column has divisive weight semantics. Use score-original with its declared column");
        int lower = FollowupSupport.integer(opts, "lower", 6, 0, Integer.MAX_VALUE);
        int upper = FollowupSupport.integer(opts, "upper", 300, lower, Integer.MAX_VALUE);
        double minimum = FollowupSupport.number(opts, "minimum-prob", 0.5);
        if (!Double.isFinite(minimum) || minimum < 0 || minimum > 1)
            throw new IOException("--minimum-prob must be finite and within [0,1]");
        try (var hdf = new HdfFile(file.toFile())) {
            var cooler = new ScHiClusterCooler(hdf, uri.length == 1 ? "/" : uri[1]);
            if (!cooler.symmetricUpper) throw new IOException("Select symmetric-upper Cooler storage or use score-original");
            int res = FollowupSupport.integer(opts, "resolution", cooler.resolution, 1, Integer.MAX_VALUE);
            if (res != cooler.resolution) throw new IOException("--resolution disagrees with Cooler bin-size " + cooler.resolution);
            var chrom = cooler.chromosomes.stream().filter(c -> c.name().equals(name)).findFirst()
                    .orElseThrow(() -> new IOException("Chromosome absent from selected Cooler group: " + name));
            double[] weights = weight.equalsIgnoreCase("raw") ? null : cooler.binAnnotation(chrom, weight);
            var map = new PeakachuContact(chrom.bins(), cooler.cis(chrom), weights);
            var result = PeakachuScorer.score(map, forest, lower, upper, minimum);
            String label = "chr" + name.replaceFirst("^[chr]+", "");
            try (var scores = Files.newBufferedWriter(dir.resolve("scores.bedpe"))) {
                for (var hit : result.hits()) {
                    long a = (long) res * hit.row(), b = (long) res * hit.col();
                    FollowupSupport.row(scores, new String[]{label,""+a,""+(a+res),label,""+b,""+(b+res),
                            Double.toString(hit.probability()),Double.toString(hit.signal())});
                }
            }
            try (var diag = VariantScoreAnalysis.output(dir,"distance-expected.tsv","distance_bins","expected")) {
                for (int i = 0; i < result.expected().length; i++) diag.printRecord(i, result.expected()[i]);
            }
            manifest.put("input_sha256", Map.of("map",fileHash,"forest",forestHash));
            manifest.put("cooler_group", uri.length == 1 ? "/" : uri[1]);
            manifest.put("chromosome",name);
            manifest.put("resolution_bp",res);
            manifest.put("weight",weight);
            manifest.put("model_window_radius_bins",forest.width);
            manifest.put("lower_bins",lower);
            manifest.put("upper_bins",upper);
            manifest.put("minimum_probability",minimum);
            manifest.put("poisson_candidates",result.candidates());
            manifest.put("eligible_windows",result.windows());
            manifest.put("single_window_batches",result.singletonBatches());
            manifest.put("scored_pixels_retained",result.hits().size());
            if (result.singletonBatches() > 0) warnings.add("Peakachu 2.3 skips a batch with just one eligible window; "
                    + result.singletonBatches() + " such batches contributed no scores.");
            if (result.hits().isEmpty()) warnings.add("No pixels passed all filters. Check chromosome coverage, model resolution, "
                    + "minimum probability and distance bounds before pooling.");
        }
        var after = Files.readAttributes(file, BasicFileAttributes.class);
        if (before.size() != after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())
                || !Objects.equals(before.fileKey(), after.fileKey())) throw new IOException("Cooler file changed during scoring");
    }
}
