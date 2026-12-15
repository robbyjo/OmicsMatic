/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class ZcallGtc {
    private ZcallGtc() {}
    static final Set<String> OPTIONS = Set.of("gtc", "gtc-list", "manifest", "thresholds", "emit-intensities", "out");
    static final String HELP = """
            zcall call-gtc --gtc sample.gtc --manifest array.bpm.csv --thresholds cutoffs.tsv --out NEW
              For multiple samples supply --gtc-list PATHS with one file path per line, relative to the list.
              Use the array's zCall-format CSV with Name, Chromosome, Position and NormID in GTC marker order.
              Writes A/B-coded calls.ped, calls.map, rescued.tsv and per-sample.tsv. For an intensity table
              with one row per sample and marker, add --emit-intensities true.
            """;

    static String classify(double x, double y, double tx, double ty) {
        if (x < tx && y < ty) return "NC";
        if (x >= tx && y <= ty) return "AA";
        if (x < tx && y >= ty) return "BB";
        return "AB";
    }

    private static List<Path> samples(Map<String,String> opts) throws IOException {
        if (opts.containsKey("gtc") == opts.containsKey("gtc-list"))
            throw new IOException("Supply exactly one of --gtc and --gtc-list");
        if (opts.containsKey("gtc")) return List.of(Path.of(opts.get("gtc")));
        return GenomeStudioInputs.reports(Map.of("report-list", opts.get("gtc-list")));
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path csv = Path.of(FollowupSupport.required(opts, "manifest"));
        Path thresholds = Path.of(FollowupSupport.required(opts, "thresholds"));
        var cutoffs = ZcallCutoffs.load(thresholds, warnings);
        var assay = ZcallManifest.read(csv, cutoffs);
        var paths = samples(opts);
        boolean emit = switch (opts.getOrDefault("emit-intensities", "false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--emit-intensities accepts true or false");
        };
        var ids = new HashSet<String>();
        long noCalls = 0, rescuedCount = 0, missingCutoffs = 0;
        try (var map = Files.newBufferedWriter(dir.resolve("calls.map"));
             var ped = Files.newBufferedWriter(dir.resolve("calls.ped"));
             var audit = VariantScoreAnalysis.output(dir, "per-sample.tsv", "sample", "prior_called", "prior_nc",
                     "rescued", "low_signal", "unavailable_threshold", "remaining_nc", "gtc_sha256");
             var rescued = VariantScoreAnalysis.output(dir, "rescued.tsv", "marker", "sample", "prior_call", "zcall", "x", "y", "tx", "ty");
             var xy = emit ? VariantScoreAnalysis.output(dir, "intensities.tsv", "sample", "marker", "prior_call", "x", "y") : null) {
            for (var m : assay.markers()) map.write(m.chromosome()+"\t"+m.id()+"\t0\t"+m.position()+"\n");
            for (Path path : paths) {
                String file = path.getFileName().toString();
                int dot = file.indexOf('.');
                String id = ZcallReport.plinkId(dot < 0 ? file : file.substring(0, dot), "GTC sample");
                if (!ids.add(id)) throw new IOException("Duplicate GTC sample ID " + id + ". Use unique filenames before the first dot");
                var gtc = new ZcallGtcData(path, assay.markers().size(), assay.groups());
                int priorMissing = 0, recalled = 0, low = 0, undefined = 0;
                ped.write(ZcallCaller.pedigree(id));
                for (int i = 0; i < assay.markers().size(); i++) {
                    var m = assay.markers().get(i);
                    var gt = gtc.genotype(i);
                    var intensity = (emit || gt.equals("NC")) ? gtc.intensity(i, m.group()) : null;
                    if (xy != null) xy.printRecord(id, m.id(), gt, intensity.x(), intensity.y());
                    if (gt.equals("NC")) {
                        priorMissing++;
                        var t = cutoffs.inOrder.get(i);
                        if (t.available()) {
                            gt = classify(intensity.x(), intensity.y(), t.tx(), t.ty());
                            if (gt.equals("NC")) low++;
                            else {
                                recalled++;
                                rescued.printRecord(m.id(), id, "NC", gt, intensity.x(), intensity.y(), t.tx(), t.ty());
                            }
                        } else undefined++;
                    }
                    ZcallCaller.alleles(ped, gt);
                }
                ped.write('\n');
                audit.printRecord(id, assay.markers().size()-priorMissing, priorMissing, recalled, low, undefined,
                        priorMissing-recalled, FollowupSupport.hash(path));
                noCalls += priorMissing;
                rescuedCount += recalled;
                missingCutoffs += undefined;
            }
        }
        if (missingCutoffs != 0) warnings.add(missingCutoffs+" no-calls lacked paired thresholds. Supply calibrated cutoffs or retain these as missing.");
        manifest.put("manifest_sha256", FollowupSupport.hash(csv));
        manifest.put("threshold_sha256", FollowupSupport.hash(thresholds));
        manifest.put("markers", assay.markers().size());
        manifest.put("samples", ids.size());
        manifest.put("prior_no_calls", noCalls);
        manifest.put("rescued", rescuedCount);
        manifest.put("remaining_no_calls", noCalls-rescuedCount);
    }
}
