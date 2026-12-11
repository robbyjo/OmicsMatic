/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Pooled-control depth normalization for the fractional copy-number workflow. */
final class BionanoCoverage {
    private BionanoCoverage() { }
    static final String HELP = """
            bionano normalize-coverage --input query_r.cmap --controls control-paths.txt --out NEW
            Give one control CMAP per line, relative to the list or absolute, aligned to the same reference and enzyme.
            labels.tsv gives the pooled control depth, its ratio to the median across labels, and query depth
            divided by this ratio. Missing or zero denominators are reported. Map-end records are skipped.
            This is the normalization stage preceding segmentation and copy-number inference.
            """;

    private record Key(String contig, long site, long channel) { }
    private static final class Label {
        final int index;
        final double position, length, query;
        double pooled;
        Label(int index, double position, double length, double query) {
            this.index = index; this.position = position; this.length = length; this.query = query;
        }
    }

    private static BionanoTable open(Path path) throws IOException {
        return new BionanoTable(path,"CMapId","ContigLength","SiteID","LabelChannel","Position","Coverage");
    }
    private static Key key(BionanoTable row) throws IOException {
        String contig = row.value("CMapId");
        long site = row.integer("SiteID"), channel = row.integer("LabelChannel");
        if (contig.isBlank() || site < 1 || channel < 0) throw row.error("invalid map, site or channel");
        return new Key(contig,site,channel);
    }
    private static double coordinate(BionanoTable row, String name) throws IOException {
        double x = row.nonnegative(name);
        if (!Double.isFinite(x)) throw row.error("missing " + name);
        return x;
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path query = Path.of(FollowupSupport.required(options,"input"));
        Path controlList = Path.of(FollowupSupport.required(options,"controls")).toAbsolutePath().normalize();
        var labels = new LinkedHashMap<Key,Label>();
        try (var row = open(query)) {
            while (row.next()) {
                Key k = key(row);
                if (k.channel == 0) continue;
                var label = new Label(labels.size(),coordinate(row,"Position"),coordinate(row,"ContigLength"),row.nonnegative("Coverage"));
                if (label.position > label.length || labels.putIfAbsent(k,label) != null)
                    throw row.error("invalid position or duplicate reference site " + k);
            }
        }
        if (labels.isEmpty()) throw new IOException("query contains no labeled sites");
        Map<String,String> controls = new LinkedHashMap<>();
        Set<String> hashes = new HashSet<>();
        hashes.add(FollowupSupport.hash(query));
        String controlsHash = FollowupSupport.hash(controlList);
        for (String entry : Files.readAllLines(controlList)) {
            if (entry.isBlank() || entry.stripLeading().startsWith("#")) continue;
            Path control = controlList.getParent().resolve(entry.trim()).normalize();
            String hash = FollowupSupport.hash(control);
            if (!hashes.add(hash)) throw new IOException("duplicate input or query used as a control: " + control);
            controls.put(control.toString(),hash);
            accumulate(control,labels);
        }
        if (controls.isEmpty()) throw new IOException("the control list contains no files");
        double[] finite = labels.values().stream().mapToDouble(label -> label.pooled).filter(Double::isFinite).sorted().toArray();
        if (finite.length == 0) throw new IOException("no sites have complete pooled control coverage");
        int middle = finite.length / 2;
        double median = finite.length % 2 == 1 ? finite[middle] : finite[middle - 1] + (finite[middle] - finite[middle - 1]) / 2;
        if (median <= 0) throw new IOException("median pooled coverage is zero; check reference and control depth");
        long missing = 0;
        try (var out = VariantScoreAnalysis.output(dir,"labels.tsv","CMapId","SiteID","LabelChannel","Position","Coverage",
                "pooled_control_depth","relative_control_depth","normalized_query_depth","status")) {
            for (var entry : labels.entrySet()) {
                Key k = entry.getKey();
                Label l = entry.getValue();
                double relative = l.pooled / median;
                String status = !Double.isFinite(relative) ? "missing-control" : relative == 0 ? "zero-control" :
                        Double.isNaN(l.query) ? "missing-query" : "ok";
                double normalized = status.equals("ok") ? l.query / relative : Double.NaN;
                if (status.equals("ok") && !Double.isFinite(normalized)) throw new IOException("normalized depth overflow for " + k);
                if (!status.equals("ok")) missing++;
                out.printRecord(k.contig,k.site,k.channel,l.position,value(l.query),value(l.pooled),value(relative),value(normalized),status);
            }
        }
        manifest.put("control_list_sha256",controlsHash);
        manifest.put("control_file_sha256",controls);
        manifest.put("labeled_sites",labels.size());
        manifest.put("sites_with_complete_control_depth",finite.length);
        manifest.put("median_pooled_control_depth",median);
        if (missing > 0) warnings.add(missing + " sites have undefined normalized depth. Review the status column and control coverage.");
    }

    private static String value(double x) { return Double.isFinite(x) ? Double.toString(x) : "NA"; }

    private static void accumulate(Path control, Map<Key,Label> labels) throws IOException {
        var seen = new BitSet(labels.size());
        try (var row = open(control)) {
            while (row.next()) {
                Key k = key(row);
                if (k.channel == 0) continue;
                Label label = labels.get(k);
                if (label == null || label.position != coordinate(row,"Position") || label.length != coordinate(row,"ContigLength"))
                    throw row.error("reference label differs from query at " + k);
                if (seen.get(label.index)) throw row.error("duplicate control site " + k);
                seen.set(label.index);
                label.pooled += row.nonnegative("Coverage");
                if (Double.isInfinite(label.pooled)) throw row.error("pooled control depth overflow");
            }
        }
        if (seen.cardinality() != labels.size())
            throw new IOException(control + " provides " + seen.cardinality() + " of " + labels.size() + " query labels; check the reference and enzyme");
    }
}
