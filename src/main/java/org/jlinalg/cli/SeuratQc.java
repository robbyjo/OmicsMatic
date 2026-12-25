/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SeuratQcMatrix.Column;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Per-sample, single-layer RNA QC with two explicit spike-in denominators. */
final class SeuratQc {
    private SeuratQc() {}

    private static final Set<String> OPTIONS = Set.of("samples", "profile", "min-features", "min-counts",
            "max-counts", "max-percent-mt", "mito-prefix", "spike-ins", "out");
    private record Rules(int features, long min, long max, double mt, String prefix, boolean exclude) {}
    private record Sample(String id, Pin matrix, Pin genes, Pin cells) {}
    private record Stats(long count, int features, double percent, String reason) {
        boolean keep() { return reason.equals("PASS"); }
        Object value() { return Double.isFinite(percent) ? percent : "NA"; }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        var options = FollowupSupport.options(args, OPTIONS);
        return VariantScoreAnalysis.execute("seurat-groups", "qc", options, out, err,
                (dir, manifest, warnings) -> filter(options, dir, manifest, warnings));
    }

    private static Rules rules(Map<String,String> o) throws IOException {
        String policy = FollowupSupport.required(o, "spike-ins");
        if (!policy.equals("exclude") && !policy.equals("include"))
            throw new IOException("Explicitly choose --spike-ins include or exclude for ERCC- features");
        String prefix = o.getOrDefault("mito-prefix", "MT-");
        if (prefix.isBlank() || !prefix.equals(prefix.strip())) throw new IOException("Supply a literal mitochondrial prefix");
        if (o.containsKey("profile")) {
            if (!o.get("profile").equals("r053") || !Collections.disjoint(o.keySet(),
                    List.of("min-features", "min-counts", "max-counts", "max-percent-mt")))
                throw new IOException("Use --profile r053 alone or specify all four cutoffs without a profile");
            return new Rules(300, 50000, 750000, 10, prefix, policy.equals("exclude"));
        }
        int minFeatures = Integer.parseInt(FollowupSupport.required(o,"min-features"));
        long min = Long.parseLong(FollowupSupport.required(o,"min-counts"));
        long max = Long.parseLong(FollowupSupport.required(o,"max-counts"));
        double mt = Double.parseDouble(FollowupSupport.required(o,"max-percent-mt"));
        if (minFeatures < 0 || min < 0 || max < min || max > 9007199254740991L
                || !Double.isFinite(mt) || mt < 0 || mt > 100)
            throw new IOException("Use nonnegative thresholds, ordered count bounds and 0 to 100 for --max-percent-mt");
        return new Rules(minFeatures, min, max, mt, prefix, policy.equals("exclude"));
    }

    private static List<Sample> samples(Pin list, Map<String,Pin> pins) throws IOException {
        List<Sample> result = new ArrayList<>();
        Set<String> seen = new TreeSet<>(String.CASE_INSENSITIVE_ORDER);
        try (var reader = FollowupSupport.textReader(list.path())) {
            String header = reader.readLine();
            boolean sparse = "dataset\tfile\tgenes\tcells".equals(header);
            if (!sparse && !"dataset\tfile".equals(header))
                throw new IOException("Use dataset,file for dense or dataset,file,genes,cells for Matrix Market, tab-separated");
            for (String line; (line=reader.readLine())!=null;) {
                String[] f = line.split("\t", -1);
                if (f.length != (sparse ? 4 : 2) || !f[0].matches("[A-Za-z0-9][A-Za-z0-9_-]{0,127}")
                        || f[0].matches("(?i)CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9]") || !seen.add(f[0]))
                    throw new IOException("Use distinct, portable dataset IDs and complete rows. Check line " + (result.size()+2));
                Pin[] file = new Pin[4];
                for (int i=1; i<f.length; i++) {
                    if (f[i].isBlank()) throw new IOException("Missing file name for " + f[0]);
                    file[i] = Pin.read(list.path().resolveSibling(f[i]).normalize());
                    pins.put(f[0] + "." + header.split("\t")[i], file[i]);
                }
                result.add(new Sample(f[0], file[1], file[2], file[3]));
            }
        }
        if (result.isEmpty()) throw new IOException("Supply at least one dataset");
        return result;
    }

    private static Stats stats(Column cell, boolean exclude, Rules rules) {
        long n = cell.total - (exclude ? cell.spikeCount : 0);
        int features = cell.size - (exclude ? cell.spikes : 0);
        // Follow PercentageFeatureSet's operation order. Do not round before applying limits.
        double mt = n == 0 ? Double.NaN : cell.mitochondrial / (double)n * 100;
        List<String> failures = new ArrayList<>();
        if (n == 0) failures.add("ZERO_DEPTH");
        if (features < rules.features) failures.add("LOW_FEATURES");
        if (n < rules.min) failures.add("LOW_COUNTS");
        if (n > rules.max) failures.add("HIGH_COUNTS");
        if (mt > rules.mt) failures.add("HIGH_MT");
        return new Stats(n, features, mt, failures.isEmpty() ? "PASS" : String.join("|", failures));
    }

    private static void filter(Map<String,String> o, Path dir, Map<String,Object> manifest,
                               List<String> warnings) throws IOException {
        Rules r = rules(o);
        Pin list = AnalysisFileSupport.input(o,"samples");
        Map<String,Pin> pins = new LinkedHashMap<>();
        pins.put("samples", list);
        List<Sample> samples = samples(list,pins);
        Map<String,String> hashes = new LinkedHashMap<>();
        pins.forEach((k,v) -> hashes.put(k, v.sha256()));
        manifest.put("input_sha256", hashes);
        manifest.put("qc_limits", Map.of("min_features",r.features,"min_counts",r.min,
                "max_counts",r.max,"max_percent_mt",r.mt,"inclusive",true));
        manifest.put("mitochondrial_prefix", r.prefix);
        manifest.put("spike_ins", o.get("spike-ins"));
        warnings.add("Check the count layer and mitochondrial prefix " + r.prefix
                + ". Inspect cell-qc.tsv before normalization. Select cells by dataset and barcode together.");
        if (o.containsKey("profile"))
            warnings.add("R053 defines cutoffs but does not specify ERCC handling or mitochondrial labels. "
                    + "GSE260657 reports human samples and a conflicting mouse assembly. Confirm annotation before interpretation.");
        long input = 0, retained = 0, switches = 0, zero = 0;
        try (var cells = output(dir,"cell-qc.tsv","dataset","cell","nCount_RNA","nFeature_RNA","percent.mt",
                "keep","reason","changed","mt_counts","ercc_counts","ercc_features","include_count",
                "include_features","include_percent_mt","include_reason","exclude_count","exclude_features",
                "exclude_percent_mt","exclude_reason");
             var summary = output(dir,"sample-qc.tsv","dataset","features","mt_features","ercc_features",
                "cells","retained","include_retained","exclude_retained","changed");
             var filtered = output(dir,"retained.tsv","dataset","file","genes","cells")) {
            for (Sample sample : samples) {
                String id = sample.id;
                var matrix = new SeuratQcMatrix(r.prefix);
                try {
                    if (sample.genes == null) matrix.dense(sample.matrix);
                    else SeuratQcSparse.read(sample.matrix,sample.genes,sample.cells,matrix);
                } catch (IOException ex) {
                    if (ex instanceof NoSuchFileException || ex instanceof VariantScoreAnalysis.Unavailable) throw ex;
                    throw new IOException(id + ". " + ex.getMessage(),ex);
                }
                if (matrix.genes.isEmpty() || matrix.cells.isEmpty()) throw new IOException("Empty dataset " + id);
                if (matrix.mtGenes == 0) warnings.add(id + " has no matching mitochondrial symbols. "
                        + "Positive-depth percentages are zero. Check --mito-prefix and the feature names.");
                List<Column> kept = new ArrayList<>();
                int includeN = 0, excludeN = 0, changed = 0;
                for (Column col : matrix.cells) {
                    Stats with = stats(col,false,r), without = stats(col,true,r);
                    Stats s = r.exclude ? without : with;
                    boolean differs = with.keep()!=without.keep();
                    if (with.keep()) includeN++;
                    if (without.keep()) excludeN++;
                    if (differs) changed++;
                    if (s.keep()) kept.add(col);
                    if (s.count == 0) zero++;
                    cells.printRecord(id,col.name,s.count,s.features,s.value(),s.keep(),s.reason,differs,
                            col.mitochondrial,col.spikeCount,col.spikes,with.count,with.features,with.value(),
                            with.reason,without.count,without.features,without.value(),without.reason);
                }
                summary.printRecord(id,matrix.genes.size(),matrix.mtGenes,matrix.spikeGenes,matrix.cells.size(),
                        kept.size(),includeN,excludeN,changed);
                if (kept.isEmpty()) warnings.add("No cells retained for " + id
                        + ". No matrix exported. Review thresholds, feature names and input depth.");
                else {
                    matrix.write(dir.resolve(id),kept,r.exclude);
                    filtered.printRecord(id,id+"/matrix.mtx",id+"/genes.tsv",id+"/cells.tsv");
                }
                input += matrix.cells.size();
                retained += kept.size();
                switches += changed;
            }
        }
        if (switches > 0) warnings.add(switches + " retention decisions change when ERCC- rows are removed. "
                + "Inspect changed=true and both reason columns. Confirm the spike-in policy before using retained.tsv.");
        if (zero > 0) warnings.add(zero + " cells have zero selected counts. Mitochondrial percentages are NA. Check depth.");
        manifest.put("input_cells",input);
        manifest.put("retained_cells",retained);
        manifest.put("changed_cells",switches);
        for (Pin pin : pins.values()) {
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256()))
                throw new IOException("Input changed during QC. Restore " + pin.path());
        }
    }
}
