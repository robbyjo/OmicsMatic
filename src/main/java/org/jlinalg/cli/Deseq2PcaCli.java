/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.sequence.Deseq2Pca;

/** Sample PCA on a transformed assay, with DESeq2 feature selection and grouping. */
final class Deseq2PcaCli {
    private Deseq2PcaCli() {}

    private static final String HELP = """
            deseq2-normalize pca --matrix transformed.tsv --metadata samples.tsv --out NEW
                                 [--intgroup condition] [--ntop 500] [--pcs 1,2]
            Use a finite, transformed feature-by-sample matrix (gene, feature or feature_id)
            and sample or sample_id followed by metadata columns in exact sample order.
            Choose one or more comma-separated color fields and two distinct one-based PCs.
            Reads UTF-8 TSV or TSV.gz. Java only. Do not supply raw counts for this plot.
            Inspect pca.svg, scores.tsv, variance.tsv, loadings.tsv and WARNINGS.md.
            SKIP3 means restore a missing file. FAIL2 means correct the inputs or options.
            Always retry in a new directory. See docs/literature/deseq2-pca.md.
            """;
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private record Assay(List<String> samples, List<String> ids, double[][] genes) {}
    private record Metadata(List<String> fields, List<String[]> records, List<String> groups) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String[] local = Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var opts = FollowupSupport.options(local, Set.of("out","matrix","metadata","intgroup","ntop","pcs"));
            return VariantScoreAnalysis.execute("deseq2-normalize","pca",
                    Map.of("out", FollowupSupport.required(opts,"out")), out, err,
                    (dir, meta, warnings) -> analyze(opts,dir,meta,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See deseq2-normalize pca --help");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        int ntop = FollowupSupport.integer(opts,"ntop",500,2,Integer.MAX_VALUE);
        String[] pcs = opts.getOrDefault("pcs","1,2").split(",",-1);
        if (pcs.length != 2 || !pcs[0].matches("[1-9][0-9]{0,3}") || !pcs[1].matches("[1-9][0-9]{0,3}")
                || pcs[0].equals(pcs[1])) throw new IOException("Use two distinct one-based PCs such as --pcs 1,2");
        int x = Integer.parseInt(pcs[0]), y = Integer.parseInt(pcs[1]);
        List<String> fields = List.of(opts.getOrDefault("intgroup","condition").split(",",-1));
        unique(fields,"--intgroup fields");
        var pins = new LinkedHashMap<String,AnalysisFileSupport.Pin>();
        for (String key : List.of("matrix","metadata")) {
            if (!opts.containsKey(key)) throw new VariantScoreAnalysis.Unavailable("Supply --" + key + " FILE.tsv");
            var pin = AnalysisFileSupport.input(opts,key);
            pins.put(key,pin);
            meta.put(key+"_sha256",pin.sha256());
        }
        Assay assay = readAssay(pins.get("matrix").path());
        Metadata data = readMetadata(pins.get("metadata").path(),assay.samples,fields,warnings);
        var result = Deseq2Pca.fit(assay.genes,ntop,Math.max(x,y));
        var pca = result.pca();
        meta.put("engine","native-java");
        meta.put("reference","DESeq2 1.52.0 plotPCA");
        meta.put("ntop",ntop);
        meta.put("pcs",List.of(x,y));
        meta.put("intgroup",fields);
        meta.put("features",assay.ids.size());
        meta.put("selected",result.selected().length);
        meta.put("samples",assay.samples.size());
        meta.put("groups",new HashSet<>(data.groups).size());
        meta.put("zero_total_variance",pca.zeroTotalVariance());
        meta.put("non_unique_axes",pca.nonUniqueAxes());
        meta.put("ambiguous_sign",pca.ambiguousSign());
        warnings.add("EXPLORATORY PCA. Confirm the transformation and sample order. Metadata controls color only. "
                + "Keep raw counts for inference. Signs may differ from R. Inspect scores.tsv for overlapping points.");
        if (pca.zeroTotalVariance()) warnings.add("ZERO VARIANCE. All selected rows are flat. Variance fractions are "
                + "undefined. Check the assay before interpreting the plot.");
        if (pca.nonUniqueAxes()) warnings.add("NONUNIQUE AXES. A retained component has tied or zero singular value. "
                + "Compare distances over the complete tied subspace instead of individual directions.");
        if (pca.ambiguousSign()) warnings.add("SIGN TIE. Align component signs before comparing coordinates across runs.");
        write(dir,assay,data,result,x,y);
        for (var pin : pins.values()) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                throw new IOException("Changed input. Restore the original file " + pin.path());
            pin.check();
        }
    }

    private static void unique(List<String> names, String what) throws IOException {
        var seen = new HashSet<String>();
        for (String name : names) if (!valid(name) || !seen.add(name))
            throw new IOException("Use unique nonblank " + what);
    }

    private static boolean valid(String value) {
        return !value.isBlank() && value.indexOf('\uFFFD') < 0 && value.chars().noneMatch(Character::isISOControl);
    }

    private static String[] fields(String line, String where) throws IOException {
        if (line == null || line.length() > 2_000_000) throw new IOException("Missing or oversized " + where);
        return line.split("\t",-1);
    }

    private static Assay readAssay(Path path) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            var h = fields(in.readLine(),"matrix header");
            if (h.length < 3 || !Set.of("gene","feature","feature_id").contains(h[0])
                    || h.length - 1 > Deseq2Pca.MAX_SAMPLES)
                throw new IOException("Use gene, feature or feature_id followed by 2 to 8192 samples");
            List<String> samples = Arrays.asList(h).subList(1,h.length);
            unique(samples,"sample IDs");
            var ids = new ArrayList<String>();
            var seen = new HashSet<String>();
            var rows = new ArrayList<double[]>();
            long chars = 0;
            String line;
            while ((line = in.readLine()) != null) {
                int n = ids.size() + 1;
                chars += line.length();
                if (n > Deseq2Pca.MAX_ROWS || (long)n * samples.size() > Deseq2Pca.MAX_ENTRIES
                        || chars > 512_000_000)
                    throw new IOException("Reduce the matrix to 2 million features, 20 million values and 512 million characters");
                String[] row = fields(line,"feature row " + n);
                if (row.length != h.length || !valid(row[0]) || !seen.add(row[0]))
                    throw new IOException("Check field count and unique feature ID at feature row " + n);
                ids.add(row[0]);
                double[] values = new double[samples.size()];
                for (int i=0;i<values.length;i++) {
                    String value = row[i+1];
                    if (value.length() > 100 || !NUMBER.matcher(value).matches()
                            || !Double.isFinite(values[i] = Double.parseDouble(value)))
                        throw new IOException("Supply finite decimal values at feature row " + n + ", sample " + (i+1));
                }
                rows.add(values);
            }
            return new Assay(samples,ids,rows.toArray(double[][]::new));
        }
    }

    private static Metadata readMetadata(Path path, List<String> samples, List<String> keys,
                                         List<String> warnings) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            var h = fields(in.readLine(),"metadata header");
            if (h.length < 2 || h.length > 257 || !Set.of("sample","sample_id").contains(h[0]))
                throw new IOException("Use sample or sample_id followed by 1 to 256 metadata fields");
            unique(Arrays.asList(h),"metadata columns");
            var names = Arrays.asList(h).subList(1,h.length);
            if (!names.containsAll(keys)) throw new IOException("Check --intgroup against metadata columns " + names);
            int[] columns = keys.stream().mapToInt(k -> names.indexOf(k)+1).toArray();
            var records = new ArrayList<String[]>();
            var groups = new ArrayList<String>();
            var labels = new HashMap<String,List<String>>();
            boolean collision = false;
            long chars = 0;
            for (String sample : samples) {
                String line = in.readLine();
                String[] row = fields(line,"metadata for sample " + sample);
                chars += line.length();
                if (chars > 16_000_000) throw new IOException("Reduce metadata to 16 million characters");
                if (row.length != h.length || !sample.equals(row[0]))
                    throw new IOException("Check metadata width and exact order. Expected sample " + sample);
                var values = new ArrayList<String>();
                for (int col : columns) {
                    if (!valid(row[col])) throw new IOException("Supply a group value for " + sample + " in " + h[col]);
                    values.add(row[col]);
                }
                String label = String.join(":",values);
                var previous = labels.putIfAbsent(label,values);
                collision |= previous != null && !previous.equals(values);
                groups.add(label);
                records.add(row);
            }
            if (in.readLine() != null) throw new IOException("Remove extra metadata rows after the final sample");
            if (collision) warnings.add("GROUP COLLISION. Different metadata values give the same colon-joined "
                    + "label and color. Inspect the metadata in scores.tsv and choose distinct labels.");
            return new Metadata(names,records,groups);
        }
    }

    private static void write(Path dir, Assay assay, Metadata data, Deseq2Pca.Result result, int x, int y)
            throws IOException {
        var p = result.pca();
        var header = new ArrayList<>(List.of("PC"+x,"PC"+y,"group","name"));
        for (String key : data.fields) header.add("meta."+key);
        try (var scores = VariantScoreAnalysis.output(dir,"scores.tsv",header.toArray(String[]::new));
             var variance = VariantScoreAnalysis.output(dir,"variance.tsv","pc","variance","fraction");
             var load = VariantScoreAnalysis.output(dir,"loadings.tsv","feature_id","input_row","variance","mean",
                     "PC"+x,"PC"+y)) {
            for (int i=0;i<assay.samples.size();i++) {
                Object[] row = new Object[header.size()];
                row[0] = p.scores()[i][x-1];
                row[1] = p.scores()[i][y-1];
                row[2] = data.groups.get(i);
                row[3] = assay.samples.get(i);
                System.arraycopy(data.records.get(i),1,row,4,data.fields.size());
                scores.printRecord(row);
            }
            for (int pc : new int[]{x,y})
                variance.printRecord("PC"+pc,p.explainedVariance()[pc-1],p.explainedVarianceRatio()[pc-1]);
            for (int k=0;k<result.selected().length;k++) {
                int index = result.selected()[k];
                load.printRecord(assay.ids.get(index),index+1,result.variances()[index],p.means()[k],
                        p.loadings()[k][x-1],p.loadings()[k][y-1]);
            }
        }
        Deseq2PcaSvg.write(dir.resolve("pca.svg"),assay.samples,data.groups,p.scores(),p.explainedVarianceRatio(),x,y);
    }
}
