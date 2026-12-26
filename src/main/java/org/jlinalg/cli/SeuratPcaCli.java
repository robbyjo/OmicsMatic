/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.singlecell.SeuratPca;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Seurat RunPCA on scale.data, including joint fits after anchor integration. */
final class SeuratPcaCli {
    private SeuratPcaCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args, Set.of("scaled","features","method","dims","components","out"));
        return VariantScoreAnalysis.execute("seurat-groups","pca",opts,out,err,
                (dir,meta,warnings) -> analyze(opts,dir,meta,warnings));
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        String method = opts.getOrDefault("method","exact");
        if (!Set.of("exact","uncentered").contains(method))
            throw new IOException("Choose --method exact or uncentered");
        boolean center = method.equals("exact");
        if (opts.containsKey("dims") == opts.containsKey("components"))
            throw new IOException("Supply either --dims N or --components 1,2,4");
        Pin input = input(opts,"scaled");
        Pin features = opts.containsKey("features") ? input(opts,"features") : null;
        meta.put("input_sha256", features == null ? Map.of("scaled",input.sha256()) :
                Map.of("scaled",input.sha256(),"features",features.sha256()));
        var matrix = SeuratTransfer.matrix(input);
        for (String id : matrix.ids())
            if (id.indexOf('"') >= 0) throw new IOException("Remove double quotes from cell IDs for UMAP");
        List<String> columns = matrix.header().subList(1,matrix.header().size());
        List<String> requested = features == null ? columns : panel(features);
        var index = new HashMap<String,Integer>();
        for (int j = 0; j < columns.size(); j++) index.put(columns.get(j),j);
        var available = new LinkedHashMap<String,Integer>();
        for (String name : requested) if (index.containsKey(name)) available.put(name,index.get(name));
        if (available.isEmpty()) throw new IOException("No requested features found. Check names and the scaled layer");
        int[] components = components(opts, Math.min(available.size(),matrix.ids().size() - (center ? 1 : 0)));
        double[][] values = matrix.data();
        if (features != null) {
            // Discard unrequested values row by row instead of keeping two dense input matrices.
            for (int i = 0; i < values.length; i++) {
                double[] selected = new double[available.size()];
                int j = 0;
                for (int k : available.values()) selected[j++] = values[i][k];
                values[i] = selected;
            }
        }
        var fit = SeuratPca.fit(values,components,center);
        var names = List.copyOf(available.keySet());
        var used = Arrays.stream(fit.retained()).mapToObj(names::get).toList();
        audit(dir,requested,available.keySet(),new HashSet<>(used),warnings);
        if (!center) warnings.add("WARNING. Uncentered full SVD targets the matrix used by Seurat IRLBA. "
                + "This does not reproduce randomized iterations. Check feature means in centers.tsv. "
                + "Squared deviations divided by total centered variance need not sum to one.");
        meta.put("engine","Java dense SVD, Seurat RunPCA forward variance-weighted scores");
        meta.put("method",method);
        meta.put("center",center);
        meta.put("components",Arrays.stream(components).boxed().toList());
        meta.put("cells",matrix.ids().size());
        meta.put("requested_features",requested.size());
        meta.put("retained_features",used.size());
        meta.put("total_variance",fit.totalVariance());
        write(dir.resolve("scores.tsv"),"cell",matrix.ids(),components,fit.scores());
        write(dir.resolve("loadings.tsv"),"feature",used,components,fit.loadings());
        try (var means = output(dir,"centers.tsv","feature","mean","subtracted");
             var stats = output(dir,"variance.tsv","component","stdev","total_variance","variance_ratio")) {
            for (int j = 0; j < used.size(); j++)
                means.printRecord(used.get(j),fit.means()[j],center ? fit.means()[j] : 0);
            for (int d = 0; d < components.length; d++) {
                double sd = fit.stdev()[d];
                double ratio = sd * sd / fit.totalVariance();
                if (!Double.isFinite(ratio)) throw new IOException("Invalid variance ratio. Check scaled values");
                stats.printRecord("PC_"+components[d],sd,fit.totalVariance(),ratio);
            }
        }
        input.check();
        if (features != null) features.check();
    }

    private static int[] components(Map<String,String> opts, int limit) throws IOException {
        if (limit < 1) throw new IOException("Supply enough cells and nonconstant features for PCA");
        if (opts.containsKey("dims"))
            return IntStream.rangeClosed(1,FollowupSupport.integer(opts,"dims",1,1,limit)).toArray();
        String[] parts = opts.get("components").split(",",-1);
        int[] selected = new int[parts.length];
        for (int i = 0; i < parts.length; i++) selected[i] = positive(parts[i],"component");
        return selected;
    }

    private static List<String> panel(Pin file) throws IOException {
        var requested = new ArrayList<String>();
        try (var table = open(file.path(),CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get())) {
            var header = table.getHeaderNames();
            boolean ranked = header.equals(List.of("feature","rank"));
            if (!ranked && !header.equals(List.of("feature")) && !header.equals(List.of("gene")))
                throw new IOException("Supply feature, feature followed by rank, or gene in --features");
            for (var row : table) {
                String name = field(row,header.get(0));
                if (!name.equals(name.strip()) || name.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Remove padding and control characters in feature IDs");
                if (ranked && positive(field(row,"rank"),"rank") != requested.size()+1)
                    throw new IOException("Use consecutive one-based ranks in feature order");
                requested.add(name);
            }
        }
        if (requested.isEmpty()) throw new IOException("Supply at least one requested feature");
        return requested;
    }

    private static void audit(Path dir, List<String> requests, Set<String> available, Set<String> kept,
                              List<String> warnings) throws IOException {
        var seen = new HashSet<String>();
        var counts = new LinkedHashMap<String,Integer>();
        try (var table = output(dir,"features.tsv","request","feature","status")) {
            int i = 0;
            for (String name : requests) {
                String status = !seen.add(name) ? "duplicate" : !available.contains(name) ? "missing"
                        : kept.contains(name) ? "kept" : "constant";
                table.printRecord(++i,name,status);
                if (!status.equals("kept")) counts.merge(status,1,Integer::sum);
            }
        }
        if (!counts.isEmpty()) warnings.add("WARNING. Omitted feature requests " + counts
                + ". Review features.tsv and verify the selected assay and feature IDs before using scores.");
    }

    // cell-embed consumes literal TSV fields and does not interpret CSV quoting.
    private static void write(Path file, String axis, List<String> ids, int[] components, double[][] data)
            throws IOException {
        try (var out = Files.newBufferedWriter(file)) {
            out.write(axis);
            for (int pc : components) out.write("\tPC_"+pc);
            out.write('\n');
            for (int i = 0; i < ids.size(); i++) {
                if (ids.get(i).indexOf('"') >= 0) throw new IOException("Remove double quotes from "+axis+" IDs");
                out.write(ids.get(i));
                for (double x : data[i]) out.write("\t"+x);
                out.write('\n');
            }
        }
    }
}
