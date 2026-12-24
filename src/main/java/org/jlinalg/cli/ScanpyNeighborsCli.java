/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native pp.neighbors on a caller-selected representation, such as retained PCA scores. */
final class ScanpyNeighborsCli {
    private ScanpyNeighborsCli() {}

    static final String HELP = """
            scanpy-tools neighbors --matrix SCORES.tsv --out NEW
              Exact Java search on a cell-by-dimension TSV. Start with cell and distinct axis names.
              Use scanpy-tools pca results/selected-scores.tsv or an explicit representation. Gzip accepted.
              [--n-neighbors K] default 15 including self, 2 <= K < cells. [--n-pcs M] first M axes, default all.
              [--metric euclidean|cosine|manhattan] [--method umap|gauss|jaccard] defaults euclidean and umap.
              For umap only, [--solver newton|bisection] defaults to Newton. Use bisection for umap-learn 0.5.x.
              Read results/distances.tsv (K-1 other cells) and results/connectivities.tsv (both directions).
              [--export-umap true] also write nodes.tsv and graph.tsv for cell-embed --engine java.
              Time grows quadratically in cells. For approximate search use scanpy-tools --request REQUEST.json.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args, Set.of("matrix","out","n-neighbors","n-pcs","metric","method","solver","export-umap"));
            return VariantScoreAnalysis.execute("scanpy-tools", "neighbors", o, out, err,
                    (dir, manifest, warnings) -> analyze(o,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See scanpy-tools neighbors --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        String method = o.getOrDefault("method","umap");
        String metric = o.getOrDefault("metric","euclidean");
        String solver = o.getOrDefault("solver","newton");
        if (!Set.of("umap","gauss","jaccard").contains(method))
            throw new IOException("Select --method umap, gauss or jaccard");
        if (!Set.of("euclidean","cosine","manhattan").contains(metric))
            throw new IOException("Select --metric euclidean, cosine or manhattan");
        if (!Set.of("newton","bisection").contains(solver) || o.containsKey("solver") && !method.equals("umap"))
            throw new IOException("Use --solver newton or bisection only with --method umap");

        boolean export = bool(o,"export-umap",false);
        var pin = AnalysisFileSupport.input(o,"matrix");
        var cells = new ArrayList<String>();
        var seen = new HashSet<String>();
        var points = new ArrayList<double[]>();
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var table = AnalysisFileSupport.open(pin.path(),format,"cell")) {
            var header = table.getHeaderNames();
            if (header.size() < 2 || !header.get(0).equals("cell") || header.stream().anyMatch(String::isBlank))
                throw new IOException("Start the header with cell and supply distinct, nonblank axis names");
            int m = integer(o,"n-pcs",header.size()-1,1,header.size()-1);
            manifest.put("axes",List.copyOf(header.subList(1,m+1)));
            manifest.put("n_pcs",m);
            for (var row : table) {
                String id = AnalysisFileSupport.field(row,"cell");
                if (!seen.add(id)) throw new IOException("Duplicate cell at row " + row.getRecordNumber());
                double[] x = new double[m];
                for (int j = 1; j < header.size(); j++) {
                    double value = AnalysisFileSupport.number(row.get(j),header.get(j));
                    if (j <= m) x[j-1] = value;
                }
                cells.add(id);
                points.add(x);
            }
        }
        pin.check();
        if (!pin.sha256().equals(hash(pin.path()))) throw new IOException("Matrix changed during input");
        int n = cells.size();
        int k = integer(o,"n-neighbors",15,2,Integer.MAX_VALUE);
        var nearest = ScanpyNeighbors.search(points.toArray(double[][]::new),k,metric,warnings);
        Path folder = Files.createDirectory(dir.resolve("results"));
        if (export) {
            // cell-embed expects unquoted TSV and one row per unordered pair.
            try (var nodes = Files.newBufferedWriter(folder.resolve("nodes.tsv"))) {
                nodes.write("obs_id\n");
                for (String id : cells) {
                    if (!id.equals(id.strip()) || id.indexOf('"') >= 0 || id.indexOf('\uFFFD') >= 0
                            || id.indexOf('\n') >= 0 || id.indexOf('\r') >= 0 || id.indexOf('\t') >= 0)
                        throw new IOException("Use plain, unpadded cell IDs without quotes or control characters for --export-umap");
                    nodes.write(id);
                    nodes.write('\n');
                }
            }
        }
        int[] degree = new int[n];
        try (var distances = output(folder,"distances.tsv","cell","neighbor","rank","distance");
             var graph = output(folder,"connectivities.tsv","cell","neighbor","connectivity");
             var edges = export ? Files.newBufferedWriter(folder.resolve("graph.tsv")) : null) {
            if (export) edges.write("source\ttarget\tweight\n");
            for (int i = 0; i < n; i++)
                for (int j = 0; j < k-1; j++)
                    distances.printRecord(cells.get(i),cells.get(nearest.indices()[i][j]),j+1,nearest.distances()[i][j]);
            ScanpyNeighbors.connect(nearest,method,solver,(i,j,w) -> {
                if (!Double.isFinite(w) || w <= 0 || w > 1.0000001)
                    throw new IOException("Invalid connectivity. Inspect the coordinate scale");
                graph.printRecord(cells.get(i),cells.get(j),w);
                if (export && i < j) {
                    if (w > 1 || (float)w <= 0)
                        throw new IOException("Weight outside cell-embed range. Inspect the scale or disable --export-umap");
                    edges.write(cells.get(i) + "\t" + cells.get(j) + "\t" + w + "\n");
                }
                degree[i]++;
            });
        }
        long isolates = Arrays.stream(degree).filter(d -> d == 0).count();
        if (isolates > 0) warnings.add("WARNING. " + isolates + " cells have no positive edges. "
                + "Keep all input IDs and check the neighborhood size before clustering.");
        manifest.put("engine","Java exact pairwise search");
        manifest.put("matrix_sha256",pin.sha256());
        manifest.put("cells",n);
        manifest.put("n_neighbors",k);
        manifest.put("metric",metric);
        manifest.put("method",method);
        manifest.put("export_umap",export);
        if (method.equals("umap")) manifest.put("solver",solver);
        manifest.put("cutoff_tie_rows",nearest.cutoffTies());
        manifest.put("zero_distances",nearest.zeroDistances());
        manifest.put("isolates",isolates);
        manifest.put("directed_distances",(long)n*(k-1));
        manifest.put("connectivity_entries",Arrays.stream(degree).asLongStream().sum());
    }
}
