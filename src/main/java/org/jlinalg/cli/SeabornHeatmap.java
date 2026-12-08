/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Native rendering and export of the data displayed by seaborn.heatmap and seaborn.clustermap. */
final class SeabornHeatmap {
    static final String HELP = """
            seaborn heatmap|clustermap --input MATRIX.tsv[.gz] --out NEW_DIRECTORY
                The first column labels rows. Remaining headers label numeric columns; NA cells may be masked.
                clustermap options: --row-cluster true|false --col-cluster true|false (both default true)
                  --method average|complete|weighted|single|ward --metric euclidean|cityblock|cosine|correlation
                  --z-score row|column or --standard-scale row|column (0=row, 1=column)
                Both plots: --cmap rocket|mako|vlag|icefire|viridis|RdBu|Blues (or append _r)
                  --vmin NUMBER --vmax NUMBER --width PX --height PX --title TEXT
                Writes heatmap.png, displayed matrix.tsv, row/col-order.tsv and row/col-linkage.tsv.
            """;
    private static final Set<String> COMMON = Set.of("input","out","cmap","vmin","vmax","width","height","title");
    private static final Set<String> CLUSTER = Set.of("row-cluster","col-cluster","method","metric","z-score","standard-scale");
    record Matrix(String corner, List<String> rows, List<String> columns, double[][] values) {}

    private SeabornHeatmap() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            boolean cluster = args[0].equals("clustermap");
            Set<String> allowed = new HashSet<>(COMMON);
            if (cluster) allowed.addAll(CLUSTER);
            Map<String,String> opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            int[] code = {0};
            FollowupSupport.transaction(opts, "seaborn-" + args[0], (directory, manifest) -> {
                List<String> warnings = new ArrayList<>();
                Path work = Files.createDirectory(directory.resolve("work"));
                try {
                    Path input = Path.of(FollowupSupport.required(opts,"input"));
                    if (!Files.exists(input)) throw new NoSuchFileException(input.toString());
                    Matrix m = read(input);
                    if (new HashSet<>(m.rows()).size() != m.rows().size() ||
                            new HashSet<>(m.columns()).size() != m.columns().size())
                        warnings.add("Repeated axis labels were preserved. Use the zero-based input positions in the order tables to distinguish them.");
                    String method = opts.getOrDefault("method","average"), metric = opts.getOrDefault("metric","euclidean");
                    if (!SeabornLinkage.METHODS.contains(method) || !SeabornLinkage.METRICS.contains(metric))
                        throw new IllegalArgumentException("Choose a documented --method and --metric.");
                    if (method.equals("ward") && !metric.equals("euclidean"))
                        throw new IllegalArgumentException("Ward clustering requires --metric euclidean.");
                    if (opts.containsKey("z-score") && opts.containsKey("standard-scale"))
                        throw new IllegalArgumentException("Choose one of --z-score or --standard-scale.");
                    for (String option : List.of("z-score","standard-scale")) if (opts.containsKey(option))
                        scale(m.values(), axis(opts.get(option)), option.equals("z-score"));
                    boolean rowCluster = cluster && bool(opts, "row-cluster");
                    boolean colCluster = cluster && bool(opts, "col-cluster");
                    double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
                    long missing = 0;
                    for (double[] row : m.values()) for (double v : row) {
                        if (Double.isNaN(v)) missing++;
                        else {
                            if (!Double.isFinite(v)) throw new IOException("Scaling overflow. Check input magnitudes and scaling choices.");
                            min = Math.min(min,v); max = Math.max(max,v);
                        }
                    }
                    if (missing > 0 && (rowCluster || colCluster))
                        throw new IOException(missing + " missing or undefined scaled cells prevent distance calculation. Check missing inputs and constant scaling axes, or disable both dendrograms to display masked cells.");
                    if (missing > 0) warnings.add("Masked " + missing + " missing or undefined cells. Use matrix.tsv to identify their original labels.");
                    boolean noValues = min == Double.POSITIVE_INFINITY;
                    min = optionNumber(opts,"vmin",noValues ? 0 : min);
                    max = optionNumber(opts,"vmax",noValues ? 1 : max);
                    if (min > max) throw new IOException("--vmin must be less than or equal to --vmax.");
                    int width = dimension(opts, "width"), height = dimension(opts, "height");
                    SeabornLinkage.Tree rowTree = rowCluster ? SeabornLinkage.cluster(m.values(),true,method,metric)
                            : SeabornLinkage.Tree.identity(m.rows().size());
                    SeabornLinkage.Tree colTree = colCluster ? SeabornLinkage.cluster(m.values(),false,method,metric)
                            : SeabornLinkage.Tree.identity(m.columns().size());
                    SeabornHeatmapImage.draw(work.resolve("heatmap.png"),m,rowTree,colTree, min,max,
                            opts.getOrDefault("cmap","rocket"),width,height,opts.getOrDefault("title",""));
                    writeMatrix(work.resolve("matrix.tsv"), m, rowTree.order(), colTree.order());
                    writeAxis(work,"row",m.rows(),rowTree);
                    writeAxis(work,"col",m.columns(),colTree);
                    manifest.put("matrix_shape", List.of(m.rows().size(),m.columns().size()));
                    manifest.put("masked_cells",missing); manifest.put("color_limits",List.of(min,max));
                    manifest.put("row_cluster",rowCluster); manifest.put("col_cluster",colCluster);
                    try (var paths = Files.list(work)) {
                        for (Path p : paths.toList()) Files.move(p,directory.resolve(p.getFileName()));
                    }
                } catch (NoSuchFileException e) {
                    code[0] = 3; warnings.add("SKIP3. Missing input " + e.getMessage() + ". Restore the labelled matrix and rerun in a new directory.");
                } catch (Exception e) {
                    code[0] = 2; warnings.add("FAIL2. " + e.getMessage() + " Check the matrix and options, then rerun in a new directory.");
                } finally {
                    FollowupSupport.removeTree(work);
                    if (code[0] != 0) for (String file : List.of("heatmap.png","matrix.tsv","row-order.tsv",
                            "col-order.tsv","row-linkage.tsv","col-linkage.tsv")) Files.deleteIfExists(directory.resolve(file));
                }
                String status = code[0] == 2 ? "failed" : code[0] == 3 ? "skipped" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status); manifest.put("warnings",warnings);
                Files.writeString(directory.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(directory.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dest = Path.of(opts.get("out"));
            if (Files.exists(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote heatmap and its numeric tables to " + dest);
            return code[0];
        } catch (Exception e) { err.println("FAIL2. " + e.getMessage() + ". See seaborn --help."); return 2; }
    }

    private static boolean bool(Map<String,String> opts, String key) {
        return switch (opts.getOrDefault(key,"true")) {
            case "true" -> true; case "false" -> false;
            default -> throw new IllegalArgumentException("--"+key+" requires true or false.");
        };
    }
    private static int dimension(Map<String,String> opts, String key) {
        int value = Integer.parseInt(opts.getOrDefault(key,"900"));
        if (value < 320 || value > 4096) throw new IllegalArgumentException("--"+key+" requires 320 through 4096 pixels.");
        return value;
    }
    private static double optionNumber(Map<String,String> opts,String key,double fallback) {
        if (!opts.containsKey(key)) return fallback;
        double n = Double.parseDouble(opts.get(key));
        if (!Double.isFinite(n)) throw new IllegalArgumentException("--"+key+" requires a finite value.");
        return n;
    }
    private static boolean axis(String label) {
        return switch (label) {
            case "row","0" -> true; case "column","col","1" -> false;
            default -> throw new IllegalArgumentException("Choose row (0) or column (1) for the scaling axis.");
        };
    }

    private static Matrix read(Path path) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Missing input matrix header.");
            String[] h = header.split("\t",-1);
            if (h.length < 2) throw new IOException("Expected a row identifier followed by tab-separated numeric column headers.");
            List<String> cols = List.copyOf(Arrays.asList(h).subList(1,h.length));
            if (cols.stream().anyMatch(String::isBlank)) throw new IOException("Empty column label. Provide labels for all sample columns.");
            List<String> rows = new ArrayList<>(); List<double[]> data = new ArrayList<>();
            for (String line; (line = in.readLine()) != null;) {
                String[] parts = line.split("\t",-1);
                if (parts.length != h.length || parts[0].isBlank())
                    throw new IOException("Missing row label or unequal column count on line "+(rows.size()+2)+".");
                if ((long)(rows.size()+1) * (64 + 16L*cols.size()) > Runtime.getRuntime().maxMemory()/4)
                    throw new IOException("Matrix exceeds available Java heap. Increase heap or supply a smaller matrix.");
                double[] values = new double[cols.size()];
                for (int j = 0; j < values.length; j++) {
                    String value = parts[j+1].trim();
                    if (value.isEmpty() || value.equalsIgnoreCase("NA") || value.equalsIgnoreCase("NaN")) values[j] = Double.NaN;
                    else try {
                        values[j] = Double.parseDouble(value);
                        if (!Double.isFinite(values[j])) throw new NumberFormatException();
                    } catch (NumberFormatException e) {
                        throw new IOException("Expected a finite number or NA at row '"+parts[0]+"', column '"+cols.get(j)+"'.");
                    }
                }
                rows.add(parts[0]); data.add(values);
            }
            if (data.isEmpty()) throw new IOException("The matrix has no data rows.");
            return new Matrix(h[0],List.copyOf(rows),cols,data.toArray(double[][]::new));
        }
    }

    static void scale(double[][] a, boolean rows, boolean zScore) {
        int groups = rows ? a.length : a[0].length, size = rows ? a[0].length : a.length;
        for (int i = 0; i < groups; i++) {
            double sum = 0, low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
            int valid = 0;
            for (int j = 0; j < size; j++) {
                double x = rows ? a[i][j] : a[j][i];
                if (!Double.isNaN(x)) { valid++; sum += x; low = Math.min(low,x); high = Math.max(high,x); }
            }
            double center = zScore ? sum / valid : low;
            double denom = high - low;
            if (zScore) {
                double sq = 0;
                for (int j = 0; j < size; j++) {
                    double x = rows ? a[i][j] : a[j][i];
                    if (!Double.isNaN(x)) sq += (x-center)*(x-center);
                }
                denom = valid > 1 ? Math.sqrt(sq/(valid-1)) : Double.NaN;
            }
            for (int j = 0; j < size; j++) {
                int r = rows ? i : j, c = rows ? j : i;
                a[r][c] = (a[r][c]-center)/denom;
            }
        }
    }

    private static void writeMatrix(Path path,Matrix m,int[] rows,int[] cols) throws IOException {
        try (BufferedWriter out = Files.newBufferedWriter(path)) {
            out.write(m.corner());
            for (int c : cols) { out.write("\t"); out.write(m.columns().get(c)); }
            out.write("\n");
            for (int r : rows) {
                out.write(m.rows().get(r));
                for (int c : cols) { out.write("\t"); out.write(Double.toString(m.values()[r][c])); }
                out.write("\n");
            }
        }
    }
    private static void writeAxis(Path dir,String axis,List<String> labels,SeabornLinkage.Tree tree) throws IOException {
        try (var out = Files.newBufferedWriter(dir.resolve(axis+"-order.tsv"))) {
            out.write("display_index\tinput_index\tlabel\n");
            int pos = 0;
            for (int i : tree.order()) out.write((pos++)+"\t"+i+"\t"+labels.get(i)+"\n");
        }
        try (var out = Files.newBufferedWriter(dir.resolve(axis+"-linkage.tsv"))) {
            out.write("left\tright\theight\tcount\n");
            for (var m : tree.merges()) out.write(m.left()+"\t"+m.right()+"\t"+m.height()+"\t"+m.size()+"\n");
        }
    }
}
