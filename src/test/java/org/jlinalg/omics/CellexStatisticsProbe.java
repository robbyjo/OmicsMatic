/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPInputStream;

/** Independent comparison of the native estimator layer to exported original 1.2.2 summaries and all 18 original outputs. */
public final class CellexStatisticsProbe {
    private CellexStatisticsProbe() {}

    private record Table(List<String> ids, List<String> columns, double[][] values) {}

    public static void main(String[] args) throws Exception {
        if (args.length != 2 || !List.of("float32","float64").contains(args[1])) {
            throw new IllegalArgumentException("Usage: CellexStatisticsProbe ORIGINAL_TABLE_DIRECTORY float32|float64");
        }
        Path dir = Path.of(args[0]), source = dir.resolve("summary");
        Table base = read(source, "mean");
        var observed = summary(source, "", base);
        var shuffled = summary(source, "_null", base);
        Table overall = read(source, "overall_mean"), detected = read(source, "overall_nonzero");
        require(overall.ids.equals(base.ids) && detected.ids.equals(base.ids), "Overall gene order differs");
        var result = CellexStatistics.compute(observed,shuffled,
                Arrays.stream(overall.values).mapToDouble(r -> r[0]).toArray(),
                Arrays.stream(detected.values).mapToInt(r -> (int) r[0]).toArray(),args[1].equals("float32"));
        System.out.println("table\tcells\tnonidentical\tmissing_or_infinite_mismatch\tmaximum_absolute_error\tmaximum_relative_error");
        boolean failed = false;
        for (var entry : result.entrySet()) {
            Table ref = read(dir,entry.getKey());
            require(ref.ids.equals(base.ids) && ref.columns.equals(base.columns), "Output axes differ");
            int n=0, different=0, nonfinite=0;
            double maxAbs=0, maxRel=0;
            for (int g=0;g<ref.values.length;g++) {
                for (int t=0;t<ref.values[g].length;t++) {
                    double a = ref.values[g][t], b = entry.getValue()[g][t];
                    n++;
                    if (a == b || (Double.isNaN(a) && Double.isNaN(b))) continue;
                    different++;
                    if (!Double.isFinite(a) || !Double.isFinite(b)) {
                        nonfinite++;
                        continue;
                    }
                    double abs = Math.abs(a-b), rel = abs/Math.max(Math.abs(a),Math.abs(b));
                    maxAbs = Math.max(maxAbs,abs);
                    maxRel = Math.max(maxRel,rel);
                }
            }
            System.out.println(entry.getKey()+"\t"+n+"\t"+different+"\t"+nonfinite+"\t"+maxAbs+"\t"+maxRel);
            failed |= nonfinite!=0 || maxRel>1e-12;
        }
        if (failed) throw new IllegalStateException("Mismatch against exported original CELLEX summary controls");
    }

    private static CellexStatistics.Summary summary(Path dir,String suffix,Table base) throws IOException {
        Table mean=read(dir,"mean"+suffix), var=read(dir,"variance"+suffix), nnz=read(dir,"n_nonzero"+suffix);
        for (Table table : List.of(mean,var,nnz)) {
            require(table.ids.equals(base.ids) && table.columns.equals(base.columns), "Summary axes differ");
        }
        Table sizes=read(dir,"n_cells_per_anno"+suffix);
        require(sizes.ids.equals(base.columns), "Type sizes are in different order");
        return new CellexStatistics.Summary(mean.values,var.values,Arrays.stream(nnz.values)
                .map(row -> Arrays.stream(row).mapToInt(v -> (int)v).toArray()).toArray(int[][]::new),
                Arrays.stream(sizes.values).mapToInt(row -> (int)row[0]).toArray());
    }

    private static Table read(Path dir,String name) throws IOException {
        try (var source = new BufferedReader(new InputStreamReader(
                new GZIPInputStream(Files.newInputStream(dir.resolve(name+".tsv.gz"))),StandardCharsets.UTF_8))) {
            String[] header=source.readLine().split("\t",-1);
            var rows=new ArrayList<double[]>();
            var ids=new ArrayList<String>();
            for (String line; (line=source.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                require(fields.length==header.length,"Wrong original column count");
                ids.add(fields[0]);
                double[] row=new double[header.length-1];
                for (int j=1;j<fields.length;j++) {
                    row[j-1]=switch(fields[j]){
                        case "", "nan","NaN","NA" -> Double.NaN;
                        case "inf","Inf" -> Double.POSITIVE_INFINITY;
                        case "-inf","-Inf" -> Double.NEGATIVE_INFINITY;
                        default -> Double.parseDouble(fields[j]);
                    };
                }
                rows.add(row);
            }
            return new Table(ids,List.of(Arrays.copyOfRange(header,1,header.length)),rows.toArray(double[][]::new));
        }
    }

    private static void require(boolean condition,String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }
}
