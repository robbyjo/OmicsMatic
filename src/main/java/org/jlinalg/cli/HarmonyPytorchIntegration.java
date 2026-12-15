/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class HarmonyPytorchIntegration {
    private HarmonyPytorchIntegration() {}
    static final Set<String> OPTIONS = Set.of("edition", "embedding", "metadata", "batch-cols", "cell-col",
            "n-clusters", "max-iter-harmony", "max-iter-clustering", "tol-harmony", "tol-clustering",
            "ridge-lambda", "sigma", "block-proportion", "theta", "tau", "correction-method",
            "random-state", "kmeans-profile");

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String edition = options.getOrDefault("edition","0.1.7");
        if (!Set.of("0.1.7","0.1.8").contains(edition)) throw new IllegalArgumentException("Select edition 0.1.7 or 0.1.8");
        var columns = List.of(FollowupSupport.required(options,"batch-cols").split(",",-1));
        if (columns.stream().anyMatch(String::isBlank) || new HashSet<>(columns).size() != columns.size())
            throw new IllegalArgumentException("Supply unique, nonempty comma-separated metadata column names with --batch-cols");
        Path file = GgdistData.file(options,"embedding",manifest);
        var pcs = ScibMetricsInputs.embedding(file);
        List<String> header;
        try (var table = MilopyTable.open(file)) { header = List.copyOf(table.header); }
        Path metadata = GgdistData.file(options,"metadata",manifest);
        String[] batches = batches(metadata,pcs.ids(),options.getOrDefault("cell-col","cell"),columns,warnings);
        var settings = new HarmonyPytorchNative.Options(
                options.containsKey("n-clusters") ? Integer.valueOf(options.get("n-clusters")) : null,
                Integer.parseInt(options.getOrDefault("max-iter-harmony","10")),
                Integer.parseInt(options.getOrDefault("max-iter-clustering","200")),
                Double.parseDouble(options.getOrDefault("tol-harmony","0.0001")),
                Double.parseDouble(options.getOrDefault("tol-clustering","0.00001")),
                Double.parseDouble(options.getOrDefault("ridge-lambda","1")),
                Double.parseDouble(options.getOrDefault("sigma","0.1")),
                Double.parseDouble(options.getOrDefault("block-proportion","0.05")),
                Double.parseDouble(options.getOrDefault("theta","2")),
                Integer.parseInt(options.getOrDefault("tau","0")),
                options.getOrDefault("correction-method","fast"),
                Long.parseLong(options.getOrDefault("random-state","0")),
                options.getOrDefault("kmeans-profile","legacy"));
        var result = HarmonyPytorchNative.integrate(pcs.x(),batches,settings);
        try (var table = VariantScoreAnalysis.output(dir,"corrected.tsv",header.toArray(String[]::new))) {
            for (int i=0; i<pcs.ids().size(); i++) {
                Object[] row = new Object[header.size()];
                row[0] = pcs.ids().get(i);
                for (int j=1; j<row.length; j++) row[j] = result.corrected()[i][j-1];
                table.printRecord(row);
            }
        }
        try (var table = VariantScoreAnalysis.output(dir,"objectives.tsv","position","objective")) {
            double[] values = result.objectives();
            for (int i=0; i<values.length; i++) table.printRecord(i,values[i]);
        }
        manifest.put("edition",edition);
        manifest.put("precision","float32");
        manifest.put("kmeans_profile",options.getOrDefault("kmeans-profile","legacy"));
        manifest.put("cells",pcs.ids().size());
        manifest.put("components",header.size()-1);
        manifest.put("batch_columns",columns);
        manifest.put("joint_batches",result.batches());
        manifest.put("clusters",result.clusters());
        manifest.put("harmony_iterations",result.harmonyIterations());
        manifest.put("clustering_iterations",result.clusteringIterations());
        manifest.put("converged",result.converged());
        if (!result.converged())
            warnings.add("Harmony reached the requested iteration limit. Inspect objectives.tsv and the iteration settings before using the corrected coordinates.");
    }

    private static String[] batches(Path metadata,List<String> ids,String cellColumn,List<String> columns,List<String> warnings) throws IOException {
        Map<String,List<String>> byCell = new HashMap<>();
        try (var table = MilopyTable.open(metadata)) {
            int idColumn = table.column(cellColumn);
            int[] batchIndices = new int[columns.size()];
            for (int j=0;j<columns.size();j++) batchIndices[j] = table.column(columns.get(j));
            for (CSVRecord row; (row=table.next())!=null;) {
                String id=row.get(idColumn);
                var fields=new ArrayList<String>(columns.size());
                for (int index : batchIndices) fields.add(row.get(index));
                if (id.isEmpty() || byCell.putIfAbsent(id,fields)!=null) throw new IOException("Empty or duplicate metadata cell " + id);
            }
        }
        String[] joint=new String[ids.size()];
        Map<String,List<String>> grouped = new HashMap<>();
        boolean collision=false;
        for (int i=0; i<ids.size(); i++) {
            var fields=byCell.get(ids.get(i));
            if (fields==null || fields.contains("")) throw new IOException("Supply batch metadata for cell " + ids.get(i));
            joint[i]=String.join(",",fields);
            var prior=grouped.putIfAbsent(joint[i],fields);
            if (prior!=null && !prior.equals(fields)) collision=true;
        }
        if (collision) warnings.add("Distinct batch tuples share the same comma-joined label. The upstream algorithm groups those cells together. Inspect your batch columns.");
        return joint;
    }
}
