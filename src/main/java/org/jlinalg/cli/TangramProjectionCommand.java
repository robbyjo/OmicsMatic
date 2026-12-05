/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import org.jlinalg.spatial.TangramProjection;

import java.io.IOException;
import java.io.PrintStream;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Reads the dense AnnData mapping produced by Tangram's trainer and projects its cell annotations. */
final class TangramProjectionCommand {
    private static final String HELP = """
            tangram project-cell-annotations --mapping MAPPING.h5ad --spatial SPATIAL.h5ad --out NEW_DIR
                [--annotation cell_type] [--threshold 0.5]
            Writes results/cell-type-scores.tsv (spots by annotation) using Tangram 1.0.3 semantics.
            The mapping X must contain dense float32 or float64 values, with cells by spatial observations.
            Original 1.0.3 includes all mapping rows even when obs/F_out and a threshold are supplied.
            """;
    private static final String FILTER_WARNING =
            "Tangram 1.0.3 projects all mapping rows when F_out is present, including rows below the threshold. "
            + "An analysis that requires filtering must explicitly subset the mapping before projection.";
    private static final Set<String> OPTIONS = Set.of("mapping", "spatial", "out", "annotation", "threshold");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, OPTIONS);
            Path mapFile = Path.of(required(opts, "mapping"));
            Path spatialFile = Path.of(required(opts, "spatial"));
            double threshold = Double.parseDouble(opts.getOrDefault("threshold", "0.5"));
            transaction(opts, "tangram-project-cell-annotations", (directory, manifest) -> {
                manifest.put("tangram_version", "1.0.3");
                manifest.put("implementation", "native-java");
                manifest.put("input_sha256", Map.of("mapping", hash(mapFile), "spatial", hash(spatialFile)));
                try (HdfFile mapping = new HdfFile(mapFile); HdfFile spatial = new HdfFile(spatialFile)) {
                    project(mapping, spatial, opts.getOrDefault("annotation", "cell_type"), directory, manifest);
                }
                manifest.put("threshold", threshold);
            });
            Path warnings = Path.of(opts.get("out"), "WARNINGS.md");
            if (Files.exists(warnings)) err.println("WARNING. " + FILTER_WARNING);
            out.println("Tangram cell type scores written to " + Path.of(opts.get("out"), "results", "cell-type-scores.tsv"));
            return 0;
        } catch (Exception failure) {
            err.println("ERROR. Tangram projection failed. " + failure.getMessage());
            return 2;
        }
    }

    private static Group frame(HdfFile h5ad, String name) {
        if (h5ad.getChild(name) instanceof Group group) return group;
        throw new IllegalArgumentException("Expected an H5AD /" + name + " dataframe in " + h5ad.getFileAsPath());
    }

    private static void project(HdfFile mapping, HdfFile spatial, String annotation,
                                Path directory, Map<String, Object> manifest) throws IOException {
        if (!(mapping.getChild("X") instanceof Dataset matrix))
            throw new IllegalArgumentException("Supply a Tangram dense cell-by-spot mapping in /X.");
        if (matrix.getJavaType() != float.class && matrix.getJavaType() != double.class)
            throw new IllegalArgumentException("Mapping X must have float32 or float64 dtype.");
        Group obs = frame(mapping, "obs");
        Object[] labels = GsMapObs.column(obs, annotation);
        Object[] spots = GsMapObs.index(frame(mapping, "var"));
        if (!Arrays.equals(spots, GsMapObs.index(frame(spatial, "obs"))))
            throw new IllegalArgumentException("Mapping var index must equal the spatial obs index in the same order.");
        int[] shape = matrix.getDimensions();
        if (shape.length != 2 || shape[0] != labels.length || shape[1] != spots.length
                || GsMapObs.index(obs).length != labels.length)
            throw new IllegalArgumentException("AnnData axes and mapping X dimensions disagree.");

        boolean hasFilter = obs.getChild("F_out") != null;
        if (hasFilter) {
            Object[] filter = GsMapObs.column(obs, "F_out");
            if (filter.length != labels.length) throw new IllegalArgumentException("F_out length differs from the cell axis.");
            for (Object value : filter)
                if (value != null && !(value instanceof Number) && !(value instanceof Boolean))
                    throw new IllegalArgumentException("F_out must support a numeric threshold comparison.");
        }
        TangramProjection projection = new TangramProjection(labels, spots.length);
        int rowsPerBlock = Math.max(1, (1 << 20) / Math.max(1, spots.length));
        for (int start = 0; start < labels.length;) {
            int rows = Math.min(rowsPerBlock, labels.length - start);
            Object block = spots.length == 0 ? new double[0]
                    : matrix.getDataFlat(new long[]{start, 0}, new int[]{rows, spots.length});
            projection.addBlock(block, rows);
            start += rows;
        }
        writeTable(Files.createDirectory(directory.resolve("results")).resolve("cell-type-scores.tsv"),
                spots, projection.columns(), projection.scores());
        manifest.put("mapping_dtype", matrix.getJavaType() == float.class ? "float32" : "float64");
        manifest.put("scores_dtype", "float64");
        manifest.put("cells", labels.length);
        manifest.put("spots", spots.length);
        manifest.put("annotation_columns", projection.columns());
        if (hasFilter) Files.writeString(directory.resolve("WARNINGS.md"), "# Tangram projection warning\n\n" + FILTER_WARNING + "\n");
        manifest.put("has_F_out", hasFilter);
        manifest.put("rows_used", labels.length);
    }

    private static void writeTable(Path file, Object[] spots, List<String> columns, double[][] scores) throws IOException {
        try (var writer = Files.newBufferedWriter(file)) {
            String[] fields = new String[columns.size() + 1];
            fields[0] = "spot_id";
            for (int j = 0; j < columns.size(); j++) fields[j + 1] = columns.get(j);
            writeRow(writer, fields);
            for (int i = 0; i < spots.length; i++) {
                fields[0] = spots[i].toString();
                for (int j = 0; j < columns.size(); j++) {
                    double value = scores[i][j];
                    fields[j + 1] = Double.isNaN(value) ? "" : value == Double.POSITIVE_INFINITY ? "inf"
                            : value == Double.NEGATIVE_INFINITY ? "-inf" : Double.toString(value);
                }
                writeRow(writer, fields);
            }
        }
    }

    private static void writeRow(Writer writer, String[] fields) throws IOException {
        for (int i = 0; i < fields.length; i++) {
            if (i > 0) writer.write('\t');
            String value = fields[i];
            if (value.indexOf('\t') >= 0 || value.indexOf('"') >= 0 || value.indexOf('\n') >= 0 || value.indexOf('\r') >= 0) {
                writer.write('"');
                writer.write(value.replace("\"", "\"\""));
                writer.write('"');
            } else writer.write(value);
        }
        writer.write('\n');
    }

    private TangramProjectionCommand() {}
}
