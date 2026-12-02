/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Numeric CPU inference for an exported AutoComplete 1.0.0 network. */
final class AutoCompleteModel {
    private record Layer(int in, int out, float[] weights, float[] biases) {}
    private final List<String> traits = new ArrayList<>();
    private final List<Layer> layers = new ArrayList<>();
    private final int continuous;
    private final double[] means, deviations;

    AutoCompleteModel(Path file) throws IOException {
        long size = Files.size(file);
        if (size > 268435456) throw new IOException("Model exceeds 256 MiB");
        try (var input = new DataInputStream(new BufferedInputStream(Files.newInputStream(file)))) {
            if (!Arrays.equals(input.readNBytes(8), "OMAC0001".getBytes(StandardCharsets.US_ASCII)))
                throw new IOException("Expected an OmicsMatic AutoComplete numeric model");
            int count = input.readInt();
            continuous = input.readInt();
            int depth = input.readInt();
            if (count < 1 || count > 100000 || continuous < 0 || continuous > count || depth < 2 || depth > 256 || depth % 2 != 0)
                throw new IOException("Invalid numeric model dimensions");
            means = new double[count];
            deviations = new double[count];
            var seen = new HashSet<String>();
            for (int i = 0; i < count; i++) {
                int length = input.readInt();
                if (length < 1 || length > 65536) throw new IOException("Invalid trait name length");
                String name = new String(input.readNBytes(length), StandardCharsets.UTF_8);
                if (name.isBlank() || !seen.add(name)) throw new IOException("Blank or repeated trait in model");
                traits.add(name);
                means[i] = input.readDouble();
                deviations[i] = input.readDouble();
                if (!Double.isFinite(means[i]) || !Double.isFinite(deviations[i]) || deviations[i] <= 0)
                    throw new IOException("Invalid normalization for " + name);
            }
            int previous = count;
            long budget = size;
            for (int i = 0; i < depth; i++) {
                int in = input.readInt(), out = input.readInt();
                long parameters = (long) in * out + out;
                if (in != previous || out < 1 || parameters > budget / Float.BYTES)
                    throw new IOException("Inconsistent network dimensions");
                budget -= parameters * Float.BYTES;
                layers.add(new Layer(in, out, floats(input, in * out), floats(input, out)));
                previous = out;
            }
            if (previous != count || input.read() != -1) throw new IOException("Invalid final model width or extra bytes");
        }
    }

    private static float[] floats(DataInputStream input, int count) throws IOException {
        float[] values = new float[count];
        for (int i = 0; i < count; i++) {
            values[i] = input.readFloat();
            if (!Float.isFinite(values[i])) throw new IOException("Invalid nonfinite network parameter");
        }
        return values;
    }

    private float[] predict(float[] values) {
        for (int i = 0; i < layers.size(); i++) {
            var layer = layers.get(i);
            float[] next = new float[layer.out];
            for (int j = 0; j < next.length; j++) {
                float sum = 0;
                int offset = j * layer.in;
                for (int k = 0; k < layer.in; k++) sum += values[k] * layer.weights[offset + k];
                sum += layer.biases[j];
                next[j] = i + 1 < layers.size() && sum < 0 ? 0.01f * sum : sum;
            }
            values = next;
        }
        return values;
    }

    Map<String,Object> apply(Path source, String id, Path output) throws IOException {
        long rows = 0, filled = 0;
        var ids = new HashSet<String>();
        try (var reader = Files.newBufferedReader(source); var writer = Files.newBufferedWriter(output)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Empty input");
            if (first.startsWith("\uFEFF")) first = first.substring(1);
            var header = DelimitedData.parse(first, ',', 1, source);
            int idCol = header.indexOf(id);
            if (idCol < 0 || header.size() != traits.size() + 1 || new HashSet<>(header).size() != header.size() || traits.contains(id))
                throw new IOException("Input requires one ID and every stored trait exactly once");
            var cols = new int[traits.size()];
            for (int i = 0; i < cols.length; i++) {
                cols[i] = header.indexOf(traits.get(i));
                if (cols[i] < 0) throw new IOException("Missing model trait " + traits.get(i));
            }
            writeRow(writer, header);
            String line;
            while ((line = reader.readLine()) != null) {
                var fields = DelimitedData.parse(line, ',', ++rows + 1, source);
                if (fields.size() != header.size() || fields.get(idCol).isBlank() || !ids.add(fields.get(idCol)))
                    throw new IOException("Wrong field count, blank ID or duplicate ID at data row " + rows);
                float[] values = new float[cols.length];
                boolean missing = false;
                for (int i = 0; i < cols.length; i++) {
                    String value = fields.get(cols[i]);
                    if (value.isEmpty()) { missing = true; continue; }
                    double number = FollowupSupport.finite(value, traits.get(i));
                    values[i] = (float)((number - means[i]) / deviations[i]);
                    if (!Float.isFinite(values[i])) throw new IOException("Normalized value overflow for " + traits.get(i));
                }
                if (missing) {
                    float[] result = predict(values);
                    for (int i = 0; i < cols.length; i++) {
                        if (!fields.get(cols[i]).isEmpty()) continue;
                        float raw = result[i];
                        if (i >= continuous) raw = (float)(1 / (1 + Math.exp(-raw)));
                        float scaled = (float)(raw * deviations[i]);
                        float value = (float)(scaled + means[i]);
                        if (!Float.isFinite(value)) throw new IOException("Nonfinite prediction for " + traits.get(i));
                        fields.set(cols[i], Double.toString(value));
                        filled++;
                    }
                }
                writeRow(writer, fields);
            }
            if (rows == 0) throw new IOException("Input has no participant rows");
        }
        return Map.of("target_rows", rows, "filled", filled, "binary_traits", traits.subList(continuous, traits.size()));
    }

    private static void writeRow(Writer out, List<String> fields) throws IOException {
        for (int i = 0; i < fields.size(); i++) {
            if (i > 0) out.write(',');
            String s = fields.get(i);
            if (s.indexOf(',') >= 0 || s.indexOf('"') >= 0) out.write("\"" + s.replace("\"", "\"\"") + "\"");
            else out.write(s);
        }
        out.write('\n');
    }
}
