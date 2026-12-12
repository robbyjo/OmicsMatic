/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import com.google.gson.JsonArray;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;

/** Evaluation-mode posterior mean from a fitted SysVI encoder. */
public final class SysviEncoder {
    private interface Layer { double[] apply(double[] x, double[] cov); }
    private record Tensor(int[] shape, float[] values) {}
    private record Covariate(String key, String kind, int width, Map<String,Integer> levels, float[] embedding) {}

    private final List<Layer> layers = new ArrayList<>();
    private final List<Covariate> covariates = new ArrayList<>();
    private final List<String> genes;
    private final String matrix;
    private final int dimensions;
    private final int covWidth;

    public static SysviEncoder load(Path file) throws IOException {
        try (var h = new HdfFile(file)) {
            return new SysviEncoder(h);
        }
    }

    private SysviEncoder(HdfFile h) throws IOException {
        if (!(h.getChild("schema") instanceof Dataset ds) || !(ds.getDataFlat() instanceof byte[] data))
            throw new IOException("Missing SysVI encoder schema. Supply the encoder.h5 from a successful fit.");
        JsonObject schema = JsonParser.parseString(new String(data, StandardCharsets.UTF_8)).getAsJsonObject();
        if (!"OmicsMatic-SysVI-mean-v1".equals(string(schema, "format"))) throw new IOException("Unrecognized encoder format.");
        genes = strings(schema.getAsJsonArray("genes"));
        if (genes.isEmpty() || new HashSet<>(genes).size() != genes.size()) throw new IOException("Expected distinct training feature names.");
        matrix = string(schema, "matrix");
        if (!matrix.equals("X") && !matrix.matches("layers/[^/]+")) throw new IOException("Invalid registered matrix path: " + matrix);
        dimensions = schema.get("latent_dimensions").getAsInt();
        int covSize = 0;
        for (var item : schema.getAsJsonArray("covariates")) {
            var c = item.getAsJsonObject();
            String name = string(c, "name"), kind = string(c, "kind");
            Map<String,Integer> levels = new LinkedHashMap<>();
            int width = 1;
            float[] embedding = null;
            if (!kind.equals("continuous")) {
                for (String label : strings(c.getAsJsonArray("levels"))) {
                    if (levels.putIfAbsent(label, levels.size()) != null) throw new IOException("Duplicate category for " + name);
                }
                if (levels.isEmpty()) throw new IOException("Missing training categories for " + name);
                if (kind.equals("embedding")) {
                    Tensor t = tensor(h, c, "weight", 2);
                    if (t.shape[0] != levels.size()) throw new IOException("Wrong embedding dimensions for " + name);
                    width = t.shape[1];
                    embedding = t.values;
                } else if (kind.equals("onehot")) {
                    width = levels.size() > 1 ? levels.size() : 0;
                } else throw new IOException("Unrecognized covariate encoding " + kind);
            }
            covariates.add(new Covariate(name, kind, width, levels, embedding));
            covSize = Math.addExact(covSize, width);
        }
        covWidth = covSize;
        int width = genes.size();
        for (var instruction : schema.getAsJsonArray("operations")) {
            JsonObject op = instruction.getAsJsonObject();
            String type = string(op, "type");
            switch (type) {
                case "linear" -> {
                    Tensor w = tensor(h, op, "weight", 2);
                    boolean cov = op.get("cov").getAsBoolean();
                    if (w.shape[1] != width + (cov ? covWidth : 0)) throw new IOException("Inconsistent linear-layer input dimensions.");
                    float[] bias = optionalVector(h, op, "bias", w.shape[0]);
                    layers.add((x, c) -> linear(x, c, cov, w, bias));
                    width = w.shape[0];
                }
                case "batch_norm" -> {
                    float[] mean = vector(h, op, "mean", width), variance = vector(h, op, "var", width);
                    float[] scale = optionalVector(h, op, "weight", width), bias = optionalVector(h, op, "bias", width);
                    double eps = epsilon(op);
                    for (float v : variance) if (v < 0) throw new IOException("Negative running variance.");
                    layers.add((x, c) -> {
                        for (int j=0; j<x.length; j++) x[j] = affine((x[j]-mean[j])/Math.sqrt(variance[j]+eps), scale, bias, j);
                        return x;
                    });
                }
                case "layer_norm" -> {
                    if (op.get("width").getAsInt() != width) throw new IOException("Inconsistent LayerNorm shape.");
                    double eps = epsilon(op);
                    float[] scale = optionalVector(h, op, "weight", width), bias = optionalVector(h, op, "bias", width);
                    layers.add((x, c) -> {
                        double mean = 0, variance = 0;
                        for (double v : x) mean += v;
                        mean /= x.length;
                        for (double v : x) variance += (v-mean)*(v-mean);
                        double sd = Math.sqrt(variance / x.length + eps);
                        for (int j=0; j<x.length; j++) x[j] = affine((x[j]-mean)/sd, scale, bias, j);
                        return x;
                    });
                }
                case "relu", "leaky_relu", "elu" -> {
                    double slope = type.equals("leaky_relu") ? op.get("slope").getAsDouble() : 0;
                    double alpha = type.equals("elu") ? op.get("alpha").getAsDouble() : 0;
                    layers.add((x,c) -> {
                        for (int j=0; j<x.length; j++) if (x[j]<0) x[j] = type.equals("elu") ? alpha*Math.expm1(x[j]) : slope*x[j];
                        return x;
                    });
                }
                default -> throw new IOException("Unsupported fitted operation " + type);
            }
        }
        if (layers.isEmpty() || dimensions != width || width <= 0) throw new IOException("Inconsistent exported posterior-mean dimensions.");
    }

    private static double epsilon(JsonObject op) throws IOException {
        double eps = op.get("eps").getAsDouble();
        if (!Double.isFinite(eps) || eps <= 0) throw new IOException("Invalid normalization epsilon");
        return eps;
    }

    private static double affine(double value, float[] scale, float[] bias, int j) {
        return (float)(value * (scale == null ? 1 : scale[j]) + (bias == null ? 0 : bias[j]));
    }

    private static double[] linear(double[] x, double[] cov, boolean inject, Tensor w, float[] bias) {
        double[] out = new double[w.shape[0]];
        for (int j=0; j<out.length; j++) {
            int offset = j * w.shape[1];
            double v = bias == null ? 0 : bias[j];
            for (int i=0; i<x.length; i++) v += w.values[offset+i] * x[i];
            if (inject) for (int i=0; i<cov.length; i++) v += w.values[offset+x.length+i] * cov[i];
            out[j] = (float)v;
        }
        return out;
    }

    private static String string(JsonObject obj, String name) { return obj.get(name).getAsString(); }

    private static List<String> strings(JsonArray array) {
        var values = new ArrayList<String>(array.size());
        for (var el : array) values.add(el.getAsString());
        return List.copyOf(values);
    }

    private static Tensor tensor(HdfFile h, JsonObject op, String key, int rank) throws IOException {
        String name = string(op, key);
        if (!name.matches("w[0-9]+") || !(h.getChild(name) instanceof Dataset d) || d.getDimensions().length != rank)
            throw new IOException("Missing or malformed fitted tensor " + name);
        int[] shape = d.getDimensions();
        int count = 1;
        for (int n : shape) {
            if (n <= 0) throw new IOException("Empty tensor " + name);
            count = Math.multiplyExact(count, n);
        }
        if (!(d.getDataFlat() instanceof float[] values) || values.length != count) throw new IOException("Expected a float32 tensor at " + name);
        for (float v : values) if (!Float.isFinite(v)) throw new IOException("Nonfinite fitted tensor " + name);
        return new Tensor(shape,values);
    }

    private static float[] vector(HdfFile h, JsonObject op, String key, int width) throws IOException {
        Tensor t = tensor(h, op, key, 1);
        if (t.values.length != width) throw new IOException("Inconsistent dimensions for " + key);
        return t.values;
    }

    private static float[] optionalVector(HdfFile h, JsonObject op, String key, int width) throws IOException {
        return op.get(key).isJsonNull() ? null : vector(h, op, key, width);
    }

    public List<String> features() { return genes; }
    public String matrix() { return matrix; }
    public int dimensions() { return dimensions; }
    public List<String> covariateNames() { return covariates.stream().map(Covariate::key).toList(); }

    /** Expression must use the trained feature order. Covariates follow covariateNames(). */
    public double[] encode(double[] expression, Object[] values) throws IOException {
        if (expression.length != genes.size() || values.length != covariates.size()) throw new IOException("Wrong number of features or covariates.");
        double[] x = expression.clone(), cov = new double[covWidth];
        for (int i=0; i<x.length; i++) {
            x[i] = (float)x[i];
            if (!Double.isFinite(x[i])) throw new IOException("Nonfinite expression for " + genes.get(i));
        }
        int pos = 0;
        for (int i=0; i<values.length; i++) {
            Covariate c = covariates.get(i);
            Object value = values[i];
            if (value == null) throw new IOException("Missing covariate " + c.key);
            if (c.kind.equals("continuous")) {
                if (!(value instanceof Number n) || !Float.isFinite(n.floatValue())) throw new IOException("Provide finite numbers for " + c.key);
                cov[pos] = n.floatValue();
            } else {
                String text = value instanceof Boolean b ? (b ? "True" : "False") : value.toString();
                Integer category = c.levels.get(text);
                if (category == null) throw new IOException("Unknown category '" + text + "' for " + c.key + ". Use categories seen during training.");
                if (c.embedding != null) {
                    for (int j=0; j<c.width; j++) cov[pos+j] = c.embedding[category*c.width+j];
                } else if (c.width > 0) cov[pos+category] = 1;
            }
            pos += c.width;
        }
        for (Layer layer : layers) x = layer.apply(x, cov);
        for (double v : x) if (!Double.isFinite(v)) throw new IOException("Nonfinite posterior mean. Check the expression scale and trained weights.");
        return x;
    }
}
