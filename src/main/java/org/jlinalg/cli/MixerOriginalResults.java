/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class MixerOriginalResults {
    private MixerOriginalResults() {}
    private static final Set<String> MODEL = Set.of("analysis","params");
    private static final Set<String> OUTPUT = Set.of("analysis","params","ci","options","optimize","inft_optimize");
    private static final Set<String> CURVES = Set.of("power","power_ci","qqplot","qqplot_bins","pdf","pdf_zgrid");

    static void checkLoadable(Path file, String dimension) throws IOException {
        JsonObject model = read(file, MODEL, null);
        validateParameters(model, dimension);
    }

    static void publish(Path file, Path table, String operation, List<String> warnings, Map<String,Object> evidence) throws IOException {
        boolean two = operation.endsWith("2");
        String dimension = two ? "bivariate" : "univariate";
        var curves = new LinkedHashMap<String,long[]>();
        JsonObject model = read(file, OUTPUT, curves);
        validateParameters(model, dimension);
        JsonObject options = object(model, "options");
        if (!operation.equals(text(options, "analysis"))) throw new IOException("Original result operation differs from requested " + operation);
        for (String name : List.of("num_snp","num_tag","sum_weights","totalhet")) {
            double n = numeric(options.get(name), name);
            if (!Double.isFinite(n) || n <= 0) throw new IOException("No reportable reference variants or positive analysis weights: " + name);
            evidence.put(name, n);
        }
        JsonObject ci = object(model, "ci");
        List<String> mandatory = two ? List.of("pi1","pi2","pi12","rg","dice","nc12@p9") : List.of("pi","h2","sig2_beta","sig2_zero","nc@p9");
        if (!ci.keySet().containsAll(mandatory)) throw new IOException("Original result lacks required " + dimension + " statistics");
        var rows = new ArrayList<String[]>();
        int undefined = 0;
        for (var metric : ci.entrySet()) {
            JsonObject summary = object(ci, metric.getKey());
            if (!summary.has("point_estimate")) throw new IOException("Missing point estimate for " + metric.getKey());
            for (var stat : summary.entrySet()) {
                double v = numeric(stat.getValue(), metric.getKey() + "/" + stat.getKey());
                if (!Double.isFinite(v)) undefined++;
                rows.add(new String[]{metric.getKey(), stat.getKey(), stat.getValue().getAsString()});
            }
        }
        if (undefined > 0) warnings.add("Original MiXeR reported " + undefined + " non-finite estimate or uncertainty values. Inspect results.tsv and original/model.json before interpreting those fields.");
        for (String name : List.of("optimize","inft_optimize")) {
            if (!model.has(name)) {
                if (name.equals("optimize") || !two) throw new IOException("Original optimizer record missing: " + name);
                continue;
            }
            JsonElement stages = model.get(name);
            if (!stages.isJsonArray()) throw new IOException("Invalid optimizer record " + name);
            for (JsonElement item : stages.getAsJsonArray()) {
                if (!item.isJsonArray() || item.getAsJsonArray().size()!=2) throw new IOException("Invalid optimization stage in " + name);
                JsonArray step = item.getAsJsonArray();
                if (!step.get(1).isJsonObject()) throw new IOException("Missing optimizer diagnostic in " + name);
                JsonObject info = step.get(1).getAsJsonObject();
                if (info.has("success") && !info.get("success").getAsBoolean()) warnings.add("Original " + name + " stage " + step.get(0).getAsString()
                        + " reported unsuccessful termination (" + (info.has("message") ? info.get("message").getAsString() : "see engine log")
                        + "). Review convergence and model fit before use.");
            }
        }
        if (operation.startsWith("test")) {
            List<String> expected = two ? List.of("pdf","pdf_zgrid","qqplot") : List.of("power","qqplot","qqplot_bins");
            if (!curves.keySet().containsAll(expected)) throw new IOException("Original test lacks expected power, PDF or QQ diagnostics: " + expected);
        }
        var counts = new LinkedHashMap<String,Object>();
        for (var entry : curves.entrySet()) {
            long finite = entry.getValue()[0], missing = entry.getValue()[1];
            counts.put(entry.getKey(), Map.of("finite_values", finite, "nonfinite_values", missing));
            if (finite == 0 || missing > 0) warnings.add("Original " + entry.getKey() + " contains " + finite + " finite and " + missing +
                    " non-finite diagnostic values. Inspect the underlying variant selection and curves in original/model.json.");
        }
        evidence.put("diagnostic_curve_values", counts);
        evidence.put("statistics", ci.size());
        FollowupSupport.table(table, List.of("metric","summary","value"), rows);
    }

    private static JsonObject read(Path file, Set<String> fields, Map<String,long[]> curves) throws IOException {
        if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing original MiXeR model " + file);
        var retained = new JsonObject();
        var seen = new HashSet<String>();
        try (JsonReader input = new JsonReader(Files.newBufferedReader(file))) {
            // Original Python JSON can include NaN and Infinity in diagnostics.
            input.setStrictness(Strictness.LENIENT);
            input.beginObject();
            while (input.hasNext()) {
                String key = input.nextName();
                if (!seen.add(key)) throw new IOException("Duplicate top-level MiXeR result key " + key);
                if (fields.contains(key)) retained.add(key, JsonParser.parseReader(input));
                else if (curves != null && CURVES.contains(key)) {
                    long[] count = new long[2];
                    countNumbers(input, count);
                    curves.put(key, count);
                } else input.skipValue();
            }
            input.endObject();
            if (input.peek() != JsonToken.END_DOCUMENT) throw new IOException("Trailing material in original MiXeR JSON");
        } catch (RuntimeException e) {
            throw new IOException("Invalid original MiXeR JSON in " + file + ": " + e.getMessage(),e);
        }
        return retained;
    }

    private static void countNumbers(JsonReader r, long[] n) throws IOException {
        switch (r.peek()) {
            case BEGIN_ARRAY -> {
                r.beginArray(); while (r.hasNext()) countNumbers(r, n); r.endArray();
            }
            case BEGIN_OBJECT -> {
                r.beginObject(); while (r.hasNext()) { r.nextName(); countNumbers(r, n); } r.endObject();
            }
            case NUMBER -> { double value = r.nextDouble(); n[Double.isFinite(value) ? 0 : 1]++; }
            case STRING -> {
                String value = r.nextString();
                if (Set.of("NaN","Infinity","-Infinity").contains(value)) n[1]++;
            }
            case NULL -> { r.nextNull(); n[1]++; }
            default -> r.skipValue();
        }
    }

    private static void validateParameters(JsonObject model, String dim) throws IOException {
        if (!dim.equals(text(model, "analysis"))) throw new IOException("Expected " + dim + " parameters in upstream JSON");
        JsonObject params = object(model, "params");
        boolean two = dim.equals("bivariate");
        for (String key : List.of("pi","sig2_beta","sig2_zero")) {
            JsonElement entry = params.get(key);
            boolean pi = key.equals("pi");
            if (two && (entry == null || !entry.isJsonArray() || entry.getAsJsonArray().size() != (pi ? 3 : 2)))
                throw new IOException("Invalid MiXeR model dimensions for " + key);
            int count = two ? entry.getAsJsonArray().size() : 1;
            double total = 0;
            for (int i=0; i<count; i++) {
                double value = numeric(two ? entry.getAsJsonArray().get(i) : entry, key);
                if (!Double.isFinite(value) || value < 0 || (pi && value > 1)) throw new IOException("Invalid MiXeR mixture or variance parameter " + key);
                total += value;
            }
            if (pi && total > 1 + 1e-12) throw new IOException("MiXeR causal mixture fractions sum to more than one");
        }
        if (two) for (String key : List.of("rho_beta","rho_zero")) {
            double value = numeric(params.get(key), key);
            if (!Double.isFinite(value) || Math.abs(value) > 1 + 1e-12) throw new IOException("Invalid MiXeR correlation " + key);
        }
    }
    private static double numeric(JsonElement value, String label) throws IOException {
        if (value == null || !value.isJsonPrimitive()) throw new IOException("Expected numeric MiXeR field " + label);
        try { return value.getAsDouble(); } catch (RuntimeException e) { throw new IOException("Invalid numeric MiXeR field " + label,e); }
    }
    private static String text(JsonObject obj, String key) throws IOException {
        if (!obj.has(key) || !obj.get(key).isJsonPrimitive()) throw new IOException("Missing original MiXeR field " + key);
        return obj.get(key).getAsString();
    }
    private static JsonObject object(JsonObject obj, String key) throws IOException {
        if (!obj.has(key) || !obj.get(key).isJsonObject()) throw new IOException("Missing original MiXeR object " + key);
        return obj.getAsJsonObject(key);
    }
}
