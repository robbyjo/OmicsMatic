/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Column mappings for independent study effects and their sampling uncertainties. */
record MetaforInput(String effect, String uncertainty, boolean standardError, boolean moderatedT, String weight, String study,
                    List<String> numeric, List<String> factors, Map<String,String> references,
                    List<String> groups, boolean omit) {
    record Observation(long row, String study, double effect, double variance, double weight,
                       double[] numeric, String[] factors) {}
    record Design(List<String> terms, double[][] moderators) {}

    static MetaforInput from(Map<String,String> options) {
        if (List.of("se","variance","moderated-t").stream().filter(options::containsKey).count() > 1)
            throw new IllegalArgumentException("Choose one uncertainty column with --se, --variance or --moderated-t");
        List<String> numeric = names(options, "moderators"), factors = names(options, "factors");
        if (!Collections.disjoint(numeric, factors))
            throw new IllegalArgumentException("A moderator cannot be both numeric and categorical");
        var refs = new LinkedHashMap<String,String>();
        for (String item : names(options, "reference-levels")) {
            String[] pair = item.split("=", 2);
            if (pair.length != 2 || pair[1].isEmpty() || !factors.contains(pair[0]) || refs.put(pair[0], pair[1]) != null)
                throw new IllegalArgumentException("Use one --reference-levels factor=observed_level assignment per selected factor");
        }
        String na = options.getOrDefault("na-action","omit");
        if (!na.equals("omit") && !na.equals("fail")) throw new IllegalArgumentException("--na-action must be omit or fail");
        return new MetaforInput(options.getOrDefault("effect","yi"), options.getOrDefault("moderated-t", options.getOrDefault("se", options.getOrDefault("variance","vi"))),
                options.containsKey("se"), options.containsKey("moderated-t"), options.get("weights"), options.get("study"), numeric, factors, refs,
                names(options,"group-by"), na.equals("omit"));
    }

    static List<String> names(Map<String,String> options, String option) {
        if (!options.containsKey(option)) return List.of();
        var names = Arrays.stream(options.get(option).split(",", -1)).map(String::strip).toList();
        if (names.contains("") || new HashSet<>(names).size() != names.size())
            throw new IllegalArgumentException("--" + option + " requires distinct, nonempty comma-separated entries");
        return names;
    }

    List<String> required() {
        var columns = new ArrayList<>(List.of(effect, uncertainty));
        if (weight != null) columns.add(weight);
        if (study != null) columns.add(study);
        columns.addAll(numeric);
        columns.addAll(factors);
        columns.addAll(groups);
        return columns;
    }

    List<String> key(CSVRecord record) throws IOException {
        var key = new ArrayList<String>(groups.size());
        for (String name : groups) {
            String value = record.get(name);
            if (missing(value)) throw new IOException("Missing group key " + name + " in row " + record.getRecordNumber());
            key.add(value);
        }
        return key;
    }

    Observation read(CSVRecord record) throws IOException {
        double y = number(record, effect), v = number(record, uncertainty);
        if (moderatedT) v = y / v;
        if (!moderatedT && v <= 0) throw new IOException("Nonpositive " + uncertainty + " in row " + record.getRecordNumber());
        if (standardError || moderatedT) {
            v *= v;
            if (Double.isInfinite(v) || v == 0) throw new IOException("Squared standard error outside numeric range in row " + record.getRecordNumber());
        }
        double w = weight == null ? 1 : number(record, weight);
        if (w < 0) throw new IOException("Negative weight in row " + record.getRecordNumber());
        boolean incomplete = Double.isNaN(y) || Double.isNaN(v) || Double.isNaN(w);
        double[] x = new double[numeric.size()];
        for (int i = 0; i < x.length; i++) {
            x[i] = number(record, numeric.get(i));
            incomplete |= Double.isNaN(x[i]);
        }
        String[] f = new String[factors.size()];
        for (int i = 0; i < f.length; i++) {
            f[i] = record.get(factors.get(i));
            incomplete |= missing(f[i]);
        }
        String label = study == null ? Long.toString(record.getRecordNumber()) : record.get(study);
        incomplete |= missing(label);
        if (incomplete && !omit) throw new IOException("Missing selected value in row " + record.getRecordNumber() + " with --na-action fail");
        return incomplete ? null : new Observation(record.getRecordNumber(), label, y, v, w, x, f);
    }

    private static boolean missing(String raw) {
        return raw.isBlank() || raw.equals("NA") || raw.equals("NaN");
    }

    private static double number(CSVRecord row, String column) throws IOException {
        String raw = row.get(column).strip();
        if (missing(raw)) return Double.NaN;
        try {
            double value = Double.parseDouble(raw);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite number in " + column + ", row " + row.getRecordNumber() + ": " + raw);
    }

    Design design(List<Observation> observations) {
        List<String> terms = new ArrayList<>(List.of("intrcpt"));
        terms.addAll(numeric);
        var levels = new ArrayList<List<String>>();
        for (int j = 0; j < factors.size(); j++) {
            String name = factors.get(j);
            // Unsigned UTF-8 byte ordering reproduces R factor levels under LC_COLLATE=C.
            var ordered = new TreeSet<String>((a,b) -> Arrays.compareUnsigned(
                    a.getBytes(java.nio.charset.StandardCharsets.UTF_8), b.getBytes(java.nio.charset.StandardCharsets.UTF_8)));
            for (Observation record : observations) ordered.add(record.factors()[j]);
            if (ordered.size() < 2) throw new IllegalArgumentException("Factor " + name + " has fewer than two observed levels");
            String reference = references.getOrDefault(name, ordered.first());
            if (!ordered.remove(reference)) throw new IllegalArgumentException("Unobserved reference level " + reference + " for " + name);
            levels.add(List.copyOf(ordered));
            for (String value : ordered) terms.add(name + value);
        }
        if (new HashSet<>(terms).size() != terms.size()) throw new IllegalArgumentException("Model term labels collide; rename the columns or factor levels");
        double[][] design = new double[observations.size()][terms.size()-1];
        for (int i = 0; i < observations.size(); i++) {
            Observation row = observations.get(i);
            System.arraycopy(row.numeric(), 0, design[i], 0, numeric.size());
            int col = numeric.size();
            for (int j = 0; j < levels.size(); j++) {
                for (String level : levels.get(j)) design[i][col++] = level.equals(row.factors()[j]) ? 1 : 0;
            }
        }
        return new Design(terms, design);
    }
}
