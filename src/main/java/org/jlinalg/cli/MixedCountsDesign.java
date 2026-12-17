/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Select and validate complete observations before constructing the mixed-model formula. */
final class MixedCountsDesign {
    private MixedCountsDesign() {}

    private static final Set<String> FAMILIES = Set.of("compois","nbinom1","nbinom2","beta");
    private static final Pattern NAME = Pattern.compile("[A-Za-z][A-Za-z0-9_]*");
    private static final Set<String> RESERVED = Set.of(
            "if","else","repeat","while","function","for","in","next","break",
            "TRUE","FALSE","NULL","Inf","NaN","NA","NA_integer_","NA_real_","NA_complex_","NA_character_");

    static Map<String,Object> prepare(Path input, Path destination, Map<String,String> opts) throws IOException {
        String family = required(opts, "family");
        if (!FAMILIES.contains(family)) throw new IOException("Choose compois, nbinom1, nbinom2 or beta for --family");
        String response = name(required(opts, "response"));
        var predictors = new LinkedHashSet<String>();
        var terms = parseTerms(required(opts, "terms"), predictors);
        for (String predictor : predictors) {
            if (!terms.containsKey(Set.of(predictor)))
                throw new IOException("Include the main effect " + predictor + " in --terms for its interactions");
        }
        List<String> test = droppedTerms(opts, terms);
        List<String> factors = columns(opts, "factors");
        if (!predictors.containsAll(factors))
            throw new IOException("Choose --factors from the predictors in --terms");
        List<String> random = columns(opts, "random");
        String offset = opts.containsKey("offset") ? name(required(opts, "offset")) : "";

        var selected = new ArrayList<>(List.of("id", response));
        selected.addAll(predictors);
        selected.addAll(random);
        if (!offset.isEmpty()) selected.add(offset);
        if (new HashSet<>(selected).size() != selected.size())
            throw new IOException("Use distinct columns for id, response, fixed predictors, random groups and offset");

        var numeric = new ArrayList<>(predictors);
        numeric.removeAll(factors);
        int rows = stage(input, destination, selected, family, factors, random);

        var meta = new LinkedHashMap<String,Object>();
        meta.put("family", family);
        meta.put("response", response);
        meta.put("terms", List.copyOf(terms.values()));
        meta.put("test", test);
        meta.put("factors", factors);
        meta.put("random", random);
        meta.put("numeric", List.copyOf(numeric));
        meta.put("offset", offset);
        meta.put("rows", rows);
        return meta;
    }

    private static String required(Map<String,String> opts, String key) throws IOException {
        String raw = opts.get(key);
        if (raw == null || raw.isBlank() || raw.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Supply a nonblank --" + key + " without control characters");
        return raw.strip();
    }

    private static String name(String text) throws IOException {
        if (!NAME.matcher(text).matches() || RESERVED.contains(text))
            throw new IOException("Use a nonreserved column name starting with an ASCII letter and containing only "
                    + "letters, digits or underscores. Check " + text);
        return text;
    }

    private static List<String> columns(Map<String,String> opts, String key) throws IOException {
        if (!opts.containsKey(key)) return List.of();
        var columns = new LinkedHashSet<String>();
        for (String item : required(opts,key).split(",",-1)) {
            if (!columns.add(name(item.strip()))) throw new IOException("Use each column only once in --" + key);
        }
        return List.copyOf(columns);
    }

    // Set keys identify permutations of the same interaction. Keep the original
    // spelling and insertion order separately for the model and its output labels.
    private static Map<Set<String>,String> parseTerms(String raw, Set<String> predictors) throws IOException {
        var result = new LinkedHashMap<Set<String>,String>();
        for (String item : raw.split(",",-1)) {
            String term = item.strip();
            String[] parts = term.split(":",-1);
            if (parts.length > 3) throw new IOException("Use at most three predictors in an interaction");
            var members = new LinkedHashSet<String>();
            for (String part : parts) {
                if (!members.add(name(part))) throw new IOException("Repeated predictor in " + term);
            }
            if (result.putIfAbsent(members, term) != null)
                throw new IOException("Duplicate model term including reordered interactions. Check " + term);
            predictors.addAll(members);
        }
        return result;
    }

    private static List<String> droppedTerms(Map<String,String> opts, Map<Set<String>,String> terms)
            throws IOException {
        if (!opts.containsKey("test")) return List.of();
        var drop = parseTerms(required(opts,"test"), new HashSet<>());
        var result = new ArrayList<String>();
        for (var key : drop.keySet()) {
            if (!terms.containsKey(key)) throw new IOException("Choose --test terms from --terms. Check " + drop.get(key));
            for (var other : terms.keySet()) {
                if (!drop.containsKey(other) && other.containsAll(key))
                    throw new IOException("Also drop " + terms.get(other) + " when testing " + terms.get(key)
                            + " to preserve the reduced model hierarchy");
            }
            result.add(terms.get(key));
        }
        return List.copyOf(result);
    }

    private static void numeric(String value, String column, String family) throws IOException {
        double parsed = number(value, column);
        // Double parsing alone rounds large integers and near-integer fractions.
        // Compare against the original decimal token before passing counts to R.
        BigDecimal decimal;
        try {
            decimal = new BigDecimal(value);
        } catch (NumberFormatException ex) {
            throw new IOException("Use decimal numbers in " + column, ex);
        }
        if (parsed == 0 && decimal.signum() != 0) throw new IOException("Underflow in " + column + ". Check the scale");
        if (family == null) return;
        if (family.equals("beta")) {
            if (!(parsed > 0 && parsed < 1))
                throw new IOException("Beta responses must be strictly between 0 and 1");
        } else if (parsed < 0 || parsed != Math.rint(parsed) || decimal.compareTo(new BigDecimal(parsed)) != 0) {
            throw new IOException("Supply exactly representable nonnegative integer counts in " + column);
        }
    }

    private static int stage(Path input, Path destination, List<String> columns, String family,
                             List<String> factors, List<String> random) throws IOException {
        if (Files.exists(destination) && Files.isSameFile(input,destination))
            throw new IOException("Keep the original input separate from the prepared design");
        var ids = new HashSet<String>();
        var categories = new HashSet<>(factors);
        var levels = new LinkedHashMap<String,Set<String>>();
        for (String group : random) levels.put(group, new HashSet<>());
        String[] header = columns.toArray(String[]::new);
        Path temp = Files.createTempFile(destination.toAbsolutePath().getParent(), ".design-", ".tsv");
        try {
            try (var data = open(input,header);
                 var output = new VariantScoreAnalysis.TableWriter(Files.newBufferedWriter(temp))) {
                output.printRecord((Object[]) header);
                String[] values = new String[header.length];
                for (var row : data) {
                    for (int j = 0; j < header.length; j++) {
                        String col = header[j];
                        String value = field(row,col);
                        if (value.strip().equals("NA") || value.codePoints().anyMatch(Character::isISOControl))
                            throw new IOException("Use complete values without control characters in " + col
                                    + " at data row " + row.getRecordNumber());
                        if (j == 0) {
                            if (!ids.add(value)) throw new IOException("Duplicate id at data row " + row.getRecordNumber());
                        } else if (levels.containsKey(col)) {
                            levels.get(col).add(value);
                        } else if (!categories.contains(col)) {
                            numeric(value, col, j == 1 ? family : null);
                        }
                        values[j] = value;
                    }
                    output.printRecord((Object[]) values);
                }
            } catch (UncheckedIOException ex) {
                throw new IOException("Invalid TSV. Check quoting and field counts", ex.getCause());
            } catch (IllegalArgumentException ex) {
                throw new IOException("Check the TSV header and fields", ex);
            }
            if (ids.isEmpty()) throw new IOException("Supply at least one complete data row");
            for (var entry : levels.entrySet()) {
                int n = entry.getValue().size();
                if (n < 2 || n == ids.size())
                    throw new IOException("Use at least two distinct groups with some repeated observations in "
                            + entry.getKey());
            }
            Files.move(temp, destination, java.nio.file.StandardCopyOption.REPLACE_EXISTING);
            return ids.size();
        } finally {
            Files.deleteIfExists(temp);
        }
    }
}
