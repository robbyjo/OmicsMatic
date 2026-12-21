/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.LdscAnnotations.*;

/** Select named hypotheses explicitly. Nuisance annotations stay outside the tested family. */
record LdscAnnotationInput(Map<Key,Value> values, List<Pin> sources) {
    private record Model(String format, String trait, Map<String,List<Key>> wanted) {}

    static LdscAnnotationInput read(Map<String,String> opts, String test) throws IOException {
        boolean models = opts.containsKey("models");
        if (models == opts.containsKey("input")) throw new IOException("Choose one of --input or --models");
        if (models && test.equals("coefficient-p")) throw new IOException("Use --input for reported coefficient_p");
        Pin plan = input(opts, models ? "models" : "input");
        List<Pin> sources = new ArrayList<>();
        sources.add(plan);
        Map<Path,Model> files = new LinkedHashMap<>();
        Map<Key,Value> values = new LinkedHashMap<>();
        Map<String,Integer> expected = new LinkedHashMap<>(), observed = new HashMap<>();
        try (var table = open(plan.path(),"family","family_size","trait","annotation")) {
            for (var row : table) {
                String family = label(row, "family");
                var key = new Key(family, label(row,"trait"), label(row,"annotation"));
                if (values.containsKey(key)) throw new IOException("Duplicate hypothesis " + key);
                int size = positive(field(row,"family_size"), "family_size");
                if (expected.computeIfAbsent(family, unused -> size) != size)
                    throw new IOException("Inconsistent family_size for " + family);
                observed.merge(family, 1, Integer::sum);
                if (values.size() >= 1_000_000) throw new IOException("More than one million hypotheses");
                if (models) {
                    String format = label(row, "format");
                    if (!Set.of("native","ldsc").contains(format))
                        throw new IOException("Expected format native or ldsc for " + key);
                    Path path = plan.path().resolveSibling(field(row,"path")).normalize();
                    var model = files.computeIfAbsent(path, unused -> new Model(format, key.trait(), new LinkedHashMap<>()));
                    if (!model.format().equals(format) || !model.trait().equals(key.trait()))
                        throw new IOException("One format and trait required per result file " + path);
                    model.wanted().computeIfAbsent(key.annotation(), unused -> new ArrayList<>()).add(key);
                    values.put(key, null);
                } else {
                    values.put(key, value(row, test, false));
                }
            }
        }
        if (values.isEmpty()) throw new IOException("No hypotheses supplied");
        for (String family : expected.keySet())
            if (!observed.get(family).equals(expected.get(family)))
                throw new IOException("Check family_size for " + family + ". Expected "
                        + expected.get(family) + " tests, observed " + observed.get(family));
        for (var entry : files.entrySet()) {
            Pin pin = Pin.read(entry.getKey());
            sources.add(pin);
            load(pin.path(), entry.getValue(), test, values);
        }
        return new LdscAnnotationInput(values, sources);
    }

    private static String label(CSVRecord row, String name) throws IOException {
        String s = field(row, name);
        if (!s.strip().equals(s) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check surrounding whitespace and control characters in " + name
                    + " at row " + row.getRecordNumber());
        return s;
    }

    private static void load(Path file, Model model, String test, Map<Key,Value> values) throws IOException {
        boolean upstream = model.format().equals("ldsc");
        String name = upstream ? "Category" : "annotation";
        Set<String> seen = new HashSet<>();
        try (var table = open(file, name)) {
            for (var row : table) {
                String id = label(row, name);
                if (!seen.add(id)) throw new IOException("Duplicate annotation " + id);
                List<Key> matches = model.wanted().get(id);
                if (matches == null) continue;
                Value value = value(row, test, upstream);
                for (Key k : matches) values.put(k, value);
            }
            for (String id : model.wanted().keySet())
                if (!seen.contains(id)) throw new IOException("Missing selected annotation " + id);
        } catch (IOException | IllegalArgumentException e) {
            throw new IOException(file + " (" + model.trait() + "). " + e.getMessage(), e);
        }
    }

    private static double readNumber(CSVRecord row, String name) throws IOException {
        return number(field(row, name), name + " at row " + row.getRecordNumber());
    }

    private static Value value(CSVRecord row, String test, boolean upstream) throws IOException {
        if (test.equals("z"))
            return Value.normal(readNumber(row, upstream ? "Coefficient_z-score" : "coefficient_z"));
        if (test.equals("coefficient")) {
            double se = readNumber(row, upstream ? "Coefficient_std_error" : "coefficient_se");
            if (se <= 0) throw new IOException("Expected positive coefficient SE at row " + row.getRecordNumber());
            return Value.normal(readNumber(row, upstream ? "Coefficient" : "coefficient") / se);
        }
        String prefix = test.equals("coefficient-p") ? "coefficient" : upstream ? "Enrichment" : "enrichment";
        String logName = prefix + "_log_p";
        double p = readNumber(row, prefix + "_p");
        if (p < 0 || p > 1) throw new IOException("Require 0 <= P <= 1 at row " + row.getRecordNumber());
        if (p == 0 && !row.isMapped(logName))
            throw new IOException("Zero P needs an unrounded finite " + logName + " at row " + row.getRecordNumber());
        double lp = row.isMapped(logName) ? readNumber(row, logName) : Math.log(p);
        if (lp > 0 || (p < Double.MIN_NORMAL ? Math.exp(lp) != p : Math.abs(Math.log(p) - lp) > 1e-10))
            throw new IOException("Inconsistent P and " + logName + " at row " + row.getRecordNumber());
        return new Value(Double.NaN, p, lp);
    }

    void verify(Map<String,Object> manifest) throws IOException {
        Map<String,String> hashes = new LinkedHashMap<>();
        for (Pin pin : sources) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                throw new IOException("Input content changed during analysis: " + pin.path());
            pin.check();
            hashes.put(pin.path().toString(), pin.sha256());
        }
        manifest.put("annotation_inputs_sha256", hashes);
    }
}
