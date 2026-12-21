/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Evaluate explicitly assigned GC/FID peaks on the full corrected-area scale. */
final class ChemProfile {
    private ChemProfile() {}

    private record Key(String sample, String peak) {}
    private record Assignment(String trait, String group, BigDecimal factor) {
        boolean included() { return !group.equals("EXCLUDE"); }
    }
    private record Ratio(String name, String numerator, String denominator) {}

    private static final class Sample {
        final Map<String,BigDecimal> components = new LinkedHashMap<>();
        BigDecimal total = BigDecimal.ZERO;
    }

    private static BigDecimal positiveFinite(BigDecimal x, String label) throws IOException {
        double v = x.doubleValue();
        if (!(v > 0) || !Double.isFinite(v))
            throw new IOException("Expected positive finite " + label + ". Check peak values and multiplier units");
        return x;
    }

    private static BigDecimal amount(CSVRecord row, String name) throws IOException {
        try {
            return positiveFinite(new BigDecimal(field(row, name)), name);
        } catch (NumberFormatException ex) {
            throw new IOException("Expected decimal " + name + " at row " + row.getRecordNumber(), ex);
        }
    }

    private static Key key(CSVRecord row) throws IOException {
        return new Key(field(row, "SAMPLE"), field(row, "PEAK"));
    }

    private static Map<Key,BigDecimal> areas(Path path) throws IOException {
        var areas = new LinkedHashMap<Key,BigDecimal>();
        try (var table = open(path, "SAMPLE", "PEAK", "AREA")) {
            for (var row : table) {
                var key = key(row);
                if (areas.putIfAbsent(key, amount(row, "AREA")) != null)
                    throw new IOException("Duplicate area for " + key.sample + " peak " + key.peak);
            }
        }
        if (areas.isEmpty()) throw new Unavailable("Supply a populated peak area table");
        return areas;
    }

    private static Map<Key,Assignment> assignments(Path path, Set<Key> keys) throws IOException {
        var assignments = new HashMap<Key,Assignment>();
        var classes = new HashMap<String,String>();
        try (var table = open(path, "SAMPLE", "PEAK", "TRAIT", "CLASS", "MULTIPLIER")) {
            for (var row : table) {
                var key = key(row);
                var a = new Assignment(field(row, "TRAIT"), field(row, "CLASS"), amount(row, "MULTIPLIER"));
                if (!keys.contains(key))
                    throw new IOException("No area for assignment " + key.sample + " peak " + key.peak);
                if (assignments.putIfAbsent(key, a) != null)
                    throw new IOException("Duplicate assignment for " + key.sample + " peak " + key.peak);
                if (!a.group.equals(classes.computeIfAbsent(a.trait, t -> a.group)))
                    throw new IOException("Use one CLASS across all samples and peaks for " + a.trait);
                for (String reserved : List.of("EXCLUDE", "OTHER"))
                    if (a.group.equalsIgnoreCase(reserved) && !a.group.equals(reserved))
                        throw new IOException("Spell reserved CLASS " + reserved + " in uppercase");
            }
        }
        for (var key : keys)
            if (!assignments.containsKey(key))
                throw new IOException("Assign every peak, including " + key.sample + " peak " + key.peak);
        return assignments;
    }

    private static List<Ratio> ratios(Pin pin, Set<String> components, Set<String> groups) throws IOException {
        if (pin == null) return List.of();
        var definitions = new ArrayList<Ratio>();
        var names = new HashSet<String>();
        try (var table = open(pin.path(), "TRAIT", "NUMERATOR", "DENOMINATOR")) {
            for (var row : table) {
                var r = new Ratio(field(row, "TRAIT"), field(row, "NUMERATOR"), field(row, "DENOMINATOR"));
                if (!names.add(r.name) || components.contains(r.name) || groups.contains(r.name))
                    throw new IOException("Duplicate or conflicting ratio TRAIT " + r.name);
                if (r.numerator.equals(r.denominator) || !components.contains(r.numerator)
                        || !components.contains(r.denominator))
                    throw new IOException("Select two distinct included component identifiers for " + r.name);
                definitions.add(r);
            }
        }
        if (definitions.isEmpty()) throw new IOException("Supply ratio definitions or omit --ratios");
        return definitions;
    }

    private static BigDecimal percent(BigDecimal area, BigDecimal total) throws IOException {
        return positiveFinite(area.scaleByPowerOfTen(2).divide(total, MathContext.DECIMAL128), "area percentage");
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        Pin areaPin = input(opts, "areas"), assignmentPin = input(opts, "assignments");
        Pin ratioPin = opts.containsKey("ratios") ? input(opts, "ratios") : null;
        manifest.put("areas_sha256", areaPin.sha256());
        manifest.put("assignments_sha256", assignmentPin.sha256());
        if (ratioPin != null) manifest.put("ratios_sha256", ratioPin.sha256());

        var areas = areas(areaPin.path());
        var assignments = assignments(assignmentPin.path(), areas.keySet());
        var samples = new LinkedHashMap<String,Sample>();
        var components = new LinkedHashSet<String>();
        var groups = new LinkedHashMap<String,Set<String>>();
        for (var entry : areas.entrySet()) {
            var sample = samples.computeIfAbsent(entry.getKey().sample, k -> new Sample());
            var a = assignments.get(entry.getKey());
            BigDecimal corrected = positiveFinite(entry.getValue().multiply(a.factor), "corrected peak area");
            if (!a.included()) continue;
            sample.total = sample.total.add(corrected);
            sample.components.merge(a.trait, corrected, BigDecimal::add);
            components.add(a.trait);
            if (!a.group.equals("OTHER"))
                groups.computeIfAbsent(a.group, k -> new LinkedHashSet<>()).add(a.trait);
        }
        for (var entry : samples.entrySet())
            positiveFinite(entry.getValue().total, "included area total for " + entry.getKey());
        for (String name : groups.keySet())
            if (components.contains(name))
                throw new IOException("Use different TRAIT and CLASS identifiers for " + name);
        var ratios = ratios(ratioPin, components, groups.keySet());

        try (var audit = output(dir, "corrected.tsv", "SAMPLE", "PEAK", "TRAIT", "CLASS",
                "AREA", "MULTIPLIER", "CORRECTED", "INCLUDED", "TOTAL")) {
            for (var entry : areas.entrySet()) {
                var k = entry.getKey();
                var a = assignments.get(k);
                var raw = entry.getValue();
                audit.printRecord(k.sample, k.peak, a.trait, a.group, raw, a.factor, raw.multiply(a.factor),
                        a.included() ? "TRUE" : "FALSE", samples.get(k.sample).total);
            }
        }
        int missing = 0;
        try (var out = output(dir, "profiles.tsv", "SAMPLE", "TRAIT", "KIND", "VALUE")) {
            for (var entry : samples.entrySet()) {
                String id = entry.getKey();
                var sample = entry.getValue();
                var observed = sample.components;
                for (String trait : components) {
                    BigDecimal x = observed.get(trait);
                    if (x == null) missing++;
                    out.printRecord(id, trait, "COMPONENT", x == null ? "NA" : percent(x, sample.total));
                }
                for (var group : groups.entrySet()) {
                    // Require every constituent assigned to this class anywhere in the cohort.
                    boolean complete = observed.keySet().containsAll(group.getValue());
                    BigDecimal sum = BigDecimal.ZERO;
                    if (complete) {
                        for (String trait : group.getValue()) sum = sum.add(observed.get(trait));
                    } else missing++;
                    out.printRecord(id, group.getKey(), "CLASS", complete ? percent(sum, sample.total) : "NA");
                }
                for (Ratio r : ratios) {
                    var x = observed.get(r.numerator);
                    var y = observed.get(r.denominator);
                    if (x == null || y == null) {
                        missing++;
                        out.printRecord(id, r.name, "RATIO", "NA");
                    } else {
                        out.printRecord(id, r.name, "RATIO",
                                positiveFinite(x.divide(y, MathContext.DECIMAL128), "ratio " + r.name));
                    }
                }
            }
        }
        areaPin.check();
        assignmentPin.check();
        if (ratioPin != null) ratioPin.check();
        manifest.put("samples", samples.size());
        manifest.put("peaks", areas.size());
        manifest.put("missing_values", missing);
        warnings.add("WARNING. Verify peak identities, response multipliers and full fatty-acid coverage. "
                + "For R049, do not normalize only the published subset. Use OTHER for unlisted fatty acids "
                + "in the denominator and EXCLUDE for standards. Check totals in corrected.tsv.");
        if (missing > 0) warnings.add("WARNING. " + missing + " profile values are NA due to missing components. "
                + "Check sample coverage and assignments. Incomplete classes and ratios are withheld.");
    }
}
