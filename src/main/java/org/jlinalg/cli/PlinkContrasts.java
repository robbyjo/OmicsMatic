/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.PlinkStrata.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Explicit binary case definitions with potentially overlapping participants. */
final class PlinkContrasts {
    private PlinkContrasts() {}

    static List<String> names(String value, List<String> covariates) throws IOException {
        var labels = List.of(value.split(",", -1));
        if (labels.size() < 2 || labels.size() > 64)
            throw new IOException("Select 2 to 64 contrast columns");
        var used = new TreeSet<String>(String.CASE_INSENSITIVE_ORDER);
        used.addAll(List.of("fid", "iid", "phenotype", "NA"));
        for (var list : List.of(labels, covariates)) {
            for (String name : list) {
                if (!name.matches("[A-Za-z][A-Za-z0-9_]{0,63}") || !used.add(name))
                    throw new IOException("Use distinct simple names for contrasts and covariates");
            }
        }
        return labels;
    }

    static Map<String,List<Row>> read(Path cohort, List<PlinkGlmInputs.Id> ids, List<String> labels,
            List<String> covariates, String coding, String missing) throws IOException {
        if (!Set.of("0/1", "1/2").contains(coding)) throw new IOException("Declare --binary-coding 0/1 or 1/2");
        if (!Set.of("exclude", "error").contains(missing)) throw new IOException("Specify --missing exclude or error");
        var header = new ArrayList<>(List.of("fid", "iid"));
        header.addAll(labels);
        header.addAll(covariates);
        var index = new HashMap<PlinkGlmInputs.Id,Integer>();
        for (int i = 0; i < ids.size(); i++)
            if (index.put(ids.get(i), i) != null) throw new IOException("Duplicate genotype FID/IID");
        var groups = new LinkedHashMap<String,List<Row>>();
        for (String name : labels) groups.put(name, new ArrayList<>());
        int low = coding.equals("0/1") ? 0 : 1;
        try (var input = PlinkGlmInputs.limited(cohort, 64L << 20)) {
            if (!String.join("\t", header).equals(PlinkGlmInputs.line(input, 16384)))
                throw new IOException("Use the exact TSV header " + String.join(" ", header));
            int lineNumber = 1;
            for (String line; (line = PlinkGlmInputs.line(input, 16384)) != null;) {
                lineNumber++;
                String[] f = line.split("\t", -1);
                if (f.length != header.size()) throw new IOException("Wrong cohort width at line " + lineNumber);
                Integer i = index.remove(new PlinkGlmInputs.Id(f[0], f[1]));
                if (i == null) throw new IOException("Unknown or duplicate FID/IID at line " + lineNumber);
                var x = new double[covariates.size()];
                boolean assigned = false, control = false, affected = false;
                for (int j = 0; j < labels.size(); j++) {
                    if (f[j+2].equals(".")) continue; // Structural exclusion, distinct from missing data.
                    assigned = true;
                    double code = number(f[j+2], missing);
                    if (!Double.isNaN(code) && ((code != low && code != low + 1)
                            || new java.math.BigDecimal(f[j+2]).compareTo(java.math.BigDecimal.valueOf((long)code)) != 0))
                        throw new IOException("Check --binary-coding for " + labels.get(j) + " at line " + lineNumber);
                    double y = code - low;
                    if (y == 0) control = true;
                    if (y == 1) affected = true;
                    if (control && affected)
                        throw new IOException("Conflicting case and control roles at line " + lineNumber
                                + ". Use a dot for a case outside a comparison");
                    String label = labels.get(j);
                    groups.get(label).add(new Row(i, label, y, x));
                }
                for (int j = 0; j < x.length; j++)
                    x[j] = number(f[j+2+labels.size()], assigned ? missing : "exclude");
            }
        }
        if (!index.isEmpty()) throw new IOException("Supply every genotype FID/IID once. Use dots outside comparisons");
        // Preserve the genotype roster order even when the cohort file was permuted.
        for (var rows : groups.values()) rows.sort(Comparator.comparingInt(Row::index));
        return groups;
    }

    static Panel panel(String name, List<Row> rows, int base, boolean adjusted) {
        var complete = new ArrayList<Row>();
        for (Row r : rows) {
            boolean ok = Double.isFinite(r.y());
            for (int j = 0; j < base + (adjusted ? 1 : 0); j++) ok &= Double.isFinite(r.covariates()[j]);
            if (ok) complete.add(r);
        }
        return new Panel(name, adjusted ? "quadratic" : "base", base + (adjusted ? 2 : 0), complete);
    }

    private record Members(String label, BitSet cases, BitSet controls) {}

    static void audit(Path dir, int samples, Map<String,List<Row>> groups, List<Panel> panels,
            Map<String,Object> manifest, List<String> warnings) throws IOException {
        var byPanel = new LinkedHashMap<String,List<Members>>();
        int shared = 0;
        try (var counts = output(dir, "membership.tsv", "stratum", "panel", "outside", "missing", "cases", "controls");
             var overlap = output(dir, "overlap.tsv", "panel", "left", "right", "shared_cases", "shared_controls")) {
            for (Panel p : panels) {
                var cases = new BitSet(samples);
                var controls = new BitSet(samples);
                for (Row row : p.complete()) (row.y() == 1 ? cases : controls).set(row.index());
                int assigned = groups.get(p.group()).size();
                counts.printRecord(p.group(), p.name(), samples - assigned, assigned - p.complete().size(),
                        cases.cardinality(), controls.cardinality());
                byPanel.computeIfAbsent(p.name(), k -> new ArrayList<>()).add(new Members(p.group(), cases, controls));
            }
            for (var entry : byPanel.entrySet()) {
                var sets = entry.getValue();
                for (int i = 0; i < sets.size(); i++) {
                    Members a = sets.get(i);
                    for (int j = i + 1; j < sets.size(); j++) {
                        Members b = sets.get(j);
                        int affected = intersection(a.cases, b.cases);
                        int unaffected = intersection(a.controls, b.controls);
                        overlap.printRecord(entry.getKey(), a.label, b.label, affected, unaffected);
                        if (affected + unaffected > 0) shared++;
                    }
                }
            }
        }
        manifest.put("contrast_columns", List.copyOf(groups.keySet()));
        manifest.put("overlapping_panel_pairs", shared);
        manifest.put("overlap_stage", "Complete phenotype and covariates before per-marker genotype exclusions");
        if (shared > 0) warnings.add("OVERLAPPING SAMPLES. " + shared + " comparison pairs share participants. "
                + "Check overlap.tsv. Do not combine their estimates as independent studies.");
        warnings.add("CONTRAST MEMBERSHIP. Check cases and controls in membership.tsv. A dot excludes someone "
                + "from a comparison. NA records missing data. Marker-specific sample counts can be lower.");
    }

    private static int intersection(BitSet a, BitSet b) {
        BitSet shared = (BitSet)a.clone();
        shared.and(b);
        return shared.cardinality();
    }
}
