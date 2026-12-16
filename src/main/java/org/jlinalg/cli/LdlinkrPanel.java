/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/** Select the union of named IGSR populations/superpopulations in exact VCF column order. */
final class LdlinkrPanel {
    private LdlinkrPanel() {}

    static int[] select(Path panel, String population, String[] vcfSampleNames) throws IOException {
        Set<String> requested = new HashSet<>();
        for (String code : population.split("\\+", -1)) {
            if (code.isBlank() || !requested.add(code))
                throw new IOException("Blank or duplicate population code in " + population);
        }
        boolean all = requested.contains("ALL");
        if (all && requested.size() != 1) throw new IOException("Select ALL alone or name the populations");
        Set<String> seen = new HashSet<>(), selected = new HashSet<>(), matched = new HashSet<>();
        try (BufferedReader reader = FollowupSupport.textReader(panel)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Empty IGSR sample panel");
            boolean tabular = line.indexOf('\t') >= 0;
            List<String> header = Arrays.asList(line.replaceFirst("^#", "").strip().split(tabular ? "\t" : "\\s+", -1));
            int sample = column(header, "sample"), pop = column(header, "pop"), superPop = column(header, "super_pop");
            int last = Math.max(sample, Math.max(pop, superPop));
            int lineNumber = 1;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (line.isBlank()) continue;
                String[] row = tabular ? line.split("\t", -1) : line.strip().split("\\s+");
                if (row.length <= last || row[sample].isBlank() || row[pop].isBlank() || row[superPop].isBlank()
                        || !seen.add(row[sample]))
                    throw new IOException("Missing fields or duplicate sample in IGSR panel at line " + lineNumber);
                boolean sub = requested.contains(row[pop]), sup = requested.contains(row[superPop]);
                if (sub) matched.add(row[pop]);
                if (sup) matched.add(row[superPop]);
                if (all || sub || sup) selected.add(row[sample]);
            }
        }
        if (!all && !matched.containsAll(requested)) {
            Set<String> missing = new java.util.TreeSet<>(requested);
            missing.removeAll(matched);
            throw new IOException("Population absent from IGSR panel: " + String.join(", ", missing));
        }
        if (selected.isEmpty()) throw new IOException("No samples selected from IGSR panel");
        List<Integer> indices = new ArrayList<>();
        Set<String> vcfIds = new HashSet<>();
        for (int i = 0; i < vcfSampleNames.length; i++) {
            String id = vcfSampleNames[i];
            if (id.isBlank() || !vcfIds.add(id)) throw new IOException("Blank or duplicate VCF sample: " + id);
            if (selected.remove(id)) indices.add(i);
        }
        if (!selected.isEmpty()) throw new IOException("Selected panel samples absent from VCF: " + selected.size()
                + " (including " + new java.util.TreeSet<>(selected).first() + ")");
        return indices.stream().mapToInt(Integer::intValue).toArray();
    }

    private static int column(List<String> header, String name) throws IOException {
        int index = header.indexOf(name);
        if (index < 0 || index != header.lastIndexOf(name)) throw new IOException("Expected one IGSR panel column " + name);
        return index;
    }
}
