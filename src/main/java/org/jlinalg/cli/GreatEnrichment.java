/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.HyperGeometric;
import org.jlinalg.enrichment.EnrichmentAnalysis;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.GreatDomains.check;

/** GREAT's explicit-background over-representation test counts regions, once per term. */
final class GreatEnrichment {
    record Counts(String group, String term, int background, int foreground, int backgroundHits, int foregroundHits) {
        double logP() {
            return HyperGeometric.cumulative(foregroundHits - 1.0, backgroundHits, background - backgroundHits,
                    foreground, false, true);
        }
    }

    static List<Counts> count(List<GreatDomains.Region> background, List<GreatDomains.Region> foreground,
                             List<GreatDomains.Domain> domains, Path gmt, Map<String,Object> manifest) throws IOException {
        Map<String, List<String>> annotations = new HashMap<>();
        Map<String, int[]> counts = new LinkedHashMap<>();
        try (var in = GreatDomains.reader(gmt)) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                check(f.length >= 3 && !f[0].isBlank() && counts.putIfAbsent(f[0], new int[2]) == null,
                        "Invalid or duplicate GMT term");
                Set<String> genes = new HashSet<>(Arrays.asList(f).subList(2, f.length));
                check(!genes.contains(""), "Empty gene identifier in term " + f[0]);
                for (String gene : genes) annotations.computeIfAbsent(gene, k -> new ArrayList<>()).add(f[0]);
            }
        }
        check(!counts.isEmpty(), "Empty gene-set collection");
        Set<String> wanted = new HashSet<>();
        for (var r : foreground) wanted.add(r.fields());
        int[] mapped = {0,0};
        GreatDomains.associate(background, domains, (r,hits) -> {
            boolean selected = wanted.remove(r.fields());
            Set<String> terms = new HashSet<>();
            for (var hit : hits) terms.addAll(annotations.getOrDefault(hit.tss().gene(), List.of()));
            if (!terms.isEmpty()) {
                mapped[0]++;
                if (selected) mapped[1]++;
            }
            for (String term : terms) {
                int[] pair = counts.get(term);
                pair[0]++;
                if (selected) pair[1]++;
            }
        });
        check(wanted.isEmpty(), "Foreground must be an exact subset of background BED records, including optional fields");
        check(mapped[0] > 0, "No background regions match annotated genes. Check gene identifiers and genome build");
        manifest.put("background_with_term", mapped[0]);
        manifest.put("foreground_with_term", mapped[1]);
        List<Counts> result = new ArrayList<>();
        counts.forEach((term, pair) -> result.add(new Counts("foreground", term, background.size(),
                foreground.size(), pair[0], pair[1])));
        return result;
    }

    static List<Counts> readCounts(Path file) throws IOException {
        List<Counts> result = new ArrayList<>();
        Map<String,Set<String>> seen = new HashMap<>();
        try (var in = GreatDomains.reader(file)) {
            String header = "group\tterm\tbackground\tforeground\tbackground_hits\tforeground_hits";
            check(header.equals(in.readLine()), "Expected counts header: " + header);
            for (String line; (line = in.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                check(f.length == 6 && !f[0].isBlank() && !f[1].isBlank()
                        && seen.computeIfAbsent(f[0], k -> new HashSet<>()).add(f[1]), "Invalid or duplicate group/term");
                result.add(new Counts(f[0],f[1],Integer.parseInt(f[2]),Integer.parseInt(f[3]),
                        Integer.parseInt(f[4]),Integer.parseInt(f[5])));
            }
        }
        check(!result.isEmpty(), "Empty count table");
        return result;
    }

    static void write(Path file, List<Counts> counts, boolean adjust) throws IOException {
        double[] logP = new double[counts.size()];
        for (int i = 0; i < counts.size(); i++) {
            Counts c = counts.get(i);
            check(c.background >= c.foreground && c.foreground > 0 && c.backgroundHits >= c.foregroundHits
                    && c.backgroundHits <= c.background && c.foregroundHits >= 0 && c.foregroundHits <= c.foreground
                    && c.backgroundHits-c.foregroundHits <= c.background-c.foreground, "Impossible region counts for " + c.term);
            logP[i] = c.logP();
            check(!Double.isNaN(logP[i]) && logP[i] <= 0, "Invalid hypergeometric tail for " + c.term);
        }
        double[] logQ = adjust ? EnrichmentAnalysis.adjustLog(logP, EnrichmentAnalysis.Fdr.BH) : new double[0];
        try (var out = Files.newBufferedWriter(file)) {
            out.write("group\tterm\tbackground\tforeground\tbackground_hits\tforeground_hits\texpected\tfold\tregion_set_coverage\tregion_term_coverage\tp\tlog_p\tq_bh\n");
            for (int i = 0; i < counts.size(); i++) {
                Counts c = counts.get(i);
                double expected = (double)c.foreground * c.backgroundHits / c.background;
                out.write(String.join("\t",c.group,c.term,String.valueOf(c.background),String.valueOf(c.foreground),
                        String.valueOf(c.backgroundHits),String.valueOf(c.foregroundHits),String.valueOf(expected),
                        expected == 0 ? "NA" : String.valueOf(c.foregroundHits / expected),
                        String.valueOf((double)c.foregroundHits/c.foreground),
                        c.backgroundHits == 0 ? "NA" : String.valueOf((double)c.foregroundHits/c.backgroundHits),
                        String.valueOf(Math.exp(logP[i])),String.valueOf(logP[i]),
                        adjust ? String.valueOf(Math.exp(logQ[i])) : "NA"));
                out.newLine();
            }
        }
    }

    private GreatEnrichment() {}
}
