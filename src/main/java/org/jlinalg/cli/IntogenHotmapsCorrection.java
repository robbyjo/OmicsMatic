/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/** IntOGen v2023 HotMAPS step 8, multiple_testing_correction.py -f min -q 0.05. */
final class IntogenHotmapsCorrection {
    private IntogenHotmapsCorrection() {}

    private static final List<String> HOTSPOT = List.of("Structure", "Tumor Type", "Model", "Chain",
            "Mutation Residues", "Hotspot P-value");
    private static final List<String> MUPIT = List.of("pdb_id", "chain", "residue", "HUGO symbol",
            "Reference Transcript", "Reference Codon Position", "Reference AA",
            "Chromosome", "Reference Genomic Position");
    private static final String HEADER = "HUGO Symbol\tTumor Type\tSequence Ontology Transcript\tCRAVAT Res"
            + "\tRef AA\tchromosome\tgenomic position\tMin p-value\tq-value\n";
    private record Site(String structure, String chain, String residue) {}
    private record Group(String gene, String transcript, int codon) {}
    private static final Comparator<Group> ORDER = Comparator.comparing(Group::gene)
            .thenComparing(Group::transcript).thenComparingInt(Group::codon);

    private static final class Test {
        final Group group;
        double p = Double.POSITIVE_INFINITY;
        double q;
        String aa, chromosome, position;
        Test(Group group) { this.group = group; }
    }

    private static String field(String s, String name, long line) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Invalid " + name + " on HotMAPS input line " + line);
        return s;
    }

    private static int readHotspots(Path file, String cohort, Map<Site,Double> p, List<String> warnings)
            throws IOException {
        int values = 0, blank = 0, rounded = 0;
        try (var table = IntogenTables.open(file, HOTSPOT)) {
            for (var row : table) {
                long line = row.getRecordNumber() + 1;
                if (!row.isConsistent()) throw new IOException("Ragged hotspot table on line " + line);
                if (!cohort.equals(row.get("Tumor Type"))) continue;
                if (row.get("Hotspot P-value").isEmpty()) { blank++; continue; }
                var structure = field(row.get("Structure"), "structure", line);
                String[] models = row.get("Model").split(",", -1);
                String[] chains = row.get("Chain").split(",", -1);
                String[] residues = row.get("Mutation Residues").split(",", -1);
                String[] probs = row.get("Hotspot P-value").split(",", -1);
                if (models.length != probs.length || chains.length != probs.length || residues.length != probs.length)
                    throw new IOException("Unequal HotMAPS model, chain, residue or P-value counts on line " + line);
                for (int i = 0; i < probs.length; i++) {
                    // get_hotspot_residues expands all models. The subsequent join drops model identity.
                    field(models[i], "model", line);
                    var site = new Site(structure, field(chains[i], "chain", line), field(residues[i], "residue", line));
                    double value = IntogenTables.numeric(probs[i]);
                    if (!Double.isFinite(value) || value < 0 || value > 1 + 1e-12)
                        throw new IOException("Invalid HotMAPS P-value on line " + line);
                    if (value > 1) rounded++;
                    p.merge(site, value, Math::min);
                    values++;
                }
            }
        }
        if (blank > 0) warnings.add("Skipped " + blank + " HotMAPS rows without P-values. Check structure scoring.");
        if (rounded > 0) warnings.add("Retained " + rounded + " P-values up to 1e-12 above one due to tail summation. Check the source probabilities.");
        if (p.isEmpty()) throw new IOException("No hotspot P-values for " + cohort
                + ". Match the MuPIT filename prefix to the Tumor Type column");
        return values;
    }

    static Map<String,Object> run(Path hotspot, Path mupit, Path table, List<String> warnings) throws IOException {
        String cohort = field(mupit.getFileName().toString().split("\\.", -1)[0], "MuPIT cohort", 1);
        var pBySite = new HashMap<Site,Double>();
        var groups = new TreeMap<Group,Test>(ORDER);
        int rows = 0, missing = 0, skipped = 0, values;
        try {
            values = readHotspots(hotspot, cohort, pBySite, warnings);
            try (var data = IntogenTables.open(mupit, MUPIT)) {
                if (!data.getHeaderNames().subList(0, 3).equals(MUPIT.subList(0, 3)))
                    throw new IOException("MuPIT must start with pdb_id, chain and residue in that order");
                for (var row : data) {
                    rows++;
                    long line = row.getRecordNumber() + 1;
                    if (!row.isConsistent()) throw new IOException("Ragged MuPIT table on line " + line);
                    String codon = row.get("Reference Codon Position");
                    if (codon.isEmpty()) { skipped++; continue; }
                    int pos;
                    try { pos = Integer.parseInt(codon); }
                    catch (NumberFormatException e) {
                        throw new IOException("Invalid MuPIT Reference Codon Position on line " + line);
                    }
                    var key = new Group(field(row.get("HUGO symbol"), "gene", line),
                            field(row.get("Reference Transcript"), "transcript", line), pos);
                    var test = groups.computeIfAbsent(key, Test::new);
                    // Stable sorting preserves input order within each group. The final annotation
                    // supplies metadata even if its particular structure has no hotspot P-value.
                    test.aa = field(row.get("Reference AA"), "reference amino acid", line);
                    test.chromosome = field(row.get("Chromosome"), "chromosome", line);
                    test.position = field(row.get("Reference Genomic Position"), "genomic position", line);
                    var site = new Site(field(row.get(0), "pdb_id", line), field(row.get(1), "chain", line),
                            field(row.get(2), "residue", line));
                    Double p = pBySite.get(site);
                    if (p == null) missing++;
                    else test.p = Math.min(test.p, p);
                }
            }
        } catch (UncheckedIOException e) { throw e.getCause(); }
        if (groups.isEmpty()) throw new IOException("No MuPIT annotations with a reference codon position");
        if (skipped > 0) warnings.add("Skipped " + skipped + " MuPIT rows without a codon. Check the annotations.");
        if (missing > 0) warnings.add("No hotspot match for " + missing
                + " MuPIT rows. Verify structure, chain and residue identifiers.");

        // get_group_pvals only flushes a group on transition. Never add the final group
        // to the testing family, even when its minimum is smaller than all earlier values.
        Group last = groups.lastKey();
        String omitted = last.gene + "/" + last.transcript + "/" + last.codon;
        warnings.add("IntOGen v2023 omits the last sorted MuPIT group (" + omitted
                + ") before BH correction. Review this omission before interpreting results.");
        var tests = new ArrayList<Test>();
        for (var test : groups.headMap(last).values()) if (Double.isFinite(test.p)) tests.add(test);
        if (tests.isEmpty()) warnings.add("No HotMAPS groups remain. Do not pass the header-only table to downstream fitting.");

        var ranked = new ArrayList<>(tests);
        ranked.sort(Comparator.comparingDouble(t -> t.p));
        double best = 1, cutoff = 0;
        int significant = 0;
        for (int i = ranked.size() - 1; i >= 0; i--) {
            Test test = ranked.get(i);
            best = Math.min(best, (ranked.size() / (i + 1.0)) * test.p);
            test.q = best;
            if (best <= .05) {
                cutoff = Math.max(cutoff, test.p);
                significant++;
            }
        }
        try (var out = Files.newBufferedWriter(table, StandardOpenOption.CREATE_NEW)) {
            out.write(HEADER);
            for (var test : tests) {
                Group key = test.group;
                out.write(String.join("\t", key.gene, cohort, key.transcript, Integer.toString(key.codon),
                        test.aa, test.chromosome, test.position, Double.toString(test.p), Double.toString(test.q)));
                out.write('\n');
            }
        }
        var summary = new LinkedHashMap<String,Object>();
        summary.put("cohort", cohort);
        summary.put("hotspot_values", values);
        summary.put("mupit_rows", rows);
        summary.put("groups", groups.size());
        summary.put("emitted", tests.size());
        summary.put("significant", significant);
        summary.put("p_cutoff", significant == 0 ? null : cutoff);
        summary.put("missing", missing);
        summary.put("empty_groups", groups.size() - 1 - tests.size());
        summary.put("omitted_last", omitted);
        summary.put("warnings", warnings);
        return summary;
    }
}
