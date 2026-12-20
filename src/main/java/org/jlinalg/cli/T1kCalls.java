/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/**
 * Reads a single T1K genotype table and its representative alleles. The prediction
 * stream follows tprodanov/locityper-bench ed5c5b4, hla/convert_t1k.py, including
 * its three-field header and two separate scored fields in each data row. The
 * command comment is omitted. Preserve the original gene, slot and candidate order.
 *
 * <p>The rectangular calls table retains raw primary triples and the entire
 * secondary field. A primary slot with multiple series counts as ambiguous once.
 * These statistics precede addition of secondary candidates and refinement.
 * Quality zero counts as a call but fails T1K's positive quality recommendation.
 * A single slot alone cannot distinguish a missing second allele from homozygosity.
 * Refinements count changes to the prediction, excluding exact and unmatched IDs.
 */
final class T1kCalls {
    record Stats(int genes, int calledSlots, int positiveSlots, int ambiguousSlots,
                 int secondaryGroups, int refinements) {}

    private static final Pattern GENE = Pattern.compile("[A-Za-z0-9][A-Za-z0-9_.-]*");
    private static final Pattern SERIES = Pattern.compile("[0-9][0-9A-Za-z]*(?::[0-9][0-9A-Za-z]*)*");
    private static final Pattern ABUNDANCE = Pattern.compile("[0-9]+(?:\\.[0-9]+)?");
    private static final String HEADER = "gene\tsample\tnum_diff_alleles\tallele_1\tabundance_1\tquality_1"
            + "\tallele_2\tabundance_2\tquality_2\tsecondary_alleles\tstatus_1\tstatus_2"
            + "\tprimary_candidates_1\tprimary_candidates_2\tsecondary_groups\trefinements\tgenotype_columns\n";

    private T1kCalls() {}

    private record Slot(List<String> series, int quality, int primaryCandidates) {
        String status() {
            return quality < 0 ? "missing" : quality == 0 ? "zero_quality" : "positive";
        }

        String prediction() {
            // T1K prints integer qualities from -1 to 60. Their .3g form is the decimal integer.
            return String.join("|", series) + " " + quality;
        }

        int similarity(String extra) {
            int best = 0;
            for (String s : series) {
                int length = 0;
                while (length < s.length() && length < extra.length()
                        && s.charAt(length) == extra.charAt(length)) length++;
                best = Math.max(best, length);
            }
            return best;
        }
    }

    private static final class Gene {
        final String[] raw;
        final Slot first;
        final Slot second;
        final int secondaryGroups;
        int refinements;

        Gene(String[] row, String where) throws IOException {
            raw = row;
            String gene = row[0];
            if (!GENE.matcher(gene).matches()) throw new IOException(where + "invalid gene name.");
            first = parse(gene, row, 2, where);
            second = parse(gene, row, 5, where);
            int called = first.quality < 0 ? 0 : second.quality < 0 ? 1 : 2;
            if (!Integer.toString(called).equals(row[1]) || (first.quality < 0 && second.quality >= 0))
                throw new IOException(where + "primary allele count disagrees with call slots.");
            String[] groups = secondary().isEmpty() ? new String[0] : secondary().split("\\|", -1);
            secondaryGroups = groups.length;
            for (int i = 0; i < groups.length; i++) {
                String[] triple = groups[i].split(";", -1);
                if (triple.length != 3 || triple[0].equals("."))
                    throw new IOException(where + "invalid secondary allele group.");
                Slot secondary = parse(gene, triple, 0, where);
                if (i != 0) continue;
                // Only the first group contributes. Each assignment affects the next comparison.
                for (String extra : secondary.series) {
                    Slot target = first.similarity(extra) >= second.similarity(extra) ? first : second;
                    if (target.quality < 0)
                        throw new IOException(where + "P247 cannot attach a secondary allele to a missing slot.");
                    target.series.add(extra);
                }
            }
        }

        String secondary() { return raw.length == 9 ? raw[8] : ""; }

        void refine(String full) {
            // First matching prefix in current order, even if another match would be longer.
            for (Slot slot : List.of(first, second)) {
                for (int i = 0; i < slot.series.size(); i++) {
                    String prefix = slot.series.get(i);
                    if (full.startsWith(prefix)) {
                        if (!full.equals(prefix)) {
                            slot.series.set(i, full);
                            refinements++;
                        }
                        return;
                    }
                }
            }
            // A representative can be unmatched, especially after refining an earlier prefix.
        }

        String summary(String sample) {
            return String.join("\t", raw[0], sample, raw[1], raw[2], raw[3], raw[4], raw[5], raw[6], raw[7],
                    secondary(), first.status(), second.status(), Integer.toString(first.primaryCandidates),
                    Integer.toString(second.primaryCandidates), Integer.toString(secondaryGroups),
                    Integer.toString(refinements), Integer.toString(raw.length)) + "\n";
        }
    }

    private static int quality(String value, String where) throws IOException {
        if (!value.matches("[0-9]|[1-5][0-9]|60"))
            throw new IOException(where + "expected integer T1K quality from 0 to 60.");
        return Integer.parseInt(value);
    }

    private static String series(String gene, String name, String where) throws IOException {
        if (!name.startsWith(gene + "*"))
            throw new IOException(where + "allele does not belong to the stated gene.");
        String suffix = name.substring(gene.length() + 1);
        if (!SERIES.matcher(suffix).matches()) throw new IOException(where + "invalid HLA or KIR allele.");
        return suffix;
    }

    private static Slot parse(String gene, String[] row, int offset, String where) throws IOException {
        String names = row[offset], abundance = row[offset + 1], score = row[offset + 2];
        if (names.equals(".")) {
            if (!abundance.equals("0") || !score.equals("-1"))
                throw new IOException(where + "use the complete T1K missing triple (. 0 -1).");
            return new Slot(List.of("<MISSING>"), -1, 0);
        }
        if (!ABUNDANCE.matcher(abundance).matches() || !Double.isFinite(Double.parseDouble(abundance)))
            throw new IOException(where + "expected a finite nonnegative abundance.");
        List<String> ids = new ArrayList<>();
        for (String name : names.split(",", -1)) ids.add(series(gene, name, where));
        return new Slot(ids, quality(score, where), ids.size());
    }

    private static Map<String,Gene> read(Path genotype, Path allele, boolean requireNine) throws IOException {
        Map<String,Gene> genes = new LinkedHashMap<>();
        try (var in = Files.newBufferedReader(genotype)) {
            int line = 0;
            for (String s; (s = in.readLine()) != null;) {
                String where = "T1K genotype line " + (++line) + " — ";
                // v1.0.5 writes the final tab even if no secondary alleles survive.
                String[] fields = s.split("\t", -1);
                if (fields.length != 9 && (requireNine || fields.length != 8))
                    throw new IOException(where + "expected " + (requireNine ? "9" : "8 or 9")
                            + " tab-separated fields with no header.");
                Gene g = new Gene(fields, where);
                if (genes.putIfAbsent(fields[0], g) != null)
                    throw new IOException(where + "duplicate gene. Use a single sample.");
            }
        }
        if (genes.isEmpty()) throw new IOException("Empty T1K genotype table. Check the upstream run.");
        try (var in = Files.newBufferedReader(allele)) {
            int line = 0;
            for (String s; (s = in.readLine()) != null;) {
                String where = "T1K representative line " + (++line) + " — ";
                String[] fields = s.strip().split("[ \t]+", -1);
                if (fields.length != 2 || fields[0].indexOf('*') < 1)
                    throw new IOException(where + "expected a representative allele and integer quality.");
                String gene = fields[0].substring(0, fields[0].indexOf('*'));
                Gene g = genes.get(gene);
                if (g == null) throw new IOException(where + "gene absent from the matching genotype table.");
                quality(fields[1], where);
                g.refine(series(gene, fields[0], where));
            }
        }
        return genes;
    }

    /**
     * Use requireNine for a fresh v1.0.5 run. For existing data also accept the
     * eight-field layout in the tagged example. Both inputs are plain text.
     * An empty representative file is valid. Both output paths must be new.
     */
    static Stats convert(Path genotype, Path allele, String sample, Path prediction, Path calls, boolean requireNine)
            throws IOException {
        if (sample == null || sample.isBlank() || sample.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply a nonblank sample ID without control characters.");
        Map<String,Gene> genes = read(genotype, allele, requireNine);
        int called = 0, positive = 0, ambiguous = 0, secondary = 0, refinements = 0;
        boolean createdCalls = false;
        BufferedWriter out = Files.newBufferedWriter(prediction, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        try (out; var table = Files.newBufferedWriter(calls, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW)) {
            createdCalls = true;
            out.write("gene\tsample\talleles\n");
            table.write(HEADER);
            for (Gene g : genes.values()) {
                out.write(g.raw[0] + "\t" + sample + "\t" + g.first.prediction() + "\t" + g.second.prediction() + "\n");
                table.write(g.summary(sample));
                for (Slot slot : List.of(g.first, g.second)) {
                    if (slot.quality >= 0) called++;
                    if (slot.quality > 0) positive++;
                    if (slot.primaryCandidates > 1) ambiguous++;
                }
                secondary += g.secondaryGroups;
                refinements += g.refinements;
            }
        } catch (IOException | RuntimeException e) {
            try { Files.deleteIfExists(prediction); }
            catch (IOException cleanup) { e.addSuppressed(cleanup); }
            if (createdCalls) {
                try { Files.deleteIfExists(calls); }
                catch (IOException cleanup) { e.addSuppressed(cleanup); }
            }
            throw e;
        }
        return new Stats(genes.size(), called, positive, ambiguous, secondary, refinements);
    }
}
