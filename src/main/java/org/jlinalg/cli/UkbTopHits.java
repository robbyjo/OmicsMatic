/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Distance-based selection from the R047 supplement, Association analysis. */
final class UkbTopHits {
    private static final String HEADER = "trait\tchrom\tpos\tid\tp";
    private static final BigDecimal LIMIT = new BigDecimal("5e-8");
    private static final long WINDOW = 500_000, MERGE = 1_000_000;
    private static final Comparator<Hit> RANK = Comparator.comparing((Hit h) -> h.p)
            .thenComparingLong(h -> h.pos).thenComparing(h -> h.id);

    private record Key(String trait, String chrom) {}
    private record Variant(long pos, String id) {}

    private static final class Hit {
        final long pos;
        final String id, text;
        final BigDecimal p;
        Hit lead, top;
        long represented = 1;

        Hit(long pos, String id, String text, BigDecimal p) {
            this.pos = pos;
            this.id = id;
            this.text = text;
            this.p = p;
        }

        String fields() { return pos + "\t" + id + "\t" + text; }
    }

    private static final class Group {
        final List<Hit> candidates = new ArrayList<>();
        final Set<Variant> seen = new HashSet<>();
        long last;
        boolean unsorted;

        // The first pass establishes order. In the second, ordered groups need only
        // the IDs at the current position, even with interleaved traits or chromosomes.
        void checkUnique(long pos, String id, long line) throws IOException {
            if (!unsorted && pos != last) seen.clear();
            last = pos;
            if (!seen.add(new Variant(pos,id)))
                throw new IOException("Duplicate trait, chrom, pos and id at line " + line);
        }
    }

    private final Map<Key,Group> groups = new LinkedHashMap<>();
    private final Map<Long,Hit> byLine = new HashMap<>();
    private long rows, leads, loci, tiedGroups, tiedRows, zeros;

    private UkbTopHits() {}

    static long calculate(Path input, Path out, List<String> warnings) throws IOException {
        var run = new UkbTopHits();
        run.scan(input,null);
        try (var w = Files.newBufferedWriter(out.resolve("loci.tsv"))) {
            w.write(HEADER + "\tfirst_pos\tlast_pos\tleads\tsignificant\n");
            for (var e : run.groups.entrySet()) run.select(e.getKey(),e.getValue().candidates,w);
        }
        try (var w = Files.newBufferedWriter(out.resolve("decisions.tsv"))) {
            w.write(HEADER + "\tstatus\tlead_pos\tlead_id\tlead_p\ttop_pos\ttop_id\ttop_p\n");
            run.scan(input,w);
        }
        run.summary(out,warnings);
        return run.loci;
    }

    private static boolean label(String s) {
        return !s.isBlank() && s.equals(s.strip()) && s.chars().noneMatch(
                c -> Character.isISOControl(c) || c == '\ufffd' || c == '\ufeff' || c == '\u2028' || c == '\u2029');
    }

    private static long position(String s, long line) throws IOException {
        try {
            if (!s.chars().allMatch(c -> c >= '0' && c <= '9')) throw new NumberFormatException();
            long pos = Long.parseLong(s);
            if (pos > 0) return pos;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a positive integer pos at line " + line);
    }

    private static BigDecimal probability(String s, long line) throws IOException {
        try {
            if (!s.chars().allMatch(c -> c < 128)) throw new NumberFormatException();
            BigDecimal p = new BigDecimal(s);
            if (p.signum() >= 0 && p.compareTo(BigDecimal.ONE) <= 0) return p;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a decimal p in [0,1] at line " + line);
    }

    // The CLI verifies the input hash across both reads and publishes only after success.
    private void scan(Path file, Writer decisions) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Expected TSV header trait, chrom, pos, id, p");
            long line = 1;
            for (String text; (text = in.readLine()) != null;) {
                line++;
                String[] f = text.split("\t",-1);
                if (f.length != 5) throw new IOException("Expected five tab-separated fields at line " + line);
                if (!label(f[0]) || !label(f[1]) || !label(f[3]))
                    throw new IOException("Check trait, chrom and id at line " + line);
                Key key = new Key(f[0],f[1]);
                long pos = position(f[2],line);
                if (decisions == null) {
                    Group g = groups.computeIfAbsent(key,k -> new Group());
                    if (pos < g.last) g.unsorted = true;
                    g.last = pos;
                    BigDecimal p = probability(f[4],line);
                    rows++;
                    if (p.compareTo(LIMIT) >= 0) continue;
                    if (p.signum() == 0) zeros++;
                    Hit hit = new Hit(pos,f[3],f[4],p);
                    g.candidates.add(hit);
                    byLine.put(line,hit);
                } else {
                    Group g = groups.get(key);
                    if (g == null) throw new IOException("Input changed at line " + line);
                    g.checkUnique(pos,f[3],line);
                    Hit h = byLine.get(line);
                    decisions.write(text);
                    if (h == null) {
                        decisions.write("\tnot_significant\t\t\t\t\t\t\n");
                    } else {
                        String status = h != h.lead ? "suppressed" : h == h.top ? "top_hit" : "merged_lead";
                        decisions.write("\t" + status + "\t" + h.lead.fields() + "\t" + h.lead.top.fields() + "\n");
                    }
                }
            }
            if (line - 1 != rows) throw new IOException("Input row count changed between reads");
        }
    }

    private void select(Key key, List<Hit> candidates, Writer out) throws IOException {
        candidates.sort(RANK);
        for (int i = 0, end; i < candidates.size(); i = end) {
            end = i + 1;
            while (end < candidates.size() && candidates.get(i).p.compareTo(candidates.get(end).p) == 0) end++;
            if (end - i > 1) {
                tiedGroups++;
                tiedRows += end - i;
            }
        }

        // Selected leads are more than WINDOW apart. Only the adjacent lead on
        // either side can cover this row. The higher-ranked one reached it first.
        var selected = new TreeMap<Long,Hit>();
        for (Hit hit : candidates) {
            var left = selected.floorEntry(hit.pos);
            var right = selected.ceilingEntry(hit.pos);
            if (left != null && hit.pos - left.getKey() <= WINDOW) hit.lead = left.getValue();
            if (right != null && right.getKey() - hit.pos <= WINDOW
                    && (hit.lead == null || RANK.compare(right.getValue(),hit.lead) < 0))
                hit.lead = right.getValue();
            if (hit.lead == null) {
                selected.put(hit.pos,hit);
                hit.lead = hit;
            } else hit.lead.represented++;
        }
        leads += selected.size();
        var ordered = new ArrayList<>(selected.values());
        for (int i = 0, end; i < ordered.size(); i = end) {
            Hit top = ordered.get(i);
            long count = top.represented;
            end = i + 1;
            while (end < ordered.size() && ordered.get(end).pos - ordered.get(end-1).pos <= MERGE) {
                Hit h = ordered.get(end++);
                count += h.represented;
                if (RANK.compare(h,top) < 0) top = h;
            }
            for (int j = i; j < end; j++) ordered.get(j).top = top;
            out.write(key.trait + "\t" + key.chrom + "\t" + top.fields() + "\t" + ordered.get(i).pos
                    + "\t" + ordered.get(end-1).pos + "\t" + (end-i) + "\t" + count + "\n");
            loci++;
        }
    }

    private void summary(Path out, List<String> warnings) throws IOException {
        long significant = byLine.size();
        Files.writeString(out.resolve("summary.tsv"), "metric\tvalue\ninput_rows\t" + rows
                + "\ngroups\t" + groups.size() + "\nsignificant\t" + significant
                + "\nnot_significant\t" + (rows-significant) + "\nleads\t" + leads
                + "\nsuppressed\t" + (significant-leads) + "\nmerged_leads\t" + (leads-loci)
                + "\nloci\t" + loci + "\ntied_p_groups\t" + tiedGroups + "\ntied_p_rows\t" + tiedRows
                + "\nzero_p\t" + zeros + "\n");
        if (loci == 0) warnings.add("NO_RESULT. No p below 5e-8. Check the input and use untransformed p values.");
        if (tiedGroups > 0) warnings.add(tiedRows + " significant rows have tied p values within a trait and chromosome. "
                + "The study gives no tie rule. Smaller position then ordinal ID breaks ties. Review decisions.tsv.");
        if (zeros > 0) warnings.add(zeros + " rows report p=0. Zeros rank first. Check for underflow and supply "
                + "the original scientific notation when available.");
    }
}
