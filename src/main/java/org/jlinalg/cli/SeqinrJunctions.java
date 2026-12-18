/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** P223. Map an existing sample's junction counts to exact human transcript exon flanks. */
final class SeqinrJunctions {
    private SeqinrJunctions() {}

    // The two featureCounts headers checked by FeatureCountsCli.parseJunctions.
    private static final String LEGACY = "PrimaryGene\tSecondaryGenes\tSite1_chr\tSite1_location\tSite1_strand"
            + "\tSite2_chr\tSite2_location\tSite2_strand\t";
    private static final String CURRENT = "Gene_SP1\tGene_SP2\tTranscript\tStatus\tDonor\tAcceptor"
            + "\tChr_SP1\tLocation_SP1\tStrand_SP1\tChr_SP2\tLocation_SP2\tStrand_SP2"
            + "\tNearestExonBoundary_SP1\tNearestExonBoundary_SP2\t";
    private static final Pattern VERSION = Pattern.compile("[^\\s;\"\\p{Cntrl}]+\\.[0-9]+(?:_[0-9]+)?(?:_PAR_Y)?");
    private static final Pattern ATTRIBUTE = Pattern.compile(
            "\\s*([^\\s;\"=]+)\\s+(?:\"([^\"]*)\"|([^\\s;\"]+))\\s*(?:;|$)");
    private static final Set<String> STRANDS = Set.of("+", "-", "NA", ".");

    private record Exon(long start, long end, long number) {}
    private record Site(String chr, long left, long right) {}
    private record Source(long line, long first, String s1, long second, String s2, long reads) {}
    private static final class Target {
        int uses;
        Source source;
    }

    private static final class Transcript {
        final String id;
        final List<Exon> exons = new ArrayList<>();
        final List<Site> sites = new ArrayList<>();
        String gene, chr, strand;

        Transcript(String id) { this.id = id; }

        void exon(String[] f, String name, long number, long line) throws IOException {
            if (!label(name) || !label(f[0]) || !(f[6].equals("+") || f[6].equals("-")))
                throw new IOException("GTF line " + line + " needs gene_name, seqname and +/- strand for " + id);
            if (!exons.isEmpty() && (!gene.equals(name) || !strand.equals(f[6]) || !chr.equals(f[0])))
                throw new IOException("Conflicting gene_name, seqname or strand for " + id + " at GTF line " + line);
            gene = name;
            chr = f[0];
            strand = f[6];
            long start = positive(f[3], "GTF start", line), end = positive(f[4], "GTF end", line);
            if (start > end) throw new IOException("Reversed exon for " + id + " at GTF line " + line);
            exons.add(new Exon(start, end, number));
        }

        void index(Map<Site, Map<String, Target>> requested) throws IOException {
            if (exons.isEmpty()) throw new IOException("No exons found for exact transcript " + id
                    + ". Check the GENCODE release and transcript version.");
            exons.sort(Comparator.comparingLong(Exon::start));
            for (int i = 0; i < exons.size(); i++) {
                Exon exon = exons.get(i);
                int ordinal = strand.equals("+") ? i + 1 : exons.size() - i;
                if (exon.number != 0 && exon.number != ordinal)
                    throw new IOException("Exon numbering disagrees with transcript order for " + id);
                if (i == 0) continue;
                long left = exons.get(i - 1).end;
                if (exon.start - left < 2)
                    throw new IOException("Duplicate, overlapping or adjacent exons without an intron for " + id);
                Site site = new Site(chr, left, exon.start);
                sites.add(site);
                requested.computeIfAbsent(site, k -> new HashMap<>())
                        .computeIfAbsent(strand, k -> new Target()).uses++;
            }
            if (strand.equals("-")) Collections.reverse(sites);
        }
    }

    static Map<String,Long> map(Path gtf, Path counts, List<String> ids, String sample, String cohort,
                                boolean absentZero, Path output, List<String> warnings) throws IOException {
        if (!label(sample) || !label(cohort)) throw new IOException("Supply exact sample and cohort labels.");
        var transcripts = new LinkedHashMap<String, Transcript>();
        for (String id : ids) {
            if (!label(id) || !VERSION.matcher(id).matches() || transcripts.putIfAbsent(id, new Transcript(id)) != null)
                throw new IOException("Supply distinct, exact versioned transcript IDs.");
        }
        if (transcripts.isEmpty()) throw new IOException("Supply at least one versioned transcript ID.");
        readGtf(gtf, transcripts);
        var requested = new LinkedHashMap<Site, Map<String, Target>>();
        long singles = 0;
        for (Transcript t : transcripts.values()) {
            t.index(requested);
            if (t.sites.isEmpty()) singles++;
        }
        var stats = new LinkedHashMap<String, Long>();
        readCounts(counts, sample, requested, stats);
        long observations = 0, absent = 0, shared = 0;
        for (Transcript t : transcripts.values()) {
            for (Site site : t.sites) {
                Target target = requested.get(site).get(t.strand);
                if (target.source == null) {
                    if (!absentZero) throw new IOException("Missing junction for " + t.id + " at " + site.chr
                            + ":" + site.left + "-" + site.right + " (" + t.strand
                            + "). Check the reference and complete counts. Explicitly enable absent-zero only if justified.");
                    absent++;
                } else observations++;
            }
        }
        for (var strands : requested.values()) for (Target target : strands.values()) if (target.uses > 1) shared++;
        stats.put("requested_transcripts", (long) transcripts.size());
        stats.put("single_exon_transcripts", singles);
        stats.put("mapped_transcripts", transcripts.size() - singles);
        stats.put("observed_junctions", observations);
        stats.put("absent_zero_junctions", absent);
        stats.put("junctions", observations + absent);
        stats.put("shared_junctions", shared);
        if (singles > 0) warnings.add("Excluded " + singles + " single-exon transcripts. See mapping.tsv.");
        if (absent > 0) warnings.add("Assigned zero to " + absent + " absent transcript junctions by explicit request."
                + " Check absent_zero rows in mapping.tsv before computing coverage.");
        if (shared > 0) warnings.add(shared + " junctions are shared across requested transcripts."
                + " Do not sum the repeated read support across isoforms.");
        if (stats.get("unstranded_source_rows") > 0) warnings.add("Used " + stats.get("unstranded_source_rows")
                + " unstranded source rows by exact coordinates. These reads do not establish strand.");
        write(output, sample, cohort, transcripts.values(), requested);
        return stats;
    }

    private static void readGtf(Path path, Map<String, Transcript> transcripts) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            long line = 0;
            var attr = ATTRIBUTE.matcher("");
            for (String row; (row = in.readLine()) != null; ) {
                line++;
                if (row.startsWith("#") || row.isBlank()) continue;
                String[] f = row.split("\t", -1);
                if (f.length != 9 || row.indexOf('\ufffd') >= 0)
                    throw new IOException("Expected nine UTF-8 GTF fields at line " + line);
                if (!f[2].equals("exon")) continue;
                String id = null, name = null, number = null;
                attr.reset(f[8]);
                int pos = 0;
                while (pos < f[8].length()) {
                    if (!attr.region(pos, f[8].length()).lookingAt()) {
                        if (f[8].substring(pos).isBlank()) break;
                        throw new IOException("Malformed GTF attributes at line " + line);
                    }
                    String key = attr.group(1);
                    pos = attr.end();
                    if (!key.equals("transcript_id") && !key.equals("gene_name") && !key.equals("exon_number"))
                        continue;
                    String value = attr.group(2) == null ? attr.group(3) : attr.group(2);
                    switch (key) {
                        case "transcript_id" -> id = unique(id, value, key, line);
                        case "gene_name" -> name = unique(name, value, key, line);
                        case "exon_number" -> number = unique(number, value, key, line);
                    }
                }
                if (!label(id)) throw new IOException("Missing transcript_id at GTF line " + line);
                Transcript t = transcripts.get(id);
                if (t != null) t.exon(f, name, number == null ? 0 : positive(number, "exon_number", line), line);
            }
        }
    }

    private static String unique(String old, String value, String key, long line) throws IOException {
        if (old != null) throw new IOException("Duplicate " + key + " at GTF line " + line);
        return value;
    }

    private static void readCounts(Path path, String sample, Map<Site, Map<String, Target>> requested,
                                   Map<String, Long> stats) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            long line = 0, matched = 0, unstranded = 0;
            String header;
            do { header = in.readLine(); line++; } while (header != null && header.startsWith("#"));
            if (header == null || header.indexOf('\ufffd') >= 0) throw new IOException("Missing UTF-8 .jcounts header.");
            int first, offset;
            if (header.startsWith(LEGACY)) { first = 2; offset = 8; }
            else if (header.startsWith(CURRENT)) { first = 6; offset = 14; }
            else throw new IOException("Expected featureCounts or Rsubread .jcounts columns before sample counts.");
            String[] columns = header.split("\t", -1);
            var names = new HashSet<String>();
            int selected = -1;
            for (int i = offset; i < columns.length; i++) {
                if (!label(columns[i]) || !names.add(columns[i]))
                    throw new IOException("Empty or duplicate sample column in .jcounts.");
                if (columns[i].equals(sample)) selected = i;
            }
            if (selected < 0) throw new IOException("No exact .jcounts sample column for " + sample);
            long start = line;
            for (String row; (row = in.readLine()) != null; ) {
                line++;
                String[] f = row.split("\t", -1);
                if (f.length != columns.length || row.indexOf('\ufffd') >= 0)
                    throw new IOException("Invalid UTF-8 .jcounts columns at line " + line);
                String c1 = f[first], c2 = f[first + 3], s1 = f[first + 2], s2 = f[first + 5];
                if (!label(c1) || !label(c2) || !STRANDS.contains(s1) || !STRANDS.contains(s2))
                    throw new IOException("Invalid contig or strand in .jcounts at line " + line);
                long a = positive(f[first + 1], ".jcounts site 1", line);
                long b = positive(f[first + 4], ".jcounts site 2", line);
                long reads = integer(f[selected], "sample reads", line);
                if (reads > Integer.MAX_VALUE)
                    throw new IOException("Sample reads exceed the 0..2147483647 support range at .jcounts line " + line);
                if (!c1.equals(c2)) continue;
                var targets = requested.get(new Site(c1, Math.min(a, b), Math.max(a, b)));
                if (targets == null) continue;
                boolean known1 = s1.equals("+") || s1.equals("-");
                boolean known2 = s2.equals("+") || s2.equals("-");
                if (known1 && known2 && !s1.equals(s2))
                    throw new IOException("Contradictory .jcounts flanking strands at line " + line);
                Target target;
                if (known1 || known2) {
                    target = targets.get(known1 ? s1 : s2);
                    if (target == null) throw new IOException("Strand contradicts GTF at .jcounts line " + line);
                } else {
                    if (targets.size() != 1)
                        throw new IOException("Ambiguous unstranded junction for opposite strands at .jcounts line " + line);
                    target = targets.values().iterator().next();
                    unstranded++;
                }
                if (target.source != null) throw new IOException("Duplicate junction at .jcounts lines "
                        + target.source.line + " and " + line + ". Supply one count per sample and site.");
                target.source = new Source(line, a, s1, b, s2, reads);
                matched++;
            }
            stats.put("source_rows", line - start);
            stats.put("matched_source_rows", matched);
            stats.put("unmatched_source_rows", line - start - matched);
            stats.put("unstranded_source_rows", unstranded);
        }
    }

    private static boolean label(String x) {
        return x != null && !x.isBlank() && x.equals(x.strip()) && !x.equals(".") && !x.equals("NA")
                && x.indexOf('\ufffd') < 0 && x.chars().noneMatch(Character::isISOControl);
    }

    private static long positive(String x, String field, long line) throws IOException {
        long n = integer(x, field, line);
        if (n == 0) throw new IOException("Expected positive " + field + " at line " + line);
        return n;
    }

    private static long integer(String x, String field, long line) throws IOException {
        try {
            for (int i = 0; i < x.length(); i++) if (x.charAt(i) < '0' || x.charAt(i) > '9')
                throw new NumberFormatException();
            return Long.parseLong(x);
        } catch (NumberFormatException e) {
            throw new IOException("Expected a nonnegative integer for " + field + " at line " + line);
        }
    }

    private static void write(Path dir, String sample, String cohort, Collection<Transcript> transcripts,
                              Map<Site, Map<String, Target>> requested) throws IOException {
        Path measurements = dir.resolve("measurements.tsv"), mapping = dir.resolve("mapping.tsv");
        if (Files.exists(measurements, LinkOption.NOFOLLOW_LINKS) || Files.exists(mapping, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Choose a fresh directory for measurements.tsv and mapping.tsv.");
        try (BufferedWriter out = Files.newBufferedWriter(measurements, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
             BufferedWriter audit = Files.newBufferedWriter(mapping, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW)) {
            out.write("cohort\tgene\ttranscript\tjunction\treads\n");
            audit.write("cohort\tgene\ttranscript\tjunction\tsample\tchromosome\tstrand\tleft_exon_end"
                    + "\tright_exon_start\tsource\tsource_line\tsite1_location\tsite1_strand\tsite2_location"
                    + "\tsite2_strand\treads\n");
            for (Transcript t : transcripts) {
                String prefix = cohort + "\t" + t.gene + "\t" + t.id + "\t";
                String locus = "\t" + sample + "\t" + t.chr + "\t" + t.strand + "\t";
                if (t.sites.isEmpty()) audit.write(prefix + "NA" + locus
                        + "NA\tNA\tsingle_exon\tNA\tNA\tNA\tNA\tNA\tNA\n");
                int ordinal = 0;
                for (Site site : t.sites) {
                    Source s = requested.get(site).get(t.strand).source;
                    long reads = s == null ? 0 : s.reads;
                    String key = prefix + (++ordinal);
                    out.write(key + "\t" + reads + "\n");
                    String origin = s == null ? "absent_zero\tNA\tNA\tNA\tNA\tNA"
                            : "observed\t" + s.line + "\t" + s.first + "\t" + s.s1 + "\t" + s.second + "\t" + s.s2;
                    audit.write(key + locus + site.left + "\t" + site.right + "\t" + origin + "\t" + reads + "\n");
                }
            }
        }
    }
}
