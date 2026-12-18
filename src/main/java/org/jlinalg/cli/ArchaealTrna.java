/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Pattern;

/** Read standard tRNAscan-SE 2.0.9 output. The table itself does not identify the search domain. */
final class ArchaealTrna {
    private ArchaealTrna() {}

    /** One-based inclusive coordinates in genomic order. Keep the original isotype, score and note. */
    record Hit(String contig, long start, long end, String strand, String type, String anticodon,
               String score, String note, boolean pseudo) {}

    private record Id(String contig, long number) {}

    // ScanResult.pm print_results_header and construct_tab_output. Intron Bounds spans two columns.
    private static final String GROUPS = "Sequence\t\ttRNA\tBounds\ttRNA\tAnti\tIntron Bounds\tInf";
    private static final String COLUMNS = "Name\ttRNA #\tBegin\tEnd\tType\tCodon\tBegin\tEnd\tScore\tNote";
    private static final String RULE = "--------\t------\t-----\t------\t----\t-----\t-----\t----\t------\t------";
    private static final Set<String> STANDARD = Set.of("Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu",
            "Gly", "His", "Ile", "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val");
    private static final Set<String> SPECIAL = Set.of("Ile2", "iMet", "fMet", "SeC", "Sup", "Undet",
            "Supres", "SelCys");
    private static final Pattern POSITIVE = Pattern.compile("[1-9][0-9]*");
    private static final Pattern SCORE = Pattern.compile("[+-]?[0-9]+(?:\\.[0-9]+)?(?:[Ee][+-]?[0-9]+)?");
    private static final Pattern TRIPLET = Pattern.compile("[ACGTRYSWKMBDHVN]{3}");
    private static final Pattern DNA = Pattern.compile("[ACGT]{3}");

    static List<Hit> parse(Path file, Map<String,Long> contigLengths, List<String> warnings) throws IOException {
        if (contigLengths.isEmpty()) throw new IOException("Supply the input FASTA contig lengths for tRNAscan-SE");
        var hits = new ArrayList<Hit>();
        var seen = new HashSet<Id>();
        int repeats = 0, pseudo = 0, special = 0, ambiguous = 0;
        try (var input = FollowupSupport.textReader(file)) {
            String header = input.readLine();
            if (header != null) {
                requireHeader(header, GROUPS, 1);
                requireHeader(input.readLine(), COLUMNS, 2);
                requireHeader(input.readLine(), RULE, 3);
            }
            long line = 3;
            for (String row; (row = input.readLine()) != null;) {
                line++;
                try {
                    String[] fields = row.split("\t", -1);
                    if (fields.length != 10)
                        throw new IOException("Expected ten tab-separated fields. Keep the final tab for an empty Note.");
                    // Only the sequence name and coordinate fields have right-hand padding.
                    fields[0] = fields[0].stripTrailing();
                    fields[2] = fields[2].stripTrailing();
                    fields[3] = fields[3].stripTrailing();
                    Hit hit = readHit(fields, contigLengths);
                    boolean forward = hit.strand().equals("+");
                    if (checkIntrons(fields[6], fields[7], forward ? hit.start() : hit.end(),
                            forward ? hit.end() : hit.start()))
                        warnings.add("WARNING. Overlapping introns in tRNAscan-SE line " + line + " on "
                                + hit.contig() + ". Preserved one call. Review the original intron coordinates.");
                    if (!seen.add(new Id(hit.contig(), positive(fields[1], "tRNA number")))) repeats++;
                    if (hit.pseudo()) pseudo++;
                    if (SPECIAL.contains(hit.type())) special++;
                    if (!DNA.matcher(hit.anticodon()).matches()) ambiguous++;
                    hits.add(hit);
                } catch (IOException ex) {
                    throw new IOException("tRNAscan-SE line " + line + ". " + ex.getMessage(), ex);
                }
            }
        }
        // Upstream prints the header with the first hit. An empty file alone cannot prove successful execution.
        if (hits.isEmpty())
            warnings.add("WARNING. No tRNAscan-SE calls. Check successful execution and the original no-hit log "
                    + "before interpreting a zero count. An incomplete output can also be empty.");
        if (pseudo > 0)
            warnings.add("WARNING. Retained " + pseudo + " tRNAscan-SE pseudo calls. Separate them from other "
                    + "predictions when counting tRNAs.");
        if (special > 0)
            warnings.add("WARNING. Retained " + special + " special or undetermined tRNA isotypes. "
                    + "Review the original labels before counting distinct amino acid types.");
        if (ambiguous > 0)
            warnings.add("WARNING. Retained " + ambiguous + " ambiguous tRNA anticodons. Check the original calls.");
        if (repeats > 0)
            warnings.add("WARNING. Preserved " + repeats + " repeated tRNA identifiers on the same contig. "
                    + "Check for duplicate results before interpreting counts.");
        return List.copyOf(hits);
    }

    private static void requireHeader(String row, String expected, int line) throws IOException {
        if (row == null || !row.stripTrailing().replaceAll(" +\\t", "\t").equals(expected))
            throw new IOException("tRNAscan-SE header line " + line
                    + ". Supply the standard 2.0.9 table with anticodons and Inf scores.");
    }

    private static Hit readHit(String[] f, Map<String,Long> lengths) throws IOException {
        Long limit = lengths.get(f[0]);
        if (limit == null || f[0].isEmpty() || f[0].chars().anyMatch(Character::isWhitespace))
            throw new IOException("Contig identifier must match the input FASTA exactly");
        long begin = positive(f[2], "Begin"), end = positive(f[3], "End");
        if (begin == end || Math.max(begin, end) > limit)
            throw new IOException("Require distinct endpoints within the FASTA contig");
        if (!STANDARD.contains(f[4]) && !SPECIAL.contains(f[4]))
            throw new IOException("Unexpected tRNA isotype. Check the original Type field.");
        if (!TRIPLET.matcher(f[5]).matches() && !(f[4].equals("Undet") && f[5].equals("???")))
            throw new IOException("Expected a three-base tRNA anticodon");
        if (!SCORE.matcher(f[8]).matches() || !Double.isFinite(Double.parseDouble(f[8])))
            throw new IOException("Expected a finite numeric Inf score");
        if (!f[9].isEmpty() && !f[9].equals("pseudo"))
            throw new IOException("Expected an empty Note or pseudo in standard tRNAscan-SE output");
        return new Hit(f[0], Math.min(begin, end), Math.max(begin, end), begin < end ? "+" : "-",
                f[4], f[5], f[8], f[9], f[9].equals("pseudo"));
    }

    private static boolean checkIntrons(String from, String to, long begin, long end) throws IOException {
        if (from.equals("0") && to.equals("0")) return false;
        boolean overlap = false;
        String[] starts = from.split(",", -1), ends = to.split(",", -1);
        if (starts.length != ends.length) throw new IOException("Unpaired intron boundaries");
        var intervals = new TreeMap<Long,Long>();
        for (int i = 0; i < starts.length; i++) {
            long a = positive(starts[i], "intron Begin"), b = positive(ends[i], "intron End");
            if (begin < end ? !(begin < a && a <= b && b < end) : !(begin > a && a >= b && b > end))
                throw new IOException("Check intron strand and boundaries within the tRNA");
            long left = Math.min(a, b), right = Math.max(a, b);
            var preceding = intervals.floorEntry(right);
            if (preceding != null && preceding.getValue() >= left) overlap = true;
            intervals.put(left, right);
        }
        return overlap;
    }

    private static long positive(String text, String field) throws IOException {
        if (!POSITIVE.matcher(text).matches()) throw new IOException("Expected a positive integer for " + field);
        try {
            return Long.parseLong(text);
        } catch (NumberFormatException ex) {
            throw new IOException("Out-of-range " + field, ex);
        }
    }
}
