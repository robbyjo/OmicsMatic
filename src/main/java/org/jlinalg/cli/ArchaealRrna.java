/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** Parse the original barrnap 0.9 GFF3 feature stream. The GFF does not record the kingdom. */
final class ArchaealRrna {
    private ArchaealRrna() {}

    /** Coordinates are one-based and inclusive. The score preserves the reported E-value text. */
    record Hit(String contig, long start, long end, String strand, String type, boolean partial, String score) {}

    // barrnap 0.9 bin/barrnap uses these model sizes when formatting partial-hit notes.
    private static final Map<String,Integer> MODEL_BASES = Map.of("5S", 119, "16S", 1585, "23S", 3232);
    private static final Pattern COORDINATE = Pattern.compile("[1-9][0-9]*");
    private static final Pattern EVALUE = Pattern.compile("[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?");

    static List<Hit> parse(Path file, Map<String,Long> contigLengths, List<String> warnings) throws IOException {
        if (contigLengths.isEmpty()) throw new IOException("Supply the input FASTA contig lengths for barrnap");
        var hits = new ArrayList<Hit>();
        var seen = new HashSet<Hit>();
        int missingScores = 0, partials = 0, repeated = 0;
        try (var input = FollowupSupport.textReader(file)) {
            if (!"##gff-version 3".equals(input.readLine()))
                throw new IOException("Expected the ##gff-version 3 header from barrnap 0.9");
            long number = 1;
            for (String row; (row = input.readLine()) != null;) {
                number++;
                if (row.startsWith("#") && !row.startsWith("##")) continue;
                try {
                    var hit = readHit(row, contigLengths);
                    if (!seen.add(hit)) repeated++;
                    if (hit.partial()) partials++;
                    if (hit.score().equals(".")) missingScores++;
                    hits.add(hit);
                } catch (IOException ex) {
                    throw new IOException("barrnap GFF3 line " + number + ". " + ex.getMessage(), ex);
                }
            }
        }
        if (hits.isEmpty())
            warnings.add("WARNING. No barrnap features. Verify successful nhmmer execution, the arc.hmm database "
                    + "and the zero count in the original log before interpreting this result.");
        if (partials != 0)
            warnings.add("WARNING. barrnap marked " + partials + " partial rRNA calls. Count them separately "
                    + "when assessing complete genes.");
        if (repeated != 0)
            warnings.add("WARNING. Preserved " + repeated + " repeated barrnap rows. Check the original GFF3 before counting.");
        if (missingScores != 0)
            warnings.add("WARNING. " + missingScores + " barrnap rows have a missing score (.). Check the original log.");
        return List.copyOf(hits);
    }

    private static Hit readHit(String row, Map<String,Long> lengths) throws IOException {
        String[] f = row.split("\t", -1);
        if (f.length != 9)
            throw new IOException("Expected nine tab-separated feature fields. Supply the GFF3 without --incseq.");
        if (!f[1].equals("barrnap:0.9") || !f[2].equals("rRNA") || !f[7].equals("."))
            throw new IOException("Expected source barrnap:0.9, feature rRNA and phase .");
        if (!f[6].equals("+") && !f[6].equals("-"))
            throw new IOException("Expected strand + or -");
        Long limit = lengths.get(f[0]);
        if (limit == null || f[0].isEmpty() || f[0].chars().anyMatch(Character::isWhitespace))
            throw new IOException("Contig identifier must match the input FASTA exactly");
        long start = coordinate(f[3]), end = coordinate(f[4]);
        if (end < start || end > limit)
            throw new IOException("Require 1 <= start <= end <= FASTA contig length");
        if (!f[5].equals(".") && (!EVALUE.matcher(f[5]).matches() || !Double.isFinite(Double.parseDouble(f[5]))))
            throw new IOException("Expected a nonnegative finite E-value or .");

        String[] tags = f[8].split(";", -1);
        String type = switch (tags[0]) {
            case "Name=5S_rRNA" -> "5S";
            case "Name=16S_rRNA" -> "16S";
            case "Name=23S_rRNA" -> "23S";
            default -> throw new IOException("Expected a barrnap 5S, 16S or 23S rRNA Name");
        };
        String product = type + " ribosomal RNA";
        boolean partial = tags.length == 3;
        if ((!partial && tags.length != 2) || !tags[1].equals("product=" + product + (partial ? " (partial)" : "")))
            throw new IOException("Check the original product and partial-hit fields");
        if (partial) {
            BigInteger percent = BigInteger.valueOf(end - start + 1).multiply(BigInteger.valueOf(100))
                    .divide(BigInteger.valueOf(MODEL_BASES.get(type)));
            if (!tags[2].equals("note=aligned only " + percent + " percent of the " + product))
                throw new IOException("Partial-hit note disagrees with model name or aligned length");
        }
        return new Hit(f[0], start, end, f[6], type, partial, f[5]);
    }

    private static long coordinate(String text) throws IOException {
        if (!COORDINATE.matcher(text).matches()) throw new IOException("Expected a positive integer coordinate");
        try {
            return Long.parseLong(text);
        } catch (NumberFormatException ex) {
            throw new IOException("Coordinate exceeds the supported integer range", ex);
        }
    }
}
