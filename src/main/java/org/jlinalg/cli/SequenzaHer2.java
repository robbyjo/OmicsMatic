/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** P042 Figure 4 ERBB2 calculations from supplied gene and regional copy numbers. */
final class SequenzaHer2 {
    private SequenzaHer2() {}

    private static final String INPUT = "tumor_id\tstart\tend\tGCN\tmajCN\tminCN\tmean_CN_chr17"
            + "\tmean_CN_padding_5mbp\tmean_CN_padding_1mbp";
    private static final String OUTPUT = INPUT + "\twidth\tdelta_CN\tdelta_CN_padding_5mbp"
            + "\tdelta_CN_padding_1mbp\tfocal\tcategory";
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern NUMBER = Pattern.compile(
            "(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?");

    private static long integer(String text, String field, long line) throws IOException {
        if (INTEGER.matcher(text).matches()) {
            try { return Long.parseLong(text); }
            catch (NumberFormatException overflow) { /* Report the column without exposing row data. */ }
        }
        throw new IOException("Line " + line + " requires a nonnegative 64-bit integer for " + field);
    }

    private static BigDecimal measurement(String text, String field, long line) throws IOException {
        if (text.equals("NA")) return null;
        if (!NUMBER.matcher(text).matches())
            throw new IOException("Line " + line + " requires a nonnegative decimal or NA for " + field);
        return new BigDecimal(text);
    }

    private static BigDecimal gain(BigDecimal gene, BigDecimal background) {
        return gene == null || background == null ? null : gene.subtract(background);
    }

    private static String format(BigDecimal gain) {
        return gain == null ? "NA" : gain.stripTrailingZeros().toPlainString();
    }

    static void run(Path input, Path dir, Map<String, Object> meta, List<String> warnings) throws IOException {
        Set<String> seen = new HashSet<>();
        long focal = 0, broad = 0, unknown = 0, incomplete = 0;
        try (var in = Files.newBufferedReader(input);
             var out = Files.newBufferedWriter(dir.resolve("her2.tsv"))) {
            if (!INPUT.equals(in.readLine()))
                throw new IOException("Use the first nine df_her2.tsv columns only. Expected " + INPUT);
            out.write(OUTPUT + "\n");
            long line = 1;
            for (String row; (row = in.readLine()) != null;) {
                line++;
                String[] v = row.split("\t", -1);
                if (v.length != 9) throw new IOException("Line " + line + " requires nine tab-separated fields");
                String id = v[0];
                if (id.isEmpty() || id.equals("NA") || id.equals("-") || id.codePoints().anyMatch(
                        c -> Character.isWhitespace(c) || Character.isSpaceChar(c) || Character.isISOControl(c)))
                    throw new IOException("Line " + line + " needs a tumor_id without whitespace");
                if (!seen.add(id)) throw new IOException("Line " + line + " repeats a tumor_id");
                long start = integer(v[1], "start", line);
                long end = integer(v[2], "end", line);
                if (start == 0 || end < start) throw new IOException("Line " + line + " needs 1 <= start <= end");
                long width = end - start; // focal_amplifications.R uses this difference, without an extra base.
                BigDecimal gene = measurement(v[3], "GCN", line);
                long major = v[4].equals("NA") ? -1 : integer(v[4], "majCN", line);
                long minor = v[5].equals("NA") ? -1 : integer(v[5], "minCN", line);
                if (major >= 0 && minor > major) throw new IOException("Line " + line + " has minCN > majCN");

                // GCN comes from the independent GeneCN table. A and B may be extrema over different segments.
                BigDecimal chr = gain(gene, measurement(v[6], "mean_CN_chr17", line));
                BigDecimal five = gain(gene, measurement(v[7], "mean_CN_padding_5mbp", line));
                BigDecimal one = gain(gene, measurement(v[8], "mean_CN_padding_1mbp", line));
                if (major < 0 || minor < 0 || chr == null || five == null || one == null) incomplete++;

                String flag, category;
                if (five == null) {
                    flag = "NA";
                    category = "UNASSESSABLE";
                    unknown++;
                } else {
                    // Extended Data Fig. 9a defines focal. ERBB2_amplification.R uses the 5 Mb contrast.
                    boolean hit = width <= 3_000_000 && gene.compareTo(BigDecimal.valueOf(7)) >= 0
                            && five.compareTo(BigDecimal.valueOf(3)) > 0;
                    flag = hit ? "TRUE" : "FALSE";
                    if (hit) {
                        focal++;
                        category = "focal";
                    } else if (five.compareTo(BigDecimal.ONE) >= 0) {
                        broad++;
                        category = "broad";
                    } else category = "no amp";
                }
                out.write(row + "\t" + width + "\t" + format(chr) + "\t" + format(five)
                        + "\t" + format(one) + "\t" + flag + "\t" + category + "\n");
            }
        }
        meta.put("her2_rows", seen.size());
        meta.put("her2_focal", focal);
        meta.put("her2_broad", broad);
        meta.put("her2_no_amp", seen.size() - focal - broad - unknown);
        meta.put("her2_unassessable", unknown);
        meta.put("her2_incomplete", incomplete);
        warnings.add("P042 research calculation only. Supply ERBB2 GeneCN independently of the allelic counts."
                + " Original Sequenza fitting, segmentation and CancerVision execution are skipped.");
        warnings.add("The released plotting code reads an existing focal flag. This reconstruction applies"
                + " Extended Data Fig. 9a with the 5 Mb gain plotted in Figure 4. Check borderline values"
                + " against unrounded inputs. The width is end minus start.");
        if (incomplete > 0) warnings.add("Missing measurements on " + incomplete + " rows. Review NA fields."
                + " Supply both GCN and the 5 Mb background to resolve UNASSESSABLE categories.");
        if (unknown == seen.size()) warnings.add("NO_RESULT. Supply ERBB2 rows with GCN and a 5 Mb background.");
    }
}
