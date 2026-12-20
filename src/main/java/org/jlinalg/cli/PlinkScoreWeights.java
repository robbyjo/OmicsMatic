/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** Match one raw PRS-CS per-allele posterior file to an already checked PVAR panel. */
final class PlinkScoreWeights {
    private static final Pattern SPACE = Pattern.compile("[ \t]+");
    private static final Pattern ID = Pattern.compile("[!-~]+");
    private static final Pattern ALLELE = Pattern.compile("[ACGT]+");

    private PlinkScoreWeights() {}

    static int prepare(Path weights, int chromosome, Map<String, PlinkDosageReports.Marker> markers,
                       boolean skipAbsent, Path dir, List<String> warnings) throws IOException {
        return prepare(weights, chromosome, markers, skipAbsent, dir, warnings, null);
    }

    static int prepare(Path weights, int chromosome, Map<String, PlinkDosageReports.Marker> markers,
                       boolean skipAbsent, Path dir, List<String> warnings, PlinkScoreParts.Spec spec) throws IOException {
        if (chromosome < 1 || chromosome > 22) throw new IOException("Choose an autosome from 1 through 22");
        String chr = Integer.toString(chromosome);
        var seen = new HashSet<String>();
        int used = 0, absent = 0, filtered = 0;
        try (var in = FollowupSupport.textReader(weights);
             var out = Files.newBufferedWriter(dir.resolve("weights.tsv"), StandardOpenOption.CREATE_NEW);
             var audit = Files.newBufferedWriter(dir.resolve("weight-audit.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write("ID\tA1\tBETA\n");
            audit.write("CHR\tID\tBP\tA1\tA2\tBETA\tREF\tALT\tSTATUS\tREASON\n");
            long row = 0;
            for (String line; (line = in.readLine()) != null;) {
                row++;
                String[] f = SPACE.split(line.strip(), 7);
                if (f.length != 6)
                    throw invalid(row, "Require headerless CHR ID BP A1 A2 BETA");
                String id = f[1], bp = f[2], a1 = f[3], a2 = f[4], beta = f[5];
                if (!chr.equals(f[0])) throw invalid(row, "Expected chromosome " + chr);
                if (!ID.matcher(id).matches() || id.startsWith("#") || id.equals(".") || id.equalsIgnoreCase("NA"))
                    throw invalid(row, "Require an unambiguous marker ID");
                if (!seen.add(id)) throw invalid(row, "Duplicate weight ID " + id);
                if (!validPosition(bp))
                    throw invalid(row, "Require a positive integer BP at " + id);
                if (a1.equals(a2) || !ALLELE.matcher(a1).matches() || !ALLELE.matcher(a2).matches())
                    throw invalid(row, "Require two distinct A/C/G/T alleles at " + id);
                checkBeta(beta, id, row);

                // Skipping missing IDs never excuses a malformed row or a disagreeing marker.
                var marker = markers.get(id);
                if (marker == null) {
                    if (markers.containsKey(id)) throw invalid(row, "Unresolved panel marker " + id);
                    if (!skipAbsent) throw invalid(row, "No panel marker for weight " + id);
                    absent++;
                    audit.write(String.join("\t", f) + "\t.\t.\tSKIPPED\tABSENT_ID\n");
                    continue;
                }
                if (!chr.equals(marker.chromosome()) || !bp.equals(marker.position()))
                    throw invalid(row, "Panel chromosome or position mismatch at " + id);
                boolean firstIsRef = a1.equals(marker.ref()) && a2.equals(marker.alt());
                if (!firstIsRef && !(a1.equals(marker.alt()) && a2.equals(marker.ref())))
                    throw invalid(row, "Panel allele mismatch at " + id + ". Check both alleles and strand");
                String reason = spec == null ? null : spec.exclude(Integer.parseInt(bp), a1, a2);
                if (reason != null) {
                    filtered++;
                    audit.write(String.join("\t", f) + "\t" + marker.ref() + "\t" + marker.alt()
                            + "\tEXCLUDED\t" + reason + "\n");
                    continue;
                }
                out.write(id + "\t" + a1 + "\t" + beta + "\n");
                audit.write(String.join("\t", f) + "\t" + marker.ref() + "\t" + marker.alt()
                        + "\tUSED\t" + (firstIsRef ? "A1_REF" : "A1_ALT") + "\n");
                used++;
            }
        }
        if (used == 0) throw new IOException("No usable weights on chromosome " + chr + ". Check panel IDs and model");
        if (absent > 0) warnings.add("WARNING. Skipped " + absent + " absent weight IDs on chromosome " + chr
                + ". Check ABSENT_ID in weight-audit.tsv and confirm model coverage before interpreting scores.");
        if (filtered > 0) warnings.add("WARNING. Excluded " + filtered
                + " weights under the requested SNP ambiguity and MHC settings. Review weight-audit.tsv.");
        return used;
    }

    private static boolean validPosition(String token) {
        try {
            int position = Integer.parseInt(token);
            return position > 0 && token.equals(Integer.toString(position));
        } catch (NumberFormatException e) {
            return false;
        }
    }

    private static void checkBeta(String token, String id, long row) throws IOException {
        try {
            double value = Double.parseDouble(token);
            // Reject Java-specific number forms and nonzero decimals rounded to zero.
            BigDecimal decimal = new BigDecimal(token);
            if (Double.isFinite(value) && (value != 0 || decimal.signum() == 0)) return;
        } catch (NumberFormatException ignored) {
            // Report the row, marker and required type below.
        }
        throw invalid(row, "Require a finite decimal BETA within double range at " + id);
    }

    private static IOException invalid(long row, String reason) {
        return new IOException("PRS-CS row " + row + ". " + reason);
    }
}
