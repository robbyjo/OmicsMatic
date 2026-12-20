/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Independent barcode assignment for the common single and hyphen-separated dual-index Bambi decoders. */
final class BambiBarcode {
    private static final Set<String> VERSIONS = Set.of("0.11.1", "0.11.2", "0.12.0", "0.12.1",
            "0.12.2", "0.13.1", "0.14.0");
    private static final Pattern EXPECTED = Pattern.compile("[ACGT]+(?:-[ACGT]+)?");
    private static final Pattern OBSERVED = Pattern.compile("[ACGTNacgtn.]+(?:-[ACGTNacgtn.]+)?");

    record Settings(String version, int maxNoCalls, int maxMismatches, int minMismatchDelta,
                    boolean convertLowQuality, int maxLowQuality) {
        Settings(String version) {
            this(version, 2, 1, 1, false, 15);
        }
    }

    record Entry(String sequence, String name, String library, String sample, String description) {
        boolean assigned() {
            return !name.equals("0");
        }

        String readGroup(String original) {
            return original + "#" + name;
        }
    }

    /**
     * observed is the tag actually used for lookup. mismatches is relative to the returned
     * entry, including the dummy entry for rejects. The original metrics writer separately
     * resets the dummy's perfect-match count to zero. reason is a local diagnostic.
     */
    record Match(Entry entry, String observed, int noCalls, int mismatches, String reason) {}

    private final Settings settings;
    private final int firstLength, secondLength;
    private final List<Entry> entries;
    private final Map<String, Entry> exact;

    private BambiBarcode(Settings settings, int firstLength, int secondLength, List<Entry> rows) {
        this.settings = settings;
        this.firstLength = firstLength;
        this.secondLength = secondLength;
        String missing = "N".repeat(firstLength) + (secondLength == 0 ? "" : "-" + "N".repeat(secondLength));
        rows.add(0, new Entry(missing, "0", "", "", ""));
        entries = List.copyOf(rows);
        exact = new HashMap<>();
        for (Entry entry : entries) exact.put(entry.sequence(), entry);
    }

    /** Dummy #0 followed by the declared barcodes in file order. */
    List<Entry> entries() {
        return entries;
    }

    static BambiBarcode load(Path sheet, Settings settings) throws IOException {
        if (settings.version() == null || !VERSIONS.contains(settings.version()))
            throw new IOException("Select a supported Bambi release for barcode decoding.");
        if (settings.maxNoCalls() < 0 || settings.maxMismatches() < 0 || settings.minMismatchDelta() < 0
                || settings.maxLowQuality() < 0 || settings.maxLowQuality() > 93)
            throw new IOException("Use nonnegative Bambi thresholds and a low-quality cutoff from 0 to 93.");

        var rows = new ArrayList<Entry>();
        var names = new HashSet<String>();
        var sequences = new HashSet<String>();
        int first = 0, second = 0;
        try (var in = new BufferedInputStream(Files.newInputStream(sheet))) {
            // The header is positional. Upstream skips it without interpreting the labels.
            String header = line(in);
            if (header == null) throw new IOException("Supply a Bambi barcode sheet with a header and data.");
            String[] labels = header.split("\t", -1);
            if (labels.length < 2 || labels.length > 5 || EXPECTED.matcher(labels[0]).matches())
                throw new IOException("Include a TSV header for sequence, barcode name and optional metadata.");
            for (String label : labels)
                if (label.isBlank()) throw new IOException("Supply nonempty barcode sheet column labels.");

            String row;
            while ((row = line(in)) != null) {
                int number = rows.size() + 2;
                String[] fields = row.split("\t", -1);
                if (fields.length < 2 || fields.length > 5 || !EXPECTED.matcher(fields[0]).matches())
                    throw invalid(number, "Use 2 to 5 TSV columns and uppercase A/C/G/T indexes with one optional hyphen.");
                int used = fields.length;
                while (used > 2 && fields[used - 1].isEmpty()) used--;
                // Empty interior tokens would shift the C decoder's library, sample and description.
                for (int i = 1; i < used; i++)
                    if (fields[i].isBlank() || !fields[i].equals(fields[i].strip()))
                        throw invalid(number, "Omit only trailing metadata. Remove empty interior fields and padding.");
                String name = fields[1];
                if (name.equals("0") || name.contains("#") || name.contains("@") || name.contains(" "))
                    throw invalid(number, "Use barcode names without spaces, # or @. Name 0 is reserved.");
                if (!sequences.add(fields[0]) || !names.add(name))
                    throw invalid(number, "Supply distinct sequences and distinct barcode names.");

                int split = fields[0].indexOf('-');
                int left = split < 0 ? fields[0].length() : split;
                int right = split < 0 ? 0 : fields[0].length() - split - 1;
                // The 0.12+ metrics formatter has 64 bytes per part, including '-' on the second.
                if (left > 63 || right > 62)
                    throw invalid(number, "Limit the first index to 63 bases and the second to 62.");
                if (!rows.isEmpty() && (first != left || second != right))
                    throw invalid(number, "Use consistent index lengths and the same layout on every row.");
                first = left;
                second = right;
                rows.add(new Entry(fields[0], name, used > 2 ? fields[2] : "", used > 3 ? fields[3] : "",
                        used > 4 ? fields[4] : ""));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply at least one barcode below the sheet header.");
        return new BambiBarcode(settings, first, second, rows);
    }

    private static IOException invalid(int row, String message) {
        return new IOException("Invalid Bambi barcode sheet row " + row + ". " + message);
    }

    // Preserve the original sheet. An implicit CRLF conversion would hide a literal CR in
    // the last field read by the C program. The shortest upstream line buffer is 8192 bytes.
    private static String line(InputStream in) throws IOException {
        var text = new StringBuilder();
        while (true) {
            int c = in.read();
            if (c == -1) return text.isEmpty() ? null : text.toString();
            if (c == '\n') return text.toString();
            if (c == '\r')
                throw new IOException("Export a separate barcode sheet with LF line endings for Bambi.");
            if (c != '\t' && (c < 32 || c > 126))
                throw new IOException("Use printable ASCII and tab separators in the Bambi barcode sheet.");
            if (text.length() == 8190)
                throw new IOException("Limit Bambi barcode sheet lines to 8190 bytes before LF.");
            text.append((char) c);
        }
    }

    Match decode(String bc, String qt) throws IOException {
        String observed = lookupTag(bc, qt);
        int noCalls = 0;
        for (int i = 0; i < observed.length(); i++) {
            char base = observed.charAt(i);
            if (base == 'N' || base == 'n' || base == '.') noCalls++;
        }
        if (noCalls > settings.maxNoCalls()) return reject(observed, noCalls, "NO_CALLS");
        if (settings.minMismatchDelta() <= 1) {
            Entry hit = exact.get(observed);
            if (hit != null)
                return new Match(hit, observed, noCalls, 0, hit.assigned() ? "MATCH" : "UNASSIGNED_INDEX");
        }

        // A single candidate still has a finite runner-up distance, including an extra
        // unit for the index separator even for a single-index sheet.
        int best = firstLength + secondLength + 1;
        int next = best;
        Entry winner = null;
        for (int i = 1; i < entries.size(); i++) {
            Entry candidate = entries.get(i);
            int n = distance(candidate.sequence(), observed, next);
            if (n < best) {
                next = best;
                best = n;
                winner = candidate;
            } else if (n < next) {
                next = n;
            }
        }
        if (winner == null || best > settings.maxMismatches()) return reject(observed, noCalls, "MISMATCHES");
        if (next - best < settings.minMismatchDelta())
            return reject(observed, noCalls, next == best ? "AMBIGUOUS" : "DELTA");
        return new Match(winner, observed, noCalls, best, "MATCH");
    }

    private Match reject(String observed, int noCalls, String reason) {
        Entry unassigned = entries.get(0);
        int n = distance(unassigned.sequence(), observed, observed.length());
        return new Match(unassigned, observed, noCalls, n, reason);
    }

    private static int distance(String expected, String observed, int limit) {
        int n = 0;
        for (int i = 0; i < expected.length(); i++) {
            char base = observed.charAt(i);
            // Lowercase n and dot are no-calls above, but only uppercase N is a wildcard.
            if (base != 'N' && base != expected.charAt(i) && ++n >= limit) break;
        }
        return n;
    }

    private String lookupTag(String bc, String qt) throws IOException {
        if (bc == null || !OBSERVED.matcher(bc).matches())
            throw new IOException("Supply a BC tag with A/C/G/T/N, dot no-calls and one optional index hyphen.");
        int split = bc.indexOf('-');
        int left = split < 0 ? bc.length() : split;
        int right = split < 0 ? 0 : bc.length() - split - 1;
        // 0.11.x assumes a full-length observed tag. Later releases compare short prefixes.
        // Require the same safe domain for all seven releases.
        if ((right == 0) != (secondLength == 0) || left < firstLength || right < secondLength)
            throw new IOException("Supply BC tags in the sheet's single or dual layout, with full-length indexes.");
        boolean trim = left > firstLength || right > secondLength;
        if (settings.convertLowQuality() && qt != null) {
            if (qt.length() != bc.length())
                throw new IOException("Use equal-length BC and QT tags, including the dual-index separator.");
            int cutoff = settings.maxLowQuality() == 0 ? 15 : settings.maxLowQuality();
            char[] masked = trim ? null : bc.toCharArray();
            for (int i = 0; i < qt.length(); i++) {
                char quality = qt.charAt(i);
                if (quality > 126 || quality < (i == split ? 32 : 33))
                    throw new IOException("Use Phred+33 QT values in the range 0 to 93.");
                if (!trim && Character.isLetter(bc.charAt(i)) && quality - 33 <= cutoff)
                    masked[i] = 'N';
            }
            if (!trim) return new String(masked);
        }
        if (!trim) return bc;
        // In all releases, shortening either part rebuilds BOTH from the unmasked BC.
        String first = bc.substring(0, firstLength);
        return secondLength == 0 ? first : first + "-" + bc.substring(split + 1, split + 1 + secondLength);
    }
}
