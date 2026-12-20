/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.StringJoiner;
import java.util.regex.Pattern;

/**
 * Retrospective reader for the SDS 2.3 RQ Results 1.2 export represented by
 * Bioconductor HTqPCR, inst/exData/SDS_sample.txt. Reads existing Ct calls.
 */
final class AbiSdsResults {
    private AbiSdsResults() {}

    private static final String[] HEADER = ("# \tPlate\tPos\tFlag\tSample\tDetector\tTask\tCt\tDelta Ct"
            + "\tAvg Delta Ct\t?Ct SE\tDelta Delta Ct SD\tRQ\tRQ Min\tRQ Max\tOmit"
            + "\tHMD\tFOS\tLME\tNAW\tEW\tBPR\tHRN\tHNS\tEAF\tBAF\tTAF\tCAF\tHSD\tGBO").split("\t");
    private static final Pattern POSITION = Pattern.compile("[A-P](?:[1-9]|1[0-9]|2[0-4])");
    private static final Pattern INDEX = Pattern.compile("[1-9][0-9]*");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    /** Validate the complete export including the plate QC footer before writing the two tables. */
    static boolean read(Path input, Path dir, List<String> warnings) throws IOException {
        var data = new Table();
        try (var raw = new BufferedInputStream(Files.newInputStream(input))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            // BufferedReader recognizes the original CR separators as well as LF and CRLF.
            try (InputStream stream = gzip ? new RepeatGzip(raw, () -> {}) : raw;
                 var reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8.newDecoder()))) {
                data.parse(reader);
            }
        }
        data.write(dir, warnings);
        return data.observed > 0;
    }

    private static final class Table {
        private final Set<String> plates = new HashSet<>(), samples = new HashSet<>(), detectors = new HashSet<>();
        private final Set<String> ids = new HashSet<>(), positions = new HashSet<>(), repeats = new HashSet<>();
        private final StringBuilder rows = new StringBuilder(
                "row_id\tplate\tposition\tflag\tsample_id\tdetector\ttask\tct\tomit\tqc_flags\n");
        private int line, numeric, observed, flagged, omitted, withQc, controls, passed, plateFlags;

        private IOException bad(String message) {
            return new IOException("ABI SDS RQ export line " + line + ". " + message);
        }

        private String next(BufferedReader reader) throws IOException {
            String s = reader.readLine();
            line++;
            if (s != null && s.chars().anyMatch(c -> c != '\t' && Character.isISOControl(c)))
                throw bad("Invalid control character in tab-separated data.");
            return s;
        }

        private String field(String s, String key, boolean required) throws IOException {
            if (s == null || !s.startsWith(key + "\t") || s.lastIndexOf('\t') != key.length())
                throw bad("Expected a two-field " + key + " record.");
            String value = s.substring(key.length() + 1);
            if (required && value.isBlank()) throw bad("Missing " + key + " value.");
            return value;
        }

        private void parse(BufferedReader reader) throws IOException {
            String s = next(reader);
            if (s != null && s.startsWith("\uFEFF")) s = s.substring(1);
            if (!"SDS 2.3 RQ Results\t1.2".equals(s))
                throw bad("Expected SDS 2.3 RQ Results export version 1.2.");
            field(next(reader), "Filename", true);
            if (!"Assay Type\tRQ Study".equals(next(reader))) throw bad("Expected Assay Type RQ Study.");
            s = next(reader);
            do {
                field(s, "EmbeddedFile", true);
                field(next(reader), "Run DateTime", true);
                field(next(reader), "Operator", false);
                field(next(reader), "ThermalCycleParams", false);
                s = next(reader);
                if (s == null) throw bad("Truncated study metadata.");
            } while (!s.isEmpty());
            s = next(reader);
            if (s == null) throw bad("Missing RQ column names.");
            String[] header = s.split("\t", -1);
            if (header[0].equals("#")) header[0] = "# ";
            if (header.length > 10 && header[10].equals("\u0394Ct SE")) header[10] = "?Ct SE";
            if (!Arrays.equals(header, HEADER)) throw bad("Expected the 30 SDS 2.3 RQ well and QC column names.");
            while ((s = next(reader)) != null && !s.isEmpty()) well(s.split("\t", -1));
            if (ids.isEmpty()) throw bad("No well records.");
            if (s == null) throw bad("Missing separator and plate QC footer.");
            footer(reader);
        }

        private boolean bool(String v, String name, boolean optional) throws IOException {
            if (v.equals("TRUE")) return true;
            if (v.equals("FALSE") || optional && v.isEmpty()) return false;
            throw bad("Expected TRUE or FALSE in " + name + ".");
        }

        private double number(String text, String name) throws IOException {
            if (!NUMBER.matcher(text).matches()) throw bad("Expected a decimal value in " + name + ".");
            double value = Double.parseDouble(text);
            if (!Double.isFinite(value)) throw bad("Nonfinite " + name + ".");
            return value;
        }

        private void well(String[] f) throws IOException {
            // The genuine export omits trailing empty QC cells. Omit itself is mandatory.
            if (f.length < 16 || f.length > HEADER.length) throw bad("Incorrect well row width.");
            if (!INDEX.matcher(f[0]).matches() || !ids.add(f[0])) throw bad("Invalid or repeated row number.");
            if (!POSITION.matcher(f[2]).matches()) throw bad("Expected a well position A1 through P24.");
            if (!positions.add(f[1] + "\t" + f[2])) throw bad("Repeated plate and well. Supply one result per well.");
            for (int j : new int[]{1, 4, 5, 6}) {
                if (f[j].isBlank() || !f[j].equals(f[j].strip()))
                    throw bad("Missing or whitespace-padded " + HEADER[j] + ".");
            }
            plates.add(f[1]);
            samples.add(f[4]);
            detectors.add(f[5]);
            repeats.add(f[4] + "\t" + f[5]);
            boolean flag = switch (f[3]) {
                case "Passed" -> false;
                case "Flagged" -> true;
                default -> throw bad("Expected Passed or Flagged.");
            };
            boolean omit = bool(f[15], "Omit", false);
            if (flag) flagged++;
            if (omit) omitted++;
            if (f[6].equals("Endogenous Control")) controls++;
            if (!f[7].equals("Undetermined")) {
                if (number(f[7], "Ct") <= 0) throw bad("Expected positive Ct or Undetermined.");
                numeric++;
                if (!omit) {
                    observed++;
                    if (!flag) passed++;
                }
            }
            for (int j = 8; j < 15; j++) if (!f[j].isEmpty()) number(f[j], HEADER[j]);
            var qc = new StringJoiner(";");
            for (int j = 16; j < f.length; j++) if (bool(f[j], HEADER[j], true)) qc.add(HEADER[j]);
            if (qc.length() > 0) withQc++;
            for (int j = 0; j < 8; j++) rows.append(f[j]).append('\t');
            rows.append(f[15]).append('\t').append(qc).append('\n');
        }

        private void footer(BufferedReader reader) throws IOException {
            String s = next(reader);
            if (s == null) throw bad("Missing plate QC footer.");
            String[] header = s.split("\t", -1);
            if (header.length < 3 || !header[0].equals("PlateID") || !header[1].equals("NAP") || !header[2].equals("LPL"))
                throw bad("Expected PlateID, NAP and LPL footer.");
            checkPadding(header);
            // The export's footer PlateID is distinct from the well table's display name.
            var seen = new HashSet<String>();
            boolean ended = false;
            while ((s = next(reader)) != null) {
                if (s.isEmpty()) {
                    ended = true;
                    continue;
                }
                String[] fields = s.split("\t", -1);
                if (ended || fields[0].isBlank() || !seen.add(fields[0]) || fields[0].equals("PlateID"))
                    throw bad("Invalid or repeated plate QC record.");
                checkPadding(fields);
                for (int i = 1; i < 3; i++)
                    if (bool(fields[i], header[i], true)) plateFlags++;
            }
            if (seen.isEmpty()) throw bad("Missing plate QC records.");
        }

        private void checkPadding(String[] fields) throws IOException {
            if (fields.length < 3 || fields.length > HEADER.length) throw bad("Incorrect plate QC record width.");
            for (int i = 3; i < fields.length; i++)
                if (!fields[i].isEmpty()) throw bad("Unexpected data in plate QC footer.");
        }

        private void write(Path dir, List<String> warnings) throws IOException {
            Path wells = dir.resolve("wells.tsv"), summary = dir.resolve("summary.tsv");
            if (Files.exists(wells) || Files.exists(summary)) throw new IOException("Use a new SDS output directory.");
            String counts = "sds_version\texport_version\twells\tplates\tsamples\tdetectors\tnumeric_ct\tundetermined"
                    + "\tflagged\tomitted\twith_qc_flags\tendogenous_controls\tpassed_numeric\n"
                    + "2.3\t1.2\t" + ids.size() + "\t" + plates.size() + "\t" + samples.size() + "\t" + detectors.size()
                    + "\t" + numeric + "\t" + (ids.size() - numeric) + "\t" + flagged + "\t" + omitted + "\t" + withQc
                    + "\t" + controls + "\t" + passed + "\n";
            Files.writeString(wells, rows, StandardOpenOption.CREATE_NEW);
            Files.writeString(summary, counts, StandardOpenOption.CREATE_NEW);
            warnings.add("EXPORTED CT. SDS 2.3 RQ Results 1.2 contains existing calls. This reader does not reproduce "
                    + "the original SDS 1.5.1 measurements. Review wells.tsv before downstream analysis.");
            if (flagged + omitted + withQc > 0) warnings.add("WELL QC. Retained " + flagged + " flagged, " + omitted
                    + " omitted and " + withQc + " QC-marked wells. Counts can overlap. Check Flag, Omit and qc_flags.");
            if (numeric < ids.size()) warnings.add("UNDETERMINED. " + (ids.size() - numeric)
                    + " wells lack a numeric Ct. No value was imputed.");
            if (plateFlags > 0) warnings.add("PLATE QC. Inspect " + plateFlags + " active NAP or LPL flags in the source footer.");
            if (repeats.size() < ids.size()) warnings.add("REPLICATES. Repeated sample and detector combinations "
                    + "remain separate. Resolve replicate handling before constructing a sample-level matrix.");
            if (observed == 0) warnings.add("NO_RESULT. No non-omitted numeric Ct values. Check the source export.");
        }
    }
}
