/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.zip.CRC32;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

/**
 * Retrospective comparison for 7500 Software v2.3 relative-quantitation EDS exports.
 * Input layout checked against Wang, doi:10.6084/m9.figshare.32706510.v1.
 * This is an independent interpolation on exported Delta Rn, distinct from 7900HT SDS 1.5.1.
 */
final class AbiSdsCurves {
    private AbiSdsCurves() {}

    private static final String MANIFEST = "apldbio/sds/Manifest.mf";
    private static final String RESULTS = "apldbio/sds/analysis_result.txt";
    private static final String EDS_HEADER = "Well\tSample Name\tDetector\tTask\tCt\tAvg Ct\tCt SD"
            + "\tDelta Ct\tQty\tAvg Qty\tQty SD";
    private static final String THRESHOLD_HEADER = "sample_id\twell\tdetector\tthreshold";
    private static final int MIB = 1024 * 1024;
    private static final int MAX_TRACES = 96 * 5;
    private static final Pattern WELL = Pattern.compile("[A-H](?:[1-9]|1[0-2])");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private record Key(String sample, String well, String detector) {}
    private record Crossing(int count, double cq, String status) {
        Crossing(int count, String status) { this(count, Double.NaN, status); }
    }

    /** Writes one row per trace, even for indeterminate cases. Returns true if any Cq could be measured. */
    static boolean analyze(Path eds, Path thresholds, Path dir, List<String> warnings) throws IOException {
        Map<Key, String> table = readThresholds(thresholds);
        List<String> lines = readResults(eds);
        if (lines.size() < 5 || !lines.get(0).startsWith("Session Name\t") || !EDS_HEADER.equals(lines.get(1))) {
            throw new IOException("Expected a 7500 v2.3 session and well header in " + RESULTS);
        }
        StringBuilder output = new StringBuilder(THRESHOLD_HEADER)
                .append("\tcycles\treported_ct\tcq\tabs_difference\tstatus\tcrossings\n");
        int ok = 0;
        int cycles = 0;
        int count = 0;
        for (int i = 2; i < lines.size();) {
            int line = i + 1;
            String[] data = lines.get(i++).split("\t", -1);
            if (data.length != 11 || !"Target".equals(data[3]) || i + 1 >= lines.size()
                    || !data[0].matches("0|[1-9][0-9]?") || Integer.parseInt(data[0]) >= 96) {
                throw new IOException("Invalid or incomplete 7500 target record at EDS line " + line);
            }
            int index = Integer.parseInt(data[0]);
            String well = Character.toString('A' + index / 12) + (1 + index % 12);
            Key key = new Key(data[1], well, data[2]);
            String token = table.remove(key);
            if (token == null) {
                throw new IOException("Duplicate EDS record or no exact sample_id, well and detector match at "
                        + well + " (EDS line " + line + "). Check plate and case-sensitive threshold labels.");
            }
            double threshold = decimal(token, "threshold at " + well);
            String[] rn = lines.get(i++).split("\t", -1);
            String[] delta = lines.get(i++).split("\t", -1);
            if (!"Rn values".equals(rn[0]) || !"Delta Rn values".equals(delta[0])
                    || delta.length < 3 || delta.length > 501 || rn.length != delta.length
                    || (cycles != 0 && cycles + 1 != delta.length)) {
                throw new IOException("Missing or inconsistent Rn and Delta Rn cycles at " + well);
            }
            cycles = delta.length - 1;
            double[] signal = new double[cycles];
            for (int j = 0; j < cycles; j++) {
                signal[j] = decimal(delta[j + 1], "Delta Rn at " + well + " cycle " + (j + 1));
            }
            // Ignore derived study summaries, never look for a curve past the next well.
            while (i < lines.size() && isSummary(lines.get(i))) i++;

            Crossing crossing = interpolate(signal, threshold);
            String reported = data[4].isEmpty() ? "NA" : data[4];
            double ct = "Undetermined".equals(reported) || "NA".equals(reported)
                    ? Double.NaN : decimal(reported, "reported Ct at " + well);
            String cq = "NA";
            String difference = "NA";
            if (Double.isFinite(crossing.cq)) {
                ok++;
                cq = Double.toString(crossing.cq);
                if (ct > 0 && ct <= cycles) {
                    difference = Double.toString(Math.abs(ct - crossing.cq));
                } else {
                    warnings.add(well + " " + key.detector + " has no in-range reported Ct. "
                            + "Check the EDS export before comparing Cq.");
                }
            } else {
                warnings.add(well + " " + key.detector + " " + crossing.status
                        + ". Cq skipped. Review the recorded threshold and Delta Rn trace for this well.");
            }
            count++;
            output.append(String.join("\t", key.sample, well, key.detector, token, Integer.toString(cycles),
                    reported, cq, difference, crossing.status, Integer.toString(crossing.count))).append('\n');
        }
        if (!table.isEmpty()) {
            throw new IOException(table.size() + " unmatched threshold rows. Supply only rows from this EDS plate.");
        }
        Files.createDirectories(dir);
        Files.writeString(dir.resolve("curves.tsv"), output, StandardOpenOption.CREATE_NEW);
        warnings.add("7500 Software v2.3 comparison only. Independent log interpolation gave Cq for "
                + ok + " of " + count + " traces. Review abs_difference against reported Ct. "
                + "7900HT SDS 1.5.1 equivalence remains unverified.");
        return ok > 0;
    }

    private static boolean isSummary(String line) {
        return line.startsWith("DDCT Values\t") || line.startsWith("Study Values\t")
                || line.startsWith("Study Stat Values\t") || line.startsWith("Study RQ Values\t");
    }

    /**
     * Cycle numbers start at 1. For the sole upward bracket y[i-1] &lt; t &lt;= y[i],
     * Cq = i + log(t/y[i-1]) / log(y[i]/y[i-1]). A single exact hit needs no log.
     * The reported Ct plays no role in crossing selection, interpolation or censoring.
     */
    private static Crossing interpolate(double[] y, double t) {
        int n = 0;
        int k = -1;
        boolean plateau = false;
        for (int i = 1; i < y.length; i++) {
            if (y[i - 1] < t && y[i] >= t) {
                n++;
                k = i;
            }
            if (y[i - 1] == t && y[i] == t) plateau = true;
        }
        if (n > 1) return new Crossing(n, "MULTIPLE_CROSSINGS");
        if (y[0] >= t) return new Crossing(n, "AMBIGUOUS_START");
        if (n == 0) return new Crossing(0, "NO_CROSSING");
        if (plateau || y[y.length - 1] < t) return new Crossing(n, "AMBIGUOUS_CROSSING");
        if (y[k] == t) return new Crossing(n, k + 1, "OK");
        if (y[k - 1] <= 0) return new Crossing(n, "NONPOSITIVE_BRACKET");
        double fraction = logRatio(t, y[k - 1]) / logRatio(y[k], y[k - 1]);
        if (!(fraction >= 0 && fraction <= 1)) return new Crossing(n, "AMBIGUOUS_CROSSING");
        return new Crossing(n, k + fraction, "OK");
    }

    private static double logRatio(double high, double low) {
        double relative = (high - low) / low;
        return Double.isFinite(relative) ? Math.log1p(relative) : Math.log(high) - Math.log(low);
    }

    private static double decimal(String raw, String field) throws IOException {
        if (raw.length() <= 64 && NUMBER.matcher(raw).matches()) {
            double value = Double.parseDouble(raw);
            if (Double.isFinite(value)) return value;
        }
        throw new IOException("Expected a finite decimal for " + field);
    }

    private static Map<Key, String> readThresholds(Path file) throws IOException {
        String text;
        try (InputStream in = Files.newInputStream(file)) {
            text = decode(in, MIB, null);
        }
        List<String> lines = text.lines().limit(MAX_TRACES + 2L).toList();
        if (lines.size() < 2 || lines.size() > MAX_TRACES + 1 || !THRESHOLD_HEADER.equals(lines.get(0))) {
            throw new IOException("Expected a threshold TSV with header " + THRESHOLD_HEADER
                    + " and 1 to " + MAX_TRACES + " data rows.");
        }
        Map<Key, String> table = new HashMap<>();
        for (int i = 1; i < lines.size(); i++) {
            String[] row = lines.get(i).split("\t", 5);
            if (row.length != 4 || !label(row[0]) || !WELL.matcher(row[1]).matches() || !label(row[2])
                    || decimal(row[3], "threshold at line " + (i + 1)) <= 0) {
                throw new IOException("Expected sample_id, well A1-H12, detector and positive threshold at TSV line "
                        + (i + 1));
            }
            if (table.put(new Key(row[0], row[1], row[2]), row[3]) != null) {
                throw new IOException("Duplicate threshold at TSV line " + (i + 1));
            }
        }
        return table;
    }

    private static boolean label(String value) {
        return !value.isBlank() && value.length() <= 512 && value.chars().noneMatch(Character::isISOControl);
    }

    /** Check the complete directory. Only two bounded text members are inflated, both in memory. */
    private static List<String> readResults(Path path) throws IOException {
        if (!Files.isRegularFile(path) || Files.size(path) > 32L * MIB) {
            throw new IOException("Expected a regular EDS file no larger than 32 MiB.");
        }
        try (ZipFile zip = new ZipFile(path.toFile(), StandardCharsets.UTF_8)) {
            if (zip.size() > 2048) throw new IOException("EDS has more than 2048 ZIP members.");
            long total = 0;
            Set<String> names = new HashSet<>();
            var entries = zip.entries();
            while (entries.hasMoreElements()) {
                ZipEntry entry = entries.nextElement();
                String name = entry.getName();
                // The archived 7500 v2.3 exports use mixed separators on five ancillary
                // calibration entries. Check collisions using slash names. Never extract these.
                String prefix = "APLDBIO\\SDS\\CALIBRATIONS/";
                if (name.startsWith(prefix) && Set.of("background.ini", "peaks.ini", "rnasep.ini",
                        "uniformity.ini", "puredye.ini").contains(name.substring(prefix.length()))) {
                    name = name.replace('\\', '/');
                }
                long size = entry.getSize();
                long compressed = entry.getCompressedSize();
                if (name.isBlank() || name.length() > 512 || name.startsWith("/") || name.contains("\\")
                        || name.contains(":") || name.contains("//") || name.chars().anyMatch(Character::isISOControl)
                        || ("/" + name + "/").contains("/../") || ("/" + name + "/").contains("/./")
                        || !names.add(name.toLowerCase(Locale.ROOT))) {
                    throw new IOException("Unsafe or duplicate EDS ZIP member name.");
                }
                if (size < 0 || size > 16L * MIB || compressed < 0 || compressed > 32L * MIB
                        || size > Math.max(65536L, 512L * compressed) || (total += size) > 64L * MIB) {
                    throw new IOException("EDS ZIP size or compression ratio exceeds limits.");
                }
            }
            List<String> manifest = member(zip, MANIFEST, 16384).lines().toList();
            requireAttribute(manifest, "Implementation-Version", "7500 Software v2.3");
            requireAttribute(manifest, "Specification-Version", "1.1.1");
            requireAttribute(manifest, "Content-Type", "rq");
            List<String> lines = member(zip, RESULTS, 8 * MIB).lines().limit(8L * MAX_TRACES + 3).toList();
            if (lines.size() > 8 * MAX_TRACES + 2 || lines.stream().anyMatch(s -> s.length() > 65536)) {
                throw new IOException("EDS analysis_result.txt record or line limit exceeded.");
            }
            return lines;
        }
    }

    private static void requireAttribute(List<String> fields, String key, String expected) throws IOException {
        String prefix = key + ":";
        if (!fields.contains(prefix + " " + expected)
                || fields.stream().filter(s -> s.regionMatches(true, 0, prefix, 0, prefix.length())).count() != 1) {
            throw new IOException("Unsupported EDS manifest. Expected " + prefix + " " + expected);
        }
    }

    private static String member(ZipFile zip, String name, int limit) throws IOException {
        ZipEntry entry = zip.getEntry(name);
        if (entry == null || entry.isDirectory() || entry.getSize() > limit) {
            throw new IOException("Missing or oversized EDS member " + name);
        }
        try (InputStream in = zip.getInputStream(entry)) {
            return decode(in, limit, entry);
        }
    }

    private static String decode(InputStream in, int limit, ZipEntry entry) throws IOException {
        byte[] bytes = in.readNBytes(limit + 1);
        if (bytes.length > limit) throw new IOException("Input exceeds " + limit + " bytes.");
        if (entry != null) {
            CRC32 crc = new CRC32();
            crc.update(bytes);
            if (entry.getSize() != bytes.length || entry.getCrc() != crc.getValue()) {
                throw new IOException("EDS size or CRC mismatch for " + entry.getName());
            }
        }
        return StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes)).toString();
    }
}
