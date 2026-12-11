/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Explicitly supplied human-control, curation and genomic-mask evidence for one SMAP. */
final class BionanoSmapEvidence {
    private BionanoSmapEvidence() {}
    record Note(String percent, String eventClass, String decision, String note) {}
    static final Note NONE = new Note("", "", "", "");

    static Map<Long, Note> notes(Path file, String smapHash) throws IOException {
        Map<Long, Note> notes = new HashMap<>();
        if (file == null) return notes;
        try (var reader = FollowupSupport.textReader(file)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("The evidence TSV is empty.");
            List<String> names = List.of(line.split("\t", -1));
            if (!names.containsAll(List.of("smap_sha256", "SmapEntryID")) || new HashSet<>(names).size() != names.size()
                    || !Set.of("smap_sha256", "SmapEntryID", "control_percent", "event_class", "manual_decision", "manual_note").containsAll(names))
                throw new IOException("Use the documented evidence TSV header, with smap_sha256 and SmapEntryID.");
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != names.size() || !smapHash.equalsIgnoreCase(fields[names.indexOf("smap_sha256")]))
                    throw new IOException("Evidence row has a wrong column count or mismatched source SMAP SHA-256.");
                long id = Long.parseLong(fields[names.indexOf("SmapEntryID")]);
                var entry = new Note(value(names, fields, "control_percent"), value(names, fields, "event_class"),
                        value(names, fields, "manual_decision"), value(names, fields, "manual_note"));
                if (!Set.of("", "intrachromosomal_fusion", "intrachromosomal_translocation").contains(entry.eventClass()))
                    throw new IOException("Unknown event_class for SMAP ID " + id);
                if (!Set.of("", "retain", "reject", "pending").contains(entry.decision())
                        || (Set.of("retain", "reject").contains(entry.decision()) && entry.note().isBlank()))
                    throw new IOException("Use retain, reject or pending. Document each retained or rejected manual call in manual_note.");
                if (id <= 0 || notes.putIfAbsent(id, entry) != null) throw new IOException("Invalid or repeated evidence SmapEntryID " + id);
            }
        }
        return notes;
    }

    static String value(List<String> header, String[] data, String key) {
        int col = header.indexOf(key);
        return col < 0 ? "" : data[col].strip();
    }

    static Double percent(String raw) throws IOException {
        if (raw.isBlank() || Set.of("-", "-1", "NA", "N/A", ".").contains(raw)) return null;
        double v = Double.parseDouble(raw);
        if (v == -1) return null;
        if (!Double.isFinite(v) || v < 0 || v > 100) throw new IOException("Healthy-control prevalence must be a percentage between 0 and 100: " + raw);
        return v;
    }

    static final class Mask {
        final AtaqvBed.Exclusions bed;
        final Map<String,String> key;
        final Set<String> contigs;
        final boolean span;
        final int origin;
        boolean sawMatchingContig;

        Mask(Path bedFile, Path keyFile, String mode, String originText) throws IOException {
            if (!Set.of("breakpoints", "span").contains(mode) || !Set.of("zero", "one").contains(originText))
                throw new IOException("Specify --mask-mode breakpoints|span and --position-origin zero|one.");
            this.span = mode.equals("span");
            this.origin = originText.equals("one") ? 1 : 0;
            bed = AtaqvBed.exclusions(List.of(bedFile));
            contigs = new HashSet<>();
            for (var region : AtaqvBed.read(bedFile)) contigs.add(region.chrom());
            if (contigs.isEmpty()) throw new IOException("The BED mask contains no intervals.");
            key = keyFile == null ? null : contigKey(keyFile);
        }

        private static Map<String,String> contigKey(Path file) throws IOException {
            Map<String,String> result = new HashMap<>();
            Set<String> targets = new HashSet<>();
            try (var reader = FollowupSupport.textReader(file)) {
                if (!"ref_id\tbed_contig".equals(reader.readLine())) throw new IOException("Expected contig key header ref_id and bed_contig.");
                String line;
                while ((line = reader.readLine()) != null) {
                    if (line.isBlank()) continue;
                    String[] pair = line.split("\t", -1);
                    if (pair.length != 2 || Arrays.stream(pair).anyMatch(String::isBlank)
                            || result.putIfAbsent(pair[0], pair[1]) != null || !targets.add(pair[1]))
                        throw new IOException("Contig key must map unique, nonblank SMAP IDs to unique BED contigs.");
                }
            }
            return result;
        }

        String status(String id1, double p1, String id2, double p2, String type) {
            String a = mapped(id1), b = mapped(id2);
            boolean first = a != null && p1 >= origin, second = b != null && p2 >= origin;
            if (first && contigs.contains(a) || second && contigs.contains(b)) sawMatchingContig = true;
            long x = (long) Math.floor(p1) - origin, y = (long) Math.floor(p2) - origin;
            if (first && bed.overlaps(a, x, x + 1) || second && bed.overlaps(b, y, y + 1)) return "OVERLAP";
            if (!first || !second) return "INCOMPLETE_BREAKPOINTS";
            if (span && a.equals(b) && !type.startsWith("trans") && !type.startsWith("fusion")
                    && bed.overlaps(a, Math.min(x, y), Math.max(x, y) + 1)) return "OVERLAP";
            return "CLEAR";
        }

        private String mapped(String id) {
            if (id.equals("-1") || id.isBlank()) return null;
            return key == null ? id : key.get(id);
        }
    }
}
