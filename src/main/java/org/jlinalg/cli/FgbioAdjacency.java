/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.SortingCollection;

import java.io.IOException;
import java.nio.file.*;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.*;

/** P137 adjacency grouping with the coordinate, filter and molecular-ID rules of fgbio 1.3.0. */
final class FgbioAdjacency {
    private FgbioAdjacency() { }

    private record Ends(int reference, int mateReference, int start, int end, boolean negative, boolean mateNegative) { }
    private record Key(Ends ends, String library, String priorMolecule, String name, boolean upper) { }
    private record Template(SAMRecord first, SAMRecord second) { }
    private static final Object SORT_KEY = new Object();
    private static final Comparator<Ends> END_ORDER = Comparator.comparingInt(Ends::reference)
            .thenComparingInt(Ends::mateReference).thenComparingInt(Ends::start).thenComparingInt(Ends::end)
            .thenComparing(Ends::negative).thenComparing(Ends::mateNegative);
    private static final Comparator<Key> KEY_ORDER = Comparator.comparing(Key::ends, END_ORDER)
            .thenComparingInt(k -> k.priorMolecule().length()).thenComparing(Key::priorMolecule)
            .thenComparing(Key::name).thenComparing(Key::library).thenComparing(Key::upper);

    static void run(Path input, Path directory, int minMapQ, int edits, Map<String,Object> manifest) throws IOException {
        var nextId = new long[1];
        var histogram = new TreeMap<Integer,Long>();
        var counters = new TreeMap<String,Long>();
        try (SamReader reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(input)) {
            SAMFileHeader header = reader.getFileHeader();
            var sorted = SortingCollection.newInstance(SAMRecord.class, new BAMRecordCodec(header),
                    Comparator.comparing(FgbioAdjacency::key, KEY_ORDER), 100_000, directory);
            try {
                for (SAMRecord r : reader) {
                    String disposition = disposition(r, minMapQ);
                    counters.merge(disposition, 1L, Long::sum);
                    if (disposition.equals("accepted")) {
                        key(r);
                        sorted.add(r);
                    }
                }
                sorted.doneAdding();
                var outHeader = header.clone();
                outHeader.setSortOrder(SAMFileHeader.SortOrder.unsorted);
                outHeader.setGroupOrder(SAMFileHeader.GroupOrder.query);
                outHeader.setAttribute("SS", "unsorted:template-coordinate");
                try (var writer = new SAMFileWriterFactory().makeBAMWriter(outHeader, true, directory.resolve("output.bam"));
                     var iter = sorted.iterator()) {
                    var records = new ArrayList<SAMRecord>(2);
                    var templates = new ArrayList<Template>();
                    while (iter.hasNext()) {
                        SAMRecord record = iter.next();
                        if (!records.isEmpty() && !records.get(0).getReadName().equals(record.getReadName())) {
                            append(template(records), templates, edits, nextId, histogram, writer);
                            records.clear();
                        }
                        records.add(record);
                    }
                    if (!records.isEmpty()) append(template(records), templates, edits, nextId, histogram, writer);
                    writeGroup(templates, edits, nextId, histogram, writer);
                }
            } finally {
                sorted.cleanup();
            }
        }
        writeHistogram(directory.resolve("family-size-histogram.txt"), histogram);
        manifest.put("record_counts", counters);
        manifest.put("molecular_families", nextId[0]);
    }

    private static String disposition(SAMRecord r, int cutoff) {
        if (r.isSecondaryOrSupplementary()) return "secondary_or_supplementary";
        if (r.getReadFailsVendorQualityCheckFlag()) return "failed_vendor_qc";
        if (r.getReadUnmappedFlag()) return "poor_alignment";
        if (r.getReadPairedFlag()) {
            if (r.getMateUnmappedFlag() || !r.getReferenceIndex().equals(r.getMateReferenceIndex())) return "poor_alignment";
            Integer mateQuality = r.getIntegerAttribute("MQ");
            if (mateQuality == null) throw new IllegalArgumentException("Missing mate mapping quality MQ for " + r.getReadName());
            if (mateQuality < cutoff) return "poor_alignment";
        }
        if (r.getMappingQuality() < cutoff) return "poor_alignment";
        String umi = r.getStringAttribute("RX");
        return umi != null && umi.indexOf('N') >= 0 ? "uppercase_N_in_RX" : "accepted";
    }

    private static Key key(SAMRecord r) {
        Key cached = (Key)r.getTransientAttribute(SORT_KEY);
        if (cached != null) return cached;
        boolean paired = r.getReadPairedFlag(), reverse = r.getReadNegativeStrandFlag();
        boolean mateReverse = paired && r.getMateNegativeStrandFlag();
        int reference = r.getReferenceIndex(), mateReference = paired ? r.getMateReferenceIndex() : Integer.MAX_VALUE;
        int pos = reverse ? r.getUnclippedEnd() : r.getUnclippedStart();
        int mate = paired ? (mateReverse ? SAMUtils.getMateUnclippedEnd(r) : SAMUtils.getMateUnclippedStart(r)) : Integer.MAX_VALUE;
        boolean upper = paired && (pos > mate || (pos == mate && reverse));
        Ends ends = upper ? new Ends(mateReference, reference, mate, pos, mateReverse, reverse)
                          : new Ends(reference, mateReference, pos, mate, reverse, mateReverse);
        SAMReadGroupRecord group = r.getReadGroup();
        String library = group == null || group.getLibrary() == null ? "Unknown" : group.getLibrary();
        String id = Objects.toString(r.getStringAttribute("MI"), "");
        int slash = id.lastIndexOf('/');
        Key result = new Key(ends, library, slash < 0 ? id : id.substring(0,slash), r.getReadName(), upper);
        r.setTransientAttribute(SORT_KEY, result);
        return result;
    }

    private static Template template(List<SAMRecord> records) {
        SAMRecord first = null, second = null;
        for (SAMRecord r : records) {
            if (r.getStringAttribute("RX") == null || r.getStringAttribute("RX").isEmpty())
                throw new IllegalArgumentException("Missing raw UMI RX for " + r.getReadName());
            if (r.getReadPairedFlag() && !r.getFirstOfPairFlag()) {
                if (second != null) throw new IllegalArgumentException("Multiple primary R2 records for " + r.getReadName());
                second = r;
            } else {
                if (first != null) throw new IllegalArgumentException("Multiple primary R1 records for " + r.getReadName());
                first = r;
            }
        }
        if (first == null) throw new IllegalArgumentException("R1 missing for " + records.get(0).getReadName());
        return new Template(first, second);
    }

    // fgbio sorts by name before library, and breaks a group on each change of library.
    private static void append(Template t, List<Template> group, int edits, long[] nextId,
                              Map<Integer,Long> histogram, SAMFileWriter writer) {
        if (!group.isEmpty()) {
            SAMRecord prior = group.get(0).first();
            if (!key(prior).ends().equals(key(t.first()).ends()) || !groupLibrary(prior).equals(groupLibrary(t.first()))) {
                writeGroup(group, edits, nextId, histogram, writer);
                group.clear();
            }
        }
        group.add(t);
    }

    private static String groupLibrary(SAMRecord record) {
        var rg = record.getReadGroup();
        return rg == null || rg.getLibrary() == null ? "unknown" : rg.getLibrary();
    }

    private static void writeGroup(List<Template> group, int edits, long[] nextId,
                                  Map<Integer,Long> histogram, SAMFileWriter writer) {
        if (group.isEmpty()) return;
        var labels = assign(group.stream().map(t -> t.first().getStringAttribute("RX")).toList(), edits, nextId);
        var families = new TreeMap<Long,List<Template>>();
        for (Template t : group)
            families.computeIfAbsent(labels.get(t.first().getStringAttribute("RX")), id -> new ArrayList<>()).add(t);
        families.forEach((id, members) -> {
            members.sort(Comparator.comparing(t -> t.first().getReadName()));
            for (Template t : members) {
                t.first().setAttribute("MI", id.toString());
                writer.addAlignment(t.first());
                if (t.second() != null) {
                    t.second().setAttribute("MI", id.toString());
                    writer.addAlignment(t.second());
                }
            }
            histogram.merge(members.size(), 1L, Long::sum);
        });
    }

    static Map<String,Long> assign(List<String> umis, int edits, long[] nextId) {
        var counts = new LinkedHashMap<String,Long>();
        int capacity = 16;
        for (String umi : umis) {
            if ((long)counts.size() + 1 >= (long)capacity * 3 / 4 && capacity < (1 << 30)) capacity *= 2;
            counts.merge(umi, 1L, Long::sum);
        }
        // The pinned Scala counter traverses buckets then signed hashes. Equal hash ties keep insertion order.
        // This can change which equally abundant root claims a shared child.
        int mask = capacity - 1;
        var remaining = new LinkedHashSet<>(counts.keySet().stream()
                .sorted(Comparator.<String>comparingLong(counts::get).reversed()
                        .thenComparingInt(s -> spread(s) & mask).thenComparingInt(FgbioAdjacency::spread)).toList());
        var membership = new HashMap<String,Long>();
        while (!remaining.isEmpty()) {
            String root = remaining.iterator().next();
            remaining.remove(root);
            long id = nextId[0]++;
            membership.put(root,id);
            var queue = new ArrayDeque<String>();
            queue.add(root);
            while (!queue.isEmpty()) {
                String parent = queue.removeFirst();
                for (var it = remaining.iterator(); it.hasNext();) {
                    String candidate = it.next();
                    if (counts.get(parent) >= 2L * counts.get(candidate) - 1 && within(parent,candidate,edits)) {
                        it.remove();
                        queue.addLast(candidate);
                        membership.put(candidate,id);
                    }
                }
            }
        }
        return membership;
    }

    private static int spread(String s) { int hash = s.hashCode(); return hash ^ (hash >>> 16); }

    private static boolean within(String parent, String candidate, int edits) {
        if (parent.length() != candidate.length())
            throw new IllegalArgumentException("UMIs of different length detected: " + parent + " vs. " + candidate);
        int differences = 0;
        for (int i=0; i<parent.length(); i++)
            if (parent.charAt(i) != candidate.charAt(i) && ++differences > edits) return false;
        return true;
    }

    private static void writeHistogram(Path path, NavigableMap<Integer,Long> counts) throws IOException {
        long total = counts.values().stream().mapToLong(Long::longValue).sum();
        var symbols = DecimalFormatSymbols.getInstance(Locale.ROOT);
        var decimal = new DecimalFormat("0.######", symbols);
        var scientific = new DecimalFormat("0.#####E0", symbols);
        try (var out = Files.newBufferedWriter(path)) {
            out.write("family_size\tcount\tfraction\tfraction_gt_or_eq_family_size\n");
            for (var bin : counts.entrySet()) {
                double f = (double)bin.getValue() / total;
                double tail = 0;
                for (long count : counts.tailMap(bin.getKey(), true).values()) tail += (double)count / total;
                out.write(bin.getKey()+"\t"+bin.getValue()+"\t"+(f < 1e-5 ? scientific : decimal).format(f)
                        +"\t"+(tail < 1e-5 ? scientific : decimal).format(tail)+"\n");
            }
        }
    }
}
