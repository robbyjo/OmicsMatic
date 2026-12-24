/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** One head record per input, with SAMtools 1.24 coordinate heap tie rules. */
final class NativeSamMerge {
    private NativeSamMerge() {}

    static int run(Map<String,String> o, PrintStream out, PrintStream err) {
        return VariantScoreAnalysis.execute("hts-tools","sam-merge",o,out,err,
                (dir,manifest,warnings) -> merge(o,dir,manifest,warnings));
    }

    private static void check(long deadline) throws IOException {
        NativeToolSupport.check();
        if (System.nanoTime() - deadline >= 0) throw new IOException("Merge timeout exceeded. Review --timeout");
    }

    private static Path file(Path p) throws IOException {
        if (Files.notExists(p)) throw new NoSuchFileException(p.toString());
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new IOException("Expected a readable local file at " + p);
        return p;
    }

    private static int ref(SAMRecord r) {
        int id = r.getReferenceIndex();
        return id == SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX ? Integer.MAX_VALUE : id;
    }

    /** Unlike a total order over all records, a heap cannot reorder ties inside a lane. */
    private static final Comparator<Lane> ORDER = Comparator
            .comparingInt((Lane x) -> ref(x.head))
            .thenComparingInt(x -> x.head.getAlignmentStart())
            .thenComparingInt(x -> x.head.getReadNegativeStrandFlag() ? 1 : 0)
            .thenComparingInt(x -> x.index);

    private static final class Lane {
        final Path path;
        final int index;
        final SamReader reader;
        final String sha;
        SAMRecordIterator iterator;
        SAMRecord head;
        long count, kept, missing;
        int lastRef = -1, lastPos;

        Lane(Path path, int index, String sha) {
            this.path = path;
            this.index = index;
            this.sha = sha;
            reader = NativeHtsCli.factory().open(path);
        }

        boolean advance(SamMergeHeader.Plan plan) throws IOException {
            if (iterator == null) iterator = reader.iterator();
            if (!iterator.hasNext()) {
                head = null;
                return false;
            }
            head = iterator.next();
            count++;
            // Resolve both sequence names against the input before switching dictionaries.
            String contig = head.getReferenceName(), mate = head.getMateReferenceName();
            if ((!contig.equals("*") && reader.getFileHeader().getSequence(contig) == null)
                    || (!mate.equals("*") && reader.getFileHeader().getSequence(mate) == null))
                throw new IOException("Unrecognized sequence or mate reference in " + path + " at record " + count);
            head.setHeaderStrict(plan.header());
            int seq = ref(head), pos = head.getAlignmentStart();
            if (seq < lastRef || (seq == lastRef && pos < lastPos))
                throw new IOException("Alignment order decreases in " + path + " at record " + count
                        + ". Coordinate-sort each input before merging");
            lastRef = seq;
            lastPos = pos;
            translate("RG",plan.groups().get(index));
            translate("PG",plan.programs().get(index));
            return true;
        }

        private void translate(String tag, Map<String,String> map) {
            String old = head.getStringAttribute(tag);
            if (old == null) return;
            String id = map.get(old);
            if (id == null) missing++;
            if (!old.equals(id)) head.setAttribute(tag,id);
        }
    }

    private static final class Readers implements AutoCloseable {
        final List<Lane> lanes = new ArrayList<>();

        @Override public void close() throws IOException {
            IOException error = null;
            for (var lane : lanes) {
                try {
                    try { if (lane.iterator != null) lane.iterator.close(); }
                    finally { lane.reader.close(); }
                } catch (Exception ex) {
                    if (error == null) error = new IOException("Could not close merge inputs",ex);
                    else error.addSuppressed(ex);
                }
            }
            if (error != null) throw error;
        }
    }

    private static void merge(Map<String,String> o, Path dir, Map<String,Object> info,
                              List<String> warnings) throws Exception {
        long deadline = System.nanoTime() + integer(o,"timeout",3600,1,86400)*1_000_000_000L;
        int seed = integer(o,"seed",1,0,Integer.MAX_VALUE);
        boolean index = bool(o,"create-index",false);
        var selection = SamSelection.parse(o);
        Path list = file(Path.of(required(o,"input")).toAbsolutePath().normalize());
        String before = hash(list);
        var hashes = new LinkedHashMap<Path,String>();
        Path bam = dir.resolve("alignment.bam");
        info.put("engine","native-java");
        info.put("seed",seed);
        info.put("input_sha256",Map.of("input",before));
        info.put("create_index",index);
        long count=0, kept=0, unresolved=0;
        int repeated=0;
        var signature = MessageDigest.getInstance("SHA-256");
        var sources = new ArrayList<Map<String,Object>>();
        SamMergeHeader.Plan plan;
        try (var pool = new Readers()) {
            try (var lines = Files.newBufferedReader(list,StandardCharsets.UTF_8)) {
                String line;
                while ((line=lines.readLine()) != null) {
                    check(deadline);
                    if (pool.lanes.isEmpty() && line.startsWith("\uFEFF")) line=line.substring(1);
                    if (line.isBlank()) throw new IOException("Blank filename in " + list);
                    Path path = file(list.getParent().resolve(line).normalize());
                    String name = path.getFileName().toString().toLowerCase(Locale.ROOT);
                    if (!(name.endsWith(".sam") || name.endsWith(".bam")))
                        throw new IOException("Only local SAM and BAM inputs are supported. Check " + path);
                    String sha = hashes.get(path);
                    if (sha == null) hashes.put(path,sha=hash(path));
                    else repeated++;
                    var lane = new Lane(path,pool.lanes.size(),sha);
                    pool.lanes.add(lane);
                    if (lane.reader.type() == SamReader.Type.CRAM_TYPE)
                        throw new IOException("Convert CRAM with the correct reference before pooling");
                }
            }
            if (pool.lanes.isEmpty()) throw new IOException("Supply at least one coordinate-sorted input file");
            plan = SamMergeHeader.combine(pool.lanes.stream().map(l -> l.reader.getFileHeader()).toList(),seed);
            warnings.addAll(plan.warnings());
            var region = o.containsKey("region") ? NativeHtsCli.region(o.get("region"),plan.header()) : null;
            var heap = new PriorityQueue<>(ORDER);
            for (var lane : pool.lanes) if (lane.advance(plan)) heap.add(lane);
            try (var writer = new SAMFileWriterFactory().setUseAsyncIo(false).makeBAMWriter(plan.header(),true,bam)) {
                while (!heap.isEmpty()) {
                    check(deadline);
                    var lane = heap.remove();
                    var r = lane.head;
                    // Test after removing the heap head. Skipping records in advance()
                    // can change the order of subsequent same-coordinate ties.
                    if (selection.test(r) && (region == null || (!r.getReadUnmappedFlag()
                            && r.getReferenceName().equals(region.contig()) && r.getAlignmentStart() <= region.end()
                            && r.getAlignmentEnd() >= region.start()))) {
                        signature.update(r.getSAMString().getBytes(StandardCharsets.UTF_8));
                        writer.addAlignment(r);
                        lane.kept++;
                    }
                    if (lane.advance(plan)) heap.add(lane);
                }
            }
            try (var ledger = output(dir,"inputs.tsv","input","path","sha256","input_records","output_records","unresolved_rg_pg")) {
                for (var lane : pool.lanes) {
                    count = Math.addExact(count,lane.count);
                    kept = Math.addExact(kept,lane.kept);
                    unresolved = Math.addExact(unresolved,lane.missing);
                    ledger.printRecord(lane.index+1,lane.path,lane.sha,lane.count,lane.kept,lane.missing);
                    sources.add(Map.of("path",lane.path.toString(),"sha256",lane.sha,"records",lane.count,
                            "selected",lane.kept,"unresolved_rg_pg",lane.missing));
                }
            }
        }
        byte[] expected = signature.digest();
        verify(bam,plan.header(),kept,expected,deadline);
        if (index) NativeHtsCli.index(bam,dir.resolve("alignment.bai"));
        for (var entry : hashes.entrySet()) {
            check(deadline);
            if (!entry.getValue().equals(hash(entry.getKey())))
                throw new IOException("Input changed during the merge. Retry with a stable copy of " + entry.getKey());
        }
        if (!before.equals(hash(list))) throw new IOException("Input list changed during the merge");
        check(deadline);
        if (repeated>0) warnings.add("WARNING. Repeated paths contributed " + repeated
                + " additional inputs. Check inputs.tsv and remove unintended repetitions before pooling.");
        if (unresolved>0) warnings.add("WARNING. Removed " + unresolved
                + " unresolved RG/PG tags across the inputs. Check lane headers and inputs.tsv before interpreting sample identities.");
        if (kept==0) warnings.add("WARNING. No records selected. Check the filters, input files and region before analysis.");
        info.put("input_alignments",sources);
        info.put("ordered_alignment_sha256",HexFormat.of().formatHex(expected));
        try (var metrics=output(dir,"results.tsv","metric","value")) {
            metrics.printRecord("input_files",sources.size());
            metrics.printRecord("input_records",count);
            metrics.printRecord("output_records",kept);
            metrics.printRecord("unresolved_input_rg_pg_tags",unresolved);
        }
    }

    /** Check the complete translated stream after BAM serialization, including mates and optional tags. */
    private static void verify(Path file, SAMFileHeader expected, long selected, byte[] digest,
                               long deadline) throws Exception {
        MessageDigest actual = MessageDigest.getInstance("SHA-256");
        long n = 0;
        try (var reader=NativeHtsCli.factory().open(file)) {
            var h=reader.getFileHeader();
            if (h.getSortOrder()!=SAMFileHeader.SortOrder.coordinate
                    || !h.getSequenceDictionary().isSameDictionary(expected.getSequenceDictionary())
                    || !h.getReadGroups().equals(expected.getReadGroups())
                    || !h.getProgramRecords().equals(expected.getProgramRecords())
                    || !h.getComments().equals(expected.getComments()))
                throw new IOException("Merged BAM header failed the readback check");
            for (var record : reader) {
                check(deadline);
                actual.update(record.getSAMString().getBytes(StandardCharsets.UTF_8));
                n++;
            }
        }
        if (n != selected || !Arrays.equals(digest,actual.digest()))
            throw new IOException("Merged BAM changed records or tags during serialization. Inspect input types and metadata");
    }
}
