/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;

final class BedopsWig {
    private final String[] headerKeys = {"chrom", "start", "step", "span"};
    private final DecimalFormat format = BedopsCli.fixedFormat(6);
    private final boolean zero;
    private String chromosome;
    private long nextStart, step, span, count;
    private boolean fixed;

    private BedopsWig(boolean zero) { this.zero = zero; }

    static void convert(Path work, Map<String,String> options, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        boolean zero = FollowupSupport.bool(options,"zero-indexed",false);
        boolean noSort = FollowupSupport.bool(options,"do-not-sort",false);
        Path input = Path.of(FollowupSupport.required(options,"input"));
        Path output = work.resolve("converted.bed");
        var converter = new BedopsWig(zero);
        try (var in = FollowupSupport.textReader(input);
             var sink = new WigSink(work,output,noSort)) {
            long lineNumber = 0;
            String line;
            while ((line = in.readLine()) != null) {
                lineNumber++;
                try {
                    BedopsRecords.Row record = converter.parse(line);
                    if (record != null) sink.add(record);
                } catch (IllegalArgumentException | ArithmeticException ex) {
                    throw new IOException(input + ":" + lineNumber + ": " + ex.getMessage(), ex);
                }
            }
            sink.finish();
        }
        if (converter.count == 0) warnings.add("The WIG supplied no signal records. Check the track and its headers.");
        manifest.put("intervals",converter.count);
        manifest.put("zero_indexed",zero);
        manifest.put("sorted",!noSort);
    }

    private BedopsRecords.Row parse(String line) {
        if (line.startsWith("#") || line.startsWith("track") || line.startsWith("browser")) return null;
        if (line.startsWith("fixedStep") || line.startsWith("variableStep")) {
            header(line);
            return null;
        }
        int chromEnd = 0;
        String chrom;
        long start, end;
        double score;
        if (line.startsWith("chr")) {
            while (chromEnd < line.length() && !Character.isWhitespace(line.charAt(chromEnd))) chromEnd++;
            chrom = line.substring(0,chromEnd);
            int first = wordStart(line,chromEnd), second = wordEnd(line,first);
            int third = wordStart(line,second), fourth = wordEnd(line,third);
            start = Long.parseLong(line,first,second,10);
            end = Long.parseLong(line,third,fourth,10);
            score = oneScore(line,wordStart(line,fourth));
            start = shift(start);
        } else {
            if (chromosome == null) throw new IllegalArgumentException("Expected fixedStep/variableStep or a chr-prefixed bedGraph record");
            chrom = chromosome;
            int first = wordStart(line,0);
            if (fixed) {
                start = shift(nextStart);
                nextStart = Math.addExact(nextStart,step);
                score = oneScore(line,first);
            } else {
                int second = wordEnd(line,first);
                start = shift(Long.parseLong(line,first,second,10));
                score = oneScore(line,wordStart(line,second));
            }
            end = Math.addExact(start,span);
        }
        if (end <= start) throw new IllegalArgumentException("Converted BED interval must have positive width");
        String coordinates = chrom + "\t" + start + "\t" + end;
        String text = coordinates + "\tid-" + (++count) + "\t" + format.format(score);
        return new BedopsRecords.Row(chrom,start,end,text,coordinates.length());
    }

    private static int wordStart(String line,int at) {
        while (at < line.length() && Character.isWhitespace(line.charAt(at))) at++;
        return at;
    }
    private static int wordEnd(String line,int at) {
        while (at < line.length() && !Character.isWhitespace(line.charAt(at))) at++;
        return at;
    }
    private static double oneScore(String line,int at) {
        int end = wordEnd(line,at);
        if (at == end || wordStart(line,end) != line.length()) throw new IllegalArgumentException("Expected one numeric score");
        double score = Double.parseDouble(line.substring(at,end));
        if (!Double.isFinite(score)) throw new IllegalArgumentException("Expected a finite numeric score");
        return score;
    }
    private long shift(long value) {
        if (value == 0 && !zero) throw new IllegalArgumentException("Found zero start. Check the track origin and use --zero-indexed true for zero-based coordinates");
        if (value < 0) throw new IllegalArgumentException("Negative WIG coordinate");
        return zero ? value : value-1;
    }
    private void header(String line) {
        String[] fields = line.trim().split("\\s+");
        fixed = fields[0].equals("fixedStep");
        int min = fixed ? 4 : 2;
        if ((!fixed && !fields[0].equals("variableStep")) || fields.length < min || fields.length > min+1)
            throw new IllegalArgumentException("Invalid WIG header fields");
        chromosome = field(fields[1],headerKeys[0]);
        if (fixed) {
            nextStart = Long.parseLong(field(fields[2],headerKeys[1]));
            step = Long.parseLong(field(fields[3],headerKeys[2]));
            if (step < 1) throw new IllegalArgumentException("Expected a positive fixedStep step");
        }
        span = fields.length == min ? 1 : Long.parseLong(field(fields[min],headerKeys[3]));
        if (span < 1) throw new IllegalArgumentException("Expected a positive span");
    }
    private static String field(String text,String name) {
        String prefix = name+"=";
        if (!text.startsWith(prefix) || text.length() == prefix.length()) throw new IllegalArgumentException("Expected "+prefix+" in WIG header");
        return text.substring(prefix.length());
    }

    /** Adjacent already-ordered chunks share a run; the final merge has a bounded number of open files. */
    private static final class WigSink implements AutoCloseable {
        private static final int CHUNK = 65_536, FAN_IN = 32;
        private final Path work, output;
        private final boolean noSort;
        private final ArrayList<BedopsRecords.Row> chunk = new ArrayList<>(CHUNK);
        private List<Path> runs = new ArrayList<>();
        private BufferedWriter writer;
        private BedopsRecords.Row last;

        WigSink(Path work,Path output,boolean noSort) throws IOException {
            this.work=work; this.output=output; this.noSort=noSort;
            if (noSort) writer=Files.newBufferedWriter(output);
        }
        void add(BedopsRecords.Row r) throws IOException {
            if (noSort) { writer.write(r.text()); writer.write('\n'); return; }
            chunk.add(r);
            if (chunk.size()==CHUNK) flushChunk();
        }
        void flushChunk() throws IOException {
            if (chunk.isEmpty()) return;
            chunk.sort(null);
            if (writer == null || last.compareTo(chunk.get(0)) > 0) {
                closeWriter();
                Path run = Files.createTempFile(work,"wig-sort-",".bed");
                runs.add(run);
                writer=Files.newBufferedWriter(run);
            }
            for (var r:chunk) { writer.write(r.text()); writer.write('\n'); }
            last=chunk.get(chunk.size()-1);
            chunk.clear();
        }
        void finish() throws IOException {
            if (noSort) { closeWriter(); return; }
            flushChunk();
            closeWriter();
            if (runs.isEmpty()) { Files.createFile(output); return; }
            while (runs.size()>1) {
                var next = new ArrayList<Path>();
                for (int i=0; i<runs.size(); i+=FAN_IN) {
                    var block = runs.subList(i,Math.min(runs.size(),i+FAN_IN));
                    if (block.size()==1) { next.add(block.get(0)); continue; }
                    Path merged=Files.createTempFile(work,"wig-merge-",".bed");
                    merge(block,merged);
                    for (Path p:block) Files.delete(p);
                    next.add(merged);
                }
                runs=next;
            }
            Files.move(runs.get(0),output);
        }
        private record Head(BedopsRecords.Row row,BedopsRecords.Reader reader) {}
        private static void merge(List<Path> block,Path merged) throws IOException {
            var readers = new ArrayList<BedopsRecords.Reader>();
            var queue = new PriorityQueue<Head>(Comparator.comparing(Head::row));
            try (var out=Files.newBufferedWriter(merged)) {
                for (Path part:block) {
                    var reader=new BedopsRecords.Reader(part);
                    readers.add(reader);
                    queue.add(new Head(reader.next(),reader));
                }
                while (!queue.isEmpty()) {
                    var head=queue.remove();
                    out.write(head.row().text()); out.write('\n');
                    var row=head.reader().next();
                    if (row!=null) queue.add(new Head(row,head.reader()));
                }
            } finally {
                for (var reader:readers) reader.close();
            }
        }
        private void closeWriter() throws IOException {
            if (writer != null) { writer.close(); writer=null; }
        }
        @Override public void close() throws IOException { closeWriter(); }
    }
}
