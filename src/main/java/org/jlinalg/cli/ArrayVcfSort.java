/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.hash;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R047 VCFtools vcf-sort -c in the C locale, followed by the existing BGZF/TBI writer. */
final class ArrayVcfSort {
    private ArrayVcfSort() {}

    private static final int FAN_IN = 16;
    private static final Pattern CHROM = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9._~-]*");
    private static final Pattern LABEL = Pattern.compile("chr([1-9]|1[0-9]|2[0-2]|X|Y|M)\\.vcf");

    private static List<Path> inputs(Path source) throws IOException {
        if (!Files.isDirectory(source)) {
            if (!Files.isRegularFile(source) || !Files.isReadable(source))
                throw new NoSuchFileException("Supply a readable VCF or mapped directory at "+source);
            return List.of(source);
        }
        var files = new TreeMap<Integer,Path>();
        try (var paths = Files.list(source)) {
            for (Path path : (Iterable<Path>)paths::iterator) {
                String name = path.getFileName().toString();
                var m = LABEL.matcher(name);
                if (!m.matches()) {
                    if (name.toLowerCase(Locale.ROOT).matches(".*\\.vcf(?:\\.gz|\\.bgz)?"))
                        throw new IOException("Unexpected VCF "+name+". Supply plain chr1.vcf through chr22.vcf, chrX.vcf, chrY.vcf or chrM.vcf");
                    continue;
                }
                if (!Files.isRegularFile(path) || !Files.isReadable(path))
                    throw new NoSuchFileException("Restore readable input "+name);
                files.put(switch (m.group(1)) {
                    case "X" -> 23; case "Y" -> 24; case "M" -> 25;
                    default -> Integer.parseInt(m.group(1));
                },path);
            }
        }
        if (files.isEmpty()) throw new NoSuchFileException("No chromosome VCFs found. Supply the mapped directory");
        return List.copyOf(files.values());
    }

    // Freeze content and membership for the full batch, including files waiting
    // behind the current chromosome. Recheck earlier files after the last sort.
    static Map<Path,AnalysisFileSupport.Pin> snapshot(Path source) throws IOException {
        var files = new LinkedHashMap<Path,AnalysisFileSupport.Pin>();
        for (Path path : inputs(source)) files.put(path,AnalysisFileSupport.Pin.read(path));
        return files;
    }

    static void verifySnapshot(Path source, Map<Path,AnalysisFileSupport.Pin> files) throws IOException {
        for (var pin : files.values()) {
            pin.check();
            if (!pin.sha256().equals(hash(pin.path())))
                throw new IOException("Input changed during sorting. Restore "+pin.path().getFileName());
        }
        if (!List.copyOf(files.keySet()).equals(inputs(source)))
            throw new IOException("Input directory changed during processing");
        for (var pin : files.values()) pin.check();
    }

    static long run(Path source, int mb, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        if (mb<1 || mb>2048) throw new IOException("Choose --memory-mb in 1..2048");
        boolean batch = Files.isDirectory(source);
        var files = snapshot(source);
        long total = 0;
        String columns = null;
        try (var report = output(dir,"sort.tsv","input","output","records","contigs","ties","runs",
                "input_sha256","sorted_sha256","bgzf_sha256","tbi_sha256")) {
            for (var pin : files.values()) {
                Path file = pin.path();
                String input = file.getFileName().toString();
                String name = batch ? input+".gz" : "array.vcf.gz";
                Path data = dir.resolve(name), index = dir.resolve(name+".tbi");
                Path sorted = dir.resolve("ordered.vcf");
                pin.check();
                var order = new Order(dir,mb*1024L*1024L);
                try {
                    order.sort(file,sorted);
                    if (columns!=null && !columns.equals(order.header))
                        throw new IOException("Supply the same sample names in the same order across chromosome files");
                    columns = order.header;
                    var stats = ArrayVcfIndex.build(sorted,data,index);
                    if (stats.records()!=order.count) throw new IOException("Record count changed during sorting");
                    pin.check();
                    if (stats.records()==0) warnings.add("NO_RESULT. "+input+" contains only a header. Check the selection.");
                    report.printRecord(input,name,stats.records(),stats.contigs(),order.ties,order.runs,
                            pin.sha256(),hash(sorted),hash(data),hash(index));
                    total += stats.records();
                } catch (IOException problem) {
                    throw new IOException(input+" at sort or index step. "+problem.getMessage(),problem);
                } finally {
                    Files.deleteIfExists(sorted);
                }
            }
        }
        verifySnapshot(source,files);
        manifest.put("study","R047");
        manifest.put("sort","vcf-sort -c (VCFtools 0.1.16, GNU sort 9.0, LC_ALL=C)");
        manifest.put("memory_mb",mb);
        manifest.put("files",files.size());
        manifest.put("records",total);
        manifest.put("sort_report_sha256",hash(dir.resolve("sort.tsv")));
        warnings.add("Check sort.tsv and keep each .vcf.gz with its .tbi. Sorting preserves source headers, alleles and calls. "
                + "Review target contigs, reference and strand flags before concordance.");
        if (batch) warnings.add("File names identify source chromosomes. Check target contigs within each file. "
                + "This operation does not merge files or include rejected variants from the unmapped directory.");
        return total;
    }

    // Version order compares arbitrarily long digit strings numerically. For labels with
    // file-like suffixes compare the stem first, then the entire label (GNU sort -V).
    private static int stem(String name) {
        // Use the 9.0 release's left-to-right suffix scan. In particular a second
        // consecutive dot invalidates the suffix instead of starting another one.
        int start = name.length();
        for (int i=0; i<name.length(); i++) {
            char c = name.charAt(i);
            if (c=='.') {
                start = Math.min(start,i);
                if (++i<name.length() && !Character.isLetter(name.charAt(i)) && name.charAt(i)!='~')
                    start = name.length();
            } else if (!Character.isLetterOrDigit(c) && c!='~') start = name.length();
        }
        return start;
    }

    private static boolean digit(char c) { return c>='0' && c<='9'; }

    private static int weight(String s, int i, int end) {
        if (i==end) return -1;
        char c = s.charAt(i);
        if (c=='~') return -2;
        if (digit(c)) return 0;
        return Character.isLetter(c) ? c : 256+c;
    }

    private static int version(String a, int m, String b, int n) {
        int i=0, j=0;
        while (i<m || j<n) {
            while ((i<m && !digit(a.charAt(i))) || (j<n && !digit(b.charAt(j)))) {
                int d = weight(a,i,m)-weight(b,j,n);
                if (d!=0) return d;
                i++;
                j++;
            }
            while (i<m && a.charAt(i)=='0') i++;
            while (j<n && b.charAt(j)=='0') j++;
            int diff = 0;
            while (i<m && j<n && digit(a.charAt(i)) && digit(b.charAt(j))) {
                if (diff==0) diff = a.charAt(i)-b.charAt(j);
                i++;
                j++;
            }
            if (i<m && digit(a.charAt(i))) return 1;
            if (j<n && digit(b.charAt(j))) return -1;
            if (diff!=0) return diff;
        }
        return 0;
    }

    private record Row(String chrom, int pos, byte[] bytes) implements Comparable<Row> {
        static Row parse(byte[] line) throws IOException {
            int a=0, b;
            while (a<line.length && line[a]!='\t') a++;
            b=a+1;
            while (b<line.length && line[b]!='\t') b++;
            String chrom = new String(line,0,a,StandardCharsets.US_ASCII);
            if (b>=line.length || a+1==b || !CHROM.matcher(chrom).matches())
                throw new IOException("Check CHROM, numeric POS and tab-separated VCF fields");
            int pos=0;
            for (int i=a+1; i<b; i++) {
                int d = line[i]-'0';
                if (d<0 || d>9 || pos>((1<<29)-d)/10) throw new IOException("Expected POS in 1..536870912");
                pos=10*pos+d;
            }
            if (pos==0) throw new IOException("Expected positive POS");
            return new Row(chrom,pos,line);
        }

        public int compareTo(Row row) {
            if (!chrom.equals(row.chrom)) {
                int a = stem(chrom), b = stem(row.chrom);
                if (a==b && chrom.regionMatches(0,row.chrom,0,a)) {
                    a = chrom.length();
                    b = row.chrom.length();
                }
                int order = version(chrom,a,row.chrom,b);
                // Coreutils 9.0 resolves equivalent versions by the literal key before POS.
                return order!=0 ? order : chrom.compareTo(row.chrom);
            }
            int d = Integer.compare(pos,row.pos);
            // GNU sort falls back to unsigned whole-line bytes for equal keys.
            return d!=0 ? d : Arrays.compareUnsigned(bytes,row.bytes);
        }

        void write(OutputStream out) throws IOException {
            out.write(bytes);
            out.write('\n');
        }
    }

    /** Read raw bytes so the sort preserves UTF-8, CRLF, sample fields and leading zeros. */
    private static final class Lines implements Closeable {
        private final InputStream in;
        private final byte[] buffer = new byte[65536];
        private int at, limit;
        Lines(Path path) throws IOException { in=Files.newInputStream(path); }
        byte[] next() throws IOException {
            ByteArrayOutputStream carry = null;
            while (true) {
                if (at==limit) {
                    at=0;
                    limit=in.read(buffer);
                    if (limit<0) {
                        limit=0;
                        return carry==null ? null : carry.toByteArray();
                    }
                }
                int start=at;
                while (at<limit && buffer[at]!='\n') at++;
                if (at<limit && carry==null) return Arrays.copyOfRange(buffer,start,at++);
                if (carry==null) carry = new ByteArrayOutputStream();
                carry.write(buffer,start,at-start);
                if (at<limit) {
                    at++;
                    return carry.toByteArray();
                }
            }
        }
        public void close() throws IOException { in.close(); }
    }

    private static final class Order {
        final Path dir;
        final long budget;
        String header;
        long count, ties;
        int runs;
        Row previous;
        Order(Path dir, long budget) { this.dir=dir; this.budget=budget; }

        void sort(Path input, Path sorted) throws IOException {
            var chunk = new ArrayList<Row>();
            var parts = new ArrayList<Path>();
            long bytes=0;
            try (var in = new Lines(input); var out = stream(sorted)) {
                for (byte[] line; (line=in.next())!=null;) {
                    if (line.length==0) throw new IOException("Empty VCF line");
                    if (line[0]=='#') {
                        if (header!=null) throw new IOException("Unexpected header after #CHROM");
                        if (line.length<2 || line[1]!='#') {
                            header = new String(line,StandardCharsets.UTF_8);
                            if (header.endsWith("\r")) header=header.substring(0,header.length()-1);
                        }
                        out.write(line);
                        out.write('\n');
                        continue;
                    }
                    if (header==null) throw new IOException("Missing #CHROM header");
                    var row = Row.parse(line);
                    long cost = 144L+line.length+row.chrom.length();
                    if (!chunk.isEmpty() && bytes+cost>budget) {
                        parts.add(spill(chunk));
                        bytes=0;
                    }
                    chunk.add(row);
                    count++;
                    bytes+=cost;
                }
                if (header==null) throw new IOException("Missing #CHROM header");
                if (parts.isEmpty()) {
                    chunk.sort(null);
                    for (Row row : chunk) emit(row,out);
                    return;
                }
                parts.add(spill(chunk));
                runs=parts.size();
                while (parts.size()>FAN_IN) {
                    var next = new ArrayList<Path>();
                    for (int i=0; i<parts.size(); i+=FAN_IN) {
                        Path part = Files.createTempFile(dir,"merge-",".tmp");
                        try (var buffer = stream(part)) {
                            merge(parts.subList(i,Math.min(parts.size(),i+FAN_IN)),buffer,false);
                        }
                        next.add(part);
                    }
                    parts=next;
                }
                merge(parts,out,true);
            }
        }

        private void emit(Row row, OutputStream out) throws IOException {
            if (previous!=null && previous.pos==row.pos && previous.chrom.equals(row.chrom)) ties++;
            row.write(out);
            previous=row;
        }

        private static OutputStream stream(Path file) throws IOException {
            return new BufferedOutputStream(Files.newOutputStream(file));
        }

        private Path spill(List<Row> rows) throws IOException {
            Path part = Files.createTempFile(dir,"part-",".tmp");
            rows.sort(null);
            try (var out = stream(part)) {
                for (Row row : rows) row.write(out);
            }
            rows.clear();
            return part;
        }

        private record Head(Lines file, Row row) {}

        private void merge(List<Path> parts, OutputStream out, boolean last) throws IOException {
            var queue = new PriorityQueue<Head>(Comparator.comparing(Head::row));
            var open = new ArrayList<Lines>();
            try {
                for (Path part : parts) {
                    var file = new Lines(part);
                    open.add(file);
                    queue.add(new Head(file,Row.parse(file.next())));
                }
                while (!queue.isEmpty()) {
                    Head head = queue.remove();
                    if (last) emit(head.row,out);
                    else head.row.write(out);
                    byte[] line = head.file.next();
                    if (line!=null) queue.add(new Head(head.file,Row.parse(line)));
                }
            } finally {
                for (Lines file : open) file.close();
            }
            for (Path part : parts) Files.delete(part);
        }
    }
}
