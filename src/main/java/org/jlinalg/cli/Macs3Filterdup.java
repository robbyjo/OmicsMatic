/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** MACS3 3.0.3 paired filterdup. Sorted primitive runs limit heap use on sequencing libraries. */
final class Macs3Filterdup {
    private Macs3Filterdup() {}
    static final String HELP = """
        macs3 filterdup --input FILE [FILE ...] [--input FILE] --format BAMPE|BEDPE --out NEW
          [--keep-dup auto|all|N] [--gsize hs|mm|ce|dm|BASES] [--dry-run]
        Native paired MACS3 3.0.3 filtering pools libraries, sorts start/end pairs within each
        chromosome and writes three columns to fragments.bedpe (deterministic chromosome order).
        The automatic cap uses TOTAL eligible fragments, effective genome size (default hs),
        and binomial tail 1e-5. Cap zero retains one copy per exact interval. Marked duplicates
        are included in the input to this positional filter. BEDPE uses MACS fragment intervals.
        summary.tsv records counts and the selected cap. --dry-run emits the summary alone.
        Scratch for bounded-memory sorting is created in the output parent and retired on return.
        Read WARNINGS.md for recovery from missing inputs (exit 3) or invalid files (exit 2).
        """;
    private static final int CHUNK=1_000_000, FAN_IN=32;
    private static final Map<String,Long> GENOMES=Map.of("hs",2913022398L,"mm",2652783500L,"ce",100286401L,"dm",142573017L);

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help") || List.of(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            List<String> inputs=new ArrayList<>(), rest=new ArrayList<>();
            boolean dry=false;
            for (int i=0;i<args.length;i++) {
                if (args[i].equals("--dry-run")) {
                    if (dry) throw new IllegalArgumentException("Duplicate --dry-run");
                    dry=true;
                } else if (args[i].equals("--input")) {
                    int prev=i;
                    while (i+1<args.length && !args[i+1].startsWith("--")) inputs.add(args[++i]);
                    if (i==prev) throw new IllegalArgumentException("--input requires a file");
                } else rest.add(args[i]);
            }
            var opts=FollowupSupport.options(rest.toArray(String[]::new),Set.of("out","format","keep-dup","gsize"));
            if (dry) opts.put("dry-run","true");
            return VariantScoreAnalysis.execute("MACS3","filterdup",opts,out,err,
                    (work,manifest,warnings)->analyze(inputs,opts,work,manifest,warnings,CHUNK));
        } catch (IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage());return 2;}
    }

    static long autoCap(long n,double gsize) {
        // Strict CDF > 1-1e-5, matching binomial_cdf_inv. Binary search avoids O(n) PDF products per candidate.
        double p=1/gsize, target=1-1e-5;
        long lo=0,hi=n;
        while (lo<hi) {
            long mid=lo+(hi-lo)/2;
            if (jdistlib.Binomial.cumulative(mid,n,p,true,false)>target) hi=mid;
            else lo=mid+1;
        }
        return lo;
    }
    private static double genomeSize(String text) {
        double size=GENOMES.containsKey(text)?GENOMES.get(text):Double.parseDouble(text);
        if (!Double.isFinite(size) || size<1) throw new IllegalArgumentException("Effective genome size must be a finite number >= 1 or hs/mm/ce/dm");
        return size;
    }
    private static long userCap(String keep) {
        if (keep.equals("all") || keep.equals("auto")) return -1;
        if (!keep.matches("[0-9]+")) throw new IllegalArgumentException("--keep-dup requires auto, all or a nonnegative integer");
        return Integer.parseInt(keep);
    }
    static void analyze(List<String> inputs,Map<String,String> o,Path work,Map<String,Object> manifest,
                        List<String> warnings,int chunkLimit) throws Exception {
        String format=FollowupSupport.required(o,"format"), keep=o.getOrDefault("keep-dup","auto");
        if (!Set.of("BAMPE","BEDPE").contains(format) || inputs.isEmpty())
            throw new IllegalArgumentException("Supply --input FILE and --format BAMPE or three-column BEDPE");
        double size=genomeSize(o.getOrDefault("gsize","hs"));
        long cap=userCap(keep);
        Path scratch=Files.createDirectory(work.resolve("sort"));
        Sorter sorter=new Sorter(scratch,chunkLimit);
        Map<String,String> hashes=new LinkedHashMap<>();
        List<String> paths=new ArrayList<>();
        for (String input:inputs) {
            Path p=Path.of(input).toAbsolutePath().normalize();
            if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore the requested fragment input "+p);
            paths.add(p.toString());
            var before=Files.readAttributes(p,java.nio.file.attribute.BasicFileAttributes.class);
            if (!hashes.containsKey(p.toString())) hashes.put(p.toString(),FollowupSupport.hash(p));
            long priorCount=sorter.count;
            if (format.equals("BEDPE")) readBed(p,sorter); else readBam(p,sorter);
            if (sorter.count==priorCount) throw new IOException("Input yielded no eligible fragments: "+p+". Check paired flags, fragment columns and coordinates");
            var after=Files.readAttributes(p,java.nio.file.attribute.BasicFileAttributes.class);
            if (before.size()!=after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime()) || !Objects.equals(before.fileKey(),after.fileKey()))
                throw new IOException("Fragment input changed during analysis: "+p);
        }
        sorter.flush();
        if (keep.equals("auto")) cap=autoCap(sorter.count,size);
        boolean dry=o.containsKey("dry-run");
        long retained;
        try (BufferedWriter writer=dry?null:Files.newBufferedWriter(work.resolve("fragments.bedpe"),StandardCharsets.UTF_8)) {
            retained=sorter.emit(cap,writer);
        }
        FollowupSupport.removeTree(scratch);
        if (sorter.extraColumns>0) warnings.add("MACS3 used only the first three columns of "+sorter.extraColumns+" BEDPE records. Verify these are whole-fragment coordinates. Convert BEDTools paired records or account for single-cell fragment multiplicity before analysis.");
        if (sorter.unusual>0) warnings.add("MACS3's release flag gate retained "+sorter.unusual+" unpaired or unusual mate/template records. Inspect their paired alignment flags, mate positions and TLEN before using the BEDPE.");
        if (cap==0) warnings.add("The selected duplicate cap is zero. MACS3 retains the first fragment at each distinct pair of endpoints.");
        long removed=sorter.count-retained;
        String capText=keep.equals("all")?"all":Long.toString(cap);
        Files.writeString(work.resolve("summary.tsv"),"parsed_fragments\tretained_fragments\tremoved_fragments\tkeep_dup\teffective_cap\tgenome_size\n"+
                sorter.count+"\t"+retained+"\t"+removed+"\t"+keep+"\t"+capText+"\t"+Double.toString(size)+"\n");
        manifest.put("engine","native paired MACS3 3.0.3 filterdup");
        manifest.put("pooled_inputs",paths);manifest.put("input_sha256",hashes);
        manifest.put("parsed_fragments",sorter.count);manifest.put("retained_fragments",retained);manifest.put("removed_fragments",removed);
        manifest.put("effective_cap",capText);manifest.put("effective_genome_size",size);manifest.put("unusual_bam_fragments",sorter.unusual);
        manifest.put("chromosome_order","UTF-8 byte order; original release uses a Python set");
    }
    private static void readBed(Path file,Sorter sorter) throws IOException {
        try (var raw=new BufferedInputStream(Files.newInputStream(file))) {
            raw.mark(2);boolean gz=raw.read()==31 && raw.read()==139;raw.reset();
            try (var r=new BufferedReader(new InputStreamReader(gz?new GZIPInputStream(raw):raw,StandardCharsets.UTF_8))) {
                String line;long n=0;boolean header=true;
                while ((line=r.readLine())!=null) {
                    n++;
                    if (header && (line.startsWith("track") || line.startsWith("browser") || line.startsWith("#"))) continue;
                    header=false;
                    String[] f=line.split("\t",-1);
                    if (f.length>3) sorter.extraColumns++;
                    if (f.length<3) throw new IOException("Expected three tab-separated MACS fragment columns at "+file+":"+n);
                    int start=Integer.parseInt(f[1]),end=Integer.parseInt(f[2]);
                    if (f[0].isEmpty() || start<0) continue;
                    if (end<=start) throw new IOException("Right position must exceed left position at "+file+":"+n);
                    sorter.add(f[0],start,end);
                }
            }
        }
    }
    private static void readBam(Path file,Sorter sorter) throws IOException {
        try (var bam=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(file)) {
            if (bam.type()!=SamReader.Type.BAM_TYPE && bam.type()!=SamReader.Type.BAM_CSI_TYPE) throw new IOException("Expected BAM for --format BAMPE: "+file);
            for (SAMRecord r:bam) {
                int flags=r.getFlags();
                boolean paired=(flags&1)!=0;
                if ((flags&2820)!=0 || (paired && ((flags&136)!=0 || (flags&2)==0)) || r.getReferenceIndex()<0) continue;
                int left=Math.min(r.getAlignmentStart(),r.getMateAlignmentStart())-1;
                // Source takes absolute signed TLEN, retaining zero and unpaired records passing the exact flag mask.
                int len=Math.abs(r.getInferredInsertSize()),right=left+len;
                if (!paired || left<0 || len==0 || right<left || !Objects.equals(r.getReferenceIndex(),r.getMateReferenceIndex())) sorter.unusual++;
                sorter.add(r.getReferenceName(),left,right);
            }
        }
    }

    /** One compact primitive array per chromosome in the current chunk; files use monotone synthetic IDs. */
    private static final class Buffer {
        long[] items=new long[8]; int n;
        void add(long key) {
            if (n==items.length) items=Arrays.copyOf(items,n*2);
            items[n++]=key;
        }
    }
    private static final class Sorter {
        final Path scratch; final int limit;
        final Map<String,Buffer> chunks=new HashMap<>();
        final Map<String,List<Path>> runs=new TreeMap<>((a,b)->Arrays.compareUnsigned(a.getBytes(StandardCharsets.UTF_8),b.getBytes(StandardCharsets.UTF_8)));
        long count,unusual,extraColumns; int buffered,serial;
        Sorter(Path dir,int limit) {scratch=dir;this.limit=limit;}
        Path path() {return scratch.resolve("run-"+(++serial)+".bin");}
        void add(String chr,int start,int end) throws IOException {
            long key=((long)start<<32) | Integer.toUnsignedLong(end^Integer.MIN_VALUE);
            chunks.computeIfAbsent(chr,k->new Buffer()).add(key);
            count++;
            if (++buffered>=limit) flush();
        }
        void flush() throws IOException {
            for (var entry:chunks.entrySet()) {
                Buffer buf=entry.getValue();
                Arrays.sort(buf.items,0,buf.n);
                Path p=path();
                try (var writer=output(p)) {for (int i=0;i<buf.n;i++) writer.writeLong(buf.items[i]);}
                runs.computeIfAbsent(entry.getKey(),k->new ArrayList<>()).add(p);
            }
            chunks.clear(); buffered=0;
        }
        long emit(long cap,BufferedWriter writer)throws IOException {
            long total=0;
            for (var entry:runs.entrySet()) {
                List<Path> chromosome=entry.getValue();
                while (chromosome.size()>FAN_IN) {
                    List<Path> next=new ArrayList<>();
                    for (int i=0;i<chromosome.size();i+=FAN_IN) {
                        List<Path> group=chromosome.subList(i,Math.min(i+FAN_IN,chromosome.size()));
                        if (group.size()==1) {next.add(group.get(0));continue;}
                        Path merged=path();
                        try (DataOutputStream out=output(merged)) { merge(group,out::writeLong); }
                        for (Path part:group) Files.delete(part);
                        next.add(merged);
                    }
                    chromosome=next;
                }
                Counter counter=new Counter(entry.getKey(),cap,writer);
                merge(chromosome,counter::accept);
                total+=counter.retained;
                for (Path part:chromosome) Files.delete(part);
            }
            return total;
        }
    }
    private static DataOutputStream output(Path path) throws IOException {
        return new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW)));
    }
    private interface Consumer {void accept(long key)throws IOException;}
    private static final class Cursor implements Closeable {
        final DataInputStream in;long remaining,key;
        Cursor(Path p)throws IOException {
            long bytes=Files.size(p);
            if (bytes%8!=0) throw new IOException("Incomplete temporary fragment run: "+p);
            in=new DataInputStream(new BufferedInputStream(Files.newInputStream(p)));remaining=bytes/8;
        }
        boolean advance()throws IOException {
            if (remaining==0) return false;
            key=in.readLong();remaining--;return true;
        }
        public void close()throws IOException {in.close();}
    }
    private static void merge(List<Path> files,Consumer consumer)throws IOException {
        List<Cursor> opened=new ArrayList<>();
        var queue=new PriorityQueue<Cursor>(Comparator.comparingLong(c->c.key));
        try {
            for (Path file:files) {
                Cursor c=new Cursor(file);opened.add(c);
                if (c.advance()) queue.add(c);
            }
            while (!queue.isEmpty()) {
                Cursor c=queue.remove();consumer.accept(c.key);
                if (c.advance()) queue.add(c);
            }
        } finally {for (Cursor c:opened)c.close();}
    }
    private static final class Counter {
        final String chrom;final long cap;final BufferedWriter out;
        long previous,n,retained;
        Counter(String chr,long cap,BufferedWriter writer) {chrom=chr;this.cap=cap;out=writer;}
        void accept(long key)throws IOException {
            if (n==0 || key!=previous) {previous=key;n=1;} else n++;
            if (cap>=0 && n>Math.max(1,cap)) return;
            retained++;
            if (out!=null) {
                out.write(chrom);out.write('\t');out.write(Integer.toString((int)(key>>32)));
                out.write('\t');out.write(Integer.toString(((int)key)^Integer.MIN_VALUE));out.write('\n');
            }
        }
    }
}
