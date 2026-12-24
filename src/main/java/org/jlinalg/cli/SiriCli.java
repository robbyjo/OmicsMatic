/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.SiriAnnotation.Intron;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** SIRI junction and junction-plus-intron retention fractions on local STAR alignments. */
final class SiriCli {
    private SiriCli() {}

    static final String HELP = """
            study-stats siri --input samples.tsv --gtf annotation.gtf[.gz] --length N --anchor N
              --read P|S --lib unstrand|first|second --out NEW
              Header sample and alignment, in sample order. Relative SAM/BAM paths use the TSV folder.
              Keep STAR integer NH tags. Supply the actual read length and library orientation.
              Review samples.tsv, count_intron.txt, intron.PI.txt and WARNINGS.md. intron.U.txt
              contains annotation class U only. Apply tissue filters separately. See docs/literature/siri.md.
            """;
    private static final String[] HEADER = {
            "Intron_id","Gene_id","Strand","Chr","Start","End","Annotated","Attributes",
            "Inclusion_counts","Skipping_counts","Inclusion_counts_with_intron_body","Inclusion_length",
            "Skipping_length","Intron_body_length","PI_Junction","PI_JunctionIntron"};
    private static final int WIDTH = SiriCounts.FIELDS * Integer.BYTES;

    static void run(Pin manifest, Path dir, Map<String,String> opts, Map<String,Object> log,
                    List<String> warnings) throws IOException {
        int length=positive(required(opts,"length"),"length");
        int anchor=positive(required(opts,"anchor"),"anchor");
        if (length>1_000_000 || length<2L*anchor)
            throw new IOException("Require a short read length at least twice the anchor");
        String layout=required(opts,"read"), lib=required(opts,"lib");
        if (!Set.of("P","S").contains(layout) || !Set.of("first","second","unstrand").contains(lib))
            throw new IOException("Choose --read P or S and --lib first, second or unstrand");
        Pin gtf=input(opts,"gtf");
        var samples=readSamples(manifest.path());
        var events=SiriAnnotation.read(gtf.path(),lib.equals("unstrand"));
        if (events.isEmpty()) throw new IOException("No positive-length introns from GTF transcript exons");
        int n=events.size(), m=samples.size();
        long space=Math.multiplyExact((long)n*WIDTH,m);
        if (space>Files.getFileStore(dir).getUsableSpace())
            throw new IOException("Need at least "+space+" bytes of scratch space plus output tables");
        log.put("annotation_sha256",gtf.sha256());
        log.put("introns",n);
        log.put("samples",m);
        log.put("read",layout);
        log.put("lib",lib);
        log.put("length",length);
        log.put("anchor",anchor);
        log.put("method","SIRI 20d10d0, annotation attributes, update=false");
        var counter=new SiriCounts(events,layout,lib,length,anchor);
        Path scratch=dir.resolve("counts.bin");
        warnings.add("Check samples.tsv for column order, library orientation, NH, read length and clipping. "
                +"Both PI values are fractions. NA means no informative support. Keep sample outputs private.");
        warnings.add("Annotation class U alone does not reproduce P193. Apply tissue-specific coverage, PI spread "
                +"and indel exclusions separately. Verify the reference assembly and choose the PI measure explicitly.");
        try (var channel=FileChannel.open(scratch,StandardOpenOption.CREATE_NEW,StandardOpenOption.READ,StandardOpenOption.WRITE);
             var qc=output(dir,"samples.tsv","column","sample","alignment_sha256","mapped","nh_excluded","cigar_excluded",
                     "flag_excluded","used","other_contigs","length_difference","spliced","multiple_junctions")) {
            int[] counts=new int[Math.multiplyExact(n,SiriCounts.FIELDS)];
            var buffer=ByteBuffer.allocate(1<<18);
            int column=0;
            for (var entry:samples.entrySet()) {
                Pin file=entry.getValue();
                var s=counter.count(file.path(),counts);
                file.check();
                qc.printRecord(++column,entry.getKey(),file.sha256(),s.mapped,s.nonUnique,s.excludedCigar,
                        s.excludedFlags,s.used,s.otherContigs,s.wrongLength,s.spliced,s.multiJunction);
                if (s.wrongLength>0) warnings.add("Sample column "+column+" has "+s.wrongLength+
                        " eligible reads of a different length. SIRI uses --length for body counts and denominators.");
                if (s.multiJunction>0) warnings.add("Sample column "+column+" contains "+s.multiJunction+
                        " multi-junction alignments. Interior blocks contribute at each adjacent junction.");
                for (int start=0;start<counts.length;) {
                    int take=Math.min(counts.length-start,buffer.capacity()/Integer.BYTES);
                    buffer.clear();
                    buffer.asIntBuffer().put(counts,start,take);
                    buffer.limit(take*Integer.BYTES);
                    while (buffer.hasRemaining()) channel.write(buffer);
                    start+=take;
                }
            }
            if (channel.size()!=space) throw new IOException("Incomplete sample count matrix");
            export(events,channel,m,length,anchor,counter.internalSplice,dir,log,warnings);
        } finally {
            Files.deleteIfExists(scratch);
        }
        gtf.check();
        for (var file:samples.values()) file.check();
    }

    private static Map<String,Pin> readSamples(Path path) throws IOException {
        var samples=new LinkedHashMap<String,Pin>();
        var files=new HashSet<Path>();
        try (var table=open(path,"sample","alignment")) {
            for (var row:table) {
                String name=field(row,"sample");
                if (!name.equals(name.strip()) || name.indexOf('\n')>=0 || name.indexOf('\r')>=0
                        || name.indexOf('\t')>=0 || samples.containsKey(name))
                    throw new IOException("Missing, duplicate or invalid sample key at record "+row.getRecordNumber());
                Pin file=Pin.read(path.resolveSibling(field(row,"alignment")).normalize());
                if (!files.add(file.path().toRealPath()))
                    throw new IOException("Repeated alignment path at record "+row.getRecordNumber());
                samples.put(name,file);
            }
        }
        if (samples.isEmpty()) throw new IOException("Supply at least one sample and alignment");
        return samples;
    }

    static String fraction(long inc,long skip,long inLength,long skLength) {
        if (inc==0 && skip==0) return "NA";
        double numerator=(double)inc/inLength;
        return Double.toString(numerator/(numerator+(double)skip/skLength));
    }

    private static void export(List<Intron> events, FileChannel file, int samples, int length, int anchor,
                               BitSet internal, Path dir, Map<String,Object> log, List<String> warnings) throws IOException {
        // The upstream matrix is sample-major. Transpose in bounded tiles, even for many GTEx samples.
        int total=events.size();
        int block=(int)Math.max(1,Math.min(total,(16L<<20)/(samples* (long)WIDTH)));
        var data=ByteBuffer.allocate(Math.multiplyExact(block,Math.multiplyExact(samples,WIDTH)));
        long skipLength=length-2L*anchor+1;
        long noJunction=0, noBody=0;
        int u=0;
        try (var all=output(dir,"intron.PI.txt",HEADER);
             var unique=output(dir,"intron.U.txt",HEADER);
             var raw=Files.newBufferedWriter(dir.resolve("count_intron.txt"))) {
            for (int base=0;base<total;base+=block) {
                int size=Math.min(block,total-base);
                data.clear().limit(samples*size*WIDTH);
                for (int s=0;s<samples;s++) {
                    data.limit((s+1)*size*WIDTH);
                    long offset=((long)s*total+base)*WIDTH;
                    while (data.hasRemaining()) {
                        int bytes=file.read(data,offset);
                        if (bytes<0) throw new EOFException("Incomplete intron counts");
                        offset+=bytes;
                    }
                }
                for (int r=0;r<size;r++) {
                    Intron e=events.get(base+r);
                    String flags=internal.get(base+r) ? "false,false" : "true,true";
                    raw.write(String.join("\t",e.id(),e.genes(),e.strands(),flags,e.chromosome(),
                            Integer.toString(e.start()),Integer.toString(e.end())));
                    long n=1L+e.end()-e.start();
                    long inclusionLength=length-4L*anchor+2+Math.min(n,length);
                    long bodyLength=n+skipLength;
                    if (inclusionLength<=0) throw new IOException("Nonpositive SIRI inclusion length for "+e.id()
                            +". Check read and anchor lengths before using short introns");
                    var inc=new StringJoiner(",");
                    var skip=new StringJoiner(",");
                    var body=new StringJoiner(",");
                    var j=new StringJoiner(",");
                    var jb=new StringJoiner(",");
                    for (int s=0;s<samples;s++) {
                        int offset=(s*size+r)*WIDTH;
                        for (int k=0;k<SiriCounts.FIELDS;k++) {
                            raw.write('\t');
                            raw.write(Integer.toString(data.getInt(offset+k*Integer.BYTES)));
                        }
                        long junction=(long)data.getInt(offset)+data.getInt(offset+8);
                        long spliced=data.getInt(offset+16);
                        long included=junction+data.getInt(offset+20);
                        inc.add(Long.toString(junction));
                        skip.add(Long.toString(spliced));
                        body.add(Long.toString(included));
                        j.add(fraction(junction,spliced,inclusionLength,skipLength));
                        jb.add(fraction(included,spliced,bodyLength,skipLength));
                        if (junction+spliced==0) noJunction++;
                        if (included+spliced==0) noBody++;
                    }
                    raw.write('\n');
                    Object[] row={e.id(),e.genes(),e.strands(),e.chromosome(),e.start(),e.end(),e.annotated(),e.type(),
                            inc.toString(),skip.toString(),body.toString(),inclusionLength,skipLength,bodyLength,
                            j.toString(),jb.toString()};
                    all.printRecord(row);
                    if (e.type().equals("U")) {
                        unique.printRecord(row);
                        u++;
                    }
                }
            }
        }
        log.put("unique_introns",u);
        log.put("missing_pi_junction",noJunction);
        log.put("missing_pi_junction_intron",noBody);
        if (u==0) warnings.add("No U introns. Review annotation overlap and strandedness.");
        if (noJunction>0) warnings.add("Missing PI_Junction in "+noJunction+" intron/sample cells and "
                +"PI_JunctionIntron in "+noBody+". Keep these values missing.");
    }
}
