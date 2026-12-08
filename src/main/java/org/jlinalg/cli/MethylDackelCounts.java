/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.reference.*;
import htsjdk.samtools.util.GZIIndex;
import htsjdk.samtools.util.IntervalTree;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Six-column counts from MethylDackel 0.5.2. Positions are zero-based half-open. */
final class MethylDackelCounts {
    private static final long UINT32_MAX=0xffffffffL;
    private MethylDackelCounts() {}

    private record Call(String chrom,int start,int end,int percent,long meth,long unmeth) {
        long depth() {return Math.addExact(meth,unmeth);}
        Call interval(int lo,int hi) {return new Call(chrom,lo,hi,percent,meth,unmeth);}
        Call plus(Call other) throws IOException {
            long m=meth+other.meth,u=unmeth+other.unmeth;
            if (m+u>UINT32_MAX) throw new IOException("Merged count exceeds the source uint32 range");
            return new Call(chrom,start,end,percent,m,u);
        }
        void print(BufferedWriter w) throws IOException {
            w.write(chrom+"\t"+start+"\t"+end+"\t"+(int)(100.0*meth/depth())+"\t"+meth+"\t"+unmeth+"\n");
        }
    }

    @FunctionalInterface private interface Consumer {void accept(Call call) throws IOException;}
    private static long readCalls(Path file,Consumer consume,List<String> warnings) throws IOException {
        long count=0,different=0,lineNo=0;
        try (var r=FollowupSupport.textReader(file)) {
            String line;
            while ((line=r.readLine())!=null) {
                lineNo++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f=line.split("\t",-1);
                if (f.length!=6) throw new IOException("Expected six tab-separated MethylDackel count columns at line "+lineNo);
                try {
                    Call c=new Call(f[0],Integer.parseInt(f[1]),Integer.parseInt(f[2]),Integer.parseInt(f[3]),
                            Long.parseLong(f[4]),Long.parseLong(f[5]));
                    if (c.chrom.isBlank() || c.start<0 || c.end<=c.start || c.percent<0 || c.percent>100 ||
                            c.meth<0 || c.meth>UINT32_MAX || c.unmeth<0 || c.unmeth>UINT32_MAX ||
                            c.depth()==0 || c.depth()>UINT32_MAX)
                        throw new IOException("Invalid interval, percentage or count at line "+lineNo+". Supply covered rows in the six-column extract format");
                    if (c.percent!=(int)(100.0*c.meth/c.depth())) different++;
                    consume.accept(c);count++;
                } catch (NumberFormatException ex) {throw new IOException("Invalid integer at bedGraph line "+lineNo,ex);}
            }
        }
        if (different>0) warnings.add(different+" reported percentages differ from truncated count-derived percentages. Review the source. Count-based products use the integer counts.");
        if (count==0) warnings.add("The input bedGraph contained no covered cytosines. Check the sample, alignment bounds, filters and reference.");
        return count;
    }

    private static final class Reference implements AutoCloseable {
        final FastaSequenceIndex index;
        final ReferenceSequenceFile fasta;
        String contig="";
        long offset;
        byte[] bases=new byte[0];
        Reference(Path path,Map<String,Object> meta) throws IOException {
            Path fai=Path.of(path+".fai");
            if (!Files.isRegularFile(fai)) throw new NoSuchFileException(fai.toString());
            meta.put("fai_sha256",FollowupSupport.hash(fai));
            index=new FastaSequenceIndex(fai);
            if (path.toString().endsWith(".gz") || path.toString().endsWith(".bgz") || path.toString().endsWith(".bgzf")) {
                Path gzi=Path.of(path+".gzi");
                if (!Files.isRegularFile(gzi)) throw new NoSuchFileException(gzi.toString());
                meta.put("gzi_sha256",FollowupSupport.hash(gzi));
                fasta=new BlockCompressedIndexedFastaSequenceFile(path,index,GZIIndex.loadIndex(gzi));
            } else fasta=new IndexedFastaSequenceFile(path,index);
        }
        int width(Call c) throws IOException {
            if (!index.hasIndexEntry(c.chrom)) throw new IOException("Unknown FASTA contig "+c.chrom+". Match the bedGraph to the exact reference assembly and contig names");
            long n=index.getIndexEntry(c.chrom).getSize(),pos=c.start;
            if (pos>=n) throw new IOException("Cytosine position outside FASTA contig "+c.chrom+" at "+pos);
            long left=Math.max(0,pos-2),right=Math.min(n,pos+3);
            if (!c.chrom.equals(contig) || left<offset || right>offset+bases.length) {
                contig=c.chrom;offset=Math.max(0,(pos/65536)*65536-2);
                long bound=Math.min(n,((pos/65536)+1)*65536+2);
                bases=fasta.getSubsequenceAt(contig,offset+1,bound).getBases();
            }
            char base=base(pos);
            int strand;
            if (base=='C') strand=1;
            else if (base=='G') strand=-1;
            else throw new IOException("BedGraph coordinate "+c.chrom+":"+c.start+" resolves to "+base+". Check assembly and the zero-based start of the cytosine");
            char partner=strand==1?'G':'C';
            long near=pos+strand,far=pos+2L*strand;
            if (near>=0 && near<n && base(near)==partner) return 2*strand;
            return far>=0 && far<n && base(far)==partner ? 3*strand : 0;
        }
        char base(long pos) {return Character.toUpperCase((char)bases[Math.toIntExact(pos-offset)]);}
        public void close() throws IOException {fasta.close();}
    }

    private static final class Merge {
        final Call[] pending=new Call[2];
        final Set<String> seen=new HashSet<>();
        final Reference ref;
        final BufferedWriter out;
        String lastChrom="";
        int lastPos=-1;
        long paired,singles,passthrough,duplicate,outputDisorder;
        String emittedChrom="";
        int emittedStart=-1;
        final Set<String> emittedContigs=new HashSet<>();
        Merge(Reference ref,BufferedWriter out) {this.ref=ref;this.out=out;}
        void emit(Call call) throws IOException {
            if (call.chrom.equals(emittedChrom)) {
                if (call.start<emittedStart) outputDisorder++;
            } else if (!emittedContigs.add(call.chrom)) outputDisorder++;
            emittedChrom=call.chrom;emittedStart=call.start;call.print(out);
        }
        void accept(Call call) throws IOException {
            if (call.end-call.start!=1) throw new IOException("merge-context requires single-base intervals. Supply unmerged MethylDackel extract output");
            if (!lastChrom.equals(call.chrom)) {
                if (!seen.add(call.chrom)) throw new IOException("A contig reappears in the input. Sort unmerged calls by contig and start");
                lastChrom=call.chrom;lastPos=-1;
            }
            if (call.start<lastPos) throw new IOException("Calls are out of coordinate order within "+call.chrom+". Sort the input by start");
            if (call.start==lastPos) duplicate++;
            lastPos=call.start;
            int width=ref.width(call);
            if (width==0) {emit(call);passthrough++;return;}
            int slot=Math.abs(width)-2;
            int lo=width>0?call.start:call.end+width;
            Call current=call.interval(lo,Math.addExact(lo,Math.abs(width)));
            Call prev=pending[slot];
            if (prev!=null && prev.chrom.equals(current.chrom) && prev.start==current.start && prev.end==current.end) {
                emit(current.plus(prev));pending[slot]=null;paired++;
            } else {
                if (prev!=null) {emit(prev);singles++;}
                pending[slot]=current;
            }
        }
        void flush() throws IOException {for (Call c:pending) if (c!=null) {emit(c);singles++;}}
    }

    static Map<String,Long> merge(Path file,Path fasta,Path work,Map<String,Object> meta,List<String> warnings) throws IOException {
        try (var ref=new Reference(fasta,meta);var out=Files.newBufferedWriter(work.resolve("merged.bedGraph"))) {
            out.write("track type=\"bedGraph\" description=\"merged Methylation metrics\"\n");
            Merge merge=new Merge(ref,out);
            long input=readCalls(file,merge::accept,warnings);
            merge.flush();
            if (merge.outputDisorder>0) warnings.add("The source emission order breaks coordinate order. Sort this mixed-context file before tools that require sorted input.");
            if (merge.duplicate>0) warnings.add(merge.duplicate+" duplicate single-base coordinates were processed in their supplied order. Verify that the input rows describe one sample.");
            return Map.of("input_calls",input,"combined_pairs",merge.paired,"single_strand_contexts",merge.singles,
                    "retained_CHH",merge.passthrough,"nonmonotonic_output_transitions",merge.outputDisorder);
        }
    }

    private static final class Region {
        final String chrom,name;
        final int start,end;
        long overlapping,eligible,meth,unmeth,percentSum;
        double fractionSum;
        Region(String chrom,int start,int end,String name) {this.chrom=chrom;this.start=start;this.end=end;this.name=name;}
        void add(Call c,long min) {
            overlapping++;
            if (c.depth()<min) return;
            eligible++;meth=Math.addExact(meth,c.meth);unmeth=Math.addExact(unmeth,c.unmeth);
            percentSum=Math.addExact(percentSum,c.percent);fractionSum+=(double)c.meth/c.depth();
        }
    }

    static Map<String,Long> regions(Path calls,Path bed,long min,Path work,List<String> warnings) throws IOException {
        List<Region> regions=new ArrayList<>();
        Map<String,IntervalTree<List<Region>>> trees=new HashMap<>();
        try (var in=FollowupSupport.textReader(bed)) {
            String line;
            while ((line=in.readLine())!=null) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f=line.split("\t",-1);
                if (f.length<3 || f[0].isBlank()) throw new IOException("Expected BED chromosome, zero-based start and exclusive end");
                int start=Integer.parseInt(f[1]),end=Integer.parseInt(f[2]);
                if (start<0 || end<=start) throw new IOException("Invalid BED interval "+f[0]+":"+start+"-"+end);
                if (regions.size()>=Runtime.getRuntime().maxMemory()/1024)
                    throw new IOException("Region index exceeds available heap. Split the BED by chromosome or increase the Java heap");
                Region r=new Region(f[0],start,end,f.length>3 && !f[3].isEmpty()?f[3]:f[0]+":"+start+"-"+end);
                regions.add(r);
                var tree=trees.computeIfAbsent(r.chrom,k->new IntervalTree<>());
                var same=tree.find(start,end-1);
                if (same==null) tree.put(start,end-1,new ArrayList<>(List.of(r))); else same.getValue().add(r);
            }
        }
        if (regions.isEmpty()) throw new IOException("No intervals in the supplied BED");
        long total=readCalls(calls,c->{
            var tree=trees.get(c.chrom);
            if (tree!=null) tree.overlappers(c.start,c.end-1).forEachRemaining(node->node.getValue().forEach(r->r.add(c,min)));
        },warnings);
        long empty=0;
        try (var out=VariantScoreAnalysis.output(work,"regions.tsv","chrom","start","end","region","overlapping_calls","eligible_calls","methylated","unmethylated","depth","pooled_fraction","mean_site_fraction","mean_reported_percent")) {
            for (Region r:regions) {
                long depth=Math.addExact(r.meth,r.unmeth);
                if (depth==0) empty++;
                out.printRecord(r.chrom,r.start,r.end,r.name,r.overlapping,r.eligible,r.meth,r.unmeth,depth,
                        depth==0?"NA":Double.toString((double)r.meth/depth),r.eligible==0?"NA":Double.toString(r.fractionSum/r.eligible),
                        r.eligible==0?"NA":Double.toString((double)r.percentSum/r.eligible));
            }
        }
        if (empty>0) warnings.add(empty+" intervals have no calls meeting minimum depth. Their rates are NA. Check coverage, contig names, coordinates and the threshold.");
        return Map.of("input_calls",total,"intervals",(long)regions.size(),"empty_intervals",empty);
    }
}
