/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original VCF TBI/CSI inventory and physical/genomic record coverage. */
final class GlimpseVcfIndex {
    private GlimpseVcfIndex() { }
    private record Bin(long genomicStart,long linear,long[] starts,long[] ends) {
        boolean covers(long first,long last) {
            int lo=0,hi=starts.length;while(lo<hi) { int mid=(lo+hi)>>>1;if(starts[mid]<=first)lo=mid+1;else hi=mid; }
            return lo>0&&ends[lo-1]>=last;
        }
    }
    private record Reference(Map<Long,Bin> bins,long[] linear,Long mapped,Long unmapped,boolean populated) { }
    record Report(String format,long records,int references,long bins,long chunks,Pin originalVcf,Pin originalIndex,boolean complete) { }
    private static final class Reader implements AutoCloseable {
        final InputStream in;final long maximum;final Runnable check;long count;
        Reader(InputStream in,long maximum,Runnable check) { this.in=in;this.maximum=maximum;this.check=check; }
        byte[] exact(int n)throws IOException {
            check.run();if(n<0||count>maximum-n)throw new IOException("Complete VCF index decoded capacity exceeded");
            byte[] b=in.readNBytes(n);if(b.length!=n)throw new EOFException("Truncated complete VCF index");count+=n;return b;
        }
        long u32()throws IOException { return Integer.toUnsignedLong(ByteBuffer.wrap(exact(4)).order(ByteOrder.LITTLE_ENDIAN).getInt()); }
        long u64()throws IOException { long n=ByteBuffer.wrap(exact(8)).order(ByteOrder.LITTLE_ENDIAN).getLong();if(n<0)throw new IOException("Unsigned VCF index value exceeds supported capacity");return n; }
        int next()throws IOException { check.run();int b=in.read();if(b>=0&&++count>maximum)throw new IOException("Complete index decoded capacity exceeded");return b; }
        @Override public void close()throws IOException { in.close(); }
    }
    private static int bounded(long n,long maximum,String what)throws IOException {
        if(n>maximum||n>Integer.MAX_VALUE)throw new IOException("Complete VCF index "+what+" capacity exceeded");return (int)n;
    }
    private static void virtual(long n,long bytes)throws IOException { if((n>>>16)>bytes)throw new IOException("VCF index offset points outside original complete BGZF file"); }
    private static List<String> names(Reader in,GlimpseCsi.Limits limits)throws IOException {
        if(in.u32()!=2||in.u32()!=1||in.u32()!=2||in.u32()!=0||in.u32()!=35||in.u32()!=0)
            throw new IOException("Require the original one-based standard VCF tabix configuration; no format reinterpretation");
        byte[] bytes=in.exact(bounded(in.u32(),limits.headerBytes(),"reference-name bytes"));var names=new ArrayList<String>();int start=0;
        for(int i=0;i<bytes.length;i++)if(bytes[i]==0) {
            String name=utf8(Arrays.copyOfRange(bytes,start,i));
            if(name.isEmpty()||name.chars().anyMatch(c->Character.isISOControl(c)||Character.isWhitespace(c)))throw new IOException("Invalid literal VCF index reference name");
            names.add(name);start=i+1;if(names.size()>limits.references())throw new IOException("Complete VCF index reference capacity exceeded");
        }
        if(start!=bytes.length||new HashSet<>(names).size()!=names.size())throw new IOException("Incomplete or duplicate VCF index reference names");return List.copyOf(names);
    }
    private static void memory(long references,long names,long bins,long chunks,long linear,GlimpseCsi.Limits limits)throws IOException {
        long retained=references*256+names*4+bins*192+chunks*32+linear*8;
        if(retained>limits.retainedBytes()||retained>Runtime.getRuntime().maxMemory()/3)throw new IOException("Whole VCF index retained capacity/heap exceeded; no bin prefix admitted");
    }
    static final class Audit {
        final Path vcf,index;final GlimpseCsi.Limits limits;final Runnable check;final Identity vcfIdentity,indexIdentity;
        final String format;final int shift,depth;final List<String> names;final Map<String,Integer> ids;final List<Reference> refs;final long[] counts;
        final long bins,chunks;long records;int previous=-1;long previousPosition=-1;boolean finished;
        Audit(Path vcf,Path index,String expected,GlimpseCsi.Limits limits,Runnable check)throws IOException {
            this.vcf=vcf;this.index=index;this.limits=limits;this.check=check;
            vcfIdentity=identity(vcf,limits.fileBytes(),check);indexIdentity=identity(index,limits.fileBytes(),check);
            int parsedShift,parsedDepth;List<String> parsedNames;var references=new ArrayList<Reference>();long totalBins=0,totalChunks=0,totalLinear=0;
            try(var physical=new BufferedInputStream(Files.newInputStream(index))) {
                physical.mark(2);int a=physical.read(),b=physical.read();physical.reset();
                try(var in=new Reader(a==31&&b==139?new RepeatGzip(physical,check):physical,limits.decodedBytes(),check)) {
                    byte[] magic=in.exact(4);int referenceCount;
                    if(Arrays.equals(magic,new byte[]{'T','B','I',1})) {
                        format="TBI";parsedShift=14;parsedDepth=5;referenceCount=bounded(in.u32(),limits.references(),"references");parsedNames=names(in,limits);
                    } else if(Arrays.equals(magic,new byte[]{'C','S','I',1})) {
                        format="CSI";parsedShift=bounded(in.u32(),31,"minimum shift");parsedDepth=bounded(in.u32(),10,"depth");
                        if(parsedShift+3*parsedDepth>62)throw new IOException("Unsupported complete CSI coordinate range");
                        int bytes=bounded(in.u32(),limits.headerBytes(),"auxiliary bytes");long begin=in.count;
                        if(bytes<28)throw new IOException("VCF CSI requires its original tabix auxiliary configuration");
                        parsedNames=names(in,limits);if(in.count-begin!=bytes)throw new IOException("Foreign or trailing VCF CSI auxiliary bytes");
                        referenceCount=bounded(in.u32(),limits.references(),"references");
                    } else throw new IOException("Require original complete VCF TBI1 or CSI1 index");
                    if(!format.equals(expected)||parsedNames.size()!=referenceCount)throw new IOException("Declared VCF index edition/name population differs");
                    long nameBytes=parsedNames.stream().mapToLong(String::length).sum();memory(referenceCount,nameBytes,0,0,0,limits);
                    long ordinary=((1L<<(3*(parsedDepth+1)))-1)/7,metadata=ordinary+1;
                    for(int rid=0;rid<referenceCount;rid++) {
                        int n=bounded(in.u32(),limits.bins(),"bins");totalBins+=n;var entries=new HashMap<Long,Bin>();var seen=new HashSet<Long>();Long mapped=null,unmapped=null;boolean populated=false;
                        if(totalBins>limits.bins())throw new IOException("Whole VCF index bin capacity exceeded");
                        for(int j=0;j<n;j++) {
                            long id=in.u32(),offset=format.equals("CSI")?in.u64():0;int m=bounded(in.u32(),limits.chunks(),"chunks");totalChunks+=m;
                            if(totalChunks>limits.chunks()||!seen.add(id)||id>=ordinary&&id!=metadata)throw new IOException("Invalid, duplicate or excessive VCF query bins/chunks");
                            memory(referenceCount,nameBytes,totalBins,totalChunks,totalLinear,limits);
                            if(id==metadata) {
                                if(m!=2)throw new IOException("VCF index metadata requires its two defined pairs");long first=in.u64(),last=in.u64();virtual(first,vcfIdentity.pin().bytes());virtual(last,vcfIdentity.pin().bytes());
                                if(last<first)throw new IOException("Reversed VCF metadata span");mapped=in.u64();unmapped=in.u64();continue;
                            }
                            virtual(offset,vcfIdentity.pin().bytes());long[] starts=new long[m],ends=new long[m];long previousStart=-1,maximumEnd=0;
                            for(int k=0;k<m;k++) {
                                long first=in.u64(),last=in.u64();virtual(first,vcfIdentity.pin().bytes());virtual(last,vcfIdentity.pin().bytes());
                                if(first<previousStart||last<first)throw new IOException("Reversed or unsorted VCF index chunks");starts[k]=first;maximumEnd=Math.max(maximumEnd,last);ends[k]=maximumEnd;previousStart=first;populated|=first<last;
                            }
                            long coordinate=-1,base=0;
                            for(int level=0;level<=parsedDepth;level++) { long width=1L<<(3*level);if(id>=base&&id<base+width) { coordinate=(id-base)<<(parsedShift+3*(parsedDepth-level));break; }base=base*8+1; }
                            if(coordinate<0)throw new IOException("VCF index bin coordinate cannot be resolved");entries.put(id,new Bin(coordinate,offset,starts,ends));
                        }
                        long[] linear=new long[0];
                        if(format.equals("TBI")) {
                            int nLinear=bounded(in.u32(),1L<<(3*parsedDepth),"linear intervals");totalLinear+=nLinear;
                            memory(referenceCount,nameBytes,totalBins,totalChunks,totalLinear,limits);linear=new long[nLinear];
                            for(int i=0;i<nLinear;i++) { linear[i]=in.u64();virtual(linear[i],vcfIdentity.pin().bytes()); }
                        }
                        references.add(new Reference(Map.copyOf(entries),linear,mapped,unmapped,populated));
                    }
                    int first=in.next();if(first>=0) { byte[] tail=in.exact(7);if(first!=0||!Arrays.equals(tail,new byte[7])||in.next()!=-1)throw new IOException("Unplaced or trailing VCF index data"); }
                }
            } catch(ArithmeticException overflow) { throw new IOException("Complete VCF index capacity overflow",overflow); }
            shift=parsedShift;depth=parsedDepth;names=parsedNames;refs=List.copyOf(references);counts=new long[refs.size()];bins=totalBins;chunks=totalChunks;
            var mapping=new HashMap<String,Integer>();for(int i=0;i<names.size();i++)mapping.put(names.get(i),i);ids=Map.copyOf(mapping);
        }
        private void record(String contig,long first,long last,long begin,long end)throws IOException {
            check.run();Integer rid=ids.get(contig);
            if(finished||rid==null||rid<previous||rid==previous&&first<previousPosition||first<0||last<first||last>=(1L<<(shift+3*depth))||begin<0||end<begin||++records>limits.records())
                throw new IOException("Original complete VCF coordinate/index order or capacity differs");
            previous=rid;previousPosition=first;Reference ref=refs.get(rid);boolean covered=false;long base=0;
            for(int level=0;level<=depth;level++) {
                int bits=shift+3*(depth-level);Bin bin=ref.bins.get(base+(first>>>bits));base=base*8+1;
                if(bin!=null) { if(bin.linear>begin)throw new IOException("Original CSI linear offset skips a VCF record");if((first>>>bits)==(last>>>bits))covered|=bin.covers(begin,end); }
            }
            if(!covered)throw new IOException("Original VCF query bins omit a complete record span");
            if(format.equals("TBI")) {
                for(long leaf=first>>>shift;leaf<=last>>>shift;leaf++) {
                    check.run();if(leaf>=ref.linear.length||ref.linear[(int)leaf]>begin)throw new IOException("Original TBI linear index skips a complete overlapping VCF record");
                }
            } else if((first>>>shift)!=(last>>>shift))
                for(Bin bin:ref.bins.values())if(bin.genomicStart>first&&bin.genomicStart<=last&&bin.linear>begin)throw new IOException("Original CSI linear offset skips an interior VCF overlap");
            counts[rid]++;
        }
        void line(GlimpseBgzfLines.Line line)throws IOException {
            if(line.text().startsWith("#"))return;
            String[] fields=line.text().split("\t",9);
            if(fields.length<8||fields[3].isEmpty())throw new IOException("Whole original VCF record lacks its fixed columns");
            try {
                if(!fields[1].matches("[0-9]+"))throw new NumberFormatException("Require a positive decimal VCF POS");
                long position=Long.parseLong(fields[1]),last=Math.addExact(position,fields[3].length()-1);boolean haveEnd=false;
                for(String item:fields[7].split(";"))if(item.startsWith("END=")) {
                    if(haveEnd||!item.substring(4).matches("[0-9]+"))throw new IOException("Invalid or duplicate literal VCF END");
                    haveEnd=true;last=Long.parseLong(item.substring(4));
                }
                record(fields[0],position-1,last-1,line.start(),line.end());
            } catch(ArithmeticException|NumberFormatException invalid) { throw new IOException("Invalid or excessive original VCF position/span",invalid); }
        }
        Report finish(GlimpseBgzfLines source)throws IOException {
            if(finished||!source.source.equals(vcf)||!source.complete())throw new IOException("Complete original VCF EOF not consumed; no prefix admitted");
            for(int i=0;i<counts.length;i++) {
                Reference ref=refs.get(i);
                if(ref.mapped!=null&&(ref.mapped!=counts[i]||ref.unmapped!=0)||counts[i]==0&&ref.populated)
                    throw new IOException("Whole original VCF/index metadata populations differ");
            }
            if(!vcfIdentity.equals(identity(vcf,limits.fileBytes(),check))||!indexIdentity.equals(identity(index,limits.fileBytes(),check)))throw new IOException("Original whole VCF/index changed during audit");
            finished=true;return new Report(format,records,refs.size(),bins,chunks,vcfIdentity.pin(),indexIdentity.pin(),true);
        }
    }
}
