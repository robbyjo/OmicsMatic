/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Ordered one-based GATK copy-number tables with SAM sample and sequence metadata. */
final class GatkCopyTable implements AutoCloseable {
    static final String LOCUS="CONTIG\tSTART\tEND\t";
    static final String GC=LOCUS+"GC_CONTENT";
    static final String RATIOS=LOCUS+"LOG2_COPY_RATIO";
    static final String COUNTS="CONTIG\tPOSITION\tREF_COUNT\tALT_COUNT\tREF_NUCLEOTIDE\tALT_NUCLEOTIDE";
    static final String SEGMENTS=LOCUS+"NUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO";
    static final String MODEL=LOCUS+"NUM_POINTS_COPY_RATIO\tNUM_POINTS_ALLELE_FRACTION\t"
            +"LOG2_COPY_RATIO_POSTERIOR_10\tLOG2_COPY_RATIO_POSTERIOR_50\tLOG2_COPY_RATIO_POSTERIOR_90\t"
            +"MINOR_ALLELE_FRACTION_POSTERIOR_10\tMINOR_ALLELE_FRACTION_POSTERIOR_50\tMINOR_ALLELE_FRACTION_POSTERIOR_90";
    record Contig(int rank,int size,String md5,String assembly) {}
    record Segment(String contig,int start,int end,int points,double mean,String[] model) {}
    record Summary(String sample,Map<String,Contig> contigs,int intervals) {}

    final List<String> metadata=new ArrayList<>();
    final Map<String,Contig> contigs=new LinkedHashMap<>();
    private final Path file;
    private final BufferedReader in;
    private final String header;
    private final int width;
    private int rank=-1,last,line;
    int gcColumn=-1;
    String sample;
    int start,end;

    GatkCopyTable(Path file,String header) throws IOException {
        this(file,header,Files.newBufferedReader(file));
    }

    // Native GATK HDF5 files store a SAM dictionary separately from the samples.
    static Map<String,Contig> dictionary(Path path,String text) throws IOException {
        try (var stream=new BufferedReader(new StringReader(text));
             var table=new GatkCopyTable(path,"",stream)) {
            return table.contigs;
        }
    }

    private GatkCopyTable(Path file,String header,BufferedReader input) throws IOException {
        this.file=file;
        this.header=header;
        in=input;
        try {
            String s;
            while ((s=in.readLine())!=null) {
                line++;
                if (!s.startsWith("@")) break;
                metadata.add(s);
                if (s.startsWith("@SQ\t")) {
                    String id=tag(s,"SN");
                    int length=integer(tag(s,"LN"));
                    if (id.isBlank() || length<1 || contigs.putIfAbsent(id,new Contig(contigs.size(),length,
                            tag(s,"M5"),tag(s,"AS")))!=null) throw bad("Invalid or duplicate SAM sequence");
                } else if (s.startsWith("@RG\t")) {
                    String name=tag(s,"SM");
                    if (name.isBlank() || sample!=null && !sample.equals(name)) throw bad("Require one sample");
                    sample=name;
                }
            }
            if (contigs.isEmpty()) throw bad("Supply @SQ dictionary");
            if (header.isEmpty()) {
                if (s!=null || sample!=null) throw bad("Expected only a SAM sequence dictionary");
                width=0;
            } else if (header.equals(GC)) {
                if (s==null || !s.startsWith(LOCUS)) throw bad("Expected CONTIG START END followed by GC_CONTENT");
                var fields=Arrays.asList(s.split("\t",-1));
                width=fields.size();
                gcColumn=fields.indexOf("GC_CONTENT");
                if (gcColumn<3 || new HashSet<>(fields).size()!=width || fields.stream().anyMatch(String::isBlank))
                    throw bad("Supply unique annotation headers including GC_CONTENT");
            } else {
                if (sample==null) throw bad("Supply @SQ dictionary and @RG sample (SM)");
                if (!header.equals(s)) throw bad("Expected "+header.replace('\t',' '));
                width=header.split("\t").length;
            }
        } catch (IOException | RuntimeException ex) {
            in.close();
            throw ex;
        }
    }

    private String tag(String line,String key) throws IOException {
        String result=null;
        for (String token:line.split("\t")) if (token.startsWith(key+":")) {
            if (result!=null) throw bad("Duplicate "+key);
            result=token.substring(key.length()+1);
        }
        return result==null ? "" : result;
    }

    IOException bad(String msg) {return new IOException(file.getFileName()+" line "+line+". "+msg);}

    int integer(String text) throws IOException {
        try {
            int n=Integer.parseInt(text);
            if (n>=0) return n;
        } catch (NumberFormatException ignored) { }
        throw bad("Expected a nonnegative integer");
    }

    private double value(String s,boolean empty) throws IOException {
        if (empty && s.equals("NaN")) return Double.NaN;
        try {
            double x=Double.parseDouble(s);
            if (Double.isFinite(x) && !empty) return x;
        } catch (NumberFormatException ignored) { }
        throw bad(empty ? "Expected NaN with no measurements" : "Expected a finite measurement");
    }

    String[] next() throws IOException {
        String text=in.readLine();
        if (text==null) return null;
        line++;
        String[] v=text.split("\t",-1);
        if (v.length!=width) throw bad("Incorrect column count");
        var chr=contigs.get(v[0]);
        start=integer(v[1]);
        end=header.equals(COUNTS) ? start : integer(v[2]);
        if (chr==null || start<1 || end<start || end>chr.size() || chr.rank()<rank || chr.rank()==rank && start<=last)
            throw bad("Unknown contig, invalid interval, overlap or out-of-order record");
        last=end;
        rank=chr.rank();
        if (header.equals(COUNTS)) {
            if ((long)integer(v[2])+integer(v[3])>Integer.MAX_VALUE) throw bad("Total count overflow");
            if (v[4].length()!=1 || v[5].length()!=1 || !"ACGTN".contains(v[4]) || !"ACGTN".contains(v[5]))
                throw bad("Expected one nucleotide per allele");
        }
        if (header.equals(RATIOS)) value(v[3],false);
        return v;
    }

    void match(Map<String,Contig> expected,String name) throws IOException {
        if (!contigs.equals(expected)) throw bad("Sequence dictionaries differ. Check build, order and contig lengths");
        if (name!=null && !name.equals(sample)) throw bad("Tumor sample name differs");
    }

    static Summary validate(Path ratios,Path tumor,Path normal,List<String> warnings,
                            Map<String,Object> manifest) throws IOException {
        try (var cr=new GatkCopyTable(ratios,RATIOS)) {
            int count=0;
            while (cr.next()!=null) count++;
            if (count==0) throw cr.bad("No denoised ratios");
            manifest.put("input_intervals",count);
            if (tumor!=null) try (var t=new GatkCopyTable(tumor,COUNTS);
                                  var n=normal==null ? null : new GatkCopyTable(normal,COUNTS)) {
                t.match(cr.contigs,cr.sample);
                if (n!=null) {
                    n.match(cr.contigs,null);
                    if (n.sample.equals(t.sample)) throw n.bad("Use a distinct matched-normal sample ID");
                }
                int sites=0,different=0;
                for (String[] v;(v=t.next())!=null;) {
                    sites++;
                    if (n==null) continue;
                    String[] a=n.next();
                    if (a==null || !a[0].equals(v[0]) || t.start!=n.start || !a[4].equals(v[4]))
                        throw t.bad("Normal and tumor must agree in site order, coordinate and reference allele");
                    if (!a[5].equals(v[5])) different++;
                }
                if (sites==0 || n!=null && n.next()!=null) throw t.bad("Empty or unmatched allelic count sites");
                manifest.put("input_count_sites",sites);
                manifest.put("different_observed_alt",different);
                if (different>0) warnings.add(different+" sites have different observed alternate bases. "+
                        "Check pileups and pairing. The original count files are passed unchanged.");
            }
            return new Summary(cr.sample,cr.contigs,count);
        }
    }

    static List<Segment> segments(Path path,Path model,Summary source,List<String> metadata) throws IOException {
        var records=new ArrayList<Segment>();
        long total=0;
        try (var s=new GatkCopyTable(path,SEGMENTS);
             var m=model==null ? null : new GatkCopyTable(model,MODEL)) {
            if (source!=null) s.match(source.contigs(),source.sample());
            if (m!=null) m.match(s.contigs,s.sample);
            metadata.addAll(s.metadata);
            for (String[] v;(v=s.next())!=null;) {
                int n=s.integer(v[3]);
                total+=n;
                double mean=s.value(v[4],n==0);
                if (n>0 && (!Double.isFinite(Math.pow(2,mean)) || Math.pow(2,mean)==0))
                    throw s.bad("Mean outside representable linear copy-ratio range");
                String[] z=null;
                if (m!=null) {
                    z=m.next();
                    if (z==null || !v[0].equals(z[0]) || s.start!=m.start || s.end!=m.end || n!=m.integer(z[3]))
                        throw s.bad("Final model and copy-ratio segment axes differ");
                    int a=m.integer(z[4]);
                    m.quantiles(z,5,n,false);
                    m.quantiles(z,8,a,true);
                }
                records.add(new Segment(v[0],s.start,s.end,n,mean,z));
            }
            if (records.isEmpty() || m!=null && m.next()!=null || source!=null && total!=source.intervals())
                throw s.bad("Empty segments, unexpected model rows or incomplete copy-ratio coverage");
        }
        return records;
    }

    void quantiles(String[] v,int offset,int count,boolean fraction) throws IOException {
        double previous=Double.NEGATIVE_INFINITY;
        for (int i=offset;i<offset+3;i++) {
            double x=value(v[i],count==0);
            if (x<previous || fraction && (x<0 || x>.5)) throw bad("Invalid model quantile");
            previous=x;
        }
    }

    @Override public void close() throws IOException {in.close();}
}
