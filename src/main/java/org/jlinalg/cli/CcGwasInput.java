/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import jdistlib.Normal;

/** Sort one cohort by marker ID on disk. Apply effective-N and duplicated-ID QC before estimating effects. */
final class CcGwasInput implements AutoCloseable {
    private static final String[] REQUIRED={"SNP","CHR","BP","EA","NEA","FRQ","OR","P","Neff"};
    private static final Pattern WS=Pattern.compile("\\s+"), TAB=Pattern.compile("\\t");
    record Row(String id,int chr,int bp,String ea,String nea,double f,double odds,double p,double n,double logSe) {
        double z() { return Double.isNaN(logSe) ? -Normal.quantile(p/2,0,1,true,false)*Math.signum(odds-1) : Math.log(odds)/logSe; }
    }
    private static class Codec implements SortingCollection.Codec<Row> {
        DataInputStream in;
        DataOutputStream out;
        public void setInputStream(InputStream input){ in=new DataInputStream(input); }
        public void setOutputStream(OutputStream output){ out=new DataOutputStream(output); }
        public Codec clone(){return new Codec();}
        public Row decode(){
            try {
                if (in.read()<0) return null;
                return new Row(in.readUTF(),in.readInt(),in.readInt(),in.readUTF(),in.readUTF(),in.readDouble(),in.readDouble(),in.readDouble(),in.readDouble(),in.readDouble());
            } catch(IOException e){throw new UncheckedIOException(e);}
        }
        public void encode(Row r){
            try {
                out.writeByte(1); out.writeUTF(r.id); out.writeInt(r.chr); out.writeInt(r.bp);
                out.writeUTF(r.ea); out.writeUTF(r.nea); out.writeDouble(r.f); out.writeDouble(r.odds);
                out.writeDouble(r.p); out.writeDouble(r.n); out.writeDouble(r.logSe);
            } catch(IOException e){throw new UncheckedIOException(e);}
        }
    }
    private final SortingCollection<Row> sorted;
    private final String label;
    final Map<String,Long> counts=new LinkedHashMap<>();
    private CloseableIterator<Row> rows;
    private Row pending;
    private double maxN=0;
    private double[] ratios=new double[1024];
    private int ratioCount;
    private CcGwasInput(String label, Path work) {
        this.label=label;
        sorted=SortingCollection.newInstance(Row.class,new Codec(),Comparator.comparing(Row::id),60000,work);
        for(String key:List.of("input","missing","frequency","low_Neff","duplicate","odds","tiny_P_without_SE","retained")) counts.put(key,0L);
    }
    private void add(String key,long n){counts.merge(key,n,Long::sum);}
    static CcGwasInput open(String label,Path path,Path work) throws IOException {
        CcGwasInput cohort=new CcGwasInput(label,work);
        try {
            cohort.read(path);
            cohort.sorted.doneAdding();
            cohort.rows=cohort.sorted.iterator();
            cohort.pending=cohort.nextByN();
            return cohort;
        } catch (IOException | RuntimeException ex) {cohort.close();throw ex;}
    }
    private void read(Path path) throws IOException {
        try(var br=FollowupSupport.textReader(path)) {
            String first=br.readLine();
            if(first==null) throw new IOException("Empty "+label+" case-control table");
            boolean tab=first.contains("\t");
            var split=tab?TAB:WS;
            String[] header=split.split(first.strip(),-1);
            Map<String,Integer> indices=new HashMap<>();
            for(int i=0;i<header.length;i++) if(header[i].isEmpty() || indices.put(header[i],i)!=null) throw new IOException("Blank or duplicate header in "+label);
            int[] cols=new int[indices.containsKey("SE")?10:9];
            for(int i=0;i<cols.length;i++) {
                String name=i==9?"SE":REQUIRED[i];
                if (!indices.containsKey(name)) throw new IOException("Missing "+label+" column "+name);
                cols[i]=indices.get(name);
            }
            for(String line;(line=br.readLine())!=null;) {
                if(line.isBlank()) continue;
                add("input",1);
                String[] values=split.split(tab?line:line.strip(),-1);
                if(values.length!=header.length) throw new IOException(label+" row "+counts.get("input")+" has inconsistent width");
                boolean missing=false;
                for(int col:cols) if(isMissing(values[col])) {missing=true;break;}
                if(missing){add("missing",1);continue;}
                try {
                    double f=Double.parseDouble(values[cols[5]]);
                    double odds=Double.parseDouble(values[cols[6]]), p=Double.parseDouble(values[cols[7]]);
                    double n=Double.parseDouble(values[cols[8]]), se=cols.length==10?Double.parseDouble(values[cols[9]]):Double.NaN;
                    if(!(f>=0 && f<=1 && odds>0 && Double.isFinite(odds) && p>=0 && p<=1 && n>0 && Double.isFinite(n))
                            || (cols.length==10 && !(se>0 && Double.isFinite(se)))) throw new IllegalArgumentException();
                    if(f<=.01 || f>=.99){add("frequency",1);continue;}
                    int chr=Integer.parseInt(values[cols[1]]), bp=Integer.parseInt(values[cols[2]]);
                    if(chr<1 || chr>22 || bp<1) throw new IllegalArgumentException();
                    String ea=allele(values[cols[3]]), nea=allele(values[cols[4]]);
                    if(ea.equals(nea)) throw new IllegalArgumentException();
                    maxN=Math.max(maxN,n);
                    sorted.add(new Row(values[cols[0]],chr,bp,ea,nea,f,odds,p,n,se));
                } catch (IllegalArgumentException e) {throw new IOException(label+" marker "+values[cols[0]]+": require autosome 1–22, positive base position, distinct alleles and valid finite FRQ/OR/P/Neff/SE");}
            }
        }
    }
    static boolean isMissing(String s){return s.isEmpty() || s.equals("NA") || s.equals("NaN");}
    static String allele(String s){return switch(s){case "A"->"A";case "C"->"C";case "G"->"G";case "T"->"T";default->s;};}
    private Row nextByN(){
        while(rows.hasNext()) {
            Row r=rows.next();
            if(r.n>=(2.0/3)*maxN) return r;
            add("low_Neff",1);
        }
        return null;
    }
    Row next() throws IOException {
        while(pending!=null) {
            Row r=pending;
            int same=0;
            do {same++;pending=nextByN();} while(pending!=null && pending.id.equals(r.id));
            if(same>1){add("duplicate",same);continue;}
            if(r.odds<.5 || r.odds>2){add("odds",1);continue;}
            if(Double.isNaN(r.logSe) && r.p<1e-309){add("tiny_P_without_SE",1);continue;}
            if(!Double.isFinite(r.z())) throw new IOException("Nonfinite case-control z for "+r.id);
            if(r.odds<.99 || r.odds>1.01){
                if(ratioCount==ratios.length) ratios=Arrays.copyOf(ratios,ratioCount*2);
                ratios[ratioCount++]=r.z()/Math.sqrt(r.n)/CcGwasModel.viaOdds(r.odds,r.f);
            }
            add("retained",1);return r;
        }
        return null;
    }
    double calibration() throws IOException {
        if(ratioCount==0) throw new IOException(label+" has no retained OR <0.99 or >1.01 for the required effect-scale calibration");
        Arrays.sort(ratios,0,ratioCount);
        double median=(ratios[(ratioCount-1)/2]+ratios[ratioCount/2])*.5;
        ratios=new double[0];
        if(!(median>=.9 && median<=1.1)) throw new IOException(label+" median beta(Neff)/beta(OR)="+median+" outside [0.9,1.1]. Check effective N, balanced frequency and log-OR uncertainty");
        return median;
    }
    public void close(){if(rows!=null)rows.close();sorted.cleanup();}
}
