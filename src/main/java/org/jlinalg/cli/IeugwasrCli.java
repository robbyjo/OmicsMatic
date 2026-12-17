/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Local LD on human reference panels. No network calls or cohort uploads. */
final class IeugwasrCli {
    private IeugwasrCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("-h","--help","help").contains(args[0])) {
            out.println("""
                    ieugwasr matrix --input ids.tsv --bfile PREFIX --out NEW [--labels alleles|id]
                    A single rsid column selects diploid autosomal variants. Supply a matching
                    PLINK 1 SNP-major BED/BIM/FAM trio. Java computes signed founder correlations
                    in BIM order with pairwise missing calls excluded. No R or PLINK required.
                    Matrix values are not clumping statistics. Review requests.tsv and WARNINGS.md.
                    SKIP3 missing prerequisite. FAIL2 invalid input. See docs/literature/ieugwasr.md.
                    """);
            return IeuClump.run(new String[]{"--help"},out,err);
        }
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (args[0].equals("clump")) return IeuClump.run(tail,out,err);
        try {
            if (!args[0].equals("matrix")) throw new IllegalArgumentException("Choose matrix or clump");
            if (tail.length==1 && tail[0].equals("--help")) return run(new String[0],out,err);
            var opt=FollowupSupport.options(tail,Set.of("input","bfile","out","labels"));
            return VariantScoreAnalysis.execute("ieugwasr","matrix",opt,out,err,
                    (dir,m,w)->matrix(opt,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See ieugwasr --help.");
            return 2;
        }
    }

    private static String required(Map<String,String> opt,String key) throws IOException {
        String value=opt.get(key);
        if (value==null || value.isBlank()) throw new IOException("Supply --"+key);
        return value;
    }

    private static String[] fields(String line,String file,int row) throws IOException {
        String[] a=line.strip().split("\\s+");
        if (a.length!=6) throw new IOException("Expected 6 fields on "+file+" line "+row);
        return a;
    }

    private record Variant(int index,String id,String a1,String a2,String label) { }

    private static void matrix(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        String prefix=required(opt,"bfile");
        String labels=opt.getOrDefault("labels","alleles");
        if (!Set.of("id","alleles").contains(labels)) throw new IOException("Use --labels alleles or id");
        Map<String,Integer> requests=new LinkedHashMap<>();
        try (var in=Files.newBufferedReader(Path.of(required(opt,"input")))) {
            if (!"rsid".equals(in.readLine())) throw new IOException("Expected single rsid header");
            for (String s;(s=in.readLine())!=null;) {
                if (s.isBlank() || s.equals(".") || s.chars().anyMatch(Character::isWhitespace))
                    throw new IOException("Use one nonmissing variant ID per line");
                requests.merge(s,1,Integer::sum);
            }
        }
        if (requests.isEmpty()) throw new IOException("Supply at least one rsid");
        var founders=new BitSet();
        var people=new HashSet<String>();
        int samples=0;
        try (var in=Files.newBufferedReader(Path.of(prefix+".fam"))) {
            for (String s;(s=in.readLine())!=null;) {
                var a=fields(s,"FAM",++samples);
                if (!people.add(a[0]+"\t"+a[1])) throw new IOException("Duplicate FID/IID on FAM line "+samples);
                if (a[2].equals("0") && a[3].equals("0")) founders.set(samples-1);
            }
        }
        int n=founders.cardinality();
        if (n<2) throw new IOException("Need at least two founders with both parents coded 0");
        var variants=new ArrayList<Variant>();
        var present=new HashSet<String>();
        var seenLabels=new HashSet<String>();
        int rows=0;
        try (var in=Files.newBufferedReader(Path.of(prefix+".bim"))) {
            for (String s;(s=in.readLine())!=null;) {
                var a=fields(s,"BIM",++rows);
                if (!requests.containsKey(a[1])) continue;
                if (!a[0].matches("[1-9]|1[0-9]|2[0-2]")) throw new IOException("Limit matrix to autosomes 1–22. Check BIM line "+rows);
                String key=labels.equals("alleles")?a[1]+"_"+a[4]+"_"+a[5]:a[1];
                if (!present.add(a[1]) || !seenLabels.add(key)) throw new IOException("Ambiguous BIM variant or label "+key);
                variants.add(new Variant(rows-1,a[1],a[4],a[5],key));
            }
        }
        if (variants.isEmpty()) throw new IOException("No requested IDs in this BIM. Check build and ID conventions");
        int absent=requests.size()-present.size();
        if (absent>0) w.add(absent+" distinct IDs absent from BIM. Check requests.tsv and assembly before using the matrix.");
        if (requests.values().stream().anyMatch(k->k>1)) w.add("Repeated requests collapsed to one BIM entry. Check requests.tsv.");
        int stride=(samples-1)/4+1, blocks=(n-1)/64+1;
        var calls=new ArrayList<Calls>();
        try (var bed=java.nio.channels.FileChannel.open(Path.of(prefix+".bed"))) {
            var header=java.nio.ByteBuffer.allocate(3);
            if (bed.size()!=3L+(long)rows*stride || bed.read(header)!=3 ||
                    !Arrays.equals(header.array(),new byte[]{108,27,1}))
                throw new IOException("Expected SNP-major PLINK 1 BED of matching size. Check BED, BIM and FAM");
            if (24L*blocks*variants.size() > Runtime.getRuntime().maxMemory()/2)
                throw new IOException("Reduce the requested variant set or increase the Java heap for founder genotypes");
            var packed=java.nio.ByteBuffer.allocate(stride);
            for (var v:variants) {
                bed.position(3L+(long)v.index*stride);
                packed.clear();
                while (packed.hasRemaining()) if (bed.read(packed)<0) throw new EOFException("Truncated BED");
                calls.add(decode(packed.array(),founders,blocks));
            }
        }
        try (var writer=Files.newBufferedWriter(dir.resolve("requests.tsv"))) {
            writer.write("rsid\trequests\tin_matrix\n");
            for (var r:requests.entrySet()) writer.write(r.getKey()+"\t"+r.getValue()+"\t"+present.contains(r.getKey())+"\n");
        }
        try (var writer=Files.newBufferedWriter(dir.resolve("variants.tsv"))) {
            writer.write("rsid\tA1\tA2\tlabel\tcalled_founders\n");
            for (int i=0;i<variants.size();i++) {
                var v=variants.get(i);
                writer.write(v.id+"\t"+v.a1+"\t"+v.a2+"\t"+v.label+"\t"+calls.get(i).count()+"\n");
            }
        }
        long undefined=0;
        try (var writer=Files.newBufferedWriter(dir.resolve("matrix.tsv"))) {
            writer.write("variant");
            for (var v:variants) writer.write("\t"+v.label);
            writer.newLine();
            for (int i=0;i<calls.size();i++) {
                writer.write(variants.get(i).label);
                for (var y:calls) {
                    double r=correlation(calls.get(i),y);
                    if (Double.isNaN(r)) undefined++;
                    writer.write('\t');
                    writer.write(Double.toString(r));
                }
                writer.newLine();
            }
        }
        if (undefined>0) w.add(undefined+" undefined matrix entries. Check missing calls and fixed alleles. Do not replace NaN with zero.");
        w.add("Matrix follows BIM order with IDs and alleles preserved literally. Align effect alleles before using signed r. Clumping uses a different estimator.");
        m.put("founders",n); m.put("samples",samples); m.put("variants",variants.size());
        m.put("undefined_entries",undefined); m.put("missing_ids",absent); m.put("labels",labels);
    }

    private record Calls(long[] valid,long[] one,long[] two) {
        int count() { int n=0; for (long b:valid) n+=Long.bitCount(b); return n; }
    }

    // Pack founder A1 dosage indicators. SNP-major 00, 01, 10, 11 encode 2, missing, 1, 0.
    private static Calls decode(byte[] packed,BitSet founders,int blocks) {
        Calls x=new Calls(new long[blocks],new long[blocks],new long[blocks]);
        int offset=0;
        for (int i=founders.nextSetBit(0);i>=0;i=founders.nextSetBit(i+1)) {
            int code=(packed[i/4] >>> (2*(i%4))) & 3;
            int word=offset/64;
            long bit=1L<<(offset++%64);
            if (code!=1) x.valid[word]|=bit;
            if (code==2) x.one[word]|=bit;
            if (code==0) x.two[word]|=bit;
        }
        return x;
    }

    private static double correlation(Calls x,Calls y) {
        double n=0,sx=0,sy=0,xx=0,yy=0,xy=0;
        for (int i=0;i<x.valid.length;i++) {
            long both=x.valid[i]&y.valid[i];
            n+=Long.bitCount(both);
            int x1=Long.bitCount(x.one[i]&both), x2=Long.bitCount(x.two[i]&both);
            int y1=Long.bitCount(y.one[i]&both), y2=Long.bitCount(y.two[i]&both);
            sx+=x1+2*x2; sy+=y1+2*y2;
            xx+=x1+4*x2; yy+=y1+4*y2;
            xy+=Long.bitCount(x.one[i]&y.one[i])+4*Long.bitCount(x.two[i]&y.two[i])
                    +2*(Long.bitCount(x.one[i]&y.two[i])+Long.bitCount(x.two[i]&y.one[i]));
        }
        double vx=n*xx-sx*sx,vy=n*yy-sy*sy;
        return vx<=0 || vy<=0 ? Double.NaN : (n*xy-sx*sy)/Math.sqrt(vx*vy);
    }
}
