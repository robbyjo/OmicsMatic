/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Post-fit peak calling and BEDPE formatting from HuMingLab MAPS, revision 0dfac91. */
final class MapsPeaks {
    private static final long GAP = 15000;
    private static final String[] LABELS = {"CountNei","label","NegLog10P","ClusterSize","lab","ClusterType"};
    private static final String[] BED = {"chr1","start1","end1","chr2","start2","end2","count","expected","fdr",
            "ClusterLabel","ClusterSize","ClusterType","ClusterNegLog10P","ClusterSummit"};
    private MapsPeaks() {}

    private record Fit(String chromosome, String type, Path path) {}
    private record Grid(long x,long y) {}
    private static final class Peak {
        final String[] row;
        final long x,y;
        final double count,dist,fdr;
        double p,score;
        int neighbors=1, label, size=1;
        String type;
        Peak(Table table,String[] row) throws IOException {
            this.row=row;
            x=coordinate(table.get(row,"bin1_mid")); y=coordinate(table.get(row,"bin2_mid"));
            count=number(table.get(row,"count")); dist=number(table.get(row,"dist"));
            p=number(table.get(row,"p_val_reg2")); fdr=number(table.get(row,"fdr"));
        }
    }

    /** Original R fit files use whitespace and an unnamed leading row number. Java TSVs have no row names. */
    private static final class Table implements AutoCloseable {
        private static final Pattern SPACE=Pattern.compile("\\s+");
        final BufferedReader reader;
        final Path path;
        final List<String> header;
        final Map<String,Integer> positions=new HashMap<>();
        int line=1;
        Table(Path path) throws IOException {
            this.path=path;
            reader=FollowupSupport.textReader(path);
            try {
                String h=reader.readLine();
                if(h==null || h.isBlank()) throw new IOException("Missing MAPS header in "+path);
                header=List.of(SPACE.split(h.strip()));
                for(int i=0;i<header.size();i++)
                    if(positions.put(header.get(i),i)!=null) throw new IOException("Duplicate MAPS header in "+path);
            } catch(IOException|RuntimeException e) {
                reader.close(); throw e;
            }
        }
        int index(String field) throws IOException {
            Integer i=positions.get(field);
            if(i==null) throw new IOException("Missing MAPS column '"+field+"' in "+path);
            return i;
        }
        String get(String[] row,String field) throws IOException { return row[index(field)]; }
        String[] next() throws IOException {
            String raw;
            while((raw=reader.readLine())!=null) {
                line++;
                if(raw.isBlank()) continue;
                String[] cols=SPACE.split(raw.strip());
                if(cols.length==header.size()+1) return Arrays.copyOfRange(cols,1,cols.length);
                if(cols.length!=header.size()) throw new IOException("Wrong field count in "+path+" at line "+line);
                return cols;
            }
            return null;
        }
        @Override public void close() throws IOException { reader.close(); }
    }

    private static double number(String s) throws IOException {
        return switch(s) {
            case "NA","NaN" -> Double.NaN;
            case "Inf","+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(s); }
                catch(NumberFormatException e) { throw new IOException("Invalid MAPS number: "+s,e); }
            }
        };
    }
    private static long coordinate(String s) throws IOException {
        double d=number(s);
        if(!Double.isFinite(d) || d<0 || d>Long.MAX_VALUE-GAP || d!=Math.rint(d)) throw new IOException("Invalid MAPS bin coordinate: "+s);
        return (long)d;
    }
    private static String text(double d) {
        if(Double.isNaN(d)) return "NA";
        if(Double.isInfinite(d)) return d>0?"Inf":"-Inf";
        if(d>=Long.MIN_VALUE && d<Long.MAX_VALUE && d==(long)d) return Long.toString((long)d);
        return Double.toString(d);
    }
    private static long resolution(Map<String,String> opts) throws IOException {
        long n=coordinate(opts.get("bin-size"));
        if(n==0) throw new IOException("Supply a positive --bin-size in base pairs");
        return n;
    }

    private static List<Fit> manifest(Path file) throws IOException {
        List<Fit> all=new ArrayList<>();
        Map<String,Set<String>> seen=new LinkedHashMap<>();
        Set<Path> files=new HashSet<>();
        Path parent=file.toAbsolutePath().getParent();
        try(var source=new OmniPathTable(file)) {
            int c=source.column("chromosome"), t=source.column("set"), p=source.column("path");
            String[] values;
            while((values=source.next())!=null) {
                String chr=values[c], set=values[t].toUpperCase(Locale.ROOT);
                if(chr.isBlank() || !Set.of("AND","XOR").contains(set) || values[p].isBlank())
                    throw new IOException("Each fit manifest row needs a chromosome, AND or XOR, and a file path");
                if(!seen.computeIfAbsent(chr,k->new HashSet<>()).add(set))
                    throw new IOException("Duplicate fit for "+chr+" "+set);
                Path resolved=parent.resolve(values[p]).normalize();
                if(!files.add(resolved)) throw new IOException("A MAPS fit is repeated: "+resolved);
                all.add(new Fit(chr,set,resolved));
            }
        }
        if(seen.isEmpty() || seen.values().stream().anyMatch(x->x.size()!=2)) throw new IOException("Supply one AND and one XOR fit for every chromosome");
        // The R program first appends all AND rows in chromosome order, then all XOR rows in that same order.
        Map<String,Integer> order=new HashMap<>();
        for(String chr:seen.keySet()) order.put(chr,order.size());
        all.sort(Comparator.comparing(Fit::type).thenComparingInt(f->order.get(f.chromosome)));
        return all;
    }
    static List<Path> inputs(Path file) throws IOException { return manifest(file).stream().map(Fit::path).toList(); }

    static Map<String,Object> write(Map<String,String> opts,Path out) throws IOException {
        List<Fit> fits=manifest(Path.of(opts.get("fits")));
        long bin=resolution(opts);
        Map<String,List<Peak>> chroms=new LinkedHashMap<>();
        List<Peak> and=new ArrayList<>(), xor=new ArrayList<>();
        List<String> header=null;
        int pIndex=-1;
        long fitted=0;
        for(Fit fit:fits) {
            try(Table t=new Table(fit.path)) {
                if(header==null) header=t.header;
                if(!header.equals(t.header)) throw new IOException("Inconsistent original MAPS fit columns in "+fit.path);
                for(String field:List.of("bin1_mid","bin2_mid","count","dist","chr","expected2","ratio2","p_val_reg2","fdr")) t.index(field);
                int count=t.index("count"), ratio=t.index("ratio2"), q=t.index("fdr"), chr=t.index("chr");
                pIndex=t.index("p_val_reg2");
                String[] row;
                while((row=t.next())!=null) {
                    fitted++;
                    if(!row[chr].equals(fit.chromosome)) throw new IOException("Fit chromosome disagrees with the manifest: "+fit.path);
                    if(!(number(row[count])>=12 && number(row[ratio])>=2 && -Math.log10(number(row[q]))>2)) continue;
                    Peak peak=new Peak(t,row);
                    (fit.type.equals("AND")?and:xor).add(peak);
                    chroms.computeIfAbsent(fit.chromosome,k->new ArrayList<>()).add(peak);
                }
            }
        }
        if(chroms.isEmpty()) {
            String warning="MAPS found zero bin pairs with count >=12, ratio >=2 and -log10(FDR)>2. The original run ends before peak and BEDPE tables. Check the fitted contacts and assay coverage.";
            return Map.of("fitted_rows",fitted,"peaks",0,"clusters",0,"singletons",0L,"bedpe_rows",0L,"warnings",List.of(warning));
        }
        List<Peak> output=new ArrayList<>();
        List<Double> scores=new ArrayList<>();
        // R retains the original fitted p-values for each set's summary before changing exact zeros in the labeled copy.
        List<String> andSummary=summary(and,bin), xorSummary=summary(xor,bin);
        for(List<Peak> group:chroms.values()) label(group,output,scores,pIndex);
        if(scores.isEmpty()) throw new IOException("All passing MAPS contacts are singletons. The original classifier requires at least one cluster to define its threshold.");
        double[] cutoffs=cutoffs(scores);
        Path peaks=out.resolve("peaks.tsv");
        try(BufferedWriter w=Files.newBufferedWriter(peaks)) {
            w.write(String.join("\t",header)+"\t"+String.join("\t",LABELS)); w.newLine();
            for(int i=0;i<output.size();i++) {
                Peak p=output.get(i);
                p.type=p.label==0?"Singleton":p.score<cutoffs[i%cutoffs.length]?"SharpPeak":"BroadPeak";
                String chromosome=p.row[header.indexOf("chr")];
                w.write(String.join("\t",p.row)+"\t"+p.neighbors+"\t"+p.label+"\t"+text(p.score)+"\t"+p.size+"\t"+chromosome+"_"+p.label+"\t"+p.type); w.newLine();
            }
        }
        long singletons=output.stream().filter(p->p.label==0).count();
        List<String> sums=new ArrayList<>(List.of("1","2",text((double)singletons/(singletons+scores.size()))));
        sums.addAll(andSummary); sums.addAll(xorSummary); sums.addAll(summary(output,bin));
        try(BufferedWriter w=Files.newBufferedWriter(out.resolve("summary.tsv"))) {
            List<String> columns=new ArrayList<>(List.of("run","log10_fdr_cutoff","singleton_fraction"));
            for(String prefix:List.of("AND_","XOR_",""))
                for(String s:List.of("size","mean_dist","median_dist","min_count","max_pval","max_fdr")) columns.add(prefix+s);
            w.write(String.join("\t",columns)); w.newLine(); w.write(String.join("\t",sums)); w.newLine();
        }
        long finalRows=bedpe(peaks,bin,out.resolve("sig3Dinteractions.bedpe"));
        return Map.of("fitted_rows",fitted,"peaks",output.size(),"clusters",scores.size(),"singletons",singletons,"bedpe_rows",finalRows);
    }

    private static List<String> summary(List<Peak> rows,long bin) {
        double[] d=rows.stream().mapToDouble(p->p.dist).sorted().toArray();
        double median=d.length==0?Double.NaN:(d[d.length/2]+d[(d.length-1)/2])/2;
        return List.of(Integer.toString(rows.size()),text(Arrays.stream(d).average().orElse(Double.NaN)*bin),text(median*bin),
                text(rows.stream().mapToDouble(p->p.count).min().orElse(Double.POSITIVE_INFINITY)),
                text(rows.stream().mapToDouble(p->p.p).max().orElse(Double.NEGATIVE_INFINITY)),
                text(rows.stream().mapToDouble(p->p.fdr).max().orElse(Double.NEGATIVE_INFINITY)));
    }

    private static int root(int[] parent,int i) {
        while(i!=parent[i]) {parent[i]=parent[parent[i]]; i=parent[i];}
        return i;
    }

    private static void label(List<Peak> rows,List<Peak> ordered,List<Double> scores,int pIndex) {
        // Square cells of width GAP+1 bound the candidate neighborhood to nine grid cells.
        Map<Grid,List<Integer>> boxes=new HashMap<>();
        int[] parent=new int[rows.size()];
        double min=rows.stream().mapToDouble(p->p.p==0?1111111:p.p).min().orElseThrow();
        for(int i=0;i<rows.size();i++) {
            Peak p=rows.get(i);
            if(p.p==0 || p.p==1111111) {p.p=min; p.row[pIndex]=text(min);}
            parent[i]=i;
            long gx=p.x/(GAP+1), gy=p.y/(GAP+1);
            for(long a=gx-1;a<=gx+1;a++) for(long b=gy-1;b<=gy+1;b++) {
                List<Integer> list=boxes.get(new Grid(a,b));
                if(list==null) continue;
                for(int j:list) {
                    Peak q=rows.get(j);
                    if(Math.abs(p.x-q.x)<=GAP && Math.abs(p.y-q.y)<=GAP) {
                        p.neighbors++;q.neighbors++;
                        int u=root(parent,i),v=root(parent,j);
                        parent[Math.max(u,v)]=Math.min(u,v);
                    }
                }
            }
            boxes.computeIfAbsent(new Grid(gx,gy),k->new ArrayList<>()).add(i);
        }
        Map<Integer,Integer> labels=new LinkedHashMap<>();
        List<DoubleSummaryStatistics> sums=new ArrayList<>();
        for(int i=0;i<rows.size();i++) {
            Peak p=rows.get(i);
            if(p.neighbors==1) {p.score=-Math.log10(p.p); ordered.add(p); continue;}
            int r=root(parent,i);
            Integer label=labels.get(r);
            if(label==null) {label=labels.size()+1; labels.put(r,label); sums.add(new DoubleSummaryStatistics());}
            p.label=label;
            sums.get(label-1).accept(-Math.log10(p.p));
        }
        for(Peak p:rows) if(p.label!=0) {
            var stats=sums.get(p.label-1);
            p.score=stats.getSum(); p.size=Math.toIntExact(stats.getCount()); ordered.add(p);
        }
        for(var stats:sums) scores.add(stats.getSum());
    }

    // Keep every source minimum. R recycles the vector of thresholds when the rotated curve has exact ties.
    private static double[] cutoffs(List<Double> scores) throws IOException {
        double[] sorted=scores.stream().mapToDouble(x->x).sorted().toArray(), delta=new double[scores.size()];
        double min=Double.POSITIVE_INFINITY, max=sorted[sorted.length-1], slope=1/Math.sqrt(2);
        for(int i=0;i<sorted.length;i++) {
            delta[i]=-slope*((i+1.0)/sorted.length)+slope*(sorted[i]/max);
            min=Math.min(min,delta[i]);
        }
        List<Double> minima=new ArrayList<>();
        for(int i=0;i<sorted.length;i++) if(delta[i]==min) minima.add(sorted[i]);
        if(minima.isEmpty()) throw new IOException("The original MAPS cluster classification has an undefined normalized rank or score. Check fitted P-values.");
        return minima.stream().mapToDouble(x->x).toArray();
    }

    static Map<String,Object> format(Map<String,String> opts,Path out) throws IOException {
        return Map.of("bedpe_rows",bedpe(Path.of(opts.get("peaks")),resolution(opts),out.resolve("sig3Dinteractions.bedpe")));
    }

    private static long bedpe(Path peaks,long bin,Path dest) throws IOException {
        // Two streaming scans avoid retaining a second copy of wide fitted data solely to calculate cluster summits.
        Map<String,Double> minima=new HashMap<>();
        try(Table t=new Table(peaks)) {
            for(String s:List.of("chr","bin1_mid","bin2_mid","count","expected2","fdr","lab","ClusterSize","ClusterType","NegLog10P")) t.index(s);
            String[] row;
            while((row=t.next())!=null) {
                double q=number(t.get(row,"fdr"));
                if(!t.get(row,"ClusterType").equals("Singleton") || q<1e-4) minima.merge(t.get(row,"lab"),q,Math::min);
            }
        }
        long n=0, singles=0;
        try(Table t=new Table(peaks); BufferedWriter w=Files.newBufferedWriter(dest)) {
            w.write(String.join("\t",BED)); w.newLine();
            String[] row;
            while((row=t.next())!=null) {
                String type=t.get(row,"ClusterType"), lab=t.get(row,"lab");
                double q=number(t.get(row,"fdr"));
                boolean singleton=type.equals("Singleton");
                if(singleton && !(q<1e-4)) continue;
                double min=minima.get(lab);
                String summit=singleton?"1":Double.isNaN(min)?"NA":q==min?"1":"0";
                if(singleton) lab+=++singles;
                long x=coordinate(t.get(row,"bin1_mid")),y=coordinate(t.get(row,"bin2_mid"));
                String chrom=t.get(row,"chr");
                w.write(String.join("\t",chrom,Long.toString(x),Long.toString(Math.addExact(x,bin)),chrom,Long.toString(y),
                        Long.toString(Math.addExact(y,bin)),t.get(row,"count"),t.get(row,"expected2"),t.get(row,"fdr"),
                        lab,t.get(row,"ClusterSize"),type,t.get(row,"NegLog10P"),summit)); w.newLine();n++;
            }
        }
        return n;
    }
}
