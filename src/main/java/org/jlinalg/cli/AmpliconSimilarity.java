/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.Beta;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;

/** Comparison of structural-variant graphs from human focal DNA amplifications, release 0.4.11. */
final class AmpliconSimilarity {
    static final String HELP = """
            ampliconclassifier similarity --graphs MANIFEST.tsv --out NEW
              Supply --low-complexity BED --conserved BED for the graph assembly, or --no-lc-filter true.
              The manifest has two columns, amplicon and graph (paths relative to the manifest or absolute).
              Compare AA graphs on one human assembly, with matching chromosome names. Plain/gzip input.
              Optional --min-cn X (default 4.5); --background FILE can restore the exact bundled distribution.
              Outputs similarity.tsv (19 stock columns), pairs.tsv (all decisions) and graphs.tsv (input counts).
            """;
    static final String HEADER = "Amp1\tAmp2\tSimilarityScore\tSimScorePercentile\tSimScorePvalue\tAsymmetricScore1\tAsymmetricScore2\tGenomicSegmentScore1\tGenomicSegmentScore2\tBreakpointScore1\tBreakpointScore2\tJaccardGenomicSegment\tJaccardBreakpoint\tNumSharedBPs\tAmp1NumBPs\tAmp2NumBPs\tAmpOverlapLen\tAmp1AmpLen\tAmp2AmpLen";
    private static final String BG_SHA = "c72be685b7d62d5c18d223c34eb3e96c4620ca1258604c8bf3b8cd2f7fcd93b6";
    private static final String BG_PATH = "/org/jlinalg/ampliconclassifier/sorted_background_scores.txt";
    private static final Set<String> OPTIONS=Set.of("graphs","out","low-complexity","conserved","no-lc-filter","background","min-cn");
    private AmpliconSimilarity() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if(Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            Map<String,String> opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ampliconclassifier","similarity",opts,out,err,
                    (dir,manifest,warnings)->compare(opts,dir,manifest));
        } catch(IllegalArgumentException e){err.println("FAIL2. "+e.getMessage());return 2;}
    }
    private record Segment(String chrom,long start,long end,double copies) {}
    private record End(String chrom,long pos) implements Comparable<End> {
        public int compareTo(End other) {int c=chrom.compareTo(other.chrom);return c!=0?c:Long.compare(pos,other.pos);}
    }
    private record Junction(End first,End second) {
        static Junction sorted(End a,End b){return a.compareTo(b)<=0?new Junction(a,b):new Junction(b,a);}
        boolean near(Junction other){
            return first.chrom.equals(other.first.chrom) && second.chrom.equals(other.second.chrom)
                    && Math.abs(first.pos-other.first.pos)+Math.abs(second.pos-other.second.pos)<250;
        }
    }
    private record Graph(String id,Path path,Set<Segment> segments,List<Junction> junctions,long length,int rawSegments,int rawJunctions) {}
    private record Score(String first,String second,double sym,Object[] values) {}

    /** Merged half-open intervals for mask lookups and sequence coverage seen so far. */
    private static final class RegionIndex {
        private final Map<String,NavigableMap<Long,Long>> spans=new HashMap<>();
        boolean overlaps(String chrom,long start,long end){
            var list=spans.get(chrom);if(list==null)return false;
            var prev=list.lowerEntry(end);return prev!=null && prev.getValue()>start;
        }
        void add(String chrom,long start,long end){
            var list=spans.computeIfAbsent(chrom,k->new TreeMap<>());
            var prev=list.floorEntry(start);
            if(prev!=null && prev.getValue()>=start){start=prev.getKey();end=Math.max(end,prev.getValue());list.remove(start);}
            var next=list.ceilingEntry(start);
            while(next!=null && next.getKey()<=end){end=Math.max(end,next.getValue());list.remove(next.getKey());next=list.ceilingEntry(start);}
            list.put(start,end);
        }
    }
    private static long coordinate(String text)throws IOException {
        try {long n=Long.parseLong(text);if(n>=0 && n<=Integer.MAX_VALUE)return n;}
        catch(NumberFormatException ignored) {}
        throw new IOException("Invalid human genomic coordinate "+text);
    }
    private static End endpoint(String part)throws IOException {
        int colon=part.lastIndexOf(':');int last=part.length()-1;
        if(colon<1 || colon>=last-1 || "+-".indexOf(part.charAt(last))<0)throw new IOException("Invalid oriented AA endpoint "+part);
        String chr=part.substring(0,colon);
        if(!chr.matches("(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)"))throw new IOException("Expected a primary human chromosome, found "+chr);
        return new End(chr,coordinate(part.substring(colon+1,last)));
    }
    private static double copyNumber(String text)throws IOException{
        try{double v=Double.parseDouble(text);if(Double.isFinite(v) && v>=0)return v==0?0:v;}
        catch(NumberFormatException ignored){}
        throw new IOException("Invalid copy number "+text);
    }
    private static RegionIndex mask(Path file,boolean lowComplexity)throws IOException{
        RegionIndex index=new RegionIndex();
        try(var r=FollowupSupport.textReader(file)){
            for(String line;(line=r.readLine())!=null;){
                if(line.isBlank()||line.startsWith("#"))continue;
                String[] f=line.trim().split("\\s+");if(f.length<3)throw new IOException("Expected BED3 in "+file);
                long a=coordinate(f[1]),b=coordinate(f[2]);if(b<=a)throw new IOException("BED end must exceed start in "+file);
                if(!lowComplexity || b-a>7500)index.add(f[0],a,b);
            }
        }return index;
    }
    private static Graph readGraph(String name,Path path,double cutoff,RegionIndex lc,RegionIndex conserved)throws IOException {
        Set<Segment> segments=new LinkedHashSet<>();
        List<Junction> edges=new ArrayList<>();RegionIndex seen=new RegionIndex();int nSeg=0,nEdge=0,number=0;
        try(var r=FollowupSupport.textReader(path)){
            for(String line;(line=r.readLine())!=null;){
                number++;
                if(line.isBlank()||line.startsWith("#"))continue;
                String[] f=line.strip().split("\\s+");
                if(f[0].equals("sequence")){
                    nSeg++;if(f.length<4)throw new IOException("Incomplete sequence record");
                    End a=endpoint(f[1]),b=endpoint(f[2]);double cn=copyNumber(f[3]);
                    if(!a.chrom.equals(b.chrom)||b.pos<a.pos)throw new IOException("Unordered or trans-chromosomal sequence edge");
                    long end=b.pos+1;
                    if(cn>cutoff && !lc.overlaps(a.chrom,a.pos,end) && !conserved.overlaps(a.chrom,a.pos,end)){
                        segments.add(new Segment(a.chrom,a.pos,end,cn));seen.add(a.chrom,a.pos,end);
                    }
                }else if(f[0].equals("discordant")){
                    nEdge++;if(f.length<3)throw new IOException("Incomplete discordant record");
                    String[] ends=f[1].split("->",-1);if(ends.length!=2)throw new IOException("Invalid AA junction");
                    End a=endpoint(ends[0]),b=endpoint(ends[1]);copyNumber(f[2]);
                    if(lc.overlaps(a.chrom,a.pos,a.pos+1)||lc.overlaps(b.chrom,b.pos,b.pos+1))continue;
                    if(!seen.overlaps(a.chrom,a.pos,a.pos+1)&&!seen.overlaps(b.chrom,b.pos,b.pos+1))continue;
                    if(a.chrom.equals(b.chrom)&&Math.abs(a.pos-b.pos)<2500)continue;
                    edges.add(Junction.sorted(a,b));
                }
            }
        }catch(IOException e){throw new IOException(path+" line "+number+": "+e.getMessage(),e);}
        if(nSeg==0)throw new IOException("No AA sequence records in "+path);
        long length=0;for(Segment s:segments)length=Math.addExact(length,s.end-s.start);
        return new Graph(name,path,segments,edges,length,nSeg,nEdge);
    }
    private static double[] background(Map<String,String> options)throws Exception{
        byte[] bytes;
        if(options.containsKey("background"))bytes=Files.readAllBytes(Path.of(options.get("background")));
        else try(var in=AmpliconSimilarity.class.getResourceAsStream(BG_PATH)){
            if(in==null)throw new IOException("Supply --background with resources/sorted_background_scores.txt from AmpliconClassifier v0.4.11.");
            bytes=in.readAllBytes();
        }
        String sha=HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes));
        if(!sha.equals(BG_SHA))throw new IOException("Background must match AmpliconClassifier v0.4.11 SHA-256 "+BG_SHA);
        return Arrays.stream(new String(bytes,StandardCharsets.UTF_8).strip().split("\\s+")).mapToDouble(Double::parseDouble).toArray();
    }
    static double percentile(double score,double[] ordered){
        int lower=0,upper=ordered.length;
        while(lower<upper){int mid=lower+(upper-lower)/2;if(ordered[mid]<=score)lower=mid+1;else upper=mid;}
        return lower*100.0/ordered.length;
    }
    private static int matches(List<Junction> from,List<Junction> to){
        int matched=0;
        for(Junction edge:from)for(Junction candidate:to)if(edge.near(candidate)){matched++;break;}
        return matched;
    }
    private static Score score(Graph a,Graph b,double[] distribution)throws IOException{
        long overlap=0;
        for(Segment s:a.segments)for(Segment t:b.segments){
            if(!s.chrom.equals(t.chrom))continue;
            overlap=Math.addExact(overlap,Math.max(0,Math.min(s.end,t.end)-Math.max(s.start,t.start)));
        }
        if(overlap==0)return null;
        int shared=matches(a.junctions,b.junctions);
        int count1=a.junctions.size(),count2=b.junctions.size();
        double n1=(double)overlap/a.length,n2=(double)overlap/b.length;
        double b1=(double)shared/count1,b2=(double)matches(b.junctions,a.junctions)/count2;
        double asym1=.25*n1+.75*b1,asym2=.25*n2+.75*b2,sym=(asym1+asym2)/2;
        long union=Math.subtractExact(Math.addExact(a.length,b.length),overlap);
        if(union==0)throw new IOException("Zero genomic Jaccard denominator for "+a.id+" and "+b.id+"; inspect overlapping graph segments.");
        double p=sym>=1?0:1-Beta.cumulative(sym,1.0394200524867749,7.018186407386179,true,false);
        Object[] values={a.id,b.id,sym,percentile(sym,distribution),p,asym1,asym2,n1,n2,b1,b2,
                (double)overlap/union,(double)shared/((long)count1+count2-shared),shared,count1,count2,overlap,a.length,b.length};
        return new Score(a.id,b.id,sym,values);
    }
    private static void row(BufferedWriter out,Object... values)throws IOException{AmpliconArchitectNative.row(out,values);}
    private static void compare(Map<String,String> opts,Path dir,Map<String,Object> manifest)throws Exception{
        Path roster=Path.of(FollowupSupport.required(opts,"graphs")).toAbsolutePath().normalize();
        boolean unmasked=FollowupSupport.bool(opts,"no-lc-filter",false);
        if(unmasked && (opts.containsKey("low-complexity")||opts.containsKey("conserved")))
            throw new IOException("Choose either build-matched BED masks or --no-lc-filter true");
        RegionIndex lc=unmasked?new RegionIndex():mask(Path.of(FollowupSupport.required(opts,"low-complexity")),true);
        RegionIndex conserved=unmasked?new RegionIndex():mask(Path.of(FollowupSupport.required(opts,"conserved")),false);
        double cn=FollowupSupport.number(opts,"min-cn",4.5);
        if(cn<0)throw new IOException("Copy-number cutoff must be nonnegative");
        double[] dist=background(opts);
        List<Graph> graphs=new ArrayList<>();Set<String> names=new HashSet<>();
        try(var r=FollowupSupport.textReader(roster);var g=Files.newBufferedWriter(dir.resolve("graphs.tsv"))){
            if(!"amplicon\tgraph".equals(r.readLine()))throw new IOException("Expected manifest header amplicon<TAB>graph");
            row(g,"amplicon","input_graph","sequence_rows","distinct_passing_segments","passing_segment_bp","discordant_rows","passing_discordant_edges");
            for(String line;(line=r.readLine())!=null;){
                if(line.isBlank())continue;
                String[] f=line.split("\t",-1);
                if(f.length!=2 || f[0].isBlank()||f[1].isBlank()||!names.add(f[0]))throw new IOException("Missing or duplicate manifest ID or malformed graph row");
                Graph graph=readGraph(f[0],roster.getParent().resolve(f[1]).normalize(),cn,lc,conserved);
                graphs.add(graph);row(g,graph.id,f[1],graph.rawSegments,graph.segments.size(),graph.length,graph.rawJunctions,graph.junctions.size());
            }
        }
        if(graphs.size()<2)throw new IOException("Supply at least two graph IDs from the same assembly");
        List<Score> passing=new ArrayList<>();
        try(var cards=Files.newBufferedWriter(dir.resolve("pairs.tsv"))){
            row(cards,"Amp1","Amp2","status","p_lt_0.05");
            for(int i=1;i<graphs.size();i++)for(int j=0;j<i;j++){
                Graph a=graphs.get(i),b=graphs.get(j);
                if(a.junctions.isEmpty()||b.junctions.isEmpty()){row(cards,a.id,b.id,"NO_ELIGIBLE_BREAKPOINT","NA");continue;}
                Score result=score(a,b,dist);
                if(result==null){row(cards,a.id,b.id,"NO_SEGMENT_OVERLAP","NA");continue;}
                passing.add(result);row(cards,a.id,b.id,"SCORED",(double)result.values[4]<.05);
            }
        }
        passing.sort(Comparator.comparingDouble(Score::sym).thenComparing(Score::second).thenComparing(Score::first).reversed());
        try(var output=Files.newBufferedWriter(dir.resolve("similarity.tsv"))){
            output.write(HEADER);output.newLine();for(Score s:passing)row(output,s.values);
        }
        manifest.put("release","0.4.11");manifest.put("graphs",graphs.size());manifest.put("scored_pairs",passing.size());
        manifest.put("options",opts);manifest.put("background_sha256",BG_SHA);manifest.put("background_scores",dist.length);
    }
}
