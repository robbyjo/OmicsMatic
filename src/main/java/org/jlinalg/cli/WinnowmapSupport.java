/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.TextCigarCodec;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.sequence.PafAlignments;

/** Single-alignment, per-read support for retrospective assembly boundaries. */
final class WinnowmapSupport {
    private WinnowmapSupport() {}
    static final String HELP="""
            winnowmap support --alignments MANIFEST.tsv --boundaries BOUNDARIES.tsv --out NEW
              [--min-flank 1] [--min-mapq 0] [--alignments-type primary|all] [--target-sizes FILE]
              Manifest: platform, paf (tab separated; HiFi or ONT; mapped PAF rows require original tp/cg tags).
              Boundaries: id, target, position (0-based interbase). Target sizes: headerless TSV/FAI.
              support.tsv counts alignments and distinct reads spanning both flanks on each supplied platform.
            """;
    private static final Set<String> FLAGS=Set.of("alignments","boundaries","out","min-flank","min-mapq","alignments-type","target-sizes");
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length<2 || Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),FLAGS);
            return VariantScoreAnalysis.execute("winnowmap","support",options,out,err,(dir,m,w)->analyze(options,dir,m,w));
        } catch(Exception e) {err.println("FAIL2. "+e.getMessage()+". See winnowmap support --help.");return 2;}
    }
    private record Boundary(String id,String target,long pos) {}
    private record Input(String platform,Path paf) {}
    private record Key(Boundary boundary,String platform) {}
    private static final int GEOMETRIC=1,ALIGNED=2,UNINTERRUPTED=4,FORWARD=8,REVERSE=16;
    private static final class Counts {
        final Map<String,Integer> reads=new HashMap<>();
        long spanned,aligned,gapFree;
        void observe(String id,int evidence,boolean forward) {
            spanned++;
            if((evidence&ALIGNED)!=0) {aligned++;evidence|=forward?FORWARD:REVERSE;}
            if((evidence&UNINTERRUPTED)!=0) gapFree++;
            reads.merge(id,evidence,(a,b)->a|b);
        }
        long number(int mask){return reads.values().stream().filter(v->(v&mask)!=0).count();}
    }
    private static final class Platform {
        final Set<String> seenTargets=new HashSet<>();
        final Map<String,Long> candidateQueryLengths=new HashMap<>();
        long rows,unmapped,secondary,lowQuality,unknownQuality;
    }
    /** The caller already established that the complete reference window is spanned. */
    static int evidence(List<CigarElement> elements,long start,long left,long right) {
        long pos=start;boolean inserted=false;
        for(var e:elements){
            var op=e.getOperator();
            if(!op.consumesReferenceBases()) {
                if(op.consumesReadBases() && left<pos && pos<right) inserted=true;
                continue;
            }
            long end=pos+e.getLength();
            if(!op.consumesReadBases() && pos<right && end>left) return GEOMETRIC;
            pos=end;
            if(pos>=right) break;
        }
        return GEOMETRIC|ALIGNED|(inserted?0:UNINTERRUPTED);
    }
    private static int firstAtLeast(List<Boundary> sorted,long pos) {
        int lo=0,hi=sorted.size();
        while(lo<hi) {int mid=lo+(hi-lo)/2;if(sorted.get(mid).pos<pos) lo=mid+1;else hi=mid;}
        return lo;
    }
    private static void verifyLength(Map<String,Long> lengths,String name,long length) throws IOException {
        if(name.isBlank() || name.equals("*") || length<=0) throw new IOException("Invalid PAF sequence name or length");
        Long old=lengths.putIfAbsent(name,length);
        if(old!=null && old!=length) throw new IOException("Conflicting sequence length for "+name);
    }
    private static void consume(Input input,Platform platform,Map<String,List<Boundary>> byTarget,Map<String,Long> sizes,
                                boolean fixedSizes,int flank,int minQ,boolean primary,Map<Key,Counts> counters) throws IOException {
        try(var stream=FollowupSupport.textReader(input.paf)) {
            String line;long lineNo=0;
            while((line=stream.readLine())!=null) {
                lineNo++;if(line.isBlank()) continue;
                String[] f=line.split("\t",13);
                try {
                    if(f.length<12 || f[0].isBlank() || f[0].equals("*")) throw new IOException("Expected a named PAF query and 12 columns");
                    long ql=Long.parseLong(f[1]);
                    if(ql<=0) throw new IOException("Invalid PAF query length");
                    platform.rows++;
                    if(f[4].equals("*") || f[5].equals("*")) {
                        if(!Arrays.equals(Arrays.copyOfRange(f,2,12),new String[]{"0","0","*","*","0","0","0","0","0","0"}))
                            throw new IOException("Malformed unmapped PAF sentinel");
                        platform.unmapped++;continue;
                    }
                    long tl=Long.parseLong(f[6]);
                    if(fixedSizes && !sizes.containsKey(f[5])) throw new IOException("Target absent from supplied sizes: "+f[5]);
                    verifyLength(sizes,f[5],tl);
                    var row=PafAlignments.parseWinnowmap(line,Map.of(f[0],ql),sizes,true);
                    if(row.type().equals("unknown")) throw new IOException("Supply aligned Winnowmap PAF with tp:A and cg:Z tags");
                    platform.seenTargets.add(row.target());
                    if(primary && (row.type().equals("S") || row.type().equals("i"))) {platform.secondary++;continue;}
                    if(row.mapq()==255) platform.unknownQuality++;
                    if(row.mapq()<minQ || minQ>0 && row.mapq()==255) {platform.lowQuality++;continue;}
                    var boundaries=byTarget.get(row.target());
                    if(boundaries==null || row.targetEnd()-row.targetStart()<2L*flank) continue;
                    int index=firstAtLeast(boundaries,row.targetStart()+flank);
                    long last=row.targetEnd()-flank;
                    if(index==boundaries.size() || boundaries.get(index).pos>last) continue;
                    verifyLength(platform.candidateQueryLengths,row.query(),row.queryLength());
                    var cigar=TextCigarCodec.decode(row.cigar()).getCigarElements();
                    for(;index<boundaries.size() && boundaries.get(index).pos<=last;index++) {
                        Boundary b=boundaries.get(index);
                        int mask=evidence(cigar,row.targetStart(),b.pos-flank,b.pos+flank);
                        counters.get(new Key(b,input.platform)).observe(row.query(),mask,row.strand().equals("+"));
                    }
                } catch(IOException|IllegalArgumentException ex) {
                    throw new IOException(input.paf+" line "+lineNo+" — "+ex.getMessage(),ex);
                }
            }
        }
    }
    private static List<Input> manifest(Path path) throws IOException {
        var data=DelimitedData.read(path);
        if(!data.header().equals(List.of("platform","paf"))) throw new IOException("Manifest header must be platform and paf");
        var result=new ArrayList<Input>();var paths=new HashSet<Path>();
        for (String[] row:data.rows()) {
            if(!Set.of("HiFi","ONT").contains(row[0])) throw new IOException("Platform must be HiFi or ONT");
            if(row[1].isBlank()) throw new IOException("Missing PAF path");
            Path file=path.toAbsolutePath().getParent().resolve(row[1]).toRealPath();
            if(!paths.add(file)) throw new IOException("A PAF was listed more than once");
            result.add(new Input(row[0],file));
        }
        return result;
    }
    private static List<Boundary> boundaries(Path path) throws IOException {
        var data=DelimitedData.read(path);
        if(!data.header().equals(List.of("id","target","position"))) throw new IOException("Boundaries header must be id, target and position");
        var ids=new HashSet<String>();var result=new ArrayList<Boundary>();
        for(String[] row:data.rows()) {
            long pos=Long.parseLong(row[2]);
            if(row[0].isBlank() || row[1].isBlank() || pos<0 || !ids.add(row[0])) throw new IOException("Invalid or repeated boundary id/coordinate");
            result.add(new Boundary(row[0],row[1],pos));
        }
        return result;
    }
    private static Map<String,Long> sizes(String path) throws IOException {
        var sizes=new HashMap<String,Long>();
        if(path==null) return sizes;
        try(var f=FollowupSupport.textReader(Path.of(path))) {
            String s;
            while((s=f.readLine())!=null){
                if(s.isBlank())continue;
                var columns=s.split("\t",-1);
                if(columns.length<2 || sizes.containsKey(columns[0])) throw new IOException("Invalid or repeated target size");
                verifyLength(sizes,columns[0],Long.parseLong(columns[1]));
            }
        }
        if(sizes.isEmpty()) throw new IOException("Empty target sizes");
        return sizes;
    }
    private static void analyze(Map<String,String> o,Path dir,Map<String,Object> report,List<String> warnings) throws IOException {
        List<Input> inputs=manifest(Path.of(FollowupSupport.required(o,"alignments")));
        List<Boundary> boundaries=boundaries(Path.of(FollowupSupport.required(o,"boundaries")));
        var targetSizes=sizes(o.get("target-sizes"));
        int flank=FollowupSupport.integer(o,"min-flank",1,1,Integer.MAX_VALUE),minQ=FollowupSupport.integer(o,"min-mapq",0,0,254);
        String type=o.getOrDefault("alignments-type","primary");
        if(!Set.of("primary","all").contains(type)) throw new IOException("--alignments-type accepts primary or all");
        var byTarget=new HashMap<String,List<Boundary>>();
        for(var b:boundaries) byTarget.computeIfAbsent(b.target,k->new ArrayList<>()).add(b);
        for(var group:byTarget.values()) group.sort(Comparator.comparingLong(Boundary::pos));
        var platforms=new LinkedHashMap<String,Platform>();
        for(var input:inputs) platforms.computeIfAbsent(input.platform,k->new Platform());
        var counters=new HashMap<Key,Counts>();
        for(var b:boundaries) for(String platform:platforms.keySet()) counters.put(new Key(b,platform),new Counts());
        boolean declared=o.containsKey("target-sizes");
        for(var input:inputs) consume(input,platforms.get(input.platform),byTarget,targetSizes,declared,flank,minQ,type.equals("primary"),counters);
        long insufficient=0,unseen=0;
        try(var t=VariantScoreAnalysis.output(dir,"support.tsv","id","target","position","platform","status","geometric_alignments","aligned_alignments","gap_free_alignments","geometric_reads","aligned_reads","gap_free_reads","aligned_forward_reads","aligned_reverse_reads")) {
            for(var b:boundaries) {
                Long length=targetSizes.get(b.target);
                if(declared && length==null || length!=null && b.pos>length) throw new IOException("Boundary absent from or beyond its target: "+b.id);
                for (var e:platforms.entrySet()) {
                    Counts c=counters.get(new Key(b,e.getKey()));
                    String status="observed-target";
                    if(length!=null && (b.pos<flank || length-b.pos<flank)) {status="insufficient-reference-flank";insufficient++;}
                    else if(!e.getValue().seenTargets.contains(b.target)) {status="target-unseen-in-paf";unseen++;}
                    t.printRecord(b.id,b.target,b.pos,e.getKey(),status,c.spanned,c.aligned,c.gapFree,c.reads.size(),
                                  c.number(ALIGNED),c.number(UNINTERRUPTED),c.number(FORWARD),c.number(REVERSE));
                }
            }
        }
        try(var t=VariantScoreAnalysis.output(dir,"platforms.tsv","platform","paf_rows","unmapped_rows","excluded_secondary","excluded_mapq","unknown_mapq_after_type_filter")) {
            for(var e:platforms.entrySet()) {
                Platform p=e.getValue();t.printRecord(e.getKey(),p.rows,p.unmapped,p.secondary,p.lowQuality,p.unknownQuality);
            }
        }
        if(unseen>0) warnings.add(unseen+" boundary/platform rows have no mapping to that target. Check reference names and the supplied files.");
        if(insufficient>0) warnings.add(insufficient+" boundary/platform rows lack the required reference flank at a target end.");
        if(platforms.values().stream().anyMatch(p->p.unknownQuality>0)) warnings.add("MAPQ 255 is unknown. It is retained with --min-mapq 0 and excluded with any positive minimum.");
        report.put("boundary_count",boundaries.size());report.put("platforms",new ArrayList<>(platforms.keySet()));
        report.put("paf_files",inputs.size());report.put("min_flank",flank);report.put("min_mapq",minQ);report.put("alignments_type",type);
    }
}
