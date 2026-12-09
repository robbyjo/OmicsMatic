/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Marker-grid comparison specified by P078's process_pedsim.ipynb and ancIBD 0.5. */
final class PedSimStudySummary {
    private static final List<AncIbdSummary.Threshold> CUTS=AncIbdSummary.thresholds("8,12,16,20");
    private static final Comparator<Key> ORDER=Comparator.comparingInt(Key::rep).thenComparing(Key::first).thenComparing(Key::second);
    private record Key(int rep,String first,String second) {}
    private record Segment(Key key,String chrom,int start,int end,double startM,double endM,double lengthM) {}
    private static final class Grid {
        double[] m=new double[1024];int n;
        void add(double pos) throws IOException {
            if (!Double.isFinite(pos) || (n>0 && pos<m[n-1])) throw new IOException("Supply finite marker positions in nondecreasing Morgan order within each chromosome.");
            if(n==m.length) m=Arrays.copyOf(m,n*2);
            m[n++]=pos;
        }
        double clip(double x) {return Math.max(m[0],Math.min(x,m[n-1]));}
        double index(double x) {
            int lo=0,hi=n;
            while(lo<hi) {int mid=(lo+hi)>>>1;if(m[mid]<=x)lo=mid+1;else hi=mid;}
            int left=lo-1;
            if (left==n-1 || m[left]==x) return left;
            return left+(x-m[left])/(m[left+1]-m[left]);
        }
    }
    private static String autosome(String label) {
        String s=label.startsWith("chr") ? label.substring(3) : label;
        try {int k=Integer.parseInt(s);return k>=1 && k<=22 ? Integer.toString(k) : null;}
        catch(NumberFormatException e) {return null;}
    }
    private static Map<String,Grid> grids(Path path) throws IOException {
        var out=new HashMap<String,Grid>();
        try(var reader=FollowupSupport.textReader(path)) {
            boolean first=true,named=false;String line;
            while((line=reader.readLine())!=null) {
                String[] f=line.strip().split("\\s+");
                if(first) {
                    first=false;named=Arrays.equals(f,new String[]{"chromosome","morgan"});
                    if(named)continue;
                }
                if((named && f.length!=2) || (!named && f.length!=6)) throw new IOException("Supply a chromosome/morgan table or six-column Eigenstrat SNP file.");
                String chr=autosome(f[named ? 0 : 1]);
                if(chr!=null) out.computeIfAbsent(chr,k->new Grid()).add(Double.parseDouble(f[named ? 1 : 2]));
            }
        }
        if(out.isEmpty() || out.values().stream().anyMatch(g->g.n<2)) throw new IOException("Each included marker chromosome needs at least two rows.");
        return out;
    }

    private final Map<String,Grid> maps;
    private final SortedMap<Key,AncIbdSummary.Stats> stats=new TreeMap<>(ORDER);
    private final boolean merge, suppliedUniverse;
    private Segment pending;
    private long raw, joined, outside, densityFailed, shortSegments, passed;
    private PedSimStudySummary(Map<String,Grid> grids,boolean merge,boolean suppliedUniverse) {
        this.maps=grids;this.merge=merge;this.suppliedUniverse=suppliedUniverse;
    }
    private static Key key(String r,String a,String b) throws IOException {
        int replicate=Integer.parseInt(r);
        if(replicate<=0 || a.isBlank() || b.isBlank()) throw new IOException("Require positive replicate and two nonempty sample IDs.");
        return new Key(replicate,a,b);
    }
    private void take(Key key,String chrom,String start,String end,String state,String startCm,String endCm,String lengthCm) throws IOException {
        String chr=autosome(chrom);
        if(chr==null || !maps.containsKey(chr)) throw new IOException("A segment chromosome has no matching autosomal marker grid: "+chrom);
        if(!Set.of("IBD1","IBD2","HBD").contains(state)) throw new IOException("Expected IBD1, IBD2 or HBD.");
        if(suppliedUniverse && !stats.containsKey(key)) throw new IOException("A segment pair is missing from --universe; include every input pair in its original orientation.");
        int a=Integer.parseInt(start),b=Integer.parseInt(end);
        double m1=Double.parseDouble(startCm)*0.01,m2=Double.parseDouble(endCm)*0.01,len=Double.parseDouble(lengthCm)*0.01;
        if(a<0 || b<a || !(m2>=m1) || !Double.isFinite(m1) || !Double.isFinite(m2) || !Double.isFinite(len) || len<0) throw new IOException("Invalid bp, cM or segment length.");
        raw++;
        if(merge && pending!=null && pending.key.equals(key) && pending.chrom.equals(chr) && (long)pending.end+1==a) {
            pending=new Segment(key,chr,pending.start,b,pending.startM,m2,m2-pending.startM);joined++;
        } else {
            flush();pending=new Segment(key,chr,a,b,m1,m2,len);
        }
    }
    private void flush() {
        if (pending==null) return;
        Segment s=pending;pending=null;
        Grid g=maps.get(s.chrom);
        double start=g.clip(s.startM),end=g.clip(s.endM);
        if (!(end>start)) {outside++;return;}
        // The notebook saves capped length as LengthM while its filters and summaries
        // continue to read lowercase lengthM. Only a physical adjacency merge changes it.
        double cm=s.lengthM*100;
        if (!(cm>4)) {shortSegments++;return;}
        if (!((g.index(end)-g.index(start))/cm>220)) {densityFailed++;return;}
        stats.computeIfAbsent(s.key,k->new AncIbdSummary.Stats(CUTS.size())).add(s.lengthM,CUTS);passed++;
    }

    static void run(Map<String,String> opts,boolean merge,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path segments=Path.of(FollowupSupport.required(opts,"segments"));
        var self=new PedSimStudySummary(grids(Path.of(FollowupSupport.required(opts,"markers"))),merge,opts.containsKey("universe"));
        if(self.suppliedUniverse) {
            try(var tab=new OmniPathTable(Path.of(opts.get("universe")))) {
                int rep=tab.column("replicate"),a=tab.column("id1"),b=tab.column("id2");
                for(String[] f;(f=tab.next())!=null;) {
                    if(self.stats.putIfAbsent(key(f[rep],f[a],f[b]),new AncIbdSummary.Stats(CUTS.size()))!=null) throw new IOException("Duplicate pair in --universe.");
                }
            }
        }
        String format=FollowupSupport.required(opts,"format");
        if(format.equals("native")) {
            try(var t=new OmniPathTable(segments)) {
                String[] names={"replicate","id1","id2","chromosome","start_bp","end_bp","state","start_cm","end_cm","length_cm"};
                int[] col=new int[names.length];for(int i=0;i<col.length;i++)col[i]=t.column(names[i]);
                for(String[] f;(f=t.next())!=null;) self.take(key(f[col[0]],f[col[1]],f[col[2]]),f[col[3]],f[col[4]],f[col[5]],f[col[6]],f[col[7]],f[col[8]],f[col[9]]);
            }
        } else if(format.equals("original")) {
            try(var input=FollowupSupport.textReader(segments)) {
                String line;
                while((line=input.readLine())!=null) {
                    String[] f=line.strip().split("\\s+");
                    if(f.length!=9)throw new IOException("Expected all nine unheaded ped-sim .seg fields.");
                    self.take(key("1",f[0],f[1]),f[2],f[3],f[4],f[5],f[6],f[7],f[8]);
                }
            }
        } else throw new IOException("Choose --format native or original.");
        self.flush();
        try(var writer=VariantScoreAnalysis.output(dir,"summary.tsv","replicate","iid1","iid2","max_IBD","sum_IBD>8","n_IBD>8",
                "sum_IBD>12","n_IBD>12","sum_IBD>16","n_IBD>16","sum_IBD>20","n_IBD>20")) {
            for(var entry:self.stats.entrySet()) {
                var k=entry.getKey();var v=entry.getValue();
                writer.printRecord(k.rep,k.first,k.second,100*v.maximum,100*v.sums[0],v.counts[0],100*v.sums[1],v.counts[1],
                        100*v.sums[2],v.counts[2],100*v.sums[3],v.counts[3]);
            }
        }
        manifest.put("merge_adjacent",merge);manifest.put("raw_segments",self.raw);manifest.put("adjacencies_merged",self.joined);
        manifest.put("zero_clipped_length",self.outside);manifest.put("raw_length_at_most_4cm",self.shortSegments);
        manifest.put("density_at_most_220_per_cm",self.densityFailed);manifest.put("retained_segments",self.passed);
        manifest.put("reported_pair_rows",self.stats.size());manifest.put("explicit_universe",self.suppliedUniverse);
        if(self.passed==0)warnings.add("No segment passed marker coverage, >4 cM and >220 SNPs per cM. Check chromosome labels, map units and density.");
    }
}
