/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Haploview 4.2 regional pair tables for unrelated, diploid autosomal subjects. */
final class HaploviewPairs {
    private HaploviewPairs() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")){
            out.println("haploview pairs --vcf genotypes.vcf.gz --chr 1 --out NEW");
            out.println("haploview pairs --ped panel.ped --map panel.map --chr 1 --out NEW");
            out.println("Supply unrelated diploid autosomal genotypes. Select one ID per line with --samples FILE or --markers FILE.");
            out.println("--min-maf 0.001 --min-hwe 0.001 --min-call-rate 0.75 --max-individual-missing 0.5 --max-distance-kb 500");
            out.println("--phase unphased|phased (default unphased; phased requires VCF haplotypes). A maximum distance of 0 is unlimited.");
            out.println("Writes Broad-format pairs.LD, markers.tsv and samples.tsv. Inspect WARNINGS.md for exclusions.");
            return 0;
        }
        try{
            var o=FollowupSupport.options(args,Set.of("vcf","ped","map","chr","out","phase","samples","markers","min-maf",
                "min-hwe","min-call-rate","max-individual-missing","max-distance-kb"));
            return VariantScoreAnalysis.execute("Haploview","pairs",o,out,err,(folder,manifest,warnings)->compute(o,folder,manifest,warnings));
        }catch(Exception e){err.println("FAIL2. "+e.getMessage()+". See haploview pairs --help.");return 2;}
    }

    static final class Site {
        final HaploviewNativeInput.Marker marker;
        final int called,missing;
        final double maf,hwe;
        final boolean flip;
        final long[][] masks;
        String reason="";
        boolean duplicate;
        Site(HaploviewNativeInput.Marker m,int[] samples,boolean phased){
            marker=m;
            int n=samples.length,hom0=0,hom1=0,het=0;
            for(int s:samples){int g=m.calls()[s];if(g==0)hom0++;else if(g==3)hom1++;else if(g>0)het++;}
            called=hom0+hom1+het;missing=n-called;
            maf=called==0?0:(2.*Math.min(hom0,hom1)+het)/(2.*called);
            hwe=HaploviewPairEstimator.hwe(hom0,het,hom1);flip=hom1>hom0;
            masks=new long[phased?4:3][(n+63)/64];
            for(int i=0;i<n;i++){
                int g=m.calls()[samples[i]];if(g<0)continue;
                if(flip)g=3-g;
                int k=phased?g:Integer.bitCount(g);
                masks[k][i>>>6]|=1L<<(i&63);
            }
        }
        boolean selected(){return reason.isEmpty();}
        boolean polymorphic(){return HaploviewPairEstimator.round(maf,3)>0;}
    }

    private static double fraction(Map<String,String> o,String key,double def,double upper) throws IOException {
        double v=FollowupSupport.number(o,key,def);
        if(v<0 || v>upper)throw new IOException("--"+key+" must be in [0, "+upper+"]");
        return v;
    }
    private static void compute(Map<String,String> o,Path folder,Map<String,Object> m,List<String>warnings)throws IOException {
        String chr=FollowupSupport.required(o,"chr");
        if(!chr.matches("(?i)(?:chr)?(?:[1-9]|1[0-9]|2[0-2])"))throw new IOException("Native pairs requires one human autosome 1–22; use the original for sex chromosomes and other ploidies");
        String phase=o.getOrDefault("phase","unphased");
        if(!Set.of("unphased","phased").contains(phase))throw new IOException("--phase must be unphased or phased");
        boolean phased=phase.equals("phased");
        long distance=1000L*FollowupSupport.integer(o,"max-distance-kb",500,0,Integer.MAX_VALUE/1000);
        double maxMissing=fraction(o,"max-individual-missing",.5,1), minMaf=fraction(o,"min-maf",.001,.5);
        double minHwe=fraction(o,"min-hwe",.001,1);
        int minCallPercent=(int)(100*fraction(o,"min-call-rate",.75,1));
        var data=HaploviewNativeInput.read(o,chr,phased);
        int[] ncalled=new int[data.samples.size()];
        for(var site:data.markers)for(int i=0;i<ncalled.length;i++)if(site.calls()[i]>=0)ncalled[i]++;
        var kept=new ArrayList<Integer>();
        try(var t=VariantScoreAnalysis.output(folder,"samples.tsv","sample","called","missing","included")){
            for(int i=0;i<ncalled.length;i++){
                boolean pass=ncalled[i]/(double)data.markers.size()>=1-maxMissing;
                if(pass)kept.add(i);
                t.printRecord(data.samples.get(i),ncalled[i],data.markers.size()-ncalled[i],pass);
            }
        }
        if(kept.isEmpty())throw new IOException("No samples passed the individual missingness filter");
        if(kept.size()<ncalled.length)warnings.add((ncalled.length-kept.size())+" samples failed the individual missingness filter; see samples.tsv.");
        int[] samples=kept.stream().mapToInt(x->x).toArray();
        var sites=new ArrayList<Site>();Site prior=null;
        for(var marker:data.markers){
            var s=new Site(marker,samples,phased);sites.add(s);
            var reasons=new ArrayList<String>();
            if(s.called==0)reasons.add("no_called_genotypes");
            if(100.0*(s.called/(double)samples.length)<minCallPercent)reasons.add("call_rate");
            if(s.maf<minMaf)reasons.add("maf");
            if(s.hwe<minHwe)reasons.add("hwe");
            s.reason=String.join(",",reasons);
            if(prior!=null && prior.marker.pos()==marker.pos()){
                boolean newerWins=HaploviewPairEstimator.round(100.0*s.called/samples.length,1)>=
                        HaploviewPairEstimator.round(100.0*prior.called/samples.length,1);
                prior.duplicate=newerWins;
                s.duplicate=!newerWins;
            }
            prior=s;
        }
        var retained=new ArrayList<Site>();
        try(var t=VariantScoreAnalysis.output(folder,"markers.tsv","marker","chrom","pos","ref","alt","called","missing","maf","hwe_p","included","reason")){
            for(var s:sites){
                if(s.duplicate)s.reason=s.reason.isEmpty()?"duplicate_position":s.reason+",duplicate_position";
                if(s.selected())retained.add(s);
                t.printRecord(s.marker.id(),chr,s.marker.pos(),s.marker.ref(),s.marker.alt(),s.called,s.missing,s.maf,s.hwe,s.selected(),s.reason);
            }
        }
        if(data.partialCalls>0)warnings.add(data.partialCalls+" partially missing calls were treated as incomplete diploid genotypes.");
        if(data.nonBiallelic>0)warnings.add(data.nonBiallelic+" multiallelic or non-SNP records were excluded from the regional panel.");
        if(retained.size()!=sites.size())warnings.add((sites.size()-retained.size())+" markers failed QC or duplicated a position; see markers.tsv.");
        long pairs=writePairs(folder,retained,phased,distance);
        if(pairs==0)warnings.add("No polymorphic marker pairs met the sample, QC and distance settings. Inspect markers.tsv and samples.tsv.");
        var hashes=new LinkedHashMap<String,String>();
        if(m.get("input_sha256") instanceof Map<?,?> seen)seen.forEach((k,v)->hashes.put(k.toString(),v.toString()));
        for(String k:List.of("vcf","map","ped","markers","samples"))if(o.containsKey(k)&&!hashes.containsKey(k))hashes.put(k,FollowupSupport.hash(Path.of(o.get(k))));
        m.put("input_sha256",hashes);m.put("source_release","Haploview 4.2");m.put("phase",phase);
        m.put("selected_samples",samples.length);m.put("included_markers",retained.size());m.put("output_pairs",pairs);
    }

    private static long writePairs(Path dir,List<Site> sites,boolean phased,long max)throws IOException {
        int n=sites.size();
        var local=new HaploviewPairEstimator.Result[n][9];
        for(int i=0;i<n;i++)for(int j=i+1;j<Math.min(n,i+10);j++){
            Site a=sites.get(i),b=sites.get(j);
            if(a.polymorphic() && b.polymorphic() && (max==0 || b.marker.pos()-a.marker.pos()<max))
                local[i][j-i-1]=pair(a,b,phased);
        }
        long rows=0;
        try(var t=VariantScoreAnalysis.output(dir,"pairs.LD","L1","L2","D'","LOD","r^2","CIlow","CIhi","Dist","T-int")){
            for(int i=0;i<n;i++){
                Site a=sites.get(i);if(!a.polymorphic())continue;
                for(int j=i+1;j<n;j++){
                    Site b=sites.get(j);long dist=(long)b.marker.pos()-a.marker.pos();
                    if(max!=0 && dist>=max)break;
                    if(!b.polymorphic())continue;
                    var result=j-i<=9?local[i][j-i-1]:pair(a,b,phased);
                    String tint="-";
                    if(j==i+1){
                        double sum=0;
                        for(int left=i;left>=Math.max(0,i-4);left--)for(int right=i+1;right<Math.min(n,i+6);right++){
                            var around=local[left][right-left-1];if(around!=null)sum+=around.lod();
                        }
                        tint=Double.toString(HaploviewPairEstimator.round(sum,2));
                    }
                    t.printRecord(a.marker.id(),b.marker.id(),result.dprime(),result.lod(),result.r2(),result.low(),result.high(),dist,tint);
                    rows++;
                }
            }
        }
        return rows;
    }

    private static HaploviewPairEstimator.Result pair(Site a,Site b,boolean phased){
        int[] known=new int[4];int ambiguous=0;
        for(int i=0;i<a.masks.length;i++)for(int j=0;j<b.masks.length;j++){
            long[] x=a.masks[i],y=b.masks[j];int count=0;
            for(int w=0;w<x.length;w++)count+=Long.bitCount(x[w]&y[w]);
            if(phased){
                known[2*(i>>>1)+(j>>>1)]+=count;known[2*(i&1)+(j&1)]+=count;
            }else if(i==1 && j==1)ambiguous+=count;
            else{
                int x0=i==2?1:0,x1=i>0?1:0,y0=j==2?1:0,y1=j>0?1:0;
                known[2*x0+y0]+=count;known[2*x1+y1]+=count;
            }
        }
        return HaploviewPairEstimator.estimate(known,ambiguous);
    }
}
