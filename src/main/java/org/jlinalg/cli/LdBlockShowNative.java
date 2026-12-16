/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringJoiner;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.*;

/** Regional diploid VCF analysis following LDBlockShow 1.40. */
final class LdBlockShowNative {
    static final String HELP = """
            ldblockshow plot --vcf FILE[.gz] --region CHR:START-END --out NEW
                [--samples IDS] [--measure dprime|r2|both] [--maf .05] [--missing .25]
                [--het 1] [--hwe 0] [--block-method none|spine|cutoff] [--block-ld .9]
                [--block-ratio .9] [--tag-ld .8] [--min-block-bp 10]
            Writes sites.tsv, pairs.tsv, blocks.tsv, selected-samples.tsv and heatmap.svg.
            Both measures adds heatmap-r2.svg. Coordinates are 1-based and inclusive.
            The default plot has no block calls. For PLINK Gabriel blocks use plot-original.
            """;
    private static final Set<String> OPTIONS = Set.of("vcf","region","out","samples","measure","maf",
            "missing","het","hwe","block-method","block-ld","block-ratio","tag-ld","min-block-bp");
    private static final Pattern REGION = Pattern.compile("([^:\\s]+):(\\d+)-(\\d+)");
    private static final String[] PALETTE = {"#A50F15","#C51B1D","#DE2D26","#EF3B2C","#FB6A4A",
            "#FC9272","#FCBBA1","#FDD0BF","#FEE5DA","#FFF5F0"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length<2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts=options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("LDBlockShow","plot",opts,out,err,
                    (dir,m,warnings)->analyze(opts,dir,m,warnings));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See ldblockshow plot --help."); return 2;
        }
    }

    private static double fraction(Map<String,String> opts,String key,double fallback,double max) {
        double x=number(opts,key,fallback);
        if (!(x>=0 && x<=max)) throw new IllegalArgumentException("--"+key+" must be between 0 and "+max);
        return x;
    }

    private static void analyze(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws Exception {
        var region=REGION.matcher(required(o,"region"));
        if (!region.matches()) throw new IOException("Expected --region CHR:START-END");
        long start=Long.parseLong(region.group(2)),end=Long.parseLong(region.group(3));
        if (start<1 || end<start || end>Integer.MAX_VALUE) throw new IOException("Choose an ascending, positive 32-bit region");
        var bounds=new PopLdDecayVcf.Region(region.group(1),start,end,fraction(o,"hwe",0,1));
        String measure=o.getOrDefault("measure","dprime"), method=o.getOrDefault("block-method","none");
        if (!Set.of("dprime","r2","both").contains(measure)) throw new IOException("Choose --measure dprime, r2 or both");
        if (!Set.of("none","spine","cutoff").contains(method))
            throw new VariantScoreAnalysis.Unavailable("Use plot-original for Gabriel/PLINK or external block definitions");
        double maf=fraction(o,"maf",.05,.5),miss=fraction(o,"missing",.25,1),het=fraction(o,"het",1,1);
        double blockLd=fraction(o,"block-ld",.9,1), ratio=fraction(o,"block-ratio",.9,1),tag=fraction(o,"tag-ld",.8,1);
        if (blockLd<.2) throw new IOException("Use --block-ld in [0.2,1], the 1.40 BlockCut range");
        long minimum=Long.parseLong(o.getOrDefault("min-block-bp","10"));
        if (minimum<0 || minimum>Integer.MAX_VALUE) throw new IOException("Supply nonnegative 32-bit --min-block-bp");
        Path input=Path.of(required(o,"vcf")),roster=o.containsKey("samples")?Path.of(o.get("samples")):null;
        var data=PopLdDecayVcf.read(input,roster,maf,het,miss,false,bounds);
        m.put("vcf_sha256",hash(input));
        if (roster!=null) m.put("sample_list_sha256",hash(roster));
        m.put("region",o.get("region")); m.put("region_rows",data.regionRows); m.put("retained_sites",data.retained);
        m.put("samples",data.samples.size()); m.put("global_phased",data.phased);
        m.put("measure",measure); m.put("block_method",method); m.put("maf",maf); m.put("max_missing",miss);
        m.put("max_het",het); m.put("min_hwe",bounds.minHwe()); m.put("block_ld",blockLd);
        m.put("block_ratio",ratio); m.put("tag_ld",tag); m.put("min_block_bp",minimum);
        m.put("multibase",data.multiBase); m.put("missing_filter",data.missingFilter); m.put("het_filter",data.hetFilter);
        m.put("allele_filter",data.alleleFilter); m.put("all_missing",data.allMissing); m.put("maf_filter",data.mafFilter);
        m.put("hwe_filter",data.hweFilter); m.put("duplicates",data.duplicates);
        m.put("mixed_separators",data.mixedPhase); m.put("partial_calls",data.partial);
        if (data.retained<3) throw new VariantScoreAnalysis.Unavailable("Only "+data.retained+
                " positions passed. At least three are required; check chromosome spelling, coordinates, sample roster and QC");
        if (!data.phased) warnings.add("The first VCF genotype chose unphased mode. At every heterozygous site 1.40 orders major then minor. These copy counts use that convention.");
        if (data.mixedPhase>0) warnings.add(data.mixedPhase+" genotype separators differ from the global phase decision.");
        if (data.partial>0) warnings.add(data.partial+" partial calls used the 1.40 first-copy missingness rule.");
        if (data.allMissing>0) warnings.add("Excluded "+data.allMissing+" all-missing sites with undefined allele frequencies.");
        if (data.duplicates>0) warnings.add("Kept the first passing record at "+data.duplicates+" repeated coordinates.");
        var sites=data.chromosomes.get(bounds.chromosome()).values().toArray(PopLdDecayVcf.Site[]::new);
        var markers=new ArrayList<LdHeatmapData.Marker>(sites.length);
        try (var f=Files.newBufferedWriter(dir.resolve("sites.tsv"))) {
            f.write("chrom\tposition\tid\tref\talt\tmajor\tminor\tcalled_samples\theterozygotes\tmaf\thwe_p\n");
            for (var site:sites) {
                var d=data.details.get(site.position());
                markers.add(new LdHeatmapData.Marker(d.id(),site.position(),markers.size()));
                f.write(bounds.chromosome()+"\t"+site.position()+"\t"+d.id()+"\t"+d.ref()+"\t"+d.alt()+"\t"+
                        d.major()+"\t"+d.minor()+"\t"+d.called()+"\t"+d.heterozygotes()+"\t"+d.maf()+"\t"+d.hwe()+"\n");
            }
        }
        Files.write(dir.resolve("selected-samples.tsv"),data.samples);
        boolean rOnly=measure.equals("r2"),both=measure.equals("both");
        long pairs=(long)sites.length*(sites.length-1)/2;
        if (pairs>Runtime.getRuntime().maxMemory()/(both?44:32)) throw new IOException("Region exceeds Java heap for triangle and drawing. Narrow --region or increase -Xmx");
        var primary=new LdHeatmapData(markers,false,markers.size(),0);
        var secondary=both?new LdHeatmapData(markers,false,markers.size(),0):null;
        var pair=new ChromosomeCopyLd();
        long undefined=0,floors=0;
        try (var f=Files.newBufferedWriter(dir.resolve("pairs.tsv"))) {
            f.write("pos1\tpos2\tn00\tn01\tn10\tn11\tchromosomes\tdprime\tr2\tstatus\n");
            for (int i=0;i<sites.length;i++) for (int j=i+1;j<sites.length;j++) {
                boolean valid=pair.compute(sites[i],sites[j],true);
                double dp=pair.dprime;
                boolean floored=pair.floored;
                if (valid && rOnly) { pair.compute(sites[i],sites[j],false); floored|=pair.floored; }
                if (!valid) undefined++;
                if (floored) floors++;
                int n=pair.n00+pair.n01+pair.n10+pair.n11;
                primary.values[i][j-i-1]=rOnly?pair.r2:dp;
                if (secondary!=null) secondary.values[i][j-i-1]=pair.r2;
                String status=!valid?"undefined":floored?"source_floor":"ok";
                f.write(sites[i].position()+"\t"+sites[j].position()+"\t"+pair.n00+"\t"+pair.n01+"\t"+
                        pair.n10+"\t"+pair.n11+"\t"+n+"\t"+dp+"\t"+pair.r2+"\t"+status+"\n");
            }
        }
        m.put("pairs",pairs); m.put("undefined_pairs",undefined); m.put("source_floor_pairs",floors);
        if (undefined>0) warnings.add(undefined+" pairs lack joint minor copies. Their statistics are NaN; 1.40 can print a stale value here.");
        if (floors>0) warnings.add(floors+" pairs used the upstream 1e-10 haplotype-frequency floor. Inspect their counts and status.");
        boolean canInfer=undefined==0;
        if (!canInfer && !method.equals("none")) warnings.add("Block inference skipped because undefined pairs make the original threshold comparisons unreliable.");
        List<int[]> blocks=(method.equals("none") || !canInfer)?List.of():blocks(primary,method,blockLd,ratio,minimum);
        try (var f=Files.newBufferedWriter(dir.resolve("blocks.tsv"))) {
            f.write("chrom\tstart\tend\tsites\ttag_positions\n");
            for (int[] b:blocks) {
                var tags=new ArrayList<Integer>(); var names=new StringJoiner(",");
                for (int s=b[0];s<=b[1];s++) {
                    boolean tagged=false;
                    for (int t:tags) if (primary.values[t][s-t-1]>tag) { tagged=true; break; }
                    if (!tagged) { tags.add(s); names.add(Long.toString(sites[s].position())); }
                }
                f.write(bounds.chromosome()+"\t"+sites[b[0]].position()+"\t"+sites[b[1]].position()+"\t"+(b[1]-b[0]+1)+"\t"+names+"\n");
            }
        }
        m.put("blocks",blocks.size()); m.put("block_inference_skipped",!canInfer && !method.equals("none"));
        LdHeatmapSvg.write(dir.resolve("heatmap.svg"),primary,rOnly?"r2":"dprime",true,PALETTE,blocks,true);
        if (secondary!=null) LdHeatmapSvg.write(dir.resolve("heatmap-r2.svg"),secondary,"r2",true,PALETTE,blocks,true);
    }

    static List<int[]> blocks(LdHeatmapData data,String method,double threshold,double ratio,long minimum) {
        int n=data.markers.size();
        var blocks=new ArrayList<int[]>();
        int[] prefix=new int[n];
        boolean spine=method.equals("spine");
        for (int start=0;start<n;) {
            prefix[start]=0;
            for (int j=start+1;j<n;j++) {
                int anchor=spine?start:j-1;
                prefix[j]=prefix[j-1]+(data.values[anchor][j-anchor-1]>threshold?1:0);
            }
            int end=n-1;
            while (end>start) {
                int total=end-start,strong=prefix[end];
                if (spine) {
                    // 1.40 tests the start/end pair once per interior site in the second spine.
                    int interior=end-start-1;
                    total+=interior;
                    if (data.values[start][end-start-1]>threshold) strong+=interior;
                }
                if (strong>=total*ratio) break;
                end--;
            }
            if (data.markers.get(end).position()-data.markers.get(start).position()>minimum)
                blocks.add(new int[]{start,end});
            start=end+1;
        }
        return blocks;
    }
}
