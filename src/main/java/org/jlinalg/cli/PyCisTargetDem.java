/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.RandomAccessFile;
import java.nio.ByteBuffer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.genetics.ScdrsScores;
import jdistlib.Normal;

/** Differential enrichment statistics for precomputed motif scores in declared human region contrasts. */
final class PyCisTargetDem {
    private PyCisTargetDem() {}
    static final String HELP = "dem --scores SCORES.tsv[.gz] --regions MEMBERSHIP.tsv[.gz] --out NEW "
            + "[--p-adjust bh|bonferroni --adjpval-thr 0.05 --log2fc-thr 0.5 --mean-fg-thr 0 --motif-hit-thr 3]";
    private static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setHeader()
            .setSkipHeaderRecord(true).setIgnoreEmptyLines(true).get();
    private static final double EPSILON = 1e-12;
    private static final long BLOCK_BYTES = 24L * 1024 * 1024;

    static int run(String[] raw, PrintStream out, PrintStream err) {
        var args = Arrays.stream(raw).filter(v -> !Set.of("--no-log","--no-config").contains(v)).toArray(String[]::new);
        if (args.length == 0 || Arrays.stream(args).anyMatch(v -> Set.of("help","--help","-h").contains(v))) {
            out.println("pycistarget " + HELP);
            out.println("Score table: region_id, followed by motif columns. Membership: contrast, group, region_id. "
                    + "Supply an explicit foreground and background in each contrast. Correction uses all provided motifs per contrast.");
            return 0;
        }
        if (!args[0].equals("dem")) { err.println("FAIL2. See pycistarget dem --help."); return 2; }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("scores","regions",
                    "out","p-adjust","adjpval-thr","log2fc-thr","mean-fg-thr","motif-hit-thr"));
            var scores = Path.of(FollowupSupport.required(opts,"scores"));
            var regions = Path.of(FollowupSupport.required(opts,"regions"));
            return VariantScoreAnalysis.execute("PyCisTarget","dem",opts,out,err,(work,manifest,warnings) -> {
                var params = new Settings(opts);
                var groups = readGroups(regions);
                var sharedCounts=new LinkedHashMap<String,Integer>();
                for (var g : groups.values()) sharedCounts.put(g.name,g.resolve(warnings));
                manifest.put("shared_region_policy","retain both supplied roles");
                manifest.put("input_regions_in_both_groups",sharedCounts);
                var rowIndex = new LinkedHashMap<String,Integer>();
                for (var g : groups.values()) {
                    for (String r : g.foreground) rowIndex.computeIfAbsent(r, key -> rowIndex.size());
                    for (String r : g.background) rowIndex.computeIfAbsent(r, key -> rowIndex.size());
                }
                Path temporary = work.resolve("region-scores.bin");
                try (var matrix = new RandomAccessFile(temporary.toFile(), "rw")) {
                    List<String> motifs = indexScores(scores, rowIndex, matrix);
                    analyze(work, groups, rowIndex, motifs, matrix, params, warnings);
                    manifest.put("motifs_per_adjustment_family", motifs.size());
                } finally { Files.deleteIfExists(temporary); }
                manifest.put("effective_regions",rowIndex.size());
                manifest.put("contrasts",groups.size());
                manifest.put("p_value_correction",params.correction);
                manifest.put("log2_fold_change_pseudocount",EPSILON);
                manifest.put("rank_sum","two-sided normal approximation, average ranks, no tie-variance or continuity adjustment");
                manifest.put("scores_sha256",FollowupSupport.hash(scores));
                manifest.put("membership_sha256",FollowupSupport.hash(regions));
            });
        } catch (RuntimeException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pycistarget dem --help.");
            return 2;
        }
    }

    private record Settings(String correction, double adjustedP, double logFold, double meanFg, double hit) {
        Settings(Map<String,String> options) {
            this(options.getOrDefault("p-adjust","bh"), FollowupSupport.number(options,"adjpval-thr",0.05),
                    FollowupSupport.number(options,"log2fc-thr",0.5), FollowupSupport.number(options,"mean-fg-thr",0),
                    FollowupSupport.number(options,"motif-hit-thr",3));
            if (!Set.of("bh","bonferroni").contains(correction)) throw new IllegalArgumentException("Use bh or bonferroni for --p-adjust");
            if (adjustedP < 0 || adjustedP > 1) {
                throw new IllegalArgumentException("Supply finite cutoffs and an adjusted P value in [0,1]");
            }
        }
    }

    private static final class Groups {
        final String name;
        final LinkedHashSet<String> foreground = new LinkedHashSet<>(), background = new LinkedHashSet<>();
        long duplicates;
        Groups(String name) { this.name=name; }
        int resolve(List<String> warnings) throws IOException {
            int common=0;
            for (String region:foreground) if (background.contains(region)) common++;
            if (common>0) {
                warnings.add(name + ": " + common + " database regions occurred in both groups. The calculation "
                        + "retained them in both groups as supplied. Inspect groups.tsv for the effective memberships.");
            }
            if (duplicates>0) warnings.add(name + ": consolidated " + duplicates + " repeated membership rows.");
            if (foreground.isEmpty() || background.isEmpty()) throw new IOException("Contrast " + name
                    + " requires at least one distinct region in each effective group");
            return common;
        }
    }

    private static Map<String,Groups> readGroups(Path path) throws IOException {
        var groups=new LinkedHashMap<String,Groups>();
        try (var reader=FollowupSupport.textReader(path);var data=TSV.parse(reader)) {
            if (!data.getHeaderMap().keySet().containsAll(List.of("contrast","group","region_id"))
                    || new HashSet<>(data.getHeaderNames()).size()!=data.getHeaderNames().size()) {
                throw new IOException("Membership requires unique contrast, group and region_id columns");
            }
            for (var row:data) {
                String name=row.get("contrast"), id=row.get("region_id");
                if (name.isBlank() || id.isBlank()) throw new IOException("Missing contrast or region ID in membership row " + row.getRecordNumber());
                var g=groups.computeIfAbsent(name,Groups::new);
                Set<String> members=switch(row.get("group")) {
                    case "foreground" -> g.foreground;
                    case "background" -> g.background;
                    default -> throw new IOException("Use foreground or background in membership row " + row.getRecordNumber());
                };
                if (!members.add(id)) g.duplicates++;
            }
        }
        if(groups.isEmpty()) throw new IOException("Supply at least one region contrast");
        return groups;
    }

    private static List<String> indexScores(Path path, Map<String,Integer> rows, RandomAccessFile matrix) throws IOException {
        try(var reader=FollowupSupport.textReader(path);var data=TSV.parse(reader)) {
            List<String> header=data.getHeaderNames();
            if (header.size()<2 || !header.get(0).equals("region_id") || header.stream().anyMatch(String::isBlank)
                    || new HashSet<>(header).size()!=header.size()) throw new IOException("Scores require region_id then unique motif identifiers");
            int n=header.size()-1;long width=8L*n;
            var bytes=ByteBuffer.allocate(Math.multiplyExact(8,n));
            var seen=new boolean[rows.size()];
            for (var row:data) {
                String region=row.get(0);
                Integer index=rows.get(region);
                if(index==null) continue;
                if(seen[index]) throw new IOException("Repeated score row for selected region " + region);
                if(row.size()!=header.size()) throw new IOException("Wrong number of motif scores in " + region);
                seen[index]=true;bytes.clear();
                for(int j=0;j<n;j++) {
                    double v;
                    try {v=Double.parseDouble(row.get(j+1));}
                    catch(NumberFormatException e) {throw new IOException("Invalid numerical score at " + region + ", " + header.get(j+1),e);}
                    if(!Double.isFinite(v) || v<0) throw new IOException("Supply finite nonnegative CRM scores at " + region + ", " + header.get(j+1));
                    bytes.putDouble(v);
                }
                matrix.seek(Math.multiplyExact((long)index,width));matrix.write(bytes.array());
            }
            for(var r:rows.entrySet()) if(!seen[r.getValue()]) throw new IOException("Missing score row for " + r.getKey()
                    + ". Supply scores for every mapped region in both effective groups");
            return List.copyOf(header.subList(1,header.size()));
        }
    }

    private record Test(double meanFg,double meanBg,double logFold,double z,double p) {}

    private static void analyze(Path work, Map<String,Groups> groups, Map<String,Integer> rows,
                                List<String> motifs,RandomAccessFile scores,Settings settings,List<String> warnings) throws IOException {
        int blockSize=(int)Math.min(motifs.size(),Math.max(1L,BLOCK_BYTES/(8L*rows.size())));
        try (var stats=VariantScoreAnalysis.output(work,"statistics.tsv","contrast","motif","n_fg","n_bg",
                "mean_fg","mean_bg","log2fc","z","p","adjusted_p","selected","foreground_hit_count");
             var hits=VariantScoreAnalysis.output(work,"hits.tsv","contrast","motif","region_id","score");
             var membership=VariantScoreAnalysis.output(work,"groups.tsv","contrast","group","region_id")) {
            for (Groups g:groups.values()) {
                for(String r:g.foreground) membership.printRecord(g.name,"foreground",r);
                for(String r:g.background) membership.printRecord(g.name,"background",r);
                int[] fg=g.foreground.stream().mapToInt(rows::get).toArray(), bg=g.background.stream().mapToInt(rows::get).toArray();
                String[] fgNames=g.foreground.toArray(String[]::new);
                var tests=new Test[motifs.size()]; double[] p=new double[tests.length];
                for(int start=0;start<tests.length;start+=blockSize) {
                    int size=Math.min(blockSize,tests.length-start);
                    double[][] x=block(scores,fg,motifs.size(),start,size),y=block(scores,bg,motifs.size(),start,size);
                    for(int i=0;i<size;i++) { tests[start+i]=test(x[i],y[i]);p[start+i]=tests[start+i].p; }
                }
                double[] adj=settings.correction.equals("bh")?ScdrsScores.benjaminiHochberg(p):
                        Arrays.stream(p).map(v->Math.min(1.0,v*p.length)).toArray();
                int enriched=0;
                for(int start=0;start<tests.length;start+=blockSize) {
                    int size=Math.min(blockSize,tests.length-start);double[][] x=null;
                    for(int i=0;i<size;i++) {
                        int j=start+i;Test t=tests[j];String motif=motifs.get(j);
                        boolean selected=adj[j]<=settings.adjustedP && t.logFold>=settings.logFold && t.meanFg>=settings.meanFg;
                        long count=0;
                        if(selected) {
                            enriched++;
                            if(x==null) x=block(scores,fg,motifs.size(),start,size);
                            for(int k=0;k<fg.length;k++) if(x[i][k]>settings.hit) {
                                hits.printRecord(g.name,motif,fgNames[k],x[i][k]);count++;
                            }
                        }
                        stats.printRecord(g.name,motif,fg.length,bg.length,t.meanFg,t.meanBg,t.logFold,t.z,t.p,adj[j],
                                selected,selected?Long.toString(count):"");
                    }
                }
                if(enriched==0) warnings.add(g.name + ": no motif passed the supplied cutoffs. Review statistics.tsv and the effective background.");
            }
        }
    }

    private static double[][] block(RandomAccessFile file,int[] group,int n,int start,int width) throws IOException {
        double[][] out=new double[width][group.length];var bytes=ByteBuffer.allocate(8*width);
        for(int i=0;i<group.length;i++) {
            file.seek(8L*((long)group[i]*n+start));bytes.clear();file.readFully(bytes.array());
            for(int j=0;j<width;j++) out[j][i]=bytes.getDouble();
        }
        return out;
    }

    private static Test test(double[] x,double[] y) {
        double mx=Arrays.stream(x).average().orElseThrow(), my=Arrays.stream(y).average().orElseThrow();
        double ratio=(mx+EPSILON)/(my+EPSILON);
        int exponent=Math.getExponent(ratio);
        double log=Math.log(Math.scalb(ratio,-exponent))/Math.log(2)+exponent;
        Arrays.sort(x);Arrays.sort(y);
        int low=0,high=0;double u=0.0;
        for(double v:x) {
            while(low<y.length && y[low]<v)low++;
            high=Math.max(high,low);
            while(high<y.length && y[high]==v) high++;
            u += low + 0.5*(high-low);
        }
        double product=(double)x.length*y.length;
        double z=(u-0.5*product)/Math.sqrt(product*((double)x.length+y.length+1)/12.0);
        // The measured 1.0a2 result uses subtraction from the positive CDF; this can round small P values to zero.
        double p=2*(1-Normal.cumulative(Math.abs(z),0,1,true,false));
        return new Test(mx,my,log,z,p);
    }
}
