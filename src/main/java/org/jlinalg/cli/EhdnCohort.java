/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.ExpansionHunterCli.*;
import static org.jlinalg.cli.EhdnIntervals.*;

final class EhdnCohort {
    private final boolean locus,outlier;
    private final int cutoff,permutations;
    private final EhdnStatistics stats;
    private final Index<Bed> targets;
    private long seen,tested,reported;

    private EhdnCohort(String op,int cutoff,int permutations,EhdnStatistics stats,Index<Bed> targets) {
        locus=op.endsWith("-locus");outlier=op.startsWith("outlier");this.cutoff=cutoff;
        this.permutations=permutations;this.stats=stats;this.targets=targets;
    }
    private static Map<String,String> assignments(Path path) throws IOException {
        var samples=new LinkedHashMap<String,String>();
        try(var in=FollowupSupport.textReader(path)) {
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.strip().split("\\s+");
                if(samples.isEmpty() && f.length==3 && f[0].equals("sample_id") && f[1].equals("status")) continue;
                if(f.length!=3 || !(f[1].equals("case") || f[1].equals("control")) || samples.put(f[0],f[1])!=null)
                    throw new IOException("Expected one unique sample_id, case|control and profile path per manifest row");
            }
        }
        return samples;
    }
    private static int permutations(String method) throws IOException {
        if(method.equals("normal")) return -1;
        if(!method.startsWith("permute_")) throw new IOException("Use --test-params normal or permute_N");
        return Math.toIntExact(count(method.substring(8),"permutations"));
    }
    private static String values(Map<String,Double> counts,boolean identifiers,boolean rounded) {
        StringJoiner join=new StringJoiner(",");
        counts.forEach((s,v)->join.add((identifiers?s+":":"")+(rounded?EhdnStatistics.twoDecimals(v):v.toString())));
        return join.toString();
    }
    private void feature(String motif,String region,Map<String,Double> counts,BufferedWriter out) throws IOException {
        seen++;
        if(!outlier) {
            if(counts.isEmpty()) throw new IOException("Empty sparse count map at "+motif+" "+region);
            if(Collections.max(counts.values())<cutoff) return;
        }
        boolean unaligned="unaligned".equals(region);
        Span span=locus && !unaligned?Span.parse(region):null;
        if(targets!=null) {
            if(unaligned) throw new IOException("The v0.9.0 target-region filter cannot parse an unaligned record");
            if(targets.get(span.chrom(),span.start(),span.end()).isEmpty()) return;
        }
        if(outlier && unaligned) return;
        tested++;
        String prefix=locus && span!=null?span.chrom()+"\t"+span.start()+"\t"+span.end()+"\t"+motif:motif;
        if(outlier) {
            var score=stats.outlier(counts);
            if(score.high().isEmpty()) return;
            write(out,prefix,EhdnStatistics.twoDecimals(score.top()),values(score.high(),true,true),values(counts,false,true));
        } else {
            double p=stats.pvalue(counts,permutations);
            if(unaligned) return; // Included in the upstream multiple-test denominator, omitted from the locus output.
            write(out,p,values(counts,true,false),prefix);
        }
        reported++;
    }
    static void run(String op,Map<String,String> opt,Path work,Map<String,Object> meta,List<String> warnings) throws IOException {
        Path manifest=input(opt,"manifest",meta),profile=input(opt,"multisample-profile",meta);
        boolean locus=op.endsWith("-locus"),outlier=op.startsWith("outlier");
        int min=FollowupSupport.integer(opt,locus?"min-inrepeat-reads":"min-inrepeat-read-pairs",5,0,Integer.MAX_VALUE);
        int perm=permutations(opt.getOrDefault("test-params","normal"));
        var assignments=assignments(manifest);var stats=new EhdnStatistics(assignments);
        if(stats.cases()==0 || (!outlier && stats.controls()==0)) throw new IOException("Supply at least one case and, for case-control analysis, one control");
        var depths=EhdnProfile.depths(profile);
        long outside=depths.keySet().stream().filter(s->!assignments.containsKey(s)).count();
        long absent=assignments.keySet().stream().filter(s->!depths.containsKey(s)).count();
        if(outside+absent>0) warnings.add("Profile and manifest sample sets differ. "+outside+" profile-only samples can affect magnitude filtering; "+absent+" manifest-only samples have no profile evidence and contribute zero counts. Check sample identities.");
        var targets=opt.containsKey("target-regions")?index(beds(input(opt,"target-regions",meta),false,true),true):null;
        var analysis=new EhdnCohort(op,min,perm,stats,targets);
        Path tmp=work.resolve("tested.tmp");
        try(var result=Files.newBufferedWriter(work.resolve("results.tsv"))) {
            result.write((locus?"contig\tstart\tend\t":"")+"motif\t"+(outlier?"top_case_zscore\thigh_case_counts\tcounts\n":"pvalue\tbonf_pvalue\tcounts\n"));
            if(outlier) EhdnProfile.visit(profile,locus,depths,(m,r,c)->analysis.feature(m,r,c,result));
            else {
                try(var spool=Files.newBufferedWriter(tmp)) {
                    EhdnProfile.visit(profile,locus,depths,(m,r,c)->analysis.feature(m,r,c,spool));
                }
                try(var in=Files.newBufferedReader(tmp)) {
                    for(String line;(line=in.readLine())!=null;) {
                        String[] f=line.split("\t",3);double p=Double.parseDouble(f[0]);
                        write(result,f[2],p,Math.min(1,p*analysis.tested),f[1]);
                    }
                } finally {Files.delete(tmp);}
            }
        }
        try(var summary=Files.newBufferedWriter(work.resolve("summary.tsv"))) {
            write(summary,"features_seen","tested","reported","cases","controls","bonferroni_tests");
            write(summary,analysis.seen,analysis.tested,analysis.reported,stats.cases(),stats.controls(),outlier?null:analysis.tested);
        }
        if(analysis.reported==0) warnings.add("No results met the selected criteria. Inspect cohort membership, coverage and region or count filters.");
        if(analysis.tested>analysis.reported && !outlier) warnings.add("The original unaligned entries contribute to the testing denominator and have no coordinates to report.");
        meta.put("normalized_depth",40);meta.put("source_seed",42);meta.put("tested",analysis.tested);meta.put("reported",analysis.reported);
    }
}
