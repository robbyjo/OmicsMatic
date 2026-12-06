/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import jdistlib.Normal;
import jdistlib.SignRank;

/** A one-sided paired comparison within each supplied cohort, model, RBP and control draw. */
final class DeepRipeDisruption {
    private DeepRipeDisruption() { }
    private record Group(String cohort,String model,String rbp,String draw) { }
    private record Test(double statistic,Double p,String method,int nonzero,int tiedGroups) { }
    private static final class Draw {
        final Set<String> ids=new HashSet<>();
        final List<Double> differences=new ArrayList<>();
    }

    static Map<String,Object> run(Path input,Map<String,String> opts,Path out) throws IOException {
        String method=opts.getOrDefault("method","auto");
        if(!Set.of("auto","exact","asymptotic").contains(method)) throw new IOException("Use --method auto, exact or asymptotic");
        boolean correction=FollowupSupport.bool(opts,"continuity",true);
        var groups=new LinkedHashMap<Group,Draw>();
        int incomplete=0;
        try(var reader=FollowupSupport.textReader(input); var rows=Files.newBufferedWriter(out.resolve("paired-effects.tsv"))) {
            String line=reader.readLine();
            if(line==null) throw new IOException("Empty matched-pair table");
            var columns=Arrays.asList(line.split("\\t",-1));
            var expected=List.of("cohort","model","rbp","draw","pair_id","case_variant","control_variant","case_ref_score",
                    "case_alt_score","control_ref_score","control_alt_score");
            if(!columns.containsAll(expected)||new HashSet<>(columns).size()!=columns.size())
                throw new IOException("Distinct columns required, including "+String.join(", ",expected));
            DeepRipeStudy.row(rows,"cohort","model","rbp","draw","pair_id","case_variant","control_variant",
                    "case_absolute_difference","control_absolute_difference","paired_difference","status");
            int lineNumber=1;
            while((line=reader.readLine())!=null) {
                lineNumber++;
                if(line.isBlank()) continue;
                String[] v=line.split("\\t",-1);
                if(v.length!=columns.size()) throw new IOException("Wrong field count at line "+lineNumber);
                var fields=new HashMap<String,String>();
                for(int i=0;i<v.length;i++) fields.put(columns.get(i),v[i]);
                for(String key:expected.subList(0,7)) DeepRipeStudy.required(fields.get(key),key+" at line "+lineNumber);
                var key=new Group(fields.get("cohort"),fields.get("model"),fields.get("rbp"),fields.get("draw"));
                var draw=groups.computeIfAbsent(key,unused->new Draw());
                if(!draw.ids.add(fields.get("pair_id"))) throw new IOException("Duplicate pair_id within a control draw at line "+lineNumber);
                Double a=absolute(fields.get("case_ref_score"),fields.get("case_alt_score"));
                Double b=absolute(fields.get("control_ref_score"),fields.get("control_alt_score"));
                Double diff=a==null||b==null ? null : a-b;
                if(diff==null) incomplete++; else draw.differences.add(diff);
                DeepRipeStudy.row(rows,key.cohort,key.model,key.rbp,key.draw,fields.get("pair_id"),fields.get("case_variant"),
                        fields.get("control_variant"),DeepRipeStudy.asText(a),DeepRipeStudy.asText(b),DeepRipeStudy.asText(diff),
                        diff==null?"MISSING_SCORE":"OK");
            }
        }
        if(groups.isEmpty()) throw new IOException("No explicitly matched pairs");
        int empty=0;
        try(var tests=Files.newBufferedWriter(out.resolve("signed-rank.tsv"))) {
            DeepRipeStudy.row(tests,"cohort","model","rbp","draw","requested_pairs","complete_pairs","nonzero_pairs",
                    "tied_absolute_rank_groups","V","p_greater","method","continuity_correction");
            for(var entry:groups.entrySet()) {
                var k=entry.getKey();var v=entry.getValue();
                Test t=test(v.differences,method,correction);
                if(t.p==null) empty++;
                DeepRipeStudy.row(tests,k.cohort,k.model,k.rbp,k.draw,Integer.toString(v.ids.size()),
                        Integer.toString(v.differences.size()),Integer.toString(t.nonzero),Integer.toString(t.tiedGroups),
                        Double.toString(t.statistic),DeepRipeStudy.asText(t.p),t.method,
                        Boolean.toString(correction && t.method.equals("normal")));
            }
        }
        var warnings=new ArrayList<String>();
        if(incomplete>0) warnings.add(incomplete+" pairs have unavailable scores. See paired-effects.tsv for the affected rows.");
        if(empty>0) warnings.add(empty+" draw groups lack a nonzero complete difference. Their P value is unavailable.");
        return Map.of("groups",groups.size(),"incomplete_pairs",incomplete,"alternative","greater","zero_handling","omitted before ranking",
                "scope","One signed-rank comparison per supplied matched draw. Pair IDs represent user-supplied matches.","warnings",warnings);
    }

    private static Double absolute(String ref,String alt) throws IOException {
        Double a=DeepRipeStudy.probability(ref),b=DeepRipeStudy.probability(alt);
        return a==null||b==null ? null : Math.abs(b-a);
    }

    private static Test test(List<Double> values,String method,boolean correction) throws IOException {
        Double[] sorted=values.stream().filter(x->x!=0.0).sorted(Comparator.comparingDouble(Math::abs)).toArray(Double[]::new);
        int n=sorted.length;
        if(n==0) return new Test(0,null,"no_nonzero_pairs",0,0);
        int[] twiceRanks=new int[n];
        int ties=0;
        long twiceStatistic=0;
        double rankSquares=0;
        for(int start=0;start<n;) {
            int end=start+1;
            while(end<n && Math.abs(sorted[start])==Math.abs(sorted[end])) end++;
            if(end-start>1) ties++;
            int twiceRank=Math.addExact(start+1,end);
            for(int i=start;i<end;i++) {
                twiceRanks[i]=twiceRank;
                if(sorted[i]>0) twiceStatistic+=twiceRank;
            }
            rankSquares+=(end-start)*Math.pow(twiceRank/2.0,2);
            start=end;
        }
        double statistic=twiceStatistic/2.0;
        if(method.equals("asymptotic") || (method.equals("auto") && n>=50)) {
            double centered=statistic-n*(n+1.0)/4.0-(correction ? 0.5 : 0);
            double p=Normal.cumulative(centered/(Math.sqrt(rankSquares)/2.0),0,1,false,false);
            return new Test(statistic,p,"normal",n,ties);
        }
        if(n>200) throw new IOException("Exact signed-rank enumeration is supported for up to 200 nonzero pairs per draw. Use --method auto or asymptotic.");
        if(ties==0) {
            double p=new SignRank(n).cumulative(statistic-1,false,false);
            return new Test(statistic,p,"exact",n,0);
        }
        // Conditional sign randomization. Doubling the ranks represents midranks as integers.
        int bound=n*(n+1);
        double[] ways=new double[bound+1];ways[0]=1;
        int current=0;
        for(int rank:twiceRanks) {
            current+=rank;
            for(int j=current;j>=rank;j--) ways[j]+=ways[j-rank];
        }
        double tail=0;
        for(int j=Math.toIntExact(twiceStatistic);j<=bound;j++) tail+=ways[j];
        return new Test(statistic,Math.scalb(tail,-n),"exact_conditional_midrank",n,ties);
    }
}
