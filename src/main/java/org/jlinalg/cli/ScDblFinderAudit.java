/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.singlecell.ScDblFinderMath.*;

/** Complete exported rows and numerical diagnostics; no independent forest or RDS decode. */
final class ScDblFinderAudit {
    private ScDblFinderAudit() { }
    record Result(Map<String,Object> summary,List<String> ids,double[] scores,boolean[] calls,boolean[] explicitKeep) { }
    static void close(double a,double b,String field)throws IOException {
        if(!Double.isFinite(a)||!Double.isFinite(b)||Math.abs(a-b)>3e-14*Math.max(Math.abs(a),Math.abs(b))+32*Math.max(Math.ulp(a),Math.ulp(b)))throw new IOException("Original scDblFinder numerical diagnostic differs: "+field);
    }
    static boolean bit(double x)throws IOException {if(x!=0&&x!=1)throw new IOException("Original logical output must be exactly0 or1");return x==1;}
    static List<String> unique(Object x,int n,String what)throws IOException {
        var values=strings(x);if(values.size()!=n||new HashSet<>(values).size()!=n||values.stream().anyMatch(String::isEmpty))throw new IOException("Complete original unique "+what+" required; no identifier repair");return values;
    }
    static Result run(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path root=bundle.resolve("source/native-output");var md=object(json(root.resolve("metadata.json"),67_108_864));
        keys(md,"schema_version","storage","rows","observed_cells","row_ids","original_cell_ids","fields","groups","source_row_identity","cluster_groups","sample_observed_counts","global_rate","rate_per_thousand","original_classifier_comparison","diagnostic_comparison","independent_raw_RDS_or_classifier_reconstruction");
        integer(md.get("schema_version"),1,1);
        if(!"FINITE_FLOAT64_LE".equals(md.get("storage"))||!"score > threshold".equals(md.get("original_classifier_comparison"))||!"score >= threshold".equals(md.get("diagnostic_comparison"))||!Boolean.FALSE.equals(md.get("independent_raw_RDS_or_classifier_reconstruction")))throw new IOException("Original scDblFinder numeric schema differs");
        int m=(int)integer(md.get("rows"),1,integer(request.get("maximum_model_rows"),1,10_000_000));int n=(int)integer(md.get("observed_cells"),1,m);
        var ids=strings(md.get("row_ids"));if(ids.size()!=m||ids.stream().anyMatch(String::isEmpty)||!"ORIGINAL_SAMPLE_GROUP_AND_MODEL_ROW_ORDINAL".equals(md.get("source_row_identity")))throw new IOException("Complete original source row identities required; no artificial identifier repair");var original=unique(md.get("original_cell_ids"),n,"input cell IDs");
        var fields=object(md.get("fields"));keys(fields,"score","class_doublet","is_real","threshold","original_row");
        long cap=integer(request.get("maximum_numeric_bytes"),8,2_000_000_000);
        if(8L*(4L*m+n)>cap)throw new IOException("Complete scDblFinder numeric capacity exceeded; no row prefix admitted");
        double[] scores=MungeSumstatsAudit.field(root,"score",fields,m,cap,check),classes=MungeSumstatsAudit.field(root,"class_doublet",fields,m,cap,check),observed=MungeSumstatsAudit.field(root,"is_real",fields,m,cap,check),thresholds=MungeSumstatsAudit.field(root,"threshold",fields,m,cap,check),mapping=MungeSumstatsAudit.field(root,"original_row",fields,n,cap,check);
        boolean[] real=new boolean[m],sourceCalls=new boolean[m];int realCount=0;
        boolean[] inferred=originalDoubletCalls(scores,thresholds);
        for(int i=0;i<m;i++){
            check.run();real[i]=bit(observed[i]);sourceCalls[i]=bit(classes[i]);if(real[i])realCount++;
            if(scores[i]<0||scores[i]>1||sourceCalls[i]!=inferred[i])throw new IOException("Original score/class threshold relationship differs at complete model row "+(i+1));
        }
        if(realCount!=n)throw new IOException("Complete original observed-cell population differs");
        var groups=list(md.get("groups"));var counts=list(md.get("sample_observed_counts"));if(groups.isEmpty()||counts.size()!=groups.size())throw new IOException("Complete source sample groups required");
        boolean[] visited=new boolean[m];var groupByLabel=new HashMap<String,Set<Integer>>();long[] sampleCounts=new long[groups.size()];long diagnosticChecks=0;
        for(int g=0;g<groups.size();g++){
            var group=object(groups.get(g));keys(group,"label","rows","threshold","observed_cells","diagnostics");String label=text(group.get("label"));var rows=list(group.get("rows"));double th=CellTypistRequest.number(group.get("threshold"));
            if(label.isEmpty()||rows.isEmpty()||groupByLabel.containsKey(label))throw new IOException("Unique complete original source group required");
            boolean[] gr=new boolean[rows.size()];double[] gs=new double[rows.size()];Set<Integer> realRows=new HashSet<>();Set<String> groupNames=new HashSet<>();
            for(int j=0;j<rows.size();j++){int row=(int)integer(rows.get(j),1,m)-1;if(visited[row]||!groupNames.add(ids.get(row)))throw new IOException("Duplicated source-group row or within-sample row identity");visited[row]=true;close(th,thresholds[row],"mapped source threshold");gr[j]=real[row];gs[j]=scores[row];if(real[row])realRows.add(row);}
            sampleCounts[g]=realRows.size();if(sampleCounts[g]!=integer(group.get("observed_cells"),1,n)||sampleCounts[g]!=integer(counts.get(g),1,n))throw new IOException("Original sample population differs");
            groupByLabel.put(label,realRows);var d=object(group.get("diagnostics"));keys(d,"FNR","FDR","FPR");
            close(falseNegativeRate(gr,gs,th,0),CellTypistRequest.number(d.get("FNR")),"FNR");
            close(falseDiscoveryRate(gr,gs,th),CellTypistRequest.number(d.get("FDR")),"FDR");
            close(falsePositiveRate(gr,gs,th),CellTypistRequest.number(d.get("FPR")),"FPR");diagnosticChecks+=3;
        }
        for(boolean value:visited)if(!value)throw new IOException("Incomplete original source-group coverage");
        var options=object(request.get("scdblfinder_arguments"));Double rate=options.get("dbr")==null?null:CellTypistRequest.number(options.get("dbr"));
        double per1k=options.get("dbr.per1k")==null?.008:CellTypistRequest.number(options.get("dbr.per1k"));close(per1k,CellTypistRequest.number(md.get("rate_per_thousand")),"declared per-thousand rate");
        close(globalDoubletRate(sampleCounts,rate==null?null:new double[]{rate},per1k),CellTypistRequest.number(md.get("global_rate")),"sample-weighted global rate");diagnosticChecks++;
        var clusterGroups=list(md.get("cluster_groups"));Set<String> clustered=new HashSet<>();long pairChecks=0;
        for(Object value:clusterGroups){
            var group=object(value);keys(group,"group","original_rows","labels","level_order","sizes","expected_heterotypic","homotypic");String label=text(group.get("group"));
            if(!groupByLabel.containsKey(label)||!clustered.add(label))throw new IOException("Original cluster diagnostic group differs");
            var rows=list(group.get("original_rows"));var labels=strings(group.get("labels"));var levels=strings(group.get("level_order"));var sizes=list(group.get("sizes"));
            if(rows.size()!=labels.size()||levels.isEmpty()||levels.size()!=sizes.size()||new HashSet<>(levels).size()!=levels.size())throw new IOException("Complete explicit original cluster labels required");
            var actual=new HashMap<String,Long>();Set<Integer> seen=new HashSet<>();
            for(int i=0;i<rows.size();i++){int row=(int)integer(rows.get(i),1,m)-1;if(!seen.add(row)||!groupByLabel.get(label).contains(row)||labels.get(i).isEmpty())throw new IOException("Original cluster-cell coverage differs");actual.merge(labels.get(i),1L,Long::sum);}
            if(!seen.equals(groupByLabel.get(label))||!actual.keySet().equals(new HashSet<>(levels)))throw new IOException("Original used cluster population differs");
            long[] cs=new long[levels.size()];for(int i=0;i<cs.length;i++){cs[i]=integer(sizes.get(i),1,n);if(cs[i]!=actual.get(levels.get(i)))throw new IOException("Original whole-cluster size differs");}
            long capacity=integer(request.get("maximum_cluster_products"),1,100_000_000);
            close(homotypicProportion(cs,capacity),CellTypistRequest.number(group.get("homotypic")),"homotypic proportion");
            var expected=list(group.get("expected_heterotypic"));var pairs=expectedDoublets(cs,rate,per1k,true,(int)capacity);
            if(expected.size()!=pairs.size())throw new IOException("Complete original expected-pair population differs");
            for(int i=0;i<pairs.size();i++)close(pairs.get(i).expected(),CellTypistRequest.number(expected.get(i)),"expected heterotypic pair");pairChecks+=pairs.size()+1;
        }
        if(!clustered.isEmpty()&&!clustered.equals(groupByLabel.keySet()))throw new IOException("Incomplete original cluster-group coverage");
        if(request.get("clusters")!=null&&!Boolean.FALSE.equals(request.get("clusters"))&&!clustered.equals(groupByLabel.keySet()))throw new IOException("Requested original cluster diagnostics are incomplete");
        double[] originalScores=new double[n];boolean[] originalCalls=new boolean[n];Set<Integer> seen=new HashSet<>();long sourceDoublets=0;
        for(int i=0;i<n;i++){double raw=mapping[i];int row=(int)raw-1;if(raw!=row+1||row<0||row>=m||!real[row]||!seen.add(row)||!original.get(i).equals(ids.get(row)))throw new IOException("Exact original input-cell mapping differs; no identifier repair");originalScores[i]=scores[row];originalCalls[i]=sourceCalls[row];if(sourceCalls[row])sourceDoublets++;}
        var criterion=object(request.get("score_criterion"));String mode=text(criterion.get("mode"));boolean[] keep=mode.equals("NONE")?null:keptByDeclaredScore(originalScores,CellTypistRequest.number(criterion.get("threshold")),ScoreCriterion.valueOf(mode));long kept=0;if(keep!=null)for(boolean k:keep)if(k)kept++;
        var summary=new LinkedHashMap<String,Object>();summary.put("status","PASS_COMPLETE_SCDBLFINDER_EXPORTED_NUMERICS_AND_SOURCE_CALLS");summary.put("observed_cells",n);summary.put("all_model_rows",m);summary.put("artificial_rows",m-n);summary.put("original_doublet_calls",sourceDoublets);summary.put("source_groups",groups.size());summary.put("native_diagnostic_checks",diagnosticChecks);summary.put("native_cluster_pair_checks",pairChecks);summary.put("declared_score_criterion",criterion);summary.put("criterion_requested",keep!=null);if(keep!=null)summary.put("declared_score_kept_cells",kept);summary.put("independent_classifier_or_raw_RDS_reconstruction",false);summary.put("whole_paper_reproduced",false);summary.put("whole_goal_complete",false);
        return new Result(summary,original,originalScores,originalCalls,keep);
    }
    static void writeCells(Path output,Result result)throws IOException {
        try(var out=Files.newBufferedWriter(output,java.nio.charset.StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)){
            out.write("cell_id,score,original_class,declared_score_keep\n");
            for(int i=0;i<result.ids.size();i++)out.write('"'+result.ids.get(i).replace("\"","\"\"")+"\","+Double.toString(result.scores[i])+','+(result.calls[i]?"doublet":"singlet")+','+(result.explicitKeep==null?"not_requested":Boolean.toString(result.explicitKeep[i]))+'\n');
        }
    }
}
