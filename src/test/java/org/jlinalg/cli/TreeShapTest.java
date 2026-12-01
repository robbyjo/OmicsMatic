/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.lang.reflect.Array;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import org.jlinalg.omics.ml.TreeShap;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class TreeShapTest {
    @TempDir Path temporary;
    static final TreeShap.Limits LIMITS=new TreeShap.Limits(100000,10000,100,10000,512,10000000,100000000,100000000000L);
    static Map<String,Object> capacities(){return Map.of("maximum_json_bytes",134217728,"maximum_rows",100000,"maximum_features",10000,"maximum_outputs",100,"maximum_trees",10000,"maximum_depth",512,"maximum_nodes",10000000,"maximum_result_values",100000000,"maximum_node_visits",100000000000L);}
    Path fixture()throws Exception{return Path.of(getClass().getResource("/org/jlinalg/omics/shap0421/SOURCE.json").toURI()).getParent();}
    Map<String,Object> mutable(Map<?,?> source)throws IOException {var result=new LinkedHashMap<String,Object>();for(var e:source.entrySet())result.put(text(e.getKey()),e.getValue());return result;}
    TreeShap.Tree split(double[] weights,double[][] values,int defaultChild){return new TreeShap.Tree(new int[]{1,-1,-1},new int[]{2,-1,-1},new int[]{defaultChild,-1,-1},new int[]{0,-2,-2},new double[]{.5,-2,-2},weights,values);}
    TreeShap.Ensemble simple(TreeShap.Precision precision,int missing){return new TreeShap.Ensemble(2,new double[]{1},List.of(split(new double[]{4,3,1},new double[][]{{999},{-2},{6}},missing)),precision);}
    long equalValues(Object expected,Object actual)throws Exception {
        if(expected instanceof List<?> values){assertTrue(actual.getClass().isArray());assertEquals(values.size(),Array.getLength(actual));long count=0;for(int i=0;i<values.size();i++)count+=equalValues(values.get(i),Array.get(actual,i));return count;}
        double e=TreeShapData.numbers(List.of(expected),false)[0],a=((Number)actual).doubleValue();assertEquals(e,a,2e-11+2e-11*Math.abs(e));return 1;
    }
    Path request(Path folder,Map<String,Object> caps)throws Exception {Path file=temporary.resolve(UUID.randomUUID()+".json");writeJson(file,Map.of("schema_version",1,"operation","NATIVE_TREE_PATH_DEPENDENT","model",folder.resolve("model.json").toString(),"observations",folder.resolve("observations.json").toString(),"capacities",caps));return file;}
    int run(Path request,Path out){return TreeShapToolsCli.run(new String[]{"--request",request.toString(),"--out",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream()));}

    @Test void all661OriginalRowsMatchEveryOriginalOutputAndAllCompleteFixturePins()throws Exception {
        Path base=fixture();var index=object(json(base.resolve("FILES.json"),4194304));for(var entry:object(index.get("files")).entrySet())assertEquals(fingerprint(entry.getValue(),134217728),pin(base.resolve(text(entry.getKey())),134217728,()->{}));
        var source=object(json(base.resolve("SOURCE.json"),4194304));long rows=0,count=0;int cases=0,independent=0;
        for(Object c:list(source.get("cases"))){var record=object(c);Path input=base.resolve(text(record.get("name")));var expected=object(json(input.resolve("expected.json"),134217728));var actual=TreeShapToolsCli.calculate(input,TreeShapData.bounds(capacities()));for(String key:List.of("expected_value","predictions","values","mean_absolute_values"))count+=equalValues(expected.get(key),actual.get(key));rows+=integer(record.get("rows"),1,1000000);if(Boolean.TRUE.equals(expected.get("independent_all_coalitions_checked")))independent++;cases++;}
        assertEquals(7,cases);assertEquals(6,independent);assertEquals(661,rows);assertEquals(29172,count);System.out.println("TREE_SHAP_COMPLETE_ORIGINAL_ROWS 661 COMPARED_VALUES 29172");
    }
    @Test void closedFormOneSplitRetainsOffsetAndEveryUnusedFeature()throws Exception {
        var r=TreeShap.explain(simple(TreeShap.Precision.FLOAT64,1),new double[][]{{0,9},{1,5}},LIMITS);assertArrayEquals(new double[]{1},r.expectedValue());assertArrayEquals(new double[]{-1},r.predictions()[0]);assertArrayEquals(new double[]{7},r.predictions()[1]);assertEquals(-2,r.values()[0][0][0]);assertEquals(6,r.values()[1][0][0]);assertEquals(0,r.values()[0][1][0]);assertEquals(4,r.meanAbsoluteValues()[0][0]);assertEquals(6,r.nodeVisits());
    }
    @Test void sourceInternalExpectationsAreInitializedWithoutRewritingCallerArrays()throws Exception {
        double[][] values={{999},{-2},{6}};int[] left={1,-1,-1};double[] weights={4,3,1};var tree=new TreeShap.Tree(left,new int[]{2,-1,-1},new int[]{1,-1,-1},new int[]{0,-2,-2},new double[]{.5,-2,-2},weights,values);assertEquals(999,values[0][0]);values[1][0]=500;left[0]=0;weights[1]=100;
        double[] offset={1};var trees=new ArrayList<>(List.of(tree));var model=new TreeShap.Ensemble(1,offset,trees,TreeShap.Precision.FLOAT64);offset[0]=50;trees.clear();var r=TreeShap.explain(model,new double[][]{{0}},LIMITS);assertEquals(1,r.expectedValue()[0]);assertEquals(-1,r.predictions()[0][0]);
    }
    @Test void equalityUsesSourceCppLessThanOrEqualAndDeclaredFloat32Casting()throws Exception {
        double next=Math.nextUp(.5);var f32=TreeShap.explain(simple(TreeShap.Precision.FLOAT32,1),new double[][]{{.5,0},{next,0}},LIMITS);var f64=TreeShap.explain(simple(TreeShap.Precision.FLOAT64,1),new double[][]{{.5,0},{next,0}},LIMITS);assertEquals(-1,f32.predictions()[1][0]);assertEquals(7,f64.predictions()[1][0]);assertEquals(-1,f64.predictions()[0][0]);
    }
    @Test void nanUsesTheLiteralDefaultChildAndInfiniteInputsAreNotImputed()throws Exception {
        double[][] input={{Double.NaN,0},{Double.POSITIVE_INFINITY,0},{Double.NEGATIVE_INFINITY,0},{1e300,0}};var r=TreeShap.explain(simple(TreeShap.Precision.FLOAT32,2),input,LIMITS);assertEquals(7,r.predictions()[0][0]);assertEquals(7,r.predictions()[1][0]);assertEquals(-1,r.predictions()[2][0]);assertEquals(7,r.predictions()[3][0]);assertEquals(1,r.missingInputCells());assertEquals(2,r.infiniteInputCells());assertEquals(1,r.float32OverflowCells());assertTrue(Double.isNaN(input[0][0]));assertEquals(1e300,input[3][0]);
    }
    @Test void everyCapacityRefusesTheWholePopulationRatherThanReturningAPrefix()throws Exception {
        var model=simple(TreeShap.Precision.FLOAT64,1);double[][] input={{0,0},{1,1}};
        for(var limit:List.of(new TreeShap.Limits(1,2,1,1,1,3,4,6),new TreeShap.Limits(2,1,1,1,1,3,4,6),new TreeShap.Limits(2,2,1,1,0,3,4,6),new TreeShap.Limits(2,2,1,1,1,2,4,6),new TreeShap.Limits(2,2,1,1,1,3,3,6),new TreeShap.Limits(2,2,1,1,1,3,4,5)))assertThrows(IOException.class,()->TreeShap.explain(model,input,limit));
        assertThrows(IllegalArgumentException.class,()->new TreeShap.Limits(1,1,1,1,513,1,1,1));
    }
    @Test void zeroLeafCoverCannotBecomeSmoothedTrainingSupport() {
        var tree=split(new double[]{1,1,0},new double[][]{{0},{0},{1}},1);var model=new TreeShap.Ensemble(1,new double[]{0},List.of(tree),TreeShap.Precision.FLOAT32);assertThrows(IOException.class,()->TreeShap.explain(model,new double[][]{{1}},LIMITS));
    }
    @Test void invalidChildGraphsAndDefaultBranchesAreRefused() {
        for(int[] left:List.of(new int[]{0,-1,-1},new int[]{1,0,-1},new int[]{1,-1,1},new int[]{9,-1,-1}))assertThrows(IllegalArgumentException.class,()->new TreeShap.Tree(left,new int[]{2,-1,-1},new int[]{1,-1,-1},new int[]{0,-2,-2},new double[]{.5,-2,-2},new double[]{4,3,1},new double[][]{{0},{0},{1}}));
        assertThrows(IllegalArgumentException.class,()->split(new double[]{4,3,1},new double[][]{{0},{0},{1}},0));
    }
    @Test void nonfiniteTreeParametersAndInconsistentTrainingCoversAreNotRepaired() {
        for(double[] weights:List.of(new double[]{3,3,1},new double[]{4,-1,5},new double[]{Double.NaN,3,1}))assertThrows(IllegalArgumentException.class,()->split(weights,new double[][]{{0},{0},{1}},1));
        assertThrows(IllegalArgumentException.class,()->split(new double[]{4,3,1},new double[][]{{0},{Double.NaN},{1}},1));
    }
    @Test void incompleteObservationAndFeaturePopulationsAreRefused() {
        var model=simple(TreeShap.Precision.FLOAT64,1);assertThrows(IOException.class,()->TreeShap.explain(model,new double[][]{{0}},LIMITS));assertThrows(IOException.class,()->TreeShap.explain(model,new double[0][],LIMITS));assertThrows(IllegalArgumentException.class,()->new TreeShap.Ensemble(1,new double[]{0,0},List.of(split(new double[]{4,3,1},new double[][]{{0},{0},{1}},1)),TreeShap.Precision.FLOAT64));
    }
    @Test void interruptedCalculationCannotReturnACompletedResult()throws Exception {
        var model=simple(TreeShap.Precision.FLOAT64,1);try{Thread.currentThread().interrupt();assertThrows(IOException.class,()->TreeShap.explain(model,new double[][]{{0,0}},LIMITS));}finally{Thread.interrupted();}
    }
    @Test void immutableModelSupportsConcurrentIndependentResults()throws Exception {
        var model=simple(TreeShap.Precision.FLOAT64,1);ExecutorService pool=Executors.newFixedThreadPool(2);try{var a=pool.submit(()->TreeShap.explain(model,new double[][]{{0,0}},LIMITS));var b=pool.submit(()->TreeShap.explain(model,new double[][]{{1,0}},LIMITS));assertEquals(-2,a.get().values()[0][0][0]);assertEquals(6,b.get().values()[0][0][0]);}finally{pool.shutdownNow();assertTrue(pool.awaitTermination(10,TimeUnit.SECONDS));}
    }
    @Test void cliCapturesEveryInputAndReplaysWithoutOriginalProducerPaths()throws Exception {
        Path base=Files.createDirectory(temporary.resolve("original-inputs"));Files.copy(fixture().resolve("weighted-binary/model.json"),base.resolve("model.json"));Files.copy(fixture().resolve("weighted-binary/observations.json"),base.resolve("observations.json"));Path request=request(base,capacities()),out=temporary.resolve("complete");assertEquals(0,run(request,out));assertTrue(Files.isRegularFile(out.resolve("COMPLETED.json")));TreeShapToolsCli.verify(out);byte[] before=Files.readAllBytes(out.resolve("attributions.json"));assertEquals(2,run(request,out));assertArrayEquals(before,Files.readAllBytes(out.resolve("attributions.json")));Files.delete(base.resolve("model.json"));Files.delete(base.resolve("observations.json"));Files.delete(base);
        Path moved=temporary.resolve("relocated");Files.move(out,moved);TreeShapToolsCli.verify(moved);
    }
    @Test void duplicateLiteralLabelsAreRetainedByPosition()throws Exception {
        Path folder=Files.createDirectory(temporary.resolve("labels"));var model=mutable(object(json(fixture().resolve("weighted-binary/model.json"),134217728)));var observations=mutable(object(json(fixture().resolve("weighted-binary/observations.json"),134217728)));var names=new ArrayList<>(TreeShapData.strings(model.get("feature_names")));names.set(1,names.get(0));model.put("feature_names",names);observations.put("feature_names",names);var ids=new ArrayList<>(TreeShapData.strings(observations.get("row_ids")));ids.set(1,ids.get(0));observations.put("row_ids",ids);writeJson(folder.resolve("model.json"),model);writeJson(folder.resolve("observations.json"),observations);
        var result=TreeShapToolsCli.calculate(folder,TreeShapData.bounds(capacities()));assertEquals(names,result.get("feature_names"));assertEquals(ids,result.get("row_ids"));
    }
    @Test void anUnchangedInputCannotBePairedWithAResealedAlteredOutput()throws Exception {
        Path out=temporary.resolve("reseal");assertEquals(0,run(request(fixture().resolve("stumps"),capacities()),out));var result=mutable(object(json(out.resolve("attributions.json"),134217728)));result.put("expected_value",List.of(999));Files.writeString(out.resolve("attributions.json"),NextflowJson.json(result)+"\n");var marker=mutable(object(json(out.resolve("COMPLETED.json"),1048576)));marker.put("attributions",pin(out.resolve("attributions.json"),134217728,()->{}));Files.writeString(out.resolve("COMPLETED.json"),NextflowJson.json(marker)+"\n");assertThrows(IOException.class,()->TreeShapToolsCli.verify(out));
    }
    @Test void featureReorderingAndLateIncompleteRowsCannotChangeAttributionIdentities()throws Exception {
        Path source=fixture().resolve("weighted-binary"),folder=Files.createDirectory(temporary.resolve("misaligned"));Files.copy(source.resolve("model.json"),folder.resolve("model.json"));var data=mutable(object(json(source.resolve("observations.json"),134217728)));var names=new ArrayList<>(TreeShapData.strings(data.get("feature_names")));Collections.swap(names,0,1);data.put("feature_names",names);writeJson(folder.resolve("observations.json"),data);Path failed=temporary.resolve("alignment-failure");assertEquals(2,run(request(folder,capacities()),failed));assertFalse(Files.exists(failed.resolve("COMPLETED.json")));
        data=mutable(object(json(source.resolve("observations.json"),134217728)));var rows=new ArrayList<Object>(list(data.get("values")));var last=new ArrayList<Object>(list(rows.get(rows.size()-1)));last.remove(last.size()-1);rows.set(rows.size()-1,last);data.put("values",rows);Files.writeString(folder.resolve("observations.json"),NextflowJson.json(data));assertEquals(2,run(request(folder,capacities()),temporary.resolve("late-failure")));
    }
    @Test void latestFailureAndCandidateCannotBeSubstitutedForACompletedAnalysis()throws Exception {
        Path out=temporary.resolve("failed");assertEquals(0,run(request(fixture().resolve("stumps"),capacities()),out));Files.move(out.resolve("COMPLETED.json"),out.resolve("CANDIDATE.json"));assertThrows(IOException.class,()->TreeShapToolsCli.verify(out));Files.move(out.resolve("CANDIDATE.json"),out.resolve("COMPLETED.json"));Files.writeString(out.resolve("FAILURE.json"),"{}");assertThrows(IOException.class,()->TreeShapToolsCli.verify(out));
    }
    @Test void methodSubstitutionMissingInputsAndInvalidDataHaveProminentDifferentOutcomes()throws Exception {
        Path r=request(fixture().resolve("stumps"),capacities());var doc=mutable(object(json(r,4194304)));doc.put("operation","INTERVENTIONAL");Files.writeString(r,NextflowJson.json(doc));Path skipped=temporary.resolve("skip");assertEquals(3,run(r,skipped));assertTrue(Files.readString(skipped.resolve("FAILURE.json")).contains("SKIP3"));assertFalse(Files.exists(skipped.resolve("COMPLETED.json")));assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("Interventional"));
        doc.put("operation","NATIVE_TREE_PATH_DEPENDENT");doc.put("model",temporary.resolve("missing.json").toString());Files.writeString(r,NextflowJson.json(doc));assertEquals(3,run(r,temporary.resolve("missing")));Files.writeString(r,"{}");Path failed=temporary.resolve("invalid");assertEquals(2,run(r,failed));assertTrue(Files.readString(failed.resolve("FAILURE.json")).contains("FAIL2"));
    }
    @Test void preparationExportContainsOnlySourcesLicenceAndAnExplicitNoAnalysisReceipt()throws Exception {
        Path out=temporary.resolve("preparation");assertEquals(0,TreeShapToolsCli.run(new String[]{"--export-preparation",out.toString()},new PrintStream(new ByteArrayOutputStream()),System.err));assertTrue(Files.readString(out.resolve("LICENSE-shap.txt")).contains("Scott Lundberg"));var receipt=object(json(out.resolve("PREPARATION_FILES_EXPORTED.json"),1048576));assertEquals(false,receipt.get("installation_performed"));assertEquals(false,receipt.get("analysis_executed"));assertEquals(3,object(receipt.get("files")).size());
    }
}
