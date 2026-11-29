package org.jlinalg.cli;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.MiloNeighborhoods;
import static org.jlinalg.singlecell.MiloNeighborhoods.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Full original-data reference audit, not an NB/QL, PCA or UMAP refit. */
final class MiloAudit {
    final Limits limits; final Runnable check;
    private MiloAudit(Limits limits,Runnable check){this.limits=limits;this.check=check;}
    static Map<String,Object> run(Path root,Limits limits,Runnable check)throws Exception{return new MiloAudit(limits,check).audit(root);}
    static Map<?,?> meta(Path p)throws Exception{return object(json(p,67_108_864));}
    static int[] integers(Object value)throws Exception {var a=list(value);int[] x=new int[a.size()];for(int i=0;i<x.length;i++)x[i]=(int)integer(a.get(i),0,Integer.MAX_VALUE);return x;}
    static int[][] columns(Object value)throws Exception {var a=list(value);int[][] x=new int[a.size()][];for(int i=0;i<x.length;i++)x[i]=integers(a.get(i));return x;}
    double[] data(Path root,String name,Object description,long...shape)throws Exception{return CellTypistAudit.data(root.resolve(name),description,limits.maximumNumericBytes(),check,shape);}
    static double close(double[] actual,double[] expected,String name,boolean probability)throws Exception {
        if(actual.length!=expected.length)throw new java.io.IOException("Whole source population differs: "+name);double max=0;
        for(int i=0;i<actual.length;i++){
            if(!Double.isFinite(actual[i])||!Double.isFinite(expected[i]))throw new java.io.IOException("No complete finite native result: "+name);
            double error=Math.abs(actual[i]-expected[i]);max=Math.max(max,error);
            double allowed=probability?Math.abs(expected[i])*2e-10+64*Math.ulp(expected[i]):3e-12+Math.abs(expected[i])*3e-11;
            if(error>allowed||probability&&((actual[i]==0)!=(expected[i]==0)))throw new java.io.IOException("Original complete value differs: "+name+" entry="+i+" actual="+actual[i]+" original="+expected[i]);
            if(probability&&(actual[i]<.05)!=(expected[i]<.05))throw new java.io.IOException("Original spatial-FDR0.05 decision differs: "+name+" "+i);
        }return max;
    }
    Map<String,Object> audit(Path root)throws Exception {
        if(Files.exists(root.resolve("FAILURE.json")))throw new java.io.IOException("Completed original control and NEW output required");
        var complete=meta(root.resolve("COMPLETED.json"));if(!Set.of("PASS_COMPLETE_ORIGINAL_MILOR_GRAPH_DA_MARKERS_PLOTS_CONTROL","PASS_COMPLETE_ORIGINAL_MILOR_GRAPH_DA_PLOTS_CONTROL").contains(complete.get("status")))throw new java.io.IOException("Complete requested source scope missing");
        String version=text(complete.get("edition"));if(!Set.of("1.8.1","2.0.0").contains(version))throw new java.io.IOException("Unqualified original edition");var edition=version.equals("1.8.1")?Edition.MILOR_1_8_1:Edition.MILOR_2_0_0;
        Path source=root.resolve("native");var md=meta(source.resolve("metadata.json"));var cells=strings(md.get("cells"));var genes=strings(md.get("genes"));var names=strings(md.get("neighborhoods"));int[][] members=columns(md.get("members"));int[] centers=integers(md.get("centers_zero_based"));
        var n=new Neighborhoods(cells,names,members,limits);if(!Boolean.TRUE.equals(md.get("graph_undirected")))throw new java.io.IOException("Original source graph is not undirected");
        var graph=fromUndirectedGraph(cells,columns(md.get("adjacency")),centers,limits,()->{check.run();return Thread.currentThread().isInterrupted();});if(!graph.names().equals(names))throw new java.io.IOException("Original complete index order differs");
        for(int j=0;j<names.size();j++)if(!Arrays.equals(graph.members(j),n.members(j)))throw new java.io.IOException("Source closed graph neighbourhood differs: "+j);
        var samples=new Labels(strings(md.get("sample_values")),Boolean.TRUE.equals(md.get("sample_was_factor"))?strings(md.get("sample_factor_levels")):null,limits);var counts=countCells(n,samples,limits,()->{check.run();return Thread.currentThread().isInterrupted();});
        if(!counts.neighborhoods().equals(strings(md.get("count_rows")))||!counts.samples().equals(strings(md.get("count_columns"))))throw new java.io.IOException("Source count row/sample labels differ");
        double[] originalCounts=data(source,"counts.f64",md.get("counts"),names.size(),counts.samples().size());
        for(int j=0;j<names.size();j++)for(int s=0;s<counts.samples().size();s++)if(counts.value(j,s)!=originalCounts[j*counts.samples().size()+s])throw new java.io.IOException("Every original sample count must match");
        var labels=new Labels(strings(md.get("cell_type_values")),Boolean.TRUE.equals(md.get("cell_type_was_factor"))?strings(md.get("cell_type_factor_levels")):null,limits);var annotation=annotate(n,labels,limits,()->{check.run();return Thread.currentThread().isInterrupted();});
        if(!annotation.labels().equals(strings(md.get("annotation_labels"))))throw new java.io.IOException("Original annotations/category ties differ");double annotationError=close(annotation.fractions(),data(source,"annotation-fractions.f64",md.get("annotation_fractions"),names.size()),"annotation fractions",false);
        double[] expression=data(source,"expression.f64",md.get("expression"),genes.size(),cells.size());var means=meanExpression(n,genes,expression,limits,()->{check.run();return Thread.currentThread().isInterrupted();});
        double expressionError=close(means.means(),data(source,"neighborhood-expression.f64",md.get("neighborhood_expression"),genes.size(),names.size()),"complete neighbourhood expression",false);
        var shape=list(object(md.get("embedding")).get("shape"));int dimensions=(int)integer(shape.get(1),1,1_000_000);double[] embedding=data(source,"embedding.f64",md.get("embedding"),cells.size(),dimensions);double[] pvalues=data(source,"pvalues.f64",md.get("pvalues"),names.size());
        int graphK=(int)integer(md.get("graph_k"),1,1_000_000);
        var allShape=list(object(md.get("embedding_for_neighbour_distance")).get("shape"));int allDimensions=(int)integer(allShape.get(1),1,1_000_000);
        double[] allEmbedding=data(source,"embedding-all-dimensions.f64",md.get("embedding_for_neighbour_distance"),cells.size(),allDimensions);
        var spatial=new LinkedHashMap<String,Object>();var expectations=object(md.get("spatial_weights"));
        for(String mode:List.of("k-distance","neighbour-distance","max","graph-overlap")){
            Weighting weighting=switch(mode){case "k-distance"->Weighting.K_DISTANCE;case "neighbour-distance"->Weighting.NEIGHBOUR_DISTANCE;case "max"->Weighting.MAX;default->Weighting.GRAPH_OVERLAP;};
            double[] connectivity=distanceConnectivity(n,mode.equals("neighbour-distance")?allEmbedding:embedding,mode.equals("neighbour-distance")?allDimensions:dimensions,centers,weighting,graphK,limits,()->{check.run();return Thread.currentThread().isInterrupted();});var expected=object(expectations.get(mode));double metricError=close(connectivity,data(source,mode+"-connectivity.f64",expected.get("connectivity"),names.size()),mode+" connectivity",false);
            var fdr=spatialFdr(edition,pvalues,connectivity,limits,()->{check.run();return Thread.currentThread().isInterrupted();});double error=close(fdr.adjusted(),data(source,mode+"-fdr.f64",expected.get("adjusted"),names.size()),mode+" FDR",true);
            spatial.put(mode,Map.of("complete_values",names.size(),"maximum_connectivity_error",metricError,"maximum_FDR_error",error,"source_infinite_reciprocal_assignments",fdr.warnings().stream().mapToLong(Warning::affected).sum()));
        }
        return Map.ofEntries(Map.entry("status","PASS_COMPLETE_ORIGINAL_MILO_NATIVE_NEIGHBOURHOOD_COUNT_EXPRESSION_ANNOTATION_AND_FOUR_FDR_AUDIT"),Map.entry("edition",version),Map.entry("dataset",complete.get("dataset")),Map.entry("cells",cells.size()),Map.entry("genes",genes.size()),Map.entry("neighborhoods",names.size()),Map.entry("memberships",n.membershipCount()),Map.entry("sample_counts_checked",originalCounts.length),Map.entry("expression_values_checked",means.means().length),Map.entry("all_graph_memberships_and_annotations_exact",true),Map.entry("maximum_annotation_fraction_error",annotationError),Map.entry("maximum_expression_mean_error",expressionError),Map.entry("spatial_weightings",spatial),Map.entry("cell_keys_are_positional_coordinates",md.get("cell_keys_are_positional_coordinates")),Map.entry("gene_keys_are_positional_coordinates",md.get("gene_keys_are_positional_coordinates")),Map.entry("native_NB_QL_PCA_UMAP_or_marker_refit",false),Map.entry("new_family_credit",0),Map.entry("whole_goal_complete",false));
    }
}
