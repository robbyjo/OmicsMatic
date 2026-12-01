/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.ScranHvgSelection;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete exported result validation; variance fitting and kNN remain original R. */
final class ScranAudit {
    private ScranAudit() { }
    static int int32(DataInputStream in)throws IOException {return Integer.reverseBytes(in.readInt());}
    static double float64(DataInputStream in)throws IOException {return Double.longBitsToDouble(Long.reverseBytes(in.readLong()));}
    static DataInputStream stream(Path path)throws IOException {return new DataInputStream(new BufferedInputStream(Files.newInputStream(path),65_536));}
    static List<String> ids(Path file,int maximum,Runnable check)throws IOException {
        return ids(file,maximum,true,check);
    }
    static List<String> ids(Path file,int maximum,boolean unique,Runnable check)throws IOException {
        pin(file,67_108_864,check);var result=new ArrayList<String>();
        try(var in=stream(file)) {
            int n=int32(in);if(n<0||n>maximum)throw new IOException("Complete scran identifier population exceeds capacity");
            for(int i=0;i<n;i++) {check.run();int length=int32(in);if(length<1||length>1_048_576)throw new IOException("Empty/oversized scran identifier");byte[] raw=in.readNBytes(length);if(raw.length!=length)throw new EOFException("Truncated original scran identifier");result.add(utf8(raw));}
            if(in.read()!=-1)throw new IOException("Trailing scran identifier payload");
        }
        if(unique&&new HashSet<>(result).size()!=result.size())throw new IOException("Duplicate scran identifiers; no repair");return List.copyOf(result);
    }
    static Double optional(Object value)throws IOException {return value==null?null:CellTypistRequest.number(value);}
    static Map<String,Object> run(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path root=bundle.resolve("source/native-output");var manifest=object(json(root.resolve("manifest.json"),16_777_216));
        keys(manifest,"schema_version","operation","features","cells","tables","graph","full_original_result_retained","no_external_cell_or_feature_subset");integer(manifest.get("schema_version"),1,1);
        if(!request.get("operation").equals(manifest.get("operation"))||!Boolean.TRUE.equals(manifest.get("full_original_result_retained"))||!Boolean.TRUE.equals(manifest.get("no_external_cell_or_feature_subset")))throw new IOException("Incomplete original scran scope");
        int nf=Math.toIntExact(integer(manifest.get("features"),1,integer(request.get("maximum_features"),1,10_000_000)));
        int nc=Math.toIntExact(integer(manifest.get("cells"),1,integer(request.get("maximum_cells"),1,10_000_000)));
        List<String> features=ids(root.resolve("feature-ids.bin"),nf,check),cells=ids(root.resolve("cell-ids.bin"),nc,check);
        if(features.size()!=nf||cells.size()!=nc)throw new IOException("Whole scran input identity coverage differs");
        var featureSet=new HashSet<>(features);long maxBytes=integer(request.get("maximum_numeric_bytes"),8,2_000_000_000),numericBytes=0,rows=0,values=0,missing=0,relations=0;
        var tableNames=new HashSet<String>();double[] bio=null,fdr=null;int tables=0;
        for(Object item:list(manifest.get("tables"))) {
            check.run();var table=object(item);keys(table,"name","rows","columns","row_ids","numeric");String name=text(table.get("name"));if(!tableNames.add(name))throw new IOException("Repeated scran result table");tables++;
            if(integer(table.get("rows"),nf,nf)!=nf)throw new IOException("A complete scran result table must retain every original feature");
            var columns=strings(table.get("columns"));if(columns.isEmpty()||new HashSet<>(columns).size()!=columns.size())throw new IOException("Empty/duplicate scran numeric columns");
            List<String> rowIds=ids(root.resolve(member(text(table.get("row_ids")))),nf,check);
            if(rowIds.size()!=nf||!new HashSet<>(rowIds).equals(featureSet))throw new IOException("Original scran table loses/adds/repeats features");
            if(name.startsWith("variance")&&!rowIds.equals(features))throw new IOException("Original variance feature order differs");
            long expected=Math.addExact(8L,Math.multiplyExact(8L,Math.multiplyExact((long)nf,columns.size())));
            Path file=root.resolve(member(text(table.get("numeric"))));if(pin(file,Math.addExact(maxBytes,8),check).bytes()!=expected)throw new IOException("Truncated/extended complete scran numeric table");
            numericBytes=Math.addExact(numericBytes,expected-8);if(numericBytes>maxBytes)throw new IOException("Whole scran result numeric capacity exceeded; no table prefix admitted");
            var retained=new HashMap<String,double[]>();
            try(var in=stream(file)) {
                if(int32(in)!=nf||int32(in)!=columns.size())throw new IOException("Original scran numeric dimensions differ");
                for(String column:columns) {
                    double[] keep=name.startsWith("variance")&&Set.of("bio","FDR","total","tech").contains(column)?new double[nf]:null;
                    for(int i=0;i<nf;i++) {
                        check.run();double value=float64(in);values++;
                        if(Double.isInfinite(value))throw new IOException("Infinite original scran result in "+name+":"+column+"; raw result retained, no repair");
                        if(Double.isNaN(value))missing++;
                        else if(Set.of("p.value","FDR").contains(column)&&(value<0||value>1))throw new IOException("Original scran probability outside [0,1]");
                        if(keep!=null)keep[i]=value;
                    }
                    if(keep!=null)retained.put(column,keep);
                }
                if(in.read()!=-1)throw new IOException("Trailing original scran numeric bytes");
            }
            if(name.startsWith("variance")) {
                if(!retained.keySet().containsAll(Set.of("bio","FDR","total","tech")))throw new IOException("Original variance decomposition fields missing");
                double[] b=retained.get("bio"),t=retained.get("total"),tech=retained.get("tech");
                for(int i=0;i<nf;i++)if(Double.isFinite(b[i])&&Double.isFinite(t[i])&&Double.isFinite(tech[i])) {
                    double scale=Math.max(Math.abs(b[i]),Math.max(Math.abs(t[i]),Math.abs(tech[i])));
                    if(Math.abs(b[i]-(t[i]-tech[i]))>64*Math.ulp(scale)+1e-12*scale)throw new IOException("Original variance decomposition is inconsistent");relations++;
                }
                if(name.equals("variance")){bio=b;fdr=retained.get("FDR");}
            }
            rows=Math.addExact(rows,nf);
            if(rows>integer(request.get("maximum_result_rows"),1,100_000_000))throw new IOException("Whole scran result row capacity exceeded");
        }
        String op=text(request.get("operation"));int selected=0;long edges=0,loops=0,zeroWeights=0;
        if(op.equals("VARIANCE_HVG")) {
            if(bio==null||manifest.get("graph")!=null)throw new IOException("Complete combined original variance result missing");
            var options=object(request.get("hvg_arguments"));
            Integer n=options.get("n")==null?null:Math.toIntExact(integer(options.get("n"),Integer.MIN_VALUE,Integer.MAX_VALUE));
            var selection=new ScranHvgSelection.Options(n,optional(options.get("prop")),optional(options.get("var.threshold")),optional(options.get("fdr.threshold")));
            int[] expected=ScranHvgSelection.indices(bio,fdr,selection);selected=expected.length;
            Path file=root.resolve("hvg-indices.i32");if(pin(file,4L+4L*nf,check).bytes()!=4L+4L*selected)throw new IOException("Original scran HVG selection size differs");
            try(var in=stream(file)) {if(int32(in)!=selected)throw new IOException("Original HVG count differs");for(int value:expected)if(int32(in)!=value)throw new IOException("Original HVG membership/order differs from native Java selection");if(in.read()!=-1)throw new IOException("Trailing HVG indices");}
        } else if(op.equals("SNN_GRAPH")) {
            if(tables!=0)throw new IOException("Graph operation contains unrelated result tables");var graph=object(manifest.get("graph"));keys(graph,"vertices","edges","directed","numeric");integer(graph.get("vertices"),nc,nc);
            if(!Boolean.FALSE.equals(graph.get("directed")))throw new IOException("Original SNN graph must be undirected");
            edges=integer(graph.get("edges"),0,integer(request.get("maximum_result_rows"),1,100_000_000));
            long bytes=Math.multiplyExact(edges,24);if(bytes>maxBytes)throw new IOException("Complete graph capacity exceeded");
            Path file=root.resolve(member(text(graph.get("numeric"))));if(pin(file,Math.addExact(maxBytes,8),check).bytes()!=bytes+8)throw new IOException("Truncated/extended original graph");
            int[] first=new int[Math.toIntExact(edges)];
            try(var in=stream(file)) {
                if(int32(in)!=edges||int32(in)!=3)throw new IOException("Original graph dimensions differ");
                for(int column=0;column<3;column++)for(int i=0;i<edges;i++) {
                    check.run();double value=float64(in);if(!Double.isFinite(value))throw new IOException("Undefined original graph endpoint/weight");
                    if(column<2){if(value!=Math.rint(value)||value<1||value>nc)throw new IOException("Original edge endpoint outside complete cells");if(column==0)first[i]=(int)value;else if(first[i]==(int)value)loops++;}
                    else {if(value<0)throw new IOException("Negative SNN edge weight");if("jaccard".equals(object(request.get("graph_arguments")).get("type"))&&value>1)throw new IOException("Jaccard edge weight exceeds1");if(value==0)zeroWeights++;}
                }
                if(in.read()!=-1)throw new IOException("Trailing original graph payload");
            }
            numericBytes=bytes;values=edges*3;
        } else {
            if(tables<2||manifest.get("graph")!=null||tableNames.stream().anyMatch(n->!n.startsWith("markers/")))throw new IOException("Complete original multi-group marker tables missing");
            var assignments=ids(root.resolve("group-labels.bin"),nc,false,check);
            var groups=ids(root.resolve("result-group-ids.bin"),nc,check);
            if(assignments.size()!=nc||!new HashSet<>(assignments).equals(new HashSet<>(groups)))throw new IOException("Original marker group/cell coverage differs");
            for(String group:groups)if(!tableNames.contains("markers/"+group))throw new IOException("A whole original group marker table is missing");
        }
        var result=new LinkedHashMap<String,Object>();
        result.put("status","PASS_COMPLETE_ORIGINAL_SCRAN_EXPORTED_RESULT_AUDIT");result.put("operation",op);result.put("features",nf);result.put("cells",nc);result.put("tables",tables);result.put("table_rows",rows);result.put("numeric_values",values);result.put("numeric_bytes",numericBytes);result.put("original_missing_numeric_values_retained",missing);result.put("variance_decomposition_relations_checked",relations);result.put("native_HVG_indices_compared",selected);result.put("graph_edges",edges);result.put("graph_self_loops_retained",loops);result.put("zero_weight_edges_retained",zeroWeights);result.put("independent_variance_fit_marker_fit_or_neighbor_search",false);result.put("whole_goal_complete",false);return result;
    }
}
