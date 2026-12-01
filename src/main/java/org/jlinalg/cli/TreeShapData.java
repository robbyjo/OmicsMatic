/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.omics.ml.TreeShap;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit prepared-model and ordered-matrix interchange. No training, model deserialization or background sampling. */
final class TreeShapData {
    private TreeShapData(){ }
    static final String FORMAT="SHAP_0.42.1_PREPARED_TREES";
    record Bounds(TreeShap.Limits nativeLimits,int jsonBytes) { }
    record Model(TreeShap.Ensemble ensemble,List<String> features,List<String> outputs,String sourceLabel) { }
    record Observations(List<String> ids,double[][] values) { }
    static Bounds bounds(Object raw)throws IOException {
        var b=object(raw);keys(b,"maximum_json_bytes","maximum_rows","maximum_features","maximum_outputs","maximum_trees","maximum_depth","maximum_nodes","maximum_result_values","maximum_node_visits");
        var limits=new TreeShap.Limits((int)integer(b.get("maximum_rows"),1,Integer.MAX_VALUE),(int)integer(b.get("maximum_features"),1,Integer.MAX_VALUE),(int)integer(b.get("maximum_outputs"),1,Integer.MAX_VALUE),(int)integer(b.get("maximum_trees"),1,Integer.MAX_VALUE),(int)integer(b.get("maximum_depth"),0,512),integer(b.get("maximum_nodes"),1,Long.MAX_VALUE),integer(b.get("maximum_result_values"),1,Long.MAX_VALUE),integer(b.get("maximum_node_visits"),1,Long.MAX_VALUE));
        return new Bounds(limits,(int)integer(b.get("maximum_json_bytes"),1024,1_073_741_823));
    }
    static Model model(Path input,Bounds bounds)throws IOException {
        var m=object(json(input,bounds.jsonBytes()));keys(m,"schema_version","format","input_precision","source_model_label","feature_names","output_names","base_offset","trees");integer(m.get("schema_version"),1,1);
        if(!FORMAT.equals(m.get("format")))throw new TreeShapToolsCli.Unavailable("Unsupported prepared-tree format; export the exact declared SHAP0.42.1 tree interchange without relabelling it");
        TreeShap.Precision precision;String dtype=text(m.get("input_precision"));if(dtype.equals("float32"))precision=TreeShap.Precision.FLOAT32;else if(dtype.equals("float64"))precision=TreeShap.Precision.FLOAT64;else throw new TreeShapToolsCli.Unavailable("Unsupported input precision; preserve and declare the original source precision");
        var features=strings(m.get("feature_names"));var outputs=strings(m.get("output_names"));var b=bounds.nativeLimits();
        if(features.isEmpty()||features.size()>b.maximumFeatures()||outputs.isEmpty()||outputs.size()>b.maximumOutputs())throw new IOException("Complete model feature/output capacity exceeded");
        var rawTrees=list(m.get("trees"));if(rawTrees.isEmpty()||rawTrees.size()>b.maximumTrees())throw new IOException("Complete tree population capacity exceeded");
        var trees=new ArrayList<TreeShap.Tree>();long nodes=0;
        for(Object item:rawTrees) {
            var t=object(item);keys(t,"children_left","children_right","children_default","features","thresholds","node_sample_weight","values");int size=list(t.get("children_left")).size();nodes=Math.addExact(nodes,size);if(size<1||nodes>b.maximumNodes())throw new IOException("Complete model node capacity exceeded");
            int[] left=integers(t.get("children_left")),right=integers(t.get("children_right")),missing=integers(t.get("children_default")),split=integers(t.get("features"));
            double[] thresholds=numbers(t.get("thresholds"),false),cover=numbers(t.get("node_sample_weight"),false);var values=list(t.get("values"));if(values.size()!=size)throw new IOException("Complete node-output population differs");double[][] matrix=new double[size][];
            for(int i=0;i<size;i++){matrix[i]=numbers(values.get(i),false);if(matrix[i].length!=outputs.size())throw new IOException("Complete node output dimensions differ");}
            var tree=new TreeShap.Tree(left,right,missing,split,thresholds,cover,matrix);if(tree.maximumDepth()>b.maximumDepth())throw new IOException("Complete original tree depth exceeds capacity");trees.add(tree);
        }
        return new Model(new TreeShap.Ensemble(features.size(),numbers(m.get("base_offset"),false),trees,precision),features,outputs,text(m.get("source_model_label")));
    }
    static Observations observations(Path input,Model model,Bounds bounds)throws IOException {
        var d=object(json(input,bounds.jsonBytes()));keys(d,"schema_version","feature_names","row_ids","values");integer(d.get("schema_version"),1,1);
        if(!strings(d.get("feature_names")).equals(model.features()))throw new IOException("Literal feature names/order differ from the prepared model; no reordering, deduplication or renaming");
        var ids=strings(d.get("row_ids"));var rows=list(d.get("values"));if(rows.isEmpty()||rows.size()!=ids.size()||rows.size()>bounds.nativeLimits().maximumRows())throw new IOException("Complete observation/row-ID population differs or exceeds capacity");
        long values=Math.multiplyExact(Math.multiplyExact((long)rows.size(),model.features().size()),model.outputs().size());if(values>bounds.nativeLimits().maximumResultValues())throw new IOException("Complete attribution result exceeds capacity");
        double[][] matrix=new double[rows.size()][];for(int i=0;i<matrix.length;i++){matrix[i]=numbers(rows.get(i),true);if(matrix[i].length!=model.features().size())throw new IOException("Incomplete ordered observation row");}return new Observations(ids,matrix);
    }
    static List<String> strings(Object raw)throws IOException {var result=new ArrayList<String>();for(Object v:list(raw))result.add(text(v));return List.copyOf(result);}
    private static int[] integers(Object raw)throws IOException {var list=list(raw);int[] result=new int[list.size()];for(int i=0;i<result.length;i++)result[i]=(int)integer(list.get(i),Integer.MIN_VALUE,Integer.MAX_VALUE);return result;}
    static double[] numbers(Object raw,boolean nonfinite)throws IOException {
        var list=list(raw);double[] result=new double[list.size()];for(int i=0;i<result.length;i++){
            Object v=list.get(i);double number;
            if(v instanceof Number n)number=n.doubleValue();
            else if(v instanceof NextflowParameters.NumberToken t){try{number=Double.parseDouble(t.text());}catch(NumberFormatException failure){throw new IOException("Invalid original numeric token",failure);}}
            else if(nonfinite&&v instanceof String s&&Set.of("NaN","Infinity","-Infinity").contains(s))number=s.equals("NaN")?Double.NaN:s.equals("Infinity")?Double.POSITIVE_INFINITY:Double.NEGATIVE_INFINITY;
            else throw new IOException("Expected a numeric tree/data value or an explicit permitted IEEE input token");
            if(!nonfinite&&!Double.isFinite(number))throw new IOException("Nonfinite prepared tree value; no replacement");result[i]=number;
        }return result;
    }
}
