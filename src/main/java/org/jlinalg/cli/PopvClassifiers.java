/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import com.google.gson.Gson;
import org.apache.commons.csv.CSVRecord;

/** Inference on numerical exports of popV's fitted sklearn classifiers. */
final class PopvClassifiers {
    static final String HELP="""
        popv predict-svm|predict-forest --model MODEL.json[.gz] --expression TSV[.gz] --out NEW
            Apply a fitted popV calibrated LinearSVC or random forest. The TSV contains cell_id
            (override with --cell-column) and one column per model feature. Use the expression
            representation used when fitting. Export trusted trained models with export_classifier.py.
        """;
    record Fold(double[][] coefficients,double[] intercept,double[] a,double[] b,int[] class_indices) {}
    record Tree(int[] left,int[] right,int[] feature,double[] threshold,double[][] leaf) {}
    record Model(String format,String kind,String[] features,String[] classes,Fold[] folds,Tree[] trees) {}

    static void run(String op,Map<String,String> options,Path work,Map<String,Object> manifest) throws Exception {
        Path modelPath=PopvCli.input(options,"model",manifest),input=PopvCli.input(options,"expression",manifest);
        Model model;
        try (var reader=FollowupSupport.textReader(modelPath)) {model=new Gson().fromJson(reader,Model.class);}
        boolean svm=op.equals("predict-svm");
        String kind=svm?"svm":"rf";
        if (model==null || !"omicsmatic.popv.classifier.v1".equals(model.format()) || !kind.equals(model.kind()))
            throw new IOException("Supply a numerical export of the requested popV "+kind+" classifier");
        checkNames(model.features(),1,"feature");checkNames(model.classes(),2,"class");
        int n=model.features().length,k=model.classes().length;
        if (svm) {
            if (model.folds()==null || model.folds().length==0) throw new IOException("Missing fitted calibrated SVM folds");
            for (Fold fold:model.folds()) validateFold(fold,n,k);
        } else {
            if (model.trees()==null || model.trees().length==0) throw new IOException("Missing fitted forest trees");
            for (Tree tree:model.trees()) validateTree(tree,n,k);
        }
        String cell=options.getOrDefault("cell-column","cell_id");
        if (Arrays.asList(model.features()).contains(cell)) throw new IOException("Cell identifier column collides with a model feature. Select a separate --cell-column");
        List<String> header=new ArrayList<>(List.of("cell_id","popv_"+kind+"_prediction","popv_"+kind+"_prediction_probabilities"));
        for (String label:model.classes()) header.add("probability:"+label);
        var ids=new HashSet<String>();
        try (var table=new NumbatTable(input,PopvCli.TSV,cell);var out=VariantScoreAnalysis.output(work,"predictions.tsv",header.toArray(String[]::new))) {
            table.require(model.features());
            CSVRecord row;
            while ((row=table.next())!=null) {
                String id=row.get(cell);
                if (id.isEmpty() || !ids.add(id)) throw new IOException("Empty or repeated cell identifier at row "+row.getRecordNumber());
                double[] x=new double[n];
                for (int j=0;j<n;j++) {
                    x[j]=Double.parseDouble(row.get(model.features()[j]));
                    if (!Double.isFinite(svm?x[j]:(float)x[j])) throw new IOException("Unusable expression for feature "+model.features()[j]+" at row "+row.getRecordNumber());
                }
                double[] p=svm?svm(model,x):forest(model,x);
                int best=0;
                for (int j=1;j<k;j++) if (p[j]>p[best]) best=j;
                Object[] fields=new Object[k+3];
                fields[0]=id;fields[1]=model.classes()[best];fields[2]=p[best];
                for (int j=0;j<k;j++) fields[j+3]=p[j];
                out.printRecord(fields);
            }
        }
        if (ids.isEmpty()) throw new IOException("No expression rows supplied");
        manifest.put("cells",ids.size());manifest.put("features",n);manifest.put("classes",Arrays.asList(model.classes()));
        manifest.put(svm?"calibration_folds":"trees",svm?model.folds().length:model.trees().length);
    }
    private static void checkNames(String[] axis,int minimum,String name) throws IOException {
        if (axis==null || axis.length<minimum) throw new IOException("Missing "+name+" axis");
        var seen=new HashSet<String>();
        for (String value:axis) if (value==null || value.isEmpty() || !seen.add(value)) throw new IOException("Missing or duplicate "+name+" label");
    }
    private static void checkValues(double[] values,int n,String what) throws IOException {
        if (values==null || values.length!=n) throw new IOException("Wrong "+what+" dimension");
        for (double v:values) if (!Double.isFinite(v)) throw new IOException("Nonfinite "+what);
    }
    private static void validateFold(Fold f,int n,int classes) throws IOException {
        if (f==null || f.coefficients()==null) throw new IOException("Missing fitted LinearSVC coefficients");
        int rows=f.coefficients().length;
        if (rows<1 || rows>classes || (classes==2 && rows!=1)) throw new IOException("Invalid LinearSVC coefficient rows");
        if (f.class_indices()==null) {
            if (rows!=(classes==2?1:classes)) throw new IOException("A reduced fold requires explicit class_indices; export the fitted model again");
        } else {
            if (f.class_indices().length!=rows) throw new IOException("One fitted class index is required per calibrated margin");
            var seen=new HashSet<Integer>();
            for (int index:f.class_indices()) if (index<0 || index>=classes || !seen.add(index) || (classes==2 && index!=1))
                throw new IOException("Invalid calibrated fold class index");
        }
        for (double[] v:f.coefficients()) checkValues(v,n,"LinearSVC feature coefficient");
        checkValues(f.intercept(),rows,"LinearSVC intercept");checkValues(f.a(),rows,"sigmoid slope");checkValues(f.b(),rows,"sigmoid intercept");
    }
    private static void validateTree(Tree t,int features,int classes) throws IOException {
        if (t==null || t.left()==null || t.left().length==0) throw new IOException("Empty forest tree");
        int nodes=t.left().length;
        if (t.right()==null || t.feature()==null || t.leaf()==null || t.right().length!=nodes || t.feature().length!=nodes || t.leaf().length!=nodes)
            throw new IOException("Inconsistent forest node arrays");
        checkValues(t.threshold(),nodes,"tree threshold");
        boolean[] seen=new boolean[nodes];
        var pending=new ArrayDeque<Integer>();pending.push(0);int visited=0;
        while (!pending.isEmpty()) {
            int i=pending.pop();
            if (i<0 || i>=nodes || seen[i]) throw new IOException("Invalid, shared or cyclic child index in forest tree");
            seen[i]=true;visited++;
            if (t.left()[i]==-1 && t.right()[i]==-1) {
                checkValues(t.leaf()[i],classes,"leaf class weights");
                double sum=0;
                for (double weight:t.leaf()[i]) {
                    if (weight<0) throw new IOException("Negative forest leaf weight");
                    sum+=weight;
                }
                if (!Double.isFinite(sum)) throw new IOException("Nonfinite forest leaf total");
            } else {
                if (t.feature()[i]<0 || t.feature()[i]>=features) throw new IOException("Invalid split feature index");
                pending.push(t.left()[i]);pending.push(t.right()[i]);
            }
        }
        if (visited!=nodes) throw new IOException("Disconnected nodes in forest tree");
    }
    private static double[] svm(Model model,double[] x) throws IOException {
        int k=model.classes().length;
        double[] total=new double[k];
        for (Fold f:model.folds()) {
            double[] p=new double[k];double sum=0;
            for (int c=0;c<f.coefficients().length;c++) {
                double margin=0;
                for (int j=0;j<x.length;j++) margin+=f.coefficients()[c][j]*x[j];
                double z=f.a()[c]*(margin+f.intercept()[c])+f.b()[c];
                if (Double.isNaN(z)) throw new IOException("Undefined decision value for a calibrated SVM fold");
                double u=Math.exp(-Math.abs(z));
                double value=z>=0?u/(1+u):1/(1+u);
                int index=f.class_indices()==null?(k==2?1:c):f.class_indices()[c];
                p[index]=value;sum+=value;
            }
            if (k==2) p[0]=1-p[1];
            else if (sum==0) Arrays.fill(p,1d/k);
            else for (int c=0;c<k;c++) p[c]/=sum;
            for (int c=0;c<k;c++) total[c]+=p[c];
        }
        for (int c=0;c<k;c++) total[c]/=model.folds().length;
        return total;
    }
    private static double[] forest(Model model,double[] x) {
        int k=model.classes().length;
        double[] total=new double[k];
        for (Tree t:model.trees()) {
            int i=0;
            while (t.left()[i]!=-1)
                i=(float)x[t.feature()[i]]<=t.threshold()[i]?t.left()[i]:t.right()[i];
            double[] leaf=t.leaf()[i];double sum=0;
            for (double w:leaf) sum+=w;
            // sklearn 0.24.2 replaces a zero leaf normalizer with one.
            if (sum>0) for (int c=0;c<k;c++) total[c]+=leaf[c]/sum;
        }
        for (int c=0;c<k;c++) total[c]/=model.trees().length;
        return total;
    }
}
