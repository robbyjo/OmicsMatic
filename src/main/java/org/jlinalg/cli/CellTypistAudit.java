/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.CellTypistInference;
import static org.jlinalg.singlecell.CellTypistInference.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Recompute every exported cell, margin, probability, vote and dotplot statistic. */
final class CellTypistAudit {
    private CellTypistAudit(){ }
    static Map<?,?> metadata(Path p)throws IOException{return object(json(p,67_108_864));}
    static double[] data(Path p,Object description,long maximum,Runnable check,long...shape)throws IOException {
        var d=object(description);keys(d,"shape","storage","identity");if(!"IEEE754_FLOAT64_LE".equals(d.get("storage")))throw new IOException("Original binary storage differs");
        var dimensions=list(d.get("shape"));if(dimensions.size()!=shape.length)throw new IOException("Original binary rank differs");long entries=1;
        try{for(int i=0;i<shape.length;i++){if(integer(dimensions.get(i),1,Integer.MAX_VALUE)!=shape[i])throw new IOException("Original binary shape differs");entries=Math.multiplyExact(entries,shape[i]);}if(Math.multiplyExact(entries,8)>maximum||entries>Integer.MAX_VALUE-8)throw new IOException("Complete native binary capacity exceeded");}catch(ArithmeticException e){throw new IOException("Native binary capacity overflow",e);}
        Pin expected=fingerprint(d.get("identity"),maximum);if(expected.bytes()!=entries*8||!pin(p,maximum,check).equals(expected))throw new IOException("Complete source binary bytes differ: "+p);
        double[] values=new double[(int)entries];byte[] block=new byte[65536];int offset=0;
        try(var in=Files.newInputStream(p)){while(offset<values.length){check.run();int n=Math.min(block.length,(values.length-offset)*8);if(in.readNBytes(block,0,n)!=n)throw new EOFException("Incomplete original binary");var buffer=ByteBuffer.wrap(block,0,n).order(ByteOrder.LITTLE_ENDIAN);for(int i=0;i<n/8;i++){double v=buffer.getDouble();if(!Double.isFinite(v))throw new IOException("Nonfinite original source binary; no repair");values[offset++]=v;}}if(in.read()!=-1)throw new IOException("Trailing original binary data");}
        if(!pin(p,maximum,check).equals(expected))throw new IOException("Original binary changed during read");return values;
    }
    static Map<String,Object> run(Path root,Runnable check)throws IOException {
        var request=CellTypistRequest.read(root.resolve("effective-request.json"));var a=object(request.get("annotation"));
        if(Files.exists(root.resolve("SOURCE-FAILURE.json"))||!"PASS_COMPLETE_ORIGINAL_CELLTYPIST_CPU_WORKFLOW".equals(metadata(root.resolve("source/COMPLETED.json")).get("status")))throw new IOException("Original CellTypist requested scope was not complete");
        long max=integer(request.get("maximum_array_bytes"),8,1_000_000_000);var limits=new Limits(1_000_000,1_000_000,10_000,integer(request.get("maximum_working_bytes"),8,1_000_000_000_000L),integer(request.get("maximum_products"),1,Long.MAX_VALUE));
        var md=metadata(root.resolve("native-model/metadata.json"));var arrays=object(md.get("arrays"));var genes=strings(md.get("genes"));var classes=strings(md.get("classes"));
        if(!request.get("edition").equals(md.get("edition")))throw new IOException("Original model edition differs");int rows=classes.size()==2?1:classes.size();
        double[] flat=data(root.resolve("native-model/coefficients.f64"),arrays.get("coefficients"),max,check,rows,genes.size());double[][] coefficients=new double[rows][];
        for(int i=0;i<rows;i++)coefficients[i]=Arrays.copyOfRange(flat,i*genes.size(),(i+1)*genes.size());
        double[] variances=data(root.resolve("native-model/variances.f64"),arrays.get("variances"),max,check,genes.size());for(double v:variances)if(v<0)throw new IOException("Negative original scaler variance");
        var model=new Model(request.get("edition").equals("1.6.0")?Edition.CELLTYPIST_1_6_0:Edition.CELLTYPIST_1_6_3,genes,classes,coefficients,data(root.resolve("native-model/intercepts.f64"),arrays.get("intercepts"),max,check,rows),data(root.resolve("native-model/means.f64"),arrays.get("means"),max,check,genes.size()),data(root.resolve("native-model/scales.f64"),arrays.get("scales"),max,check,genes.size()),CellTypistRequest.bool(md.get("with_mean")),limits);
        var qd=metadata(root.resolve("native-query/metadata.json"));var cells=strings(qd.get("cells"));var queryGenes=strings(qd.get("genes"));
        var query=new Query(cells,queryGenes,data(root.resolve("native-query/expression.f64"),qd.get("array"),max,check,cells.size(),queryGenes.size()),limits);
        var expected=metadata(root.resolve("original-predictions/metadata.json"));if(!cells.equals(strings(expected.get("cells")))||!classes.equals(strings(expected.get("classes"))))throw new IOException("Complete source score populations/order differ");
        var prediction=CellTypistInference.predictNormalized(model,query,a.get("mode").equals("best match")?Mode.BEST_MATCH:Mode.PROB_MATCH,CellTypistRequest.number(a.get("p_thres")),limits,()->{check.run();return false;});
        if(!prediction.labels().equals(strings(expected.get("labels"))))throw new IOException("Native raw labels differ from original source");
        double[] margins=data(root.resolve("original-predictions/margins.f64"),expected.get("margins"),max,check,cells.size(),classes.size()),probs=data(root.resolve("original-predictions/probabilities.f64"),expected.get("probabilities"),max,check,cells.size(),classes.size());
        double maxMargin=0,maxProbability=0,maxRelative=0;
        for(int i=0;i<margins.length;i++){
            if((i&4095)==0)check.run();int cell=i/classes.size(),type=i%classes.size();double e=Math.abs(prediction.margin(cell,type)-margins[i]);maxMargin=Math.max(maxMargin,e);
            if(e>3e-10+Math.abs(margins[i])*3e-12)throw new IOException("Original margin differs at complete matrix entry "+i);
            double p=prediction.probability(cell,type);e=Math.abs(p-probs[i]);maxProbability=Math.max(maxProbability,e);if(probs[i]>0)maxRelative=Math.max(maxRelative,e/probs[i]);
            if((p==0)!=(probs[i]==0)||e>Math.abs(probs[i])*2e-10+16*Math.ulp(probs[i]))throw new IOException("Original independent sigmoid differs at complete matrix entry "+i);
        }
        List<String> assigned=prediction.labels();boolean vote=CellTypistRequest.bool(a.get("majority_voting"));var result=new LinkedHashMap<String,Object>();
        if(vote){var voting=majorityVote(prediction.labels(),strings(expected.get("clusters")),CellTypistRequest.number(a.get("min_prop")),limits,()->{check.run();return false;});assigned=voting.labels();if(!assigned.equals(strings(expected.get("majority_labels"))))throw new IOException("Original majority-vote labels differ");result.put("majority_groups",voting.groups().stream().map(g->Map.of("cluster",g.cluster(),"dominant_label",g.dominantLabel(),"cells",g.cells(),"dominant_cells",g.dominantCells(),"dominant_fraction",g.dominantFraction(),"reported_label",g.reportedLabel())).toList());}
        if(!text(a.get("reference_column")).isEmpty()){
            var d=object(expected.get("dotplot"));if(!assigned.equals(strings(d.get("assigned"))))throw new IOException("Original dotplot assignments differ");
            var dot=dotplot(prediction,assigned,strings(d.get("references")),strings(d.get("prediction_categories")),strings(d.get("reference_categories")),limits,()->{check.run();return false;});
            if(!dot.predictions().equals(strings(d.get("prediction_order")))||!dot.references().equals(strings(d.get("reference_order"))))throw new IOException("Original complete dotplot category order differs");
            double[] f=data(root.resolve("original-predictions/dotplot-fractions.f64"),d.get("fractions"),max,check,dot.predictions().size(),dot.references().size()),m=data(root.resolve("original-predictions/dotplot-means.f64"),d.get("means"),max,check,dot.predictions().size(),dot.references().size());
            double error=0;for(int i=0;i<f.length;i++){int p=i/dot.references().size(),r=i%dot.references().size();if(Double.doubleToLongBits(f[i])!=Double.doubleToLongBits(dot.fraction(p,r)))throw new IOException("Original full dotplot cell fraction differs");double e=Math.abs(m[i]-dot.meanProbability(p,r));error=Math.max(error,e);if(e>Math.abs(m[i])*2e-10+32*Math.ulp(m[i]))throw new IOException("Original conditional dotplot mean differs");}result.put("dotplot_statistics",f.length);result.put("maximum_dotplot_mean_error",error);
        }
        result.put("status","PASS_COMPLETE_NATIVE_CELLTYPIST_SCORING_VOTING_DOTPLOT_AUDIT");result.put("edition",request.get("edition"));result.put("cells",cells.size());result.put("query_genes",queryGenes.size());result.put("model_genes",genes.size());result.put("classes",classes.size());result.put("matched_genes",prediction.matchedGenes().size());result.put("complete_margin_values",margins.length);result.put("complete_probability_values",probs.length);result.put("maximum_margin_error",maxMargin);result.put("maximum_probability_error",maxProbability);result.put("maximum_probability_relative_error",maxRelative);result.put("warnings",prediction.warnings().stream().map(w->Map.of("code",w.code(),"affected",w.affected(),"message",w.message(),"required_action",w.requiredAction())).toList());result.put("independent_training_or_Leiden_refit",false);result.put("H5AD_or_plot_pixels_independently_reparsed",false);result.put("whole_paper_reproduced",false);return result;
    }
}
