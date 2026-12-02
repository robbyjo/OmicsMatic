/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import org.jlinalg.singlecell.ReferenceLabelScores;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete exported-table audit. Does not fit anchors, SCT, UMAP or gene mapping. */
final class AzimuthMatrixAudit {
    private AzimuthMatrixAudit() { }
    private static void require(boolean condition,String message)throws IOException {
        if(!condition)throw new IOException(message);
    }
    private static List<String> axis(Path path)throws IOException {
        var rows=Files.readAllLines(path);
        require(!rows.isEmpty()&&new HashSet<>(rows).size()==rows.size()
            &&rows.stream().noneMatch(x->x.isEmpty()||x.indexOf('\t')>=0),"Complete unique literal axis required: "+path);
        return rows;
    }
    private static List<String> strings(Object value)throws IOException {
        if(!(value instanceof List<?> items))throw new IOException("Complete JSON array required");
        var result=new ArrayList<String>();for(Object item:items)result.add(text(item));return result;
    }
    private static DataInputStream stream(Path path,long count,int width)throws IOException {
        require(Files.isRegularFile(path)&&Files.size(path)==Math.multiplyExact(count,width),"Complete binary length differs: "+path);
        return new DataInputStream(new BufferedInputStream(Files.newInputStream(path),1048576));
    }
    private static int i32(DataInputStream input)throws IOException{return Integer.reverseBytes(input.readInt());}
    private static double f64(DataInputStream input)throws IOException{return Double.longBitsToDouble(Long.reverseBytes(input.readLong()));}
    private static int dim(Map<?,?> matrix,String name)throws IOException{return Math.toIntExact(integer(matrix.get(name),1,Integer.MAX_VALUE));}
    private static double[] sparse(Path path,Map<?,?> matrix,boolean counts)throws IOException {
        require(text(matrix.get("kind")).equals("canonical-csc-i32le-f64le"),"Canonical original CSC required");
        int rows=dim(matrix,"rows"),columns=dim(matrix,"columns");long nnz=integer(matrix.get("nonzeros"),0,Integer.MAX_VALUE);
        var mass=new double[columns];
        try(var pointers=stream(path.resolve("p.i32le"),columns+1L,4);
            var indices=stream(path.resolve("i.i32le"),nnz,4);var values=stream(path.resolve("x.f64le"),nnz,8)) {
            int start=i32(pointers);require(start==0,"CSC starts at zero");
            for(int column=0;column<columns;column++) {
                int end=i32(pointers),previous=-1;require(end>=start&&end<=nnz,"Invalid complete CSC pointers");
                for(int entry=start;entry<end;entry++) {
                    int row=i32(indices);double value=f64(values);
                    require(row>previous&&row<rows,"Invalid/noncanonical original CSC row index");
                    require(Double.isFinite(value)&&value>=0&&(!counts||value==Math.rint(value)),"Invalid original count/weight; no repair admitted");
                    mass[column]+=value;previous=row;
                }
                require(Double.isFinite(mass[column]),"Nonfinite original column mass");start=end;
            }
            require(start==nnz,"Complete CSC terminal pointer required");
        }
        return mass;
    }
    static Map<String,Object> audit(Path root)throws IOException {
        Path out=root.resolve("original");
        var completed=object(json(out.resolve("ORIGINAL-COMPLETED.json"),4194304));
        require(text(completed.get("status")).equals("COMPLETE_ORIGINAL_AZIMUTH051_RNA_MAPPING_EXPORT_ONLY"),"Original complete export required");
        var cells=axis(out.resolve("input-cells.txt"));var inputFeatures=axis(out.resolve("input-features.txt"));
        var suppliedFeatures=axis(out.resolve("supplied-features.txt"));var constructor=object(json(out.resolve("CONSTRUCTOR.json"),4194304));
        var request=object(json(root.resolve("effective-request.json"),4194304));
        String inputProfile=text(request.get("input_profile"));
        require(java.util.Set.of("counts-dgC-original-constructor","trusted-Seurat-RDS").contains(inputProfile),"Explicit original input profile required");
        require(inputProfile.equals(constructor.get("input_profile"))&&Boolean.TRUE.equals(constructor.get("complete_numeric_slots_identical"))
            &&Boolean.FALSE.equals(constructor.get("manual_identifier_repair_applied")),"Explicit complete original constructor/input invariants required");
        var expectedFeatures=new ArrayList<String>();
        for(String name:suppliedFeatures)expectedFeatures.add(inputProfile.equals("counts-dgC-original-constructor")?name.replace('_','-').replace('|','-'):name);
        require(expectedFeatures.equals(inputFeatures),"Original constructor feature mapping differs; no custom repair admitted");
        if(inputProfile.equals("counts-dgC-original-constructor"))require("5.4.0".equals(constructor.get("SeuratObject")),"Qualified original constructor edition required");
        long renamed=0;for(int row=0;row<inputFeatures.size();row++)if(!suppliedFeatures.get(row).equals(inputFeatures.get(row)))renamed++;
        require(integer(constructor.get("source_feature_names_changed"),0,inputFeatures.size())==renamed,"Complete original constructor rename count differs");
        var outputFeatures=axis(out.resolve("output-features.txt"));var referenceCells=axis(out.resolve("reference-cells.txt"));
        axis(out.resolve("reference-features.txt"));
        require(integer(completed.get("input_cells"),1,Integer.MAX_VALUE)==cells.size()
            &&integer(completed.get("output_cells"),1,Integer.MAX_VALUE)==cells.size(),"Every original query cell must remain");
        var matrices=object(json(out.resolve("MATRICES.json"),4194304));
        var input=object(json(out.resolve("INPUT.json"),4194304));var levels=strings(completed.get("annotation_levels"));
        require(levels.equals(strings(input.get("annotation_levels")))&&new HashSet<>(levels).size()==levels.size(),"Complete original annotation levels required");
        var expected=new HashSet<String>(List.of("input-counts","output-counts","anchor-weights"));
        long scanned=0,scoreCells=0,labelChecks=0,zeroWeightQueries=0,unassignedScoreQueries=0;
        double[] weights=null;
        for(String name:List.of("input-counts","output-counts","anchor-weights")) {
            var matrix=object(matrices.get(name));require(dim(matrix,"columns")==cells.size(),"Whole query population differs: "+name);
            if(!name.equals("anchor-weights")) {
                var features=name.equals("input-counts")?inputFeatures:outputFeatures;
                require(dim(matrix,"rows")==features.size()&&axis(out.resolve(name+"/rows.txt")).equals(features)
                    &&axis(out.resolve(name+"/columns.txt")).equals(cells),"Complete counts axes differ");
            }
            double[] mass=sparse(out.resolve(name),matrix,!name.equals("anchor-weights"));
            scanned+=integer(matrix.get("nonzeros"),0,Integer.MAX_VALUE);
            if(name.equals("anchor-weights"))weights=mass;
        }
        for(double mass:weights) {
            require(mass==0||Math.abs(mass-1)<=2e-12,"Original anchor weights have unexpected column mass; no renormalization admitted");
            if(mass==0)zeroWeightQueries++;
        }
        for(String level:levels) {
            require(level.matches("[A-Za-z][A-Za-z0-9._-]*"),"Unsafe original level name");
            String name="scores-"+level;expected.add(name);Path path=out.resolve(name),labelsPath=out.resolve("levels/"+level);
            var classes=axis(labelsPath.resolve("classes.txt"));var labels=Files.readAllLines(labelsPath.resolve("predicted-labels.txt"));
            require(labels.size()==cells.size(),"Complete predicted-label population required");
            var matrix=object(matrices.get(name));int count=dim(matrix,"rows");
            require(text(matrix.get("kind")).equals("dense-column-major-f64le")&&count==classes.size()
                &&dim(matrix,"columns")==cells.size()&&axis(path.resolve("columns.txt")).equals(cells)
                &&axis(path.resolve("rows.txt")).size()==count,"Complete original score axes/order required");
            var observed=new LinkedHashSet<Integer>();long missing=0;
            try(var codes=stream(labelsPath.resolve("reference-labels.i32le"),referenceCells.size(),4)) {
                for(int r=0;r<referenceCells.size();r++) {
                    int code=i32(codes);require(code>=-1&&code<count,"Invalid original reference label code");
                    if(code<0)missing++;else observed.add(code);
                }
            }
            require(new ArrayList<>(observed).equals(java.util.stream.IntStream.range(0,count).boxed().toList()),"Original first-appearance class order differs");
            var levelInfo=object(object(input.get("levels")).get(level));
            require(integer(levelInfo.get("missing_reference_labels"),0,referenceCells.size())==missing,"Typed missing source labels changed");
            try(var data=stream(path.resolve("values.f64le"),(long)count*cells.size(),8);
                var maxima=stream(labelsPath.resolve("maximum.f64le"),cells.size(),8)) {
                var scores=new double[count];
                for(int query=0;query<cells.size();query++) {
                    double sum=0;
                    for(int label=0;label<count;label++) {
                        double value=f64(data);require(Double.isFinite(value)&&value>=0,"Nonfinite/negative original score; preserve failure");
                        scores[label]=value;sum+=value;
                    }
                    int best=ReferenceLabelScores.firstMaximum(scores);double maximum=f64(maxima);
                    require(classes.get(best).equals(labels.get(query))&&scores[best]==maximum,"Original first-maximum label/score differs at query "+query+"/"+level);
                    require(sum<=weights[query]+2e-12&&(missing>0||Math.abs(sum-weights[query])<=2e-12),"Original labelled/unassigned anchor mass differs");
                    if(sum+2e-12<weights[query])unassignedScoreQueries++;
                    scoreCells+=count;labelChecks++;
                }
            }
        }
        for(String reduction:strings(completed.get("reductions"))) {
            require(reduction.matches("[A-Za-z][A-Za-z0-9._-]*"),"Unsafe reduction name");
            String name="reduction-"+reduction;expected.add(name);Path path=out.resolve(name);var matrix=object(matrices.get(name));
            int rows=dim(matrix,"rows"),columns=dim(matrix,"columns");
            require(rows==cells.size()&&axis(path.resolve("rows.txt")).equals(cells)
                &&axis(path.resolve("columns.txt")).size()==columns,"Complete projected reduction axes required");
            try(var data=stream(path.resolve("values.f64le"),(long)rows*columns,8)) {
                for(long entry=0;entry<(long)rows*columns;entry++)require(Double.isFinite(f64(data)),"Nonfinite original projected reduction; no repair");
            }
            scanned+=(long)rows*columns;
        }
        require(matrices.keySet().equals(expected),"Missing/extra exported matrix; no successful prefix admitted");
        try(var data=stream(out.resolve("mapping-score.f64le"),cells.size(),8)) {
            for(int cell=0;cell<cells.size();cell++)require(Double.isFinite(f64(data)),"Nonfinite original mapping score");
        }
        var report=new java.util.LinkedHashMap<String,Object>();
        report.put("status","PASS_COMPLETE_AZIMUTH_EXPORTED_POPULATIONS_SCORES_AND_PROJECTIONS");
        report.put("query_cells",cells.size());report.put("reference_cells",referenceCells.size());
        report.put("input_profile",inputProfile);report.put("original_constructor_feature_names_changed",renamed);
        report.put("annotation_levels",levels);report.put("score_cells_checked",scoreCells);report.put("label_maximum_checks",labelChecks);
        report.put("other_numeric_entries_scanned",scanned+cells.size());report.put("zero_weight_queries",zeroWeightQueries);
        report.put("unassigned_label_mass_query_levels",unassignedScoreQueries);
        report.put("native_recomputes_anchor_weights_SCT_UMAP_or_homology",false);
        report.put("native_anchor_to_reference_binding_available",false);report.put("whole_goal_complete",false);
        return report;
    }
}
