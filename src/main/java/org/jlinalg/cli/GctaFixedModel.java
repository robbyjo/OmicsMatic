/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.open;
import static org.jlinalg.cli.GctaFixedContrast.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Fixed-effect estimates and their model-based sampling covariance. */
record GctaFixedModel(List<String> terms,double[] beta,double[] se,double[][] covariance) {
    static final int MAX_TERMS=512;

    GctaFixedModel {
        if (terms.isEmpty() || terms.size()>MAX_TERMS || terms.contains("term")
                || new HashSet<>(terms).size()!=terms.size())
            throw new IllegalArgumentException("Use 1 to 512 distinct terms. The name term is reserved");
        for (int i=0;i<terms.size();i++) {
            if (!Double.isFinite(beta[i]) || !(se[i]>0) || !Double.isFinite(se[i]))
                throw new IllegalArgumentException("Invalid coefficient or SE for "+terms.get(i));
        }
        cholesky(covariance,"fixed-effect covariance");
    }

    int index(String name) throws IOException {
        int i=terms.indexOf(name);
        if (i<0) throw new IOException("Unknown fixed effect "+name);
        return i;
    }

    private static RealMatrix cholesky(double[][] data,String name) {
        for (int i=0;i<data.length;i++) for (int j=0;j<=i;j++)
            if (!Double.isFinite(data[i][j]) || data[i][j]!=data[j][i])
                throw new IllegalArgumentException("Check symmetry and finite entries of "+name);
        try {
            return new CholeskyDecomposition(new Array2DRowRealMatrix(data,false),0,0).getL();
        } catch (NonPositiveDefiniteMatrixException e) {
            throw new IllegalArgumentException("Expected positive definite "+name+". Check model rank and export precision",e);
        }
    }

    private static double[][] matrix(Path file,String key,List<String> names) throws IOException {
        var index=new HashMap<String,Integer>();
        for (int i=0;i<names.size();i++) index.put(names.get(i),i);
        if (index.containsKey(key)) throw new IOException("Reserved matrix label "+key);
        var columns=new HashSet<>(names); columns.add(key);
        int n=names.size();
        double[][] data=new double[n][n];
        try (var t=open(file,key)) {
            requireColumns(t,columns);
            if (!t.getHeaderNames().get(0).equals(key)) throw new IOException("First column must be "+key);
            for (var r:t) {
                Integer i=index.remove(label(r,key));
                if (i==null) throw new IOException("Unknown or duplicate matrix row");
                for (int j=0;j<n;j++) data[i][j]=value(r,names.get(j));
            }
        }
        if (!index.isEmpty()) throw new IOException("Missing matrix rows");
        return data;
    }

    static GctaFixedModel effects(Path file,Path matrix) throws IOException {
        var names=new ArrayList<String>();
        var betas=new ArrayList<Double>();
        var errors=new ArrayList<Double>();
        try (var t=open(file,"term","beta","se")) {
            requireColumns(t,Set.of("term","beta","se"));
            for (var r:t) {
                String term=label(r,"term");
                if (names.size()>=MAX_TERMS || names.contains(term)) throw new IOException("Too many or repeated terms");
                names.add(term); betas.add(value(r,"beta")); errors.add(value(r,"se"));
            }
        }
        double[][] cov=matrix(matrix,"term",names);
        for (int i=0;i<names.size();i++)
            if (Math.abs(Math.sqrt(cov[i][i])-errors.get(i))>1e-10*errors.get(i))
                throw new IOException("SE disagrees with covariance diagonal at "+names.get(i));
        return new GctaFixedModel(names,vector(betas),vector(errors),cov);
    }

    private static double[] vector(List<Double> v) { return v.stream().mapToDouble(Double::doubleValue).toArray(); }

    static GctaFixedModel gls(Path file,Path matrix,List<String> warnings) throws IOException {
        var ids=new ArrayList<String>();
        var rows=new ArrayList<double[]>();
        var responses=new ArrayList<Double>();
        var seen=new HashSet<String>();
        List<String> terms;
        try (var t=open(file,"id","y")) {
            var header=t.getHeaderNames();
            if (!header.subList(0,2).equals(List.of("id","y")) || header.size()<3 || header.size()>MAX_TERMS+2)
                throw new IOException("Use id y and 1 to 512 explicit fixed-effect columns");
            terms=List.copyOf(header.subList(2,header.size()));
            for (var r:t) {
                String id=label(r,"id");
                if (!seen.add(id)) throw new IOException("Duplicate design id "+id);
                if (ids.size()>=2048) throw new IOException("Dense GLS accepts up to 2048 observations. Use a fitted log for larger models");
                double[] x=new double[terms.size()];
                for (int i=0;i<x.length;i++) x[i]=value(r,terms.get(i));
                rows.add(x); responses.add(value(r,"y")); ids.add(id);
            }
        }
        if (ids.size()<=terms.size()) throw new IOException("Need more observations than parameters");
        var l=cholesky(matrix(matrix,"id",ids),"observation covariance");
        RealVector y=new ArrayRealVector(vector(responses),false);
        var design=new Array2DRowRealMatrix(rows.toArray(double[][]::new),false);
        MatrixUtils.solveLowerTriangularSystem(l,y);
        double[] scales=new double[terms.size()];
        for (int j=0;j<terms.size();j++) {
            var x=design.getColumnVector(j);
            MatrixUtils.solveLowerTriangularSystem(l,x);
            scales[j]=x.getNorm();
            if (!(scales[j]>0) || !Double.isFinite(scales[j])) throw new IOException("Invalid column scale for "+terms.get(j));
            design.setColumnVector(j,x.mapDivide(scales[j]));
        }
        var qr=new QRDecomposition(design,Math.ulp(1.0)*ids.size()).getSolver();
        if (!qr.isNonSingular()) throw new IOException("Rank-deficient fixed effects");
        var coefficients=qr.solve(y).toArray();
        var inverse=qr.getInverse();
        var cov=inverse.multiply(inverse.transpose()).getData();
        double[] se=new double[terms.size()];
        for (int i=0;i<terms.size();i++) {
            coefficients[i]/=scales[i];
            for (int j=0;j<=i;j++) cov[j][i]=cov[i][j]=cov[i][j]/scales[i]/scales[j];
            se[i]=Math.sqrt(cov[i][i]);
        }
        warnings.add("GLS uses the full supplied observation covariance as fixed, including its scale. "
                + "Verify alignment and supply the intercept explicitly. No variance components were estimated.");
        return new GctaFixedModel(terms,coefficients,se,cov);
    }

    void write(Path dir) throws IOException {
        String[] header=new String[terms.size()+1]; header[0]="term";
        for (int i=0;i<terms.size();i++) header[i+1]=terms.get(i);
        try (var effects=output(dir,"effects.tsv","term","beta","se");
             var data=output(dir,"covariance.tsv",header)) {
            for (int i=0;i<terms.size();i++) {
                effects.printRecord(terms.get(i),beta[i],se[i]);
                Object[] row=new Object[header.length]; row[0]=terms.get(i);
                for (int j=0;j<terms.size();j++) row[j+1]=covariance[i][j];
                data.printRecord(row);
            }
        }
    }
}
