/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** One harmonized exposure-outcome pair, with independent variants shared across populations. */
record TemrData(List<String> populations,List<String> snps,Row[][] rows,double[][] rho,int rhoDecimals,double minRhoEigenvalue) {
    record Row(String effect,String other,double x,double sx,double y,double sy) {}

    static TemrData read(Path instruments,String order,Path correlations) throws IOException {
        return read(instruments,order,correlations,-1);
    }
    static TemrData read(Path instruments,String order,Path correlations,int decimals) throws IOException {
        if (decimals < -1 || decimals>15 || (decimals>=0 && correlations==null))
            throw new IOException("--rho-decimals requires --rho and an integer between 0 and 15");
        List<String> names=List.of(order.split(",",-1));
        if (names.size()<2 || new HashSet<>(names).size()!=names.size())
            throw new IOException("Provide at least two distinct population labels in order, with the auxiliary last");
        for (String name:names) {
            identifier(name,"population");
            if (Set.of("snp","population").contains(name)) throw new IOException("Reserved population label: "+name);
        }
        Map<String,Row[]> bySnp=new LinkedHashMap<>();
        try (var t=new OmniPathTable(instruments)) {
            int id=t.column("snp"),population=t.column("population"),effect=t.column("effect_allele"),other=t.column("other_allele");
            int x=t.column("beta_x"),y=t.column("beta_y"),sx=t.column("se_x"),sy=t.column("se_y");
            var alleles=new HashMap<String,List<String>>();
            for (String[] row;(row=t.next())!=null;) {
                String snp=row[id];identifier(snp,"SNP");
                int k=names.indexOf(row[population]);
                if (k<0) throw new IOException("Unknown population: "+row[population]);
                String a=row[effect],b=row[other];identifier(a,"effect allele");identifier(b,"other allele");
                if (a.equals(b) || !a.matches("[ACGT]+") || !b.matches("[ACGT]+"))
                    throw new IOException("Use distinct forward-strand DNA alleles for "+snp);
                List<String> coding=List.of(a,b), first=alleles.putIfAbsent(snp,coding);
                if (first!=null && !first.equals(coding)) throw new IOException("Allele mismatch for "+snp+
                        ". Harmonize both exposure and outcome coefficients to the same ordered alleles in every population.");
                Row[] values=bySnp.computeIfAbsent(snp,key->new Row[names.size()]);
                if (values[k]!=null) throw new IOException("Duplicate SNP/population: "+snp+" "+names.get(k));
                Row value=new Row(a,b,finite(row[x]),finite(row[sx]),finite(row[y]),finite(row[sy]));
                if (value.x==0 || value.sx<=0 || value.sy<=0) throw new IOException("Require nonzero beta_x and positive SEs at "+snp+" "+names.get(k));
                values[k]=value;
            }
        }
        if (bySnp.size()<2) throw new IOException("Supply two or more independent shared instruments");
        for (var pair:bySnp.entrySet()) for (int k=0;k<names.size();k++)
            if (pair.getValue()[k]==null) throw new IOException("Missing instrument "+pair.getKey()+" in "+names.get(k)+". Harmonize a complete shared panel.");
        double[][] values=correlations==null ? null : correlation(correlations,names);
        double minEigen=Double.NaN;
        if (values!=null) {
            minEigen=Arrays.stream(new EigenDecomposition(new Array2DRowRealMatrix(values,false)).getRealEigenvalues()).min().orElseThrow();
            double tolerance=names.size()*1e-12+roundingBound(names.size(),decimals);
            if (minEigen < -tolerance) throw new IOException("Rho is indefinite beyond the supplied precision. Verify matrix labels and entries, or declare the actual rounding using --rho-decimals.");
        }
        return new TemrData(names,List.copyOf(bySnp.keySet()),bySnp.values().toArray(Row[][]::new),values,decimals,minEigen);
    }
    static double roundingBound(int populations,int decimals) {
        return decimals<0 ? 0 : (populations-1)*.5*Math.pow(10,-decimals);
    }

    private static void identifier(String id,String column) throws IOException {
        if (id.isBlank() || !id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl))
            throw new IOException("Invalid "+column+" label");
    }
    private static double finite(String value) throws IOException {
        double number=Double.parseDouble(value);
        if (!Double.isFinite(number)) throw new IOException("Nonfinite value in TEMR input: "+value);
        return number;
    }
    private static double[][] correlation(Path path,List<String> names) throws IOException {
        int n=names.size();
        double[][] values=new double[n][n];
        try (var t=new OmniPathTable(path)) {
            var header=new ArrayList<>(List.of("population"));header.addAll(names);
            if (!t.header().equals(header)) throw new IOException("Rho column labels and order must equal --populations");
            for (int i=0;i<n;i++) {
                String[] row=t.next();
                if (row==null || !names.get(i).equals(row[0])) throw new IOException("Rho row labels and order must equal --populations");
                for (int j=0;j<n;j++) {
                    double r=finite(row[j+1]);
                    if (Math.abs(r)>1 || (i==j && r!=1) || (j<i && r!=values[j][i]))
                        throw new IOException("Rho must be symmetric with ones on the diagonal and entries in [-1,1]");
                    values[i][j]=r;
                }
            }
            if (t.next()!=null) throw new IOException("Unexpected extra rho row");
        }
        return values;
    }

    void writeMatrices(Path directory) throws IOException {
        for (String name:List.of("beta-x","se-x","beta-y","se-y")) {
            try (var w=Files.newBufferedWriter(directory.resolve(name+".tsv"))) {
                w.write("snp\t"+String.join("\t",populations)+"\n");
                for (int i=0;i<snps.size();i++) {
                    w.write(snps.get(i));
                    for (Row r:rows[i]) {
                        double number=switch(name) {case "beta-x" -> r.x;case "se-x" -> r.sx;case "beta-y" -> r.y;default -> r.sy;};
                        w.write("\t"+number);
                    }
                    w.write('\n');
                }
            }
        }
        if (rho!=null) {
            try (var w=Files.newBufferedWriter(directory.resolve("rho.tsv"))) {
                w.write("population\t"+String.join("\t",populations)+"\n");
                for (int i=0;i<rho.length;i++) {
                    w.write(populations.get(i));for (double r:rho[i]) w.write("\t"+r);w.write('\n');
                }
            }
        }
    }
}
