/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.pedigree.Pedigree;

/** Constructs complete-case design and aligns a named kinship matrix or pedigree. */
final class GenabelData {
    private GenabelData() {}
    record Design(List<String> ids,List<String> used,List<String> terms,double[][] x,double[] y) {}
    static List<String> names(String list) throws IOException {
        if (list==null) return List.of();
        var result=Arrays.stream(list.split(",",-1)).map(String::trim).toList();
        if(result.contains("") || new HashSet<>(result).size()!=result.size()) throw new IOException("Empty or repeated variable name");
        return result;
    }
    private static boolean missing(String value) {return value.isBlank() || value.equals("NA") || value.equals("NaN");}
    static double number(String value,String column) throws IOException {
        try {double x=Double.parseDouble(value);if(Double.isFinite(x)) return x;}
        catch(NumberFormatException ignored) { /* handled below */ }
        throw new IOException("Expected a finite numeric value in "+column+", found "+value);
    }
    private static boolean allNumeric(Set<String> values) {
        for (String v:values) try {Double.parseDouble(v);} catch(NumberFormatException e) {return false;}
        return true;
    }
    private static boolean complete(String[] row,int trait,Collection<Integer> columns) {
        return !missing(row[trait]) && columns.stream().noneMatch(c->missing(row[c]));
    }
    static Design design(Path path,String trait,List<String> covariates,List<String> factors,List<String> warnings) throws IOException {
        var data=DelimitedData.read(path);
        if (!data.header().get(0).equals("id")) throw new IOException("First phenotype column must be id");
        if (!covariates.containsAll(factors) || covariates.contains(trait) || covariates.contains("id") || trait.equals("id"))
            throw new IOException("Choose distinct trait, id and covariate columns and list only covariates under --factors");
        int target=data.column(trait);
        var columns=new LinkedHashMap<Integer,String>();
        for (String name:covariates) columns.put(data.column(name),name);
        var ids=new ArrayList<String>();var seen=new HashSet<String>();
        var distinct=new LinkedHashMap<Integer,Set<String>>();
        for(int col:columns.keySet()) distinct.put(col,new HashSet<>());
        int firstComplete=0;
        for (String[] row:data.rows()) {
            if (missing(row[0]) || !seen.add(row[0])) throw new IOException("Empty or duplicated phenotype id: "+row[0]);
            ids.add(row[0]);
            if (!complete(row,target,columns.keySet())) continue;
            firstComplete++;
            for(int col:columns.keySet()) distinct.get(col).add(row[col]);
        }
        if(firstComplete==0) throw new VariantScoreAnalysis.Unavailable("No complete phenotype/covariate observations");
        for (var col:List.copyOf(columns.keySet())) if(distinct.get(col).size()==1) {
            warnings.add("Dropped single-valued covariate "+columns.get(col)+" as in GenABEL.");
            columns.remove(col);
        }
        if(!covariates.isEmpty() && columns.isEmpty()) throw new VariantScoreAnalysis.Unavailable("All covariates have only one value; omit --covariates to request the intercept-only model");
        var rows=data.rows().stream().filter(r->complete(r,target,columns.keySet())).toList();
        var terms=new ArrayList<String>();terms.add("(Intercept)");
        var levels=new HashMap<Integer,List<String>>();
        for (var col:columns.entrySet()) {
            String name=col.getValue();
            var observed=new TreeSet<String>();
            for (String[] row:rows) observed.add(row[col.getKey()]);
            if(factors.contains(name) || !allNumeric(observed)) {
                var ordered=List.copyOf(observed);levels.put(col.getKey(),ordered);
                for (int j=1;j<ordered.size();j++) terms.add(name+ordered.get(j));
            } else terms.add(name);
        }
        var used=new ArrayList<String>();
        double[][] x=new double[rows.size()][terms.size()];double[] y=new double[rows.size()];
        for(int i=0;i<rows.size();i++) {
            String[] r=rows.get(i);used.add(r[0]);y[i]=number(r[target],trait);x[i][0]=1;int j=1;
            for (var col:columns.entrySet()) {
                String value=r[col.getKey()];
                List<String> lev=levels.get(col.getKey());
                if(lev==null) x[i][j++]=number(value,col.getValue());
                else for(int k=1;k<lev.size();k++) x[i][j++]=lev.get(k).equals(value)?1:0;
            }
        }
        return new Design(ids,used,terms,x,y);
    }
    static double[][] relationship(Map<String,String> o,List<String> ids) throws IOException {
        if(o.containsKey("kinship")==o.containsKey("pedigree")) throw new IOException("Specify exactly one of --kinship and --pedigree");
        int n=ids.size();
        double[][] a=new double[n][n];
        if(o.containsKey("pedigree")) {
            if(o.containsKey("kinship-format")) throw new IOException("--kinship-format requires --kinship");
            var ped=Pedigree.of(PedigreeReader.read(Path.of(o.get("pedigree")),"id","sire","dam",null).individuals());
            for (int i=0;i<n;i++) for(int j=0;j<=i;j++) a[i][j]=a[j][i]=ped.relationship(ids.get(i),ids.get(j));
            return a;
        }
        String format=o.getOrDefault("kinship-format","symmetric");
        if (!Set.of("symmetric","genabel-lower").contains(format)) throw new IOException("Unknown --kinship-format");
        var k=DelimitedData.read(Path.of(o.get("kinship")));
        if (!k.header().get(0).equals("id")) throw new IOException("First kinship column must be id");
        var byId=new LinkedHashMap<String,String[]>();
        for(var row:k.rows()) if(missing(row[0]) || byId.putIfAbsent(row[0],row)!=null) throw new IOException("Duplicate or empty kinship row id");
        var order=k.header().subList(1,k.header().size());
        if (!byId.keySet().equals(new HashSet<>(order))) throw new IOException("Kinship row and column id sets must agree");
        boolean lower=format.equals("genabel-lower");
        if(lower && !order.equals(new ArrayList<>(byId.keySet()))) throw new IOException("genabel-lower requires identical source row and column order");
        int[] col=new int[n];
        for (int i=0;i<n;i++) col[i]=k.column(ids.get(i));
        for (int i=0;i<n;i++) for(int j=0;j<=i;j++) {
            int sourceRow=col[i]>=col[j]?i:j,sourceCol=sourceRow==i?j:i;
            double value=number(byId.get(ids.get(sourceRow))[col[sourceCol]],"kinship");
            if (!lower && Math.abs(value-number(byId.get(ids.get(sourceCol))[col[sourceRow]],"kinship"))>1e-10)
                throw new IOException("Asymmetric kinship; use --kinship-format genabel-lower for the GenABEL ibs format");
            a[i][j]=a[j][i]=2*value;
        }
        return a;
    }
}
