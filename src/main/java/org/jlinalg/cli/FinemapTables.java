/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.BcorMatrix;

/** Validates allele order and joins marginal probabilities by variant within one locus. */
final class FinemapTables {
    private FinemapTables() {}
    static final List<String> AXIS = List.of("rsid","chromosome","position","allele1","allele2");
    static final List<String> Z = List.of("rsid","chromosome","position","allele1","allele2","maf","beta","se");
    record Variant(String rsid,String chromosome,long position,String allele1,String allele2) {
        static Variant read(String[] row,int start) throws IOException {
            long position=Long.parseLong(row[start+2]);
            if (position<1 || row[start+3].equals(row[start+4])) throw new IOException("Invalid variant "+row[start]);
            return new Variant(row[start],row[start+1],position,row[start+3],row[start+4]);
        }
    }
    static String[] fields(String line) {
        return line==null || line.isBlank() ? new String[0] : line.trim().split("\\s+");
    }
    static double number(String s,String label) throws IOException {
        double value=Double.parseDouble(s);
        if (!Double.isFinite(value)) throw new IOException("Nonfinite "+label);
        return value;
    }
    static double probability(String s) throws IOException {
        double p=number(s,"posterior probability");
        if (p<0 || p>1) throw new IOException("Posterior probability outside [0,1]");
        return p;
    }

    static LinkedHashMap<String,Variant> variants(Path path,boolean stats) throws IOException {
        List<String> columns=stats?Z:AXIS;
        var result=new LinkedHashMap<String,Variant>();
        try (var in=VisiumInputs.reader(path)) {
            if (!Arrays.asList(fields(in.readLine())).equals(columns))
                throw new IOException("Expected columns "+String.join(" ",columns)+" in "+path);
            for (String line;(line=in.readLine())!=null;) {
                String[] row=fields(line);
                if (row.length!=columns.size()) throw new IOException("Invalid variant row in "+path);
                Variant v=Variant.read(row,0);
                if (result.putIfAbsent(v.rsid(),v)!=null) throw new IOException("Duplicate variant ID "+v.rsid());
                if (stats) {
                    double maf=number(row[5],"MAF");
                    number(row[6],"beta");
                    if (maf<=0 || maf>0.5 || number(row[7],"SE")<=0) throw new IOException("Invalid MAF or SE for "+v.rsid());
                }
            }
        }
        if (result.isEmpty()) throw new IOException("Empty variant list in "+path);
        return result;
    }

    static long bcorSamples(Path path,Map<String,Variant> locus) throws IOException {
        try (var panel=new BcorMatrix(path)) {
            var matched=new HashSet<String>();
            for (int i=0;i<panel.size();i++) {
                var v=panel.variant(i);
                Variant expected=locus.get(v.id());
                if (expected==null) continue;
                Variant actual=new Variant(v.id(),v.chromosome(),v.position(),v.allele1(),v.allele2());
                if (!expected.equals(actual) || !matched.add(v.id())) throw new IOException("Ambiguous or mismatched BCOR variant "+v.id());
            }
            if (matched.size()!=locus.size() || panel.samples()<2) throw new IOException("Incomplete BCOR panel for this locus");
            return panel.samples();
        }
    }

    // Compare symmetric entries in bounded stripes. Large LD files need additional sequential passes.
    static void denseLd(Path path,int n,boolean adjusted) throws IOException {
        int stripe=(int)Math.max(1,Math.min(n,(32L<<20)/(8L*n)));
        for (int first=0;first<n;first+=stripe) {
            int size=Math.min(stripe,n-first);
            double[][] upper=new double[size][];
            try (var in=VisiumInputs.reader(path)) {
                for (int i=0;i<n;i++) {
                    String line=in.readLine();
                    if (line==null) throw new IOException("LD has fewer rows than variants");
                    if (i<first) continue;
                    String[] row=fields(line);
                    if (row.length!=n) throw new IOException("LD width mismatch at row "+(i+1));
                    for (int k=0;k<Math.min(i-first,size);k++) {
                        double lower=number(row[first+k],"LD");
                        if (Math.abs(lower-upper[k][i-first-k])>1e-6)
                            throw new IOException("Asymmetric LD at rows "+(first+k+1)+" and "+(i+1));
                    }
                    if (i>=first+size) continue;
                    double[] values=upper[i-first]=new double[n-i];
                    for (int j=i;j<n;j++) {
                        double v=number(row[j],"LD");
                        if (Math.abs(v)>1.000001) throw new IOException("LD outside [-1,1]");
                        values[j-i]=v;
                    }
                    if (values[0]<=0 || (!adjusted && Math.abs(values[0]-1)>1e-6))
                        throw new IOException("Invalid LD diagonal at row "+(i+1));
                }
                if (in.readLine()!=null) throw new IOException("LD has more rows than variants");
            }
        }
    }

    static Map<String,Double> marginal(Path path,Map<String,Variant> expected) throws IOException {
        var probabilities=new LinkedHashMap<String,Double>();
        try (var in=Files.newBufferedReader(path)) {
            var names=Arrays.asList(fields(in.readLine()));
            int start=names.indexOf("rsid"),pip=names.indexOf("prob");
            if (start<0 || names.size()<start+5 || !names.subList(start,start+5).equals(AXIS) || pip<0)
                throw new IOException("Missing FINEMAP marginal columns");
            for (String line;(line=in.readLine())!=null;) {
                String[] row=fields(line);
                if (row.length!=names.size()) throw new IOException("Incomplete marginal row");
                Variant v=Variant.read(row,start);
                if (!v.equals(expected.get(v.rsid()))) throw new IOException("Unexpected variant or alleles in output for "+v.rsid());
                if (probabilities.putIfAbsent(v.rsid(),probability(row[pip]))!=null) throw new IOException("Duplicate marginal "+v.rsid());
            }
        }
        if (!probabilities.keySet().equals(expected.keySet())) throw new IOException("Upstream marginal output omitted input variants");
        return probabilities;
    }

    static Map<String,Double> pipTable(Path path) throws IOException {
        var result=new LinkedHashMap<String,Double>();
        try (var in=VisiumInputs.reader(path)) {
            if (!List.of(fields(in.readLine())).equals(List.of("rsid","pip")))
                throw new IOException("Expected columns rsid pip in "+path);
            for (String line;(line=in.readLine())!=null;) {
                String[] row=fields(line);
                // R write.table can prepend a row number to the two named fields.
                if (row.length!=2 && !(row.length==3 && row[0].matches("[0-9]+")))
                    throw new IOException("Invalid probability row in "+path);
                String id=row[row.length-2];
                if (result.putIfAbsent(id,probability(row[row.length-1]))!=null) throw new IOException("Duplicate PIP for "+id);
            }
        }
        return result;
    }
    static int consensus(Path susie,Map<String,Double> finemap,Path output) throws IOException {
        var other=pipTable(susie);
        if (!finemap.keySet().containsAll(other.keySet())) throw new IOException("SuSiE IDs outside this FINEMAP locus");
        return writeConsensus(finemap,other,output);
    }
    static int writeConsensus(Map<String,Double> finemap,Map<String,Double> other,Path output) throws IOException {
        var ids=new LinkedHashSet<>(finemap.keySet());
        ids.addAll(other.keySet());
        if (ids.isEmpty()) throw new IOException("Both locus PIP tables are empty");
        int missing=0;
        try (var writer=Files.newBufferedWriter(output)) {
            writer.write("rsid\tfinemap_pip\tsusie_pip\tminimum_pip\tabove_0.9\n");
            for (String id:ids) {
                Double f=finemap.get(id),s=other.get(id);
                writer.write(id+"\t"+(f==null?"NA":f)+"\t"+(s==null?"NA":s)+"\t");
                if (f==null || s==null) {
                    missing++;
                    writer.write("NA\tNA\n");
                } else {
                    double minimum=Math.min(f,s);
                    writer.write(minimum+"\t"+(minimum>0.9)+"\n");
                }
            }
        }
        return missing;
    }
}
