/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class AllelicSeriesInput {
    record Summary(String[] ids,int[] anno,double[] beta,double[] se,double[] maf,double[][] ld) {}
    private AllelicSeriesInput() {}

    static Summary read(Map<String,String> options) throws IOException {
        Path file=Path.of(FollowupSupport.required(options,"input"));
        var names=new LinkedHashMap<String,Integer>();
        var annotation=new ArrayList<Integer>();
        var beta=new ArrayList<Double>();
        var se=new ArrayList<Double>();
        var maf=new ArrayList<Double>();
        boolean withMaf;
        try (var in=FollowupSupport.textReader(file)) {
            List<String> cols=header(in,file);
            int id=column(cols,"id"), code=column(cols,"anno"), effect=column(cols,"beta"), error=column(cols,"se");
            int freq=cols.indexOf("maf");
            withMaf=freq>=0;
            long line=1;
            for (String raw; (raw=in.readLine())!=null;) {
                line++;
                if (raw.isBlank()) continue;
                var fields=DelimitedData.parse(raw,'\t',line,file);
                if (fields.size()!=cols.size()) throw new IOException("Unexpected summary width at line "+line);
                String key=fields.get(id);
                if (key.isBlank() || names.putIfAbsent(key,names.size())!=null) throw new IOException("Empty or duplicate variant ID at line "+line);
                double value=finite(fields.get(code),"anno",key);
                if (value!=Math.rint(value) || value<0 || value>Integer.MAX_VALUE)
                    throw new IOException("Expected a nonnegative integer annotation for "+key);
                annotation.add((int)value);
                beta.add(finite(fields.get(effect),"beta",key));
                double s=finite(fields.get(error),"se",key);
                if (s<=0) throw new IOException("A finite positive standard error is required for "+key);
                se.add(s);
                if (withMaf) {
                    double m=finite(fields.get(freq),"maf",key);
                    if (m<0 || m>1) throw new IOException("Allele frequency outside [0,1] for "+key);
                    maf.add(m);
                }
            }
        }
        if (names.isEmpty()) throw new IOException("The summary table has no variants");
        double[][] ld=options.containsKey("ld")?ld(Path.of(options.get("ld")),names):null;
        return new Summary(names.keySet().toArray(String[]::new),annotation.stream().mapToInt(Integer::intValue).toArray(),
                doubles(beta),doubles(se),withMaf?doubles(maf):null,ld);
    }

    private static double[] doubles(List<Double> v) { return v.stream().mapToDouble(Double::doubleValue).toArray(); }

    private static double[][] ld(Path file,Map<String,Integer> ids) throws IOException {
        int n=ids.size();
        try (var in=FollowupSupport.textReader(file)) {
            List<String> h=header(in,file);
            if (h.size()!=n+1 || !h.get(0).equals("id")) throw new IOException("LD requires column 'id' followed by all variant IDs");
            int[] columns=new int[n];
            for (int j=0;j<n;j++) {
                Integer k=ids.get(h.get(j+1));
                if (k==null) throw new IOException("LD column not found in effects: "+h.get(j+1));
                columns[j]=k;
            }
            double[][] out=new double[n][];
            long line=1;
            for (String raw; (raw=in.readLine())!=null;) {
                line++;
                if (raw.isBlank()) continue;
                var f=DelimitedData.parse(raw,'\t',line,file);
                if (f.size()!=n+1) throw new IOException("Unexpected LD width at line "+line);
                Integer row=ids.get(f.get(0));
                if (row==null || out[row]!=null) throw new IOException("Unexpected or duplicate LD row: "+f.get(0));
                out[row]=new double[n];
                for (int j=0;j<n;j++) out[row][columns[j]]=finite(f.get(j+1),"LD",f.get(0));
            }
            for (int i=0;i<n;i++) {
                if (out[i]==null) throw new IOException("Missing LD row for summary variant "+(i+1));
                for (int j=0;j<i;j++) if (out[i][j]!=out[j][i])
                    throw new IOException("LD must be symmetric for native COAST-SS; verify the row and column allele order");
            }
            return out;
        }
    }

    private static List<String> header(BufferedReader r,Path p) throws IOException {
        String raw=r.readLine();
        if (raw==null) throw new IOException("Empty file "+p);
        if (raw.startsWith("\uFEFF")) raw=raw.substring(1);
        List<String> h=DelimitedData.parse(raw,'\t',1,p);
        if (h.stream().anyMatch(String::isBlank) || new HashSet<>(h).size()!=h.size())
            throw new IOException("Empty or duplicate column names in "+p);
        return h;
    }

    private static int column(List<String> fields,String name) throws IOException {
        int col=fields.indexOf(name);
        if (col<0) throw new IOException("Missing column "+name);
        return col;
    }

    private static double finite(String text,String name,String id) throws IOException {
        try {
            double x=Double.parseDouble(text);
            if (Double.isFinite(x)) return x;
        } catch (NumberFormatException invalid) { /* report the field and variant below */ }
        throw new IOException("Expected a finite "+name+" value for "+id);
    }
}
