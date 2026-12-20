/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.ColocPriorMath.Priors;

final class ColocPriorInput {
    private ColocPriorInput() {}

    record Row(String id,int n,double[] pp,Priors original,Double r2) {}
    private static final String PP="nsnps\tPP.H0.abf\tPP.H1.abf\tPP.H2.abf\tPP.H3.abf\tPP.H4.abf";
    private static final String SIMPLE="comparison\tnsnps\th0\th1\th2\th3\th4\tp1\tp2\tp12";
    private static final String SIGNALS="group\tcomparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4"
            +"\th4_over_h3\th4_given_h3_or_h4\tdecision";

    static double number(String s) {
        if (s==null || !s.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?"))
            throw new IllegalArgumentException("Missing or invalid decimal value");
        double x=Double.parseDouble(s);
        if (!Double.isFinite(x) || x==0 && s.split("[eE]")[0].matches(".*[1-9].*"))
            throw new IllegalArgumentException("Value outside float64 range");
        return x;
    }

    private static double probability(String s) {
        double x=number(s);
        if (x<0 || x>1) throw new IllegalArgumentException("Probability or lead r-squared outside [0,1]");
        return x;
    }

    static List<Row> read(Path path,Map<String,String> o) throws IOException {
        var rows=new ArrayList<Row>();
        var seen=new HashSet<String>();
        try (var r=FollowupSupport.textReader(path)) {
            String header=r.readLine();
            boolean abf="field\tvalue".equals(header), signals=SIGNALS.equals(header);
            boolean raw=PP.equals(header), labelled=("comparison\t"+PP).equals(header);
            boolean linked=(SIMPLE+"\tlead_r2").equals(header);
            if (!(abf || signals || raw || labelled || linked || SIMPLE.equals(header)))
                throw new IOException("Unrecognized summary header. Use the exact tab-separated schema from --help");
            Priors original=null;
            if (signals || raw || labelled)
                original=new Priors(number(FollowupSupport.required(o,"p1")),number(FollowupSupport.required(o,"p2")),
                        number(FollowupSupport.required(o,"p12")));
            else if (!Collections.disjoint(o.keySet(),Set.of("p1","p2","p12")))
                throw new IOException("This summary already includes the effective priors");
            if (abf) {
                var data=new LinkedHashMap<String,String>();
                for (String line;(line=r.readLine())!=null;) {
                    String[] v=line.split("\t",-1);
                    if (v.length!=2 || data.putIfAbsent(v[0],v[1])!=null)
                        throw new IOException("Malformed or repeated native ABF summary field");
                }
                String[] fields={"common_variants","PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf","p1","p2","p12"};
                for (String key:fields) if (!data.containsKey(key)) throw new IOException("Missing ABF field "+key);
                rows.add(row("abf",Arrays.stream(fields).map(data::get).toArray(String[]::new),0,null,false));
            } else {
                int width=header.split("\t").length;
                for (String line;(line=r.readLine())!=null;) {
                    if (rows.size()>=100000) throw new IOException("Split the summary into batches of at most 100000 rows");
                    try {
                        String[] v=line.split("\t",-1);
                        if (v.length!=width) throw new IllegalArgumentException("Unexpected number of columns");
                        if (signals) for (int i=0;i<4;i++) {
                            if (v[i].isBlank() || !v[i].equals(v[i].strip()) || v[i].contains("|"))
                                throw new IllegalArgumentException("Invalid signal identity or reserved | delimiter");
                        }
                        String id=signals ? String.join("|",v[0],v[1],v[2],v[3]) : raw ? "row"+(rows.size()+1) : v[0];
                        if (id.isBlank() || !id.equals(id.strip()) || id.length()>512 || id.indexOf('\ufffd')>=0
                                || id.codePoints().anyMatch(Character::isISOControl) || !seen.add(id))
                            throw new IllegalArgumentException("Invalid or duplicate comparison key");
                        rows.add(row(id,v,signals ? 4 : raw ? 0 : 1,original,linked));
                    } catch (IllegalArgumentException ex) {
                        throw new IOException("Summary line "+(rows.size()+2)+". "+ex.getMessage(),ex);
                    }
                }
            }
        }
        if (rows.isEmpty()) throw new IOException("No complete comparisons. Check upstream analysis status");
        return rows;
    }

    private static Row row(String id,String[] v,int start,Priors supplied,boolean linked) {
        int n=Integer.parseInt(v[start]);
        if (n<2) throw new IllegalArgumentException("Require at least two shared variants");
        double[] h=new double[5];
        double sum=0;
        for (int i=0;i<5;i++) sum+=h[i]=probability(v[start+1+i]);
        if (Math.abs(sum-1)>1e-8) throw new IllegalArgumentException("H0 through H4 must sum to one. Restore full precision");
        if (supplied==null) supplied=new Priors(number(v[start+6]),number(v[start+7]),number(v[start+8]));
        return new Row(id,n,h,supplied,linked ? probability(v[start+9]) : null);
    }

    static List<Priors> grid(Path path) throws IOException {
        var grid=new ArrayList<Priors>();
        try (var r=FollowupSupport.textReader(path)) {
            if (!"p1\tp2\tp12".equals(r.readLine())) throw new IOException("Expected grid columns p1, p2, p12");
            for (String line;(line=r.readLine())!=null;) {
                var v=line.split("\t",-1);
                if (v.length!=3 || grid.size()>=10000) throw new IOException("Check grid width and maximum 10000 rows");
                grid.add(new Priors(number(v[0]),number(v[1]),number(v[2])));
            }
        }
        if (grid.size()<2) throw new IOException("Require at least two prior combinations");
        return grid;
    }
}
