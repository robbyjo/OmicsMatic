/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Sparse flow equalities and Poisson read-count likelihood from AmpliconArchitect. */
final class AmpliconFlow {
    final List<String> labels;
    final double[] cost, observed;
    final int[][] columns;
    final double[][] values;
    final int segments;

    private AmpliconFlow(List<String> labels, double[] cost, double[] observed,
                         int[][] columns, double[][] values, int segments) {
        this.labels=labels; this.cost=cost; this.observed=observed;
        this.columns=columns; this.values=values; this.segments=segments;
    }
    static AmpliconFlow load(Map<String,String> opts) throws IOException {
        var ids = new LinkedHashMap<String,Integer>();
        var c = new ArrayList<Double>();
        var w = new ArrayList<Double>();
        int segments = 0, junctions = 0;
        try (var rows = FollowupSupport.textReader(AmpliconArchitectCli.file(opts,"edges"))) {
            requireHeader(rows, "edge\tc\tobserved");
            for (String line; (line=rows.readLine()) != null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=3) throw new IOException("Expected three edge fields");
                if (f[0].equals("S"+(segments+1)) && junctions==0) segments++;
                else if (f[0].equals("J"+(junctions+1))) junctions++;
                else throw new IOException("Order edges S1..Sn then J1..Jm. Unexpected "+f[0]);
                ids.put(f[0],ids.size());
                double exposure=Double.parseDouble(f[1]), reads=Double.parseDouble(f[2]);
                if (!(exposure>0) || !Double.isFinite(exposure) || reads<0 || !Double.isFinite(reads))
                    throw new IOException("Expected positive finite c and nonnegative finite observed counts for "+f[0]);
                c.add(exposure); w.add(reads);
            }
        }
        if (segments==0 || junctions==0) throw new IOException("Expected sequence edges and junction edges");
        var constraints = new ArrayList<Map<Integer,Double>>();
        for (int i=0;i<2*segments;i++) constraints.add(new LinkedHashMap<>());
        try (var rows=FollowupSupport.textReader(AmpliconArchitectCli.file(opts,"balance"))) {
            requireHeader(rows,"constraint\tedge\tcoefficient");
            for (String line; (line=rows.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=3 || !f[0].matches("R[1-9][0-9]*"))
                    throw new IOException("Invalid constraint row " + line);
                int r=Integer.parseInt(f[0].substring(1))-1;
                Integer j=ids.get(f[1]);
                double value=Double.parseDouble(f[2]);
                if (r>=constraints.size() || j==null || !Double.isFinite(value) || value==0)
                    throw new IOException("Invalid balance coefficient "+line);
                constraints.get(r).merge(j,value,Double::sum);
            }
        }
        int[][] cols=new int[constraints.size()][];
        double[][] vals=new double[cols.length][];
        for(int r=0;r<cols.length;r++) {
            var row=constraints.get(r);
            if (!Double.valueOf(1).equals(row.get(r/2))) throw new IOException("Missing unit sequence-edge coefficient at R"+(r+1));
            for(var term:row.entrySet()) {
                if (term.getKey()!=r/2 && (term.getKey()<segments || !(term.getValue()<0) || !Double.isFinite(term.getValue())))
                    throw new IOException("Invalid AA junction incidence at R"+(r+1));
            }
            cols[r]=row.keySet().stream().mapToInt(Integer::intValue).toArray();
            vals[r]=row.values().stream().mapToDouble(Double::doubleValue).toArray();
        }
        return new AmpliconFlow(List.copyOf(ids.keySet()), c.stream().mapToDouble(Double::doubleValue).toArray(),
                w.stream().mapToDouble(Double::doubleValue).toArray(),cols,vals,segments);
    }
    private static void requireHeader(BufferedReader input,String expected) throws IOException {
        if (!expected.equals(input.readLine())) throw new IOException("Expected tab-separated header "+expected);
    }
    double[] multiply(double[] x) {
        double[] b=new double[columns.length];
        for(int r=0;r<b.length;r++) for(int k=0;k<columns[r].length;k++) b[r]+=values[r][k]*x[columns[r][k]];
        return b;
    }
    double[] transpose(double[] y) {
        double[] v=new double[cost.length];
        for(int r=0;r<y.length;r++) for(int k=0;k<columns[r].length;k++) v[columns[r][k]]+=values[r][k]*y[r];
        return v;
    }
    double objective(double[] x) {
        double total=0;
        for(int i=0;i<x.length;i++) {
            total+=cost[i]*x[i];
            if (observed[i]>0) total-=observed[i]*Math.log(x[i]);
        }
        return total;
    }
    void writeCopies(double[] x, Path dest) throws IOException {
        try(var out=Files.newBufferedWriter(dest.resolve("copies.tsv"))) {
            out.write("edge\tcopy_number\n");
            for(int i=0;i<x.length;i++) out.write(labels.get(i)+"\t"+x[i]+"\n");
        }
    }
}
