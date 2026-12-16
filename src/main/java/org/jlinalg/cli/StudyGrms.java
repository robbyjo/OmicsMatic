/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Trait, fixed effects, and disjoint precomputed MPH relationship strata. */
record StudyGrms(List<String> ids, double[] y, double[][] design, List<Stratum> strata) {
    record Stratum(String name, Path prefix, Pin binary, Pin labels, int[] index, double weight) {
        RealMatrix matrix(int n) throws IOException {
            double[][] values = new double[n][n];
            try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(binary.path())))) {
                in.skipNBytes(8);
                for (int j=0; j<index.length; j++) {
                    if (index[j]<0) {
                        in.skipNBytes(4L*(index.length-j));
                        continue;
                    }
                    for (int i=j; i<index.length; i++) {
                        double v = Float.intBitsToFloat(Integer.reverseBytes(in.readInt()))/weight;
                        if (index[i]<0) continue;
                        if (!Double.isFinite(v) || (i==j && v<0))
                            throw new IOException("Invalid relationship value in " + name);
                        values[index[i]][index[j]] = values[index[j]][index[i]] = v;
                    }
                }
            }
            return new Array2DRowRealMatrix(values,false);
        }
    }

    static StudyGrms read(Path path, Map<String,String> opts, Map<String,Object> manifest)
            throws IOException {
        String outcome = FollowupSupport.required(opts,"outcome");
        List<String> columns = new ArrayList<>(List.of("id",outcome));
        if (opts.containsKey("adjust")) columns.addAll(Arrays.asList(opts.get("adjust").split(",",-1)));
        if (columns.stream().anyMatch(String::isBlank) || new HashSet<>(columns).size()!=columns.size())
            throw new IOException("Choose distinct id, outcome and adjustment columns");
        var order = new LinkedHashMap<String,Integer>();
        var rows = new ArrayList<double[]>();
        var responses = new ArrayList<Double>();
        try (var table = open(path,columns.toArray(String[]::new))) {
            for (var row : table) {
                String id = field(row,"id");
                if (order.putIfAbsent(id,order.size())!=null) throw new IOException("Duplicate phenotype ID");
                double[] x = new double[columns.size()-1];
                x[0] = 1;
                for (int j=1; j<x.length; j++) {
                    String key = columns.get(j+1);
                    x[j] = number(field(row,key),key);
                }
                rows.add(x);
                responses.add(number(field(row,outcome),outcome));
            }
        }
        if (rows.size()<=columns.size()) throw new IOException("Need at least two residual degrees of freedom");
        Pin list = input(opts,"grms");
        manifest.put("grms_sha256",list.sha256());
        manifest.put("columns",columns);
        manifest.put("observations",order.size());
        var records = new ArrayList<Map<String,Object>>();
        var strata = new ArrayList<Stratum>();
        Set<String> names = new HashSet<>(Set.of("err","total_genetic"));
        var seen = new HashSet<String>();
        try (var table = open(list.path(),"name","prefix")) {
            for (var row : table) {
                String name = field(row,"name");
                if (!name.matches("[A-Za-z0-9_.-]+") || !names.add(name))
                    throw new IOException("Use unique stratum names without spaces, reserving err and total_genetic");
                Path prefix = list.path().resolveSibling(field(row,"prefix")).toAbsolutePath().normalize();
                var labels = Pin.read(Path.of(prefix+".grm.iid"));
                var binary = Pin.read(Path.of(prefix+".grm.bin"));
                if (!seen.add(labels.sha256()+binary.sha256())) throw new IOException("Repeated GRM content");
                int m;
                float weight;
                try (var in = new DataInputStream(Files.newInputStream(binary.path()))) {
                    m = Integer.reverseBytes(in.readInt());
                    weight = Float.intBitsToFloat(Integer.reverseBytes(in.readInt()));
                }
                if (m<order.size() || !Float.isFinite(weight) || weight<=0
                        || binary.initial().size()!=8L+2L*m*(m+1L))
                    throw new IOException("Check MPH GRM dimensions, marker weight and lower triangle for "+name);
                int[] index = new int[m];
                var unique = new HashSet<String>();
                int i=0, matched=0;
                try (var reader = Files.newBufferedReader(labels.path())) {
                    String id;
                    while ((id=reader.readLine())!=null) {
                        if (i>=m || id.isBlank() || !id.equals(id.strip()) || !unique.add(id))
                            throw new IOException("Use one unique identifier per MPH IID line in "+name);
                        index[i] = order.getOrDefault(id,-1);
                        if (index[i++]>=0) matched++;
                    }
                }
                if (i!=m || matched!=order.size())
                    throw new IOException("Check ID count and match every phenotype to "+name);
                strata.add(new Stratum(name,prefix,binary,labels,index,weight));
                records.add(Map.of("name",name,"samples",m,"weight",weight,
                        "matrix_sha256",binary.sha256(),"ids_sha256",labels.sha256()));
            }
        }
        list.check();
        if (strata.isEmpty()) throw new IOException("Supply one or more GRM prefixes");
        manifest.put("strata",records);
        return new StudyGrms(List.copyOf(order.keySet()), responses.stream().mapToDouble(v->v).toArray(),
                rows.toArray(double[][]::new),List.copyOf(strata));
    }

    void check() throws IOException {
        for (var s : strata) {
            s.binary.check();
            s.labels.check();
        }
    }
}
