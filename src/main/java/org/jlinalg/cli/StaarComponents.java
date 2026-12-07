/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.DexSeqTables.Header;

/** Long-format component intake shared by native score tests and original R outputs. */
final class StaarComponents {
    private StaarComponents() {}
    record SetId(String gene,String mask) {
        SetId {
            if (gene.isBlank() || mask.isBlank()) throw new IllegalArgumentException("Gene and mask labels must be nonempty");
        }
    }
    static final String COLUMNS="gene\tmask\ttest\tbeta_weight\tannotation\trole\tsource_label\tpvalue\n";

    static void combine(Path input,Path out,List<String> warnings) throws IOException {
        Map<SetId,Map<Integer,LinkedHashMap<String,Double>>> groups=new LinkedHashMap<>();
        try (var r=FollowupSupport.textReader(input)) {
            Header h=new Header(r.readLine());
            int g=h.find("gene"), m=h.find("mask"), t=h.find("test"), b=h.find("beta_weight");
            int a=h.find("annotation"), role=h.find("role"), pv=h.find("pvalue");
            for (String line;(line=r.readLine())!=null;) {
                String[] f=h.row(line);
                int block=block(f[t],f[b]);
                SetId key=new SetId(f[g],f[m]);
                var values=groups.computeIfAbsent(key,k->new LinkedHashMap<>()).computeIfAbsent(block,k->new LinkedHashMap<>());
                if (f[role].equals("combined")) continue; // already aggregated source rows never enter STAAR-O
                if (!(f[role].equals("baseline") && f[a].isEmpty() || f[role].equals("annotation") && !f[a].isBlank()))
                    throw new IllegalArgumentException("Invalid annotation or component role in "+key);
                if (values.putIfAbsent(f[a],DexSeqTables.probability(f[pv]))!=null)
                    throw new IllegalArgumentException("Duplicate component "+f[t]+"/"+f[b]+"/"+f[a]+" in "+key);
            }
        }
        if (groups.isEmpty()) throw new IllegalArgumentException("No component rows in "+input);
        try (var writer=Files.newBufferedWriter(out.resolve("omnibus.tsv"))) {
            header(writer);
            for (var group:groups.entrySet()) {
                var blocks=group.getValue();
                if (blocks.size()!=6 || !blocks.get(0).containsKey("")) throw new IllegalArgumentException("Need all six test/weight blocks and their baseline in "+group.getKey());
                List<String> names=new ArrayList<>(blocks.get(0).keySet());
                names.remove(""); names.add(0,"");
                double[][] ps=new double[6][names.size()];
                for (int i=0;i<6;i++) {
                    var vs=blocks.get(i);
                    if (!vs.keySet().equals(blocks.get(0).keySet())) throw new IllegalArgumentException("Annotation columns differ across blocks in "+group.getKey());
                    for (int j=0;j<names.size();j++) ps[i][j]=vs.get(names.get(j));
                }
                omnibus(writer,group.getKey(),ps,warnings);
            }
        }
    }
    private static int block(String t,String beta) {
        int i=List.of(StaarScoreTest.TEST).indexOf(t), j=List.of(StaarScoreTest.BETA).indexOf(beta);
        if (i<0 || j<0) throw new IllegalArgumentException("Unrecognized STAAR component "+t+"/"+beta);
        return 2*i+j;
    }
    static void header(Writer writer) throws IOException {
        writer.write("gene\tmask\tSTAAR_O\tACAT_O\tSTAAR_S_1_25\tSTAAR_S_1_1\tSTAAR_B_1_25\tSTAAR_B_1_1\tSTAAR_A_1_25\tSTAAR_A_1_1\n");
    }
    static void omnibus(Writer writer,SetId key,double[][] p,List<String> warnings) throws IOException {
        double[] all=Arrays.stream(p).flatMapToDouble(Arrays::stream).toArray();
        double omnibus=StaarScoreTest.cct(all);
        if (Arrays.stream(all).anyMatch(v->v==1)) warnings.add(key.gene+"/"+key.mask+" contains an exact P value of 1. The original outer CCT returns 1 for any combination containing it.");
        double[] baseline=Arrays.stream(p).mapToDouble(v->v[0]).toArray();
        writer.write(key.gene+"\t"+key.mask+"\t"+omnibus+"\t"+StaarScoreTest.cct(baseline));
        for (double[] block:p) writer.write("\t"+StaarScoreTest.cct(block));
        writer.write("\n");
    }
    static void output(Path file,SetId set,List<String> annotations,double[][] ps) throws IOException {
        try (var writer=Files.newBufferedWriter(file)) {
            writer.write(COLUMNS);
            for (int i=0;i<6;i++) {
                String test=StaarScoreTest.TEST[i/2], beta=StaarScoreTest.BETA[i%2];
                String prefix=set.gene+"\t"+set.mask+"\t"+test+"\t"+beta+"\t";
                String label=test+"("+beta+")";
                writer.write(prefix+"\tbaseline\t"+label+"\t"+ps[i][0]+"\n");
                for (int j=0;j<annotations.size();j++) {
                    String a=annotations.get(j);
                    writer.write(prefix+a+"\tannotation\t"+label+"-"+a+"\t"+ps[i][j+1]+"\n");
                }
                String combined=List.of("STAAR-S","STAAR-B","STAAR-A").get(i/2)+"("+beta+")";
                writer.write(prefix+"\tcombined\t"+combined+"\t"+StaarScoreTest.cct(ps[i])+"\n");
            }
        }
    }
}
