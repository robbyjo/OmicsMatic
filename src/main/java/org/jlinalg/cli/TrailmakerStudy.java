/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.VariantScoreAnalysis.*;
import org.jlinalg.cli.TrailmakerRanks.Cell;

/** P158 RNA count checks through the study's Seurat subset, before SCTransform. */
final class TrailmakerStudy {
    private final int[] detected;
    private final boolean[] mt;
    private final List<String> names=new ArrayList<>();
    private final List<String> ids;

    TrailmakerStudy(List<String> ids,List<String> symbols) {
        this.ids=ids;
        detected=new int[ids.size()];
        mt=new boolean[ids.size()];
        Set<String> reserved=new HashSet<>(symbols);
        Map<String,Integer> occurrence=new HashMap<>();
        for (int i=0;i<symbols.size();i++) {
            String original=symbols.get(i);
            String s=original;
            int index=occurrence.getOrDefault(original,0);
            if (index>0) {
                do s=original+"."+index++; while (!reserved.add(s));
            } else index=1;
            occurrence.put(original,index);
            String label=s.replace('_','-').replace('|','-');
            names.add(label);
            mt[i]=label.startsWith("mt-");
        }
        if (new HashSet<>(names).size()!=names.size())
            throw new IllegalArgumentException("Feature names collide after Seurat character replacement");
    }

    void detect(Cell cell,int gene) {
        if (cell.keep() && cell.genes()>=100) detected[gene]=Math.incrementExact(detected[gene]);
    }

    void add(long[] values,int gene,long count) {
        if (detected[gene]>=20 && count>0) {
            values[0]++;
            values[1]=Math.addExact(values[1],count);
            if (mt[gene]) values[2]=Math.addExact(values[2],count);
        }
    }

    static boolean pass(long genes,long umi,long mito) {
        // Compare integer counts, avoiding an inexact percentage at 1%.
        return genes>300 && genes<10000 && umi>500 && umi<100000 && mito<=(umi-1)/100;
    }

    void write(Path dir,Map<String,Object> meta,List<String> warnings,List<Cell> cells,long[][] values)
            throws IOException {
        int eligible=0,retained=0,features=0;
        var samples=new TreeMap<String,int[]>();
        try (var f=output(dir,"study_features.tsv","id","symbol","cells","keep");
             var t=output(dir,"study_cells.tsv","barcode","initial_genes","initial_umi","eligible",
                     "genes","umi","mt_umi","pass");
             var s=output(dir,"study_samples.tsv","sample","input","eligible","pass")) {
            for (int j=0;j<detected.length;j++) {
                f.printRecord(ids.get(j),names.get(j),detected[j],detected[j]>=20);
                if (detected[j]>=20) features++;
            }
            for (int i=0;i<cells.size();i++) {
                Cell c=cells.get(i);
                boolean include=c.genes()>=100;
                int[] sample=samples.computeIfAbsent(c.sample(),k->new int[3]);
                sample[0]++;
                long[] x=values[i];
                boolean kept=include && pass(x[0],x[1],x[2]);
                if (include) { eligible++; sample[1]++; }
                if (kept) { retained++; sample[2]++; }
                t.printRecord(c.id(),c.genes(),c.transcripts(),include,include?x[0]:"NA",
                        include?x[1]:"NA",include?x[2]:"NA",kept);
            }
            for (var e:samples.entrySet()) s.printRecord(e.getKey(),e.getValue()[0],e.getValue()[1],e.getValue()[2]);
        }
        meta.put("study_eligible",eligible);
        meta.put("study_features",features);
        meta.put("study_pass",retained);
        warnings.add("P158 downstream QC covers "+eligible+" eligible cells, "+features+" features and "
                +retained+" passing cells. Use the sample field for subsequent per-sample processing. "
                +"SCTransform, integration and figure replication are skipped. No sample is dropped by label.");
        if (retained==0) warnings.add("NO_RESULT. No cells pass the downstream P158 subset. Check the filtered input.");
    }
}
