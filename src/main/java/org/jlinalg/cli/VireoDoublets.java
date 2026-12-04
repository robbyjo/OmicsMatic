/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/** Expose Vireo 0.5.8's model pair order separately from its original permutation-labeled exports. */
final class VireoDoublets {
    private VireoDoublets() {}
    record Audit(int pairs,int differingBestLabels,int differingDoubletCalls) {}

    static Audit annotate(Path dir,List<String> donors,List<String> cells) throws IOException {
        List<String> ordered=new ArrayList<>(), model=new ArrayList<>();
        for (int i=0;i<donors.size();i++) {
            for (int j=0;j<donors.size();j++) {
                if(i==j) continue;
                String label=donors.get(i)+","+donors.get(j);
                ordered.add(label);
                if(i<j) model.add(label);
            }
        }
        // NumPy U100 truncates best_doublet. A truncated label must still identify exactly one model column.
        Map<String,Integer> rawIndex=new HashMap<>();
        for(int i=0;i<model.size();i++) {
            String label=ordered.get(i);
            String raw=label.substring(0,label.offsetByCodePoints(0,Math.min(100,label.codePointCount(0,label.length()))));
            if(rawIndex.put(raw,i)!=null) throw new IOException("Truncated Vireo pair labels are ambiguous. Supply unique shorter donor identifiers.");
        }
        int differing=0, called=0;
        try (var posterior=IbdSegments.reader(dir.resolve("prob_doublet.tsv.gz"));
             var ids=IbdSegments.reader(dir.resolve("donor_ids.tsv"));
             var out=new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(dir.resolve("model-pair-probabilities.tsv.gz"))),StandardCharsets.UTF_8));
             var best=Files.newBufferedWriter(dir.resolve("model-best-pair.tsv"))) {
            if(!("cell\t"+String.join("\t",ordered)).equals(posterior.readLine()))
                throw new IOException("Unexpected Vireo 0.5.8 doublet header. Check the original version and donor order.");
            ids.readLine();
            out.write("cell\t"+String.join("\t",model)+"\n");
            best.write("cell\tdonor_id\tupstream_best_doublet\tmodel_best_doublet\n");
            for(String cell:cells) {
                String line=posterior.readLine(), id=ids.readLine();
                if(line==null || id==null) throw new IOException("Missing pair output for "+cell);
                String[] p=line.split("\t",-1), row=id.split("\t",-1);
                if(p.length!=model.size()+1 || row.length!=8 || !cell.equals(p[0]) || !cell.equals(row[0]))
                    throw new IOException("Unexpected pair or assignment record for "+cell);
                Integer index=rawIndex.get(row[6]);
                if(index==null) throw new IOException("Unrecognized upstream best-doublet label for "+cell);
                double maximum=0;
                for(int i=1;i<p.length;i++) maximum=Math.max(maximum,VireoAssignments.probability(p[i]));
                if(maximum!=Double.parseDouble(p[index+1]) || maximum!=VireoAssignments.probability(row[3]))
                    throw new IOException("Upstream best doublet and reported posterior disagree for "+cell);
                String modelPair=model.get(index);
                if(!row[6].equals(modelPair)) { differing++; if(row[1].equals("doublet")) called++; }
                out.write(line); out.newLine();
                best.write(cell+"\t"+row[1]+"\t"+row[6]+"\t"+modelPair+"\n");
            }
            if(posterior.readLine()!=null || ids.readLine()!=null) throw new IOException("Unexpected additional doublet rows");
        }
        return new Audit(model.size(),differing,called);
    }
}
