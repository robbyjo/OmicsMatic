/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.SparseCounts;
import static org.jlinalg.cli.NichenetTables.*;

final class NichenetExpression {
    private NichenetExpression() {}

    static void run(Map<String,String> options,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        double fraction=Double.parseDouble(options.getOrDefault("pct","0.1"));
        if(!(fraction>=0 && fraction<=1))throw new IOException("--pct must be between zero and one");
        List<String> cells=options.containsKey("cells")?list(input(options,"cells",manifest)):null;
        boolean dense=options.containsKey("expression");
        if(dense && (options.containsKey("features") || options.containsKey("barcodes") || options.containsKey("matrix-mtx") || options.containsKey("feature-key")))
            throw new IOException("Choose the dense expression input or the sparse matrix with feature and barcode files");
        var retained=new ArrayList<String>();
        try(var table=VariantScoreAnalysis.output(dir,"detection.tsv","gene","detected_cells","selected_cells","fraction","expressed")) {
            if(dense) {
                Path file=input(options,"expression",manifest);
                try(var rows=new Rows(file)) {
                    var h=rows.header();if(h.size()<2)throw new IOException("Expression requires a gene identifier and at least one cell");
                    var selected=select(h.subList(1,h.size()),cells,file);
                    var genes=new HashSet<String>();
                    while(rows.rows.hasNext()) {
                        var r=rows.rows.next();rows.width(r,h.size());String gene=name(r.get(0),file);
                        if(!genes.add(gene))throw new IOException("Duplicate expression gene "+gene);
                        int detected=0;
                        for(int col:selected)if(number(r.get(col+1),file)>0)detected++;
                        record(gene,detected,selected.length,fraction,retained,table);
                    }
                    if(genes.isEmpty())throw new IOException("Expression input contains no genes");
                    manifest.put("selected_cells",selected.length);
                }
            } else {
                Path matrix=input(options,"matrix-mtx",manifest),features=input(options,"features",manifest),barcodes=input(options,"barcodes",manifest);
                String key=options.getOrDefault("feature-key","name");
                if(!Set.of("name","id").contains(key))throw new IOException("--feature-key must be name or id");
                Path scratch=dir.resolve("canonical-counts");
                try {
                    var data=SparseCounts.canonicalize(matrix,features,barcodes,scratch,SparseCounts.Kind.NONNEGATIVE_ESTIMATE,"Gene Expression",250000);
                    int[] selected=select(data.cells(),cells,barcodes);boolean[] chosen=new boolean[data.cells().size()];
                    for(int i:selected)chosen[i]=true;
                    int[] counts=new int[data.features().size()];
                    try(var reader=Files.newBufferedReader(scratch.resolve("matrix.mtx"))) {
                        reader.readLine(); // Canonical header; skip Matrix Market comments and dimensions.
                        String line;
                        do {line=reader.readLine();} while(line!=null && line.startsWith("%"));
                        if(line==null)throw new IOException("Missing canonical sparse dimensions");
                        while((line=reader.readLine())!=null) {
                            var entry=new StringTokenizer(line);
                            int gene=Integer.parseInt(entry.nextToken())-1,cell=Integer.parseInt(entry.nextToken())-1;
                            if(chosen[cell])counts[gene]++;
                        }
                    }
                    var ids=new HashSet<String>();
                    for(int i=0;i<counts.length;i++) {
                        var f=data.features().get(i);String gene=name(key.equals("id")?f.id():f.name(),features);
                        if(!ids.add(gene))throw new IOException("Duplicate feature "+gene+". Supply unique --feature-key id or resolve ambiguous symbols before analysis");
                        record(gene,counts[i],selected.length,fraction,retained,table);
                    }
                    manifest.put("selected_cells",selected.length);manifest.put("feature_key",key);
                } finally {if(Files.exists(scratch))FollowupSupport.removeTree(scratch);}
            }
        }
        listOutput(dir.resolve("expressed.txt"),retained);
        manifest.put("fraction_threshold",fraction);manifest.put("expressed_genes",retained.size());
        if(retained.isEmpty())warnings.add("No gene met the expression threshold. Check the selected cells and expression scale.");
    }
    private static int[] select(List<String> all,List<String> requested,Path file) throws IOException {
        var byName=index(all,file);
        if(requested==null)return java.util.stream.IntStream.range(0,all.size()).toArray();
        if(requested.isEmpty() || new HashSet<>(requested).size()!=requested.size())throw new IOException("Cell list must be nonempty and unique");
        int[] indices=new int[requested.size()];
        for(int i=0;i<indices.length;i++) {
            Integer j=byName.get(requested.get(i));if(j==null)throw new IOException("Selected cell absent from expression: "+requested.get(i));
            indices[i]=j;
        }
        return indices;
    }
    private static void record(String gene,int detected,int total,double threshold,List<String> retained,
                               VariantScoreAnalysis.TableWriter out) throws IOException {
        double rate=(double)detected/total;boolean keep=rate>=threshold;
        out.printRecord(gene,detected,total,rate,keep);
        if(keep)retained.add(gene);
    }
}
