/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Streams one cell at a time and writes each layer on its own observed-gene axis. */
final class DropEstMatrices implements AutoCloseable {
    private final int mask,before,after;
    private final List<Layer> layers=new ArrayList<>();
    private final List<String> cells=new ArrayList<>();
    private final TreeMap<String,long[]> current=new TreeMap<>();
    private String currentCell;
    private long groups,preExcluded,postExcluded,molecules;
    private final long[] marks=new long[8];

    DropEstMatrices(Path dir,int mask,int before,int after,boolean velocity) throws IOException {
        this.mask=mask;this.before=before;this.after=after;
        try {
            for (String name:velocity?List.of("cm","exon","intron","spanning"):List.of("cm"))
                layers.add(new Layer(dir,name));
        } catch (IOException e) {close();throw e;}
    }
    void molecule(String cell,String gene,int mark) throws IOException {
        if (currentCell!=null && !currentCell.equals(cell)) flushCell();
        currentCell=cell;
        long[] n=current.computeIfAbsent(gene,k->new long[4]);
        molecules++; marks[mark]++;
        if ((mask & (1<<mark))!=0) n[0]++;
        switch(mark) {case 1->n[1]++;case 2->n[2]++;case 3,7->n[3]++;default->{ }}
    }
    private void flushCell() throws IOException {
        groups++;
        long requested=current.values().stream().filter(v->v[0]>0).count();
        if (current.size()<before) preExcluded++;
        else if (requested<after) postExcluded++;
        else {
            cells.add(currentCell);
            for (var e:current.entrySet()) {
                for (int i=0;i<layers.size();i++) if (e.getValue()[i]>0)
                    layers.get(i).add(e.getKey(),cells.size(),e.getValue()[i]);
            }
        }
        current.clear();
    }
    void finish(Map<String,Object> manifest) throws IOException {
        if (currentCell!=null) flushCell();
        if (cells.isEmpty()) throw new VariantScoreAnalysis.Unavailable("No cells passed both gene-count thresholds; inspect tags and --min-genes-before/after");
        var summaries=new TreeMap<String,Object>();
        for (Layer layer:layers) summaries.put(layer.name,layer.publish(cells));
        manifest.put("matrix_dimensions_and_sums",summaries);manifest.put("retained_cells",cells.size());
        manifest.put("cells_with_assigned_reads",groups);manifest.put("below_pre_filter",preExcluded);manifest.put("below_post_filter",postExcluded);
        manifest.put("distinct_pre_filter_cell_gene_umis",molecules);
        var histogram=new LinkedHashMap<String,Long>();
        String[] names={"none","e","i","B","outside_only","E","I","A"};
        for(int i=1;i<8;i++) histogram.put(names[i],marks[i]);
        manifest.put("pre_filter_molecule_location_counts",histogram);
    }
    @Override public void close() throws IOException {
        IOException problem=null;
        for (Layer l:layers) try {l.close();} catch(IOException e) {if(problem==null)problem=e;else problem.addSuppressed(e);}
        if (problem!=null) throw problem;
    }

    private static final class Layer implements AutoCloseable {
        final String name;
        final Path root,file;
        final Set<String> genes=new TreeSet<>();
        final DataOutputStream spool;
        long entries,sum;
        Layer(Path parent,String name) throws IOException {
            this.name=name;root=Files.createDirectory(parent.resolve(name));
            file=root.resolve("entries.tmp");spool=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(file)));
        }
        void add(String gene,int col,long n) throws IOException {
            spool.writeUTF(gene);spool.writeInt(col);spool.writeLong(n);
            genes.add(gene);entries++;sum+=n;
        }
        Map<String,Number> publish(List<String> cells) throws IOException {
            spool.close();
            var ids=new HashMap<String,Integer>();
            try (var axis=Files.newBufferedWriter(root.resolve("genes.tsv"))) {
                for(String g:genes){ids.put(g,ids.size()+1);axis.write(g);axis.write('\n');}
            }
            try (var axis=Files.newBufferedWriter(root.resolve("barcodes.tsv"))) {
                for(String cell:cells){axis.write(cell);axis.write('\n');}
            }
            try (var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(file)));
                 var out=Files.newBufferedWriter(root.resolve("matrix.mtx"))) {
                out.write("%%MatrixMarket matrix coordinate integer general\n"+genes.size()+" "+cells.size()+" "+entries+"\n");
                for(long i=0;i<entries;i++) out.write(ids.get(in.readUTF())+" "+in.readInt()+" "+in.readLong()+"\n");
            }
            return Map.of("genes",genes.size(),"cells",cells.size(),"nonzero",entries,"molecules",sum);
        }
        public void close() throws IOException {try{spool.close();}finally{Files.deleteIfExists(file);}}
    }
}
