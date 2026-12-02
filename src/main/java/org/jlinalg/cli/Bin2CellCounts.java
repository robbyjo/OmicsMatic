/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VisiumInputs.*;

/** Aggregate the adrenal notebook's original integer counts one feature at a time. */
final class Bin2CellCounts {
    private Bin2CellCounts() {}
    private static class Cell {
        final String id, sample;
        int column, bins;
        double x,y;
        Cell(String id,String sample) { this.id=id; this.sample=sample; }
    }

    static int aggregate(Path input,Path out) throws IOException {
        var cells=new TreeMap<String,Cell>();
        var groups=new ArrayList<Cell>();
        int unmatched=0;
        try (var f=reader(input.resolve("bins.tsv.gz"))) {
            if (!"barcode\tsample\texpanded_label\tx\ty".equals(f.readLine())) throw new IOException("Invalid joined bin header");
            for (String line;(line=f.readLine())!=null;) {
                String[] t=line.split("\t",-1);
                if (t.length!=5 || t[0].isBlank() || t[1].isBlank()) throw new IOException("Invalid sample or barcode");
                Cell cell=null;
                if (!t[2].equals("0")) {
                    if (t[2].equals("NA")) unmatched++;
                    else if (Long.parseLong(t[2])<1) throw new IOException("Expected a positive expanded label, zero or NA");
                    String id=t[1]+"_Cell_"+t[2];
                    cell=cells.computeIfAbsent(id,k->new Cell(k,t[1]));
                    cell.bins++;
                    cell.x+=FollowupSupport.finite(t[3],"x");
                    cell.y+=FollowupSupport.finite(t[4],"y");
                }
                groups.add(cell);
            }
        }
        if (cells.isEmpty()) throw new IOException("No assigned cell groups in the requested adrenal samples");
        var genes=features(input.resolve("features.tsv.gz"));
        Files.createDirectory(out);
        Files.copy(input.resolve("features.tsv.gz"),out.resolve("features.tsv.gz"));
        try (var names=zipped(out.resolve("barcodes.tsv.gz"));var positions=zipped(out.resolve("cells.tsv.gz"))) {
            positions.write("cell\tsample\tsex\tbins\tx\ty\n");
            int column=0;
            for (Cell cell:cells.values()) {
                cell.column=++column;
                names.write(cell.id+"\n");
                positions.write(cell.id+"\t"+cell.sample+"\t"+(cell.sample.contains("Mal")?"Male":"Female")
                        +"\t"+cell.bins+"\t"+(cell.x/cell.bins)+"\t"+(cell.y/cell.bins)+"\n");
            }
        }
        Path body=input.resolve("cell-matrix-body.gz");
        long entries;
        try (var output=zipped(body)) {
            var sum=new FeatureSum(output,groups);
            scan(input.resolve("matrix.mtx.gz"),genes.size(),groups.size(),sum::add);
            sum.flush();
            entries=sum.entries;
        }
        try (var f=zipped(out.resolve("matrix.mtx.gz"));var source=reader(body)) {
            f.write("%%MatrixMarket matrix coordinate integer general\n"+genes.size()+" "+cells.size()+" "+entries+"\n");
            source.transferTo(f);
        }
        return unmatched;
    }

    private static final class FeatureSum {
        private final Writer out;
        private final List<Cell> groups;
        private final TreeMap<Integer,Long> counts=new TreeMap<>();
        private int gene=-1;
        private long entries;
        FeatureSum(Writer out,List<Cell> groups) { this.out=out; this.groups=groups; }
        void add(int next,int bin,long n) throws IOException {
            if (next<gene) throw new IOException("Internal raw count export must be ordered by feature");
            if (next!=gene) { flush(); gene=next; }
            Cell cell=groups.get(bin);
            if (cell!=null) counts.merge(cell.column,n,Math::addExact);
        }
        void flush() throws IOException {
            for (var pair:counts.entrySet()) {
                out.write((gene+1)+" "+pair.getKey()+" "+pair.getValue()+"\n");
                entries++;
            }
            counts.clear();
        }
    }
}
