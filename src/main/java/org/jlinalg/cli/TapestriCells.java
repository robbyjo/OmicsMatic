/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.api.Group;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.TapestriH5.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Mission Bio v2 DNA completeness profile. No v3 UMAP or protein intersection. */
final class TapestriCells {
    private TapestriCells() {}

    static final class Panel {
        final long[] totals, sums;
        final int[][] candidates;
        final int width;
        long reads;
        int size;

        Panel(int n, int width) {
            totals = new long[n];
            candidates = new int[n][];
            sums = new long[width];
            this.width = width;
        }

        void add(int i, Object data, int start) throws IOException {
            long total = 0;
            for (int j=0;j<width;j++) {
                long x = integer(data,start+j);
                if (x<0 || x>Integer.MAX_VALUE)
                    throw new IOException("Expected nonnegative 32-bit read counts at barcode row " + (i+1));
                total += x;
            }
            totals[i] = total;
            if (total <= 8L*width) return;
            if ((long)++size*width > 50_000_000) throw new IOException("More than 50 million candidate read counts");
            reads = Math.addExact(reads,total);
            candidates[i] = new int[width];
            for (int j=0;j<width;j++) {
                int v = (int)integer(data,start+j);
                sums[j] += v;
                candidates[i][j] = v;
            }
        }

        boolean working(int j) {
            return size > 0 && sums[j] > reads / (5L*width);
        }

        int covered(int row, boolean positive) {
            int n = 0;
            long floor = positive ? 0 : reads / (5L*size*width);
            for (int j=0;j<width;j++)
                if (working(j) && candidates[row][j]>floor) n++;
            return n;
        }

        static boolean passes(int covered, int working) {
            return working > 0 && 5L*covered >= 4L*working;
        }
    }

    static void call(Group g, Path dir, Map<String,Number> info, List<String> warnings) throws IOException {
        var layers = group(g,"layers");
        int[] shape = dimensions(dataset(layers,"read_counts"),2_000_000,100_000,1_000_000_000L);
        var data = numeric(layers,"read_counts",false,shape);
        int n = shape[0], width = shape[1];
        var ra = group(g,"ra");
        String[] ids = ids(ra,"barcode",n);
        String[] names = ids(group(g,"ca"),"id",width);
        byte[] stored = flags(ra,"cellfinder_pass",n);
        var panel = new Panel(n,width);
        int slab = 64*Math.max(1,32768/width);
        for (int start=0;start<n;start+=slab) {
            int rows = Math.min(slab,n-start);
            Object counts = block(data,start,rows,width);
            for (int i=0;i<rows;i++) panel.add(start+i,counts,i*width);
        }
        int working=0, cells=0, positive=0, disagreements=0, storedCells=0;
        long selectedReads=0;
        try (var t = output(dir,"amplicons.tsv","amplicon","reads","mean","working")) {
            for (int j=0;j<width;j++) {
                if (panel.working(j)) working++;
                t.printRecord(names[j],panel.sums[j],panel.size==0 ? "" : (double)panel.sums[j]/panel.size,panel.working(j));
            }
        }
        try (var t = output(dir,"barcodes.tsv","barcode","reads","candidate","covered","cell","stored","positive_cell")) {
            for (int i=0;i<n;i++) {
                boolean candidate = panel.candidates[i]!=null;
                int covered = candidate ? panel.covered(i,false) : 0;
                boolean call = candidate && Panel.passes(covered,working);
                boolean alt = candidate && Panel.passes(panel.covered(i,true),working);
                if (call) {
                    cells++;
                    selectedReads = Math.addExact(selectedReads,panel.totals[i]);
                }
                if (alt) positive++;
                if (stored!=null) {
                    storedCells+=stored[i];
                    if ((stored[i]==1)!=call) disagreements++;
                }
                t.printRecord(ids[i],panel.totals[i],candidate,candidate ? covered : "",call,
                        stored==null ? "" : stored[i],alt);
            }
        }
        info.put("barcodes",n);
        info.put("amplicons",width);
        info.put("candidates",panel.size);
        info.put("candidate_reads",panel.reads);
        if (panel.size>0) info.put("threshold",panel.reads/(5.0*width*panel.size));
        info.put("working",working);
        info.put("cells",cells);
        info.put("cell_reads",selectedReads);
        info.put("positive_cells",positive);
        if (stored!=null) {
            info.put("stored_cells",storedCells);
            info.put("disagreements",disagreements);
            if (disagreements!=0) warnings.add(disagreements
                    + " DNA calls differ from cellfinder_pass. Check release and tube grouping before using these results.");
        } else warnings.add("No cellfinder_pass flags. DNA calls were not compared with the original decisions.");
        if (cells==0) warnings.add("NO_RESULT. No barcode passed. Check the panel and the all-barcode read matrix.");
        warnings.add("DNA only. The working-amplicon cutoff is applied per barcode. Compare positive_cell for the "
                + "one-read sensitivity check. A combined protein assay can require additional filtering. "
                + "Original barcode suffixes are preserved.");
    }
}
