/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.lang.reflect.Array;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/** Summarizes the original spatial cell-by-gene count matrix in its stored axis order. */
final class SawCellSummary {
    private SawCellSummary() {}

    static Map<String,Object> run(Map<String,String> options, Path products) throws IOException {
        boolean h5ad = options.containsKey("h5ad");
        if (h5ad == options.containsKey("gef")) throw new IOException("Select exactly one of --h5ad and --gef");
        String export = options.getOrDefault("export-matrix","false");
        if (!Set.of("true","false").contains(export)) throw new IOException("Set --export-matrix to true or false");
        if (!h5ad && !Collections.disjoint(options.keySet(), Set.of("matrix","spatial-key","x-column","y-column")))
            throw new IOException("Cell GEF defines its own count matrix and spatial coordinates. Use these selectors with --h5ad");
        Path input = SawCli.file(options,h5ad ? "h5ad" : "gef");
        try (BufferedWriter matrix = export.equals("true") ? new BufferedWriter(new OutputStreamWriter(
                new GZIPOutputStream(Files.newOutputStream(products.resolve("expression.tsv.gz"))),StandardCharsets.UTF_8)) : null) {
            if (matrix != null) matrix.write("cell_index\tgene_index\tumi_count\n");
            Counts counts = h5ad ? SawH5adCells.read(input,options,matrix) : SawCgefCells.read(input,matrix);
            return counts.finish(products);
        }
    }

    static String field(Object value) throws IOException {
        if (value == null) throw new IOException("Missing cell or gene identifier");
        String s = value.toString();
        if (s.contains("\t") || s.contains("\n") || s.contains("\r") || s.contains("\0"))
            throw new IOException("An identifier contains a control character that cannot be written to TSV");
        return s;
    }

    static long integer(Object o) throws IOException {
        if (o instanceof BigInteger big) return big.longValueExact();
        if (o instanceof Byte || o instanceof Short || o instanceof Integer || o instanceof Long)
            return ((Number)o).longValue();
        if (o instanceof Number n) {
            double d = n.doubleValue();
            if (Double.isFinite(d) && d >= 0 && d < 0x1p63 && d == Math.rint(d)) return (long)d;
        }
        throw new IOException("Expected finite whole counts. Select the original UMI matrix with --matrix layers/NAME or raw/X");
    }

    static long[] indices(Object vector) throws IOException {
        long[] values = new long[Array.getLength(vector)];
        for (int i=0; i<values.length; i++) values[i] = integer(Array.get(vector,i));
        return values;
    }

    interface Entries {
        int minor(long position) throws IOException;
        long count(long position) throws IOException;
    }

    static final class Counts {
        final String[] cells, genes;
        final double[] x, y;
        final long[] cellUmi, geneUmi;
        final int[] cellDetected, geneDetected;
        final Map<String,Object> report = new LinkedHashMap<>();
        final List<String> warnings = new ArrayList<>();
        final BufferedWriter matrix;
        String[] geneNames;
        long[] storedCellUmi, storedGeneUmi, storedGenes, storedCells, dnb, area;
        long total, pairs;

        Counts(int nCells, int nGenes, BufferedWriter matrix) {
            this.matrix = matrix;
            cells = new String[nCells]; genes = new String[nGenes];
            x = new double[nCells]; y = new double[nCells];
            cellUmi = new long[nCells]; geneUmi = new long[nGenes];
            cellDetected = new int[nCells]; geneDetected = new int[nGenes];
        }

        void add(int cell,int gene,long value) throws IOException {
            if (value < 0) throw new IOException("Negative expression. Select an original UMI count matrix");
            if (value == 0) return;
            total = Math.addExact(total,value);
            cellUmi[cell] = Math.addExact(cellUmi[cell],value);
            geneUmi[gene] = Math.addExact(geneUmi[gene],value);
            cellDetected[cell]++; geneDetected[gene]++; pairs++;
            if (matrix != null) matrix.write(cell+"\t"+gene+"\t"+value+"\n");
        }

        void sparse(boolean cellMajor,long[] pointers,long length,Entries entries) throws IOException {
            int majorSize = cellMajor ? cells.length : genes.length;
            int minorSize = cellMajor ? genes.length : cells.length;
            if (pointers.length != (long)majorSize+1 || pointers[0] != 0 || pointers[majorSize] != length)
                throw new IOException("Sparse index pointers do not cover the declared matrix entries");
            int[] stamps = new int[minorSize], touched = new int[minorSize];
            long[] sums = new long[minorSize];
            Arrays.fill(stamps,-1);
            for (int major=0; major<majorSize; major++) {
                if (pointers[major+1] < pointers[major] || pointers[major+1] > length)
                    throw new IOException("Invalid sparse pointer at axis row " + major);
                int distinct=0;
                for (long p=pointers[major]; p<pointers[major+1]; p++) {
                    int minor=entries.minor(p);
                    if (minor<0 || minor>=minorSize) throw new IOException("Sparse index outside the matrix at entry "+p);
                    long count=entries.count(p);
                    if (count<0) throw new IOException("Negative expression at entry "+p+". Select the original UMI matrix");
                    if (stamps[minor]!=major) {
                        stamps[minor]=major; touched[distinct++]=minor; sums[minor]=count;
                    } else {
                        sums[minor]=Math.addExact(sums[minor],count);
                    }
                }
                for (int i=0; i<distinct; i++) {
                    int minor=touched[i];
                    if (cellMajor) add(major,minor,sums[minor]);
                    else add(minor,major,sums[minor]);
                }
            }
        }

        Map<String,Object> finish(Path products) throws IOException {
            boolean gef = storedCellUmi != null;
            long disagreeCells=0, disagreeGenes=0;
            try (var cw=Files.newBufferedWriter(products.resolve("cells.tsv"));
                 var gw=Files.newBufferedWriter(products.resolve("genes.tsv"))) {
                cw.write("cell_index\tcell_id\tx\ty\tdetected_genes\tumi_count");
                if (gef) cw.write("\tstored_gene_count\tstored_umi_count\tdnb_count\tarea");
                cw.newLine();
                for (int i=0;i<cells.length;i++) {
                    cw.write(i+"\t"+field(cells[i])+"\t"+x[i]+"\t"+y[i]+"\t"+cellDetected[i]+"\t"+cellUmi[i]);
                    if (gef) {
                        cw.write("\t"+storedGenes[i]+"\t"+storedCellUmi[i]+"\t"+dnb[i]+"\t"+area[i]);
                        if (storedGenes[i]!=cellDetected[i] || storedCellUmi[i]!=cellUmi[i]) disagreeCells++;
                    }
                    cw.newLine();
                }
                gw.write("gene_index\tgene_id\tdetected_cells\tumi_count");
                if (gef) gw.write("\tgene_name\tstored_cell_count\tstored_umi_count");
                gw.newLine();
                for (int i=0;i<genes.length;i++) {
                    gw.write(i+"\t"+field(genes[i])+"\t"+geneDetected[i]+"\t"+geneUmi[i]);
                    if (gef) {
                        gw.write("\t"+field(geneNames[i])+"\t"+storedCells[i]+"\t"+storedGeneUmi[i]);
                        if (storedCells[i]!=geneDetected[i] || storedGeneUmi[i]!=geneUmi[i]) disagreeGenes++;
                    }
                    gw.newLine();
                }
            }
            if (gef) {
                report.put("cells_with_stored_total_discrepancies",disagreeCells);
                report.put("genes_with_stored_total_discrepancies",disagreeGenes);
                if (disagreeCells+disagreeGenes>0) warnings.add("Original GEF stored summaries differ from the matrix for "
                    +disagreeCells+" cells and "+disagreeGenes+" genes. Inspect the stored columns alongside the matrix-derived totals.");
            }
            report.put("cells",cells.length); report.put("genes",genes.length);
            report.put("umi_count",total); report.put("positive_cell_gene_pairs",pairs);
            report.put("exported_expression",matrix!=null); report.put("warnings",warnings);
            return report;
        }
    }
}