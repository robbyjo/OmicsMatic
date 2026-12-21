/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Integer STARsolo raw counts. Column pointers include empty barcode columns. */
final class StarSoloCountMatrix {
    final AnalysisFileSupport.Pin matrix, annotations, labels;
    final int genes, columns;
    final int[] pointer, totals;
    final long[] entries, order;
    final boolean[] detected;
    final String[] barcodes;

    static AnalysisFileSupport.Pin file(Path source, String name) throws IOException {
        Path plain=source.resolve(name), gzip=source.resolve(name+".gz");
        if (Files.exists(plain) && Files.exists(gzip))
            throw new IOException("Ambiguous "+name+". Supply exactly one plain or gzip file");
        return AnalysisFileSupport.Pin.read(Files.exists(gzip) ? gzip : plain);
    }

    private static void triple(String row,int[] result) throws IOException {
        if (row==null) throw new IOException("Truncated matrix.mtx. Restore all declared entries");
        int pos=0;
        for (int i=0;i<3;i++) {
            while (pos<row.length() && Character.isWhitespace(row.charAt(pos))) pos++;
            int start=pos;
            while (pos<row.length() && row.charAt(pos)>='0' && row.charAt(pos)<='9') pos++;
            if (pos==start || pos<row.length() && !Character.isWhitespace(row.charAt(pos)))
                throw new IOException("Expected three positive integers in matrix.mtx");
            result[i]=Integer.parseInt(row,start,pos,10);
            if (result[i]<=0) throw new IOException("Matrix dimensions, indices and stored counts must be positive");
        }
        if (!row.substring(pos).isBlank()) throw new IOException("Expected one integer count per gene and barcode");
    }

    StarSoloCountMatrix(Path source) throws IOException {
        matrix=file(source,"matrix.mtx");
        annotations=file(source,"features.tsv");
        labels=file(source,"barcodes.tsv");
        int nonzero;
        try (var reader=FollowupSupport.textReader(matrix.path())) {
            String header=reader.readLine();
            if (header==null || !header.strip().matches("(?i)%%MatrixMarket\\s+matrix\\s+coordinate\\s+integer\\s+general"))
                throw new IOException("Supply an integer general Matrix Market coordinate matrix");
            String row;
            do { row=reader.readLine(); } while (row!=null && row.startsWith("%"));
            int[] t=new int[3];
            triple(row,t);
            genes=t[0]; columns=t[1]; nonzero=t[2];
            if (nonzero>(long)genes*columns || 24L*nonzero+260L*columns+192L*genes>Runtime.getRuntime().maxMemory()*0.70)
                throw new IOException("Impossible dimensions or insufficient heap. Verify matrix size or raise Java -Xmx");
            int[] column=new int[nonzero];
            long[] input=new long[nonzero];
            pointer=new int[columns+1];
            totals=new int[columns];
            detected=new boolean[genes];
            for (int k=0;k<nonzero;k++) {
                triple(reader.readLine(),t);
                int g=t[0]-1,c=t[1]-1;
                if (g>=genes || c>=columns) throw new IOException("Out-of-range coordinate at entry "+(k+1));
                detected[g]=true;
                pointer[c+1]++;
                if (totals[c]>Integer.MAX_VALUE-t[2])
                    throw new IOException("Barcode "+(c+1)+" exceeds signed integer count range");
                totals[c]+=t[2];
                column[k]=c;
                input[k]=((long)g<<32)|t[2];
            }
            while ((row=reader.readLine())!=null) if (!row.isBlank())
                throw new IOException("More entries than declared in matrix.mtx");
            for (int c=0;c<columns;c++) pointer[c+1]+=pointer[c];
            entries=new long[nonzero];
            int[] cursor=pointer.clone();
            for (int k=0;k<nonzero;k++) entries[cursor[column[k]]++]=input[k];
        }
        int active=0;
        for (int c=0;c<columns;c++) if (totals[c]>0) {
            active++;
            Arrays.sort(entries,pointer[c],pointer[c+1]);
            for (int i=pointer[c]+1;i<pointer[c+1];i++)
                if (gene(i)==gene(i-1)) throw new IOException("Duplicate gene count in barcode column "+(c+1));
        }
        order=new long[active];
        for (int c=0,j=0;c<columns;c++) if (totals[c]>0)
            order[j++]=((long)-totals[c]<<32)|c;
        Arrays.sort(order);
        barcodes=new String[columns];
        try (var in=FollowupSupport.textReader(labels.path())) {
            var seen=new HashSet<String>();
            for (int i=0;i<columns;i++) {
                String barcode=in.readLine();
                if (barcode==null || barcode.isBlank() || !barcode.equals(barcode.strip())
                        || barcode.contains("\t") || !seen.add(barcode))
                    throw new IOException("Missing, padded or duplicate barcode at column "+(i+1));
                barcodes[i]=barcode;
            }
            if (in.readLine()!=null) throw new IOException("Extra rows in barcodes.tsv");
        }
    }

    int cell(int rank) { return (int)order[rank]; }
    int total(int rank) { return totals[cell(rank)]; }
    int gene(int index) { return (int)(entries[index]>>>32); }
    int count(int index) { return (int)entries[index]; }

    void write(Path dir,boolean[] keep) throws IOException {
        Files.createDirectory(dir);
        try (var in=FollowupSupport.textReader(annotations.path());
             var out=Files.newBufferedWriter(dir.resolve("features.tsv"))) {
            for (int i=0;i<genes;i++) {
                String line=in.readLine();
                if (line==null || line.isBlank() || line.startsWith("\t"))
                    throw new IOException("Missing feature ID at row "+(i+1));
                out.write(line); out.write('\n');
            }
            if (in.readLine()!=null) throw new IOException("Extra rows in features.tsv");
        }
        try (var labelsOut=Files.newBufferedWriter(dir.resolve("barcodes.tsv"));
             var counts=Files.newBufferedWriter(dir.resolve("matrix.mtx"))) {
            int chosen=0,n=0;
            for (int c=0;c<columns;c++) if (keep[c]) {
                chosen++;
                n+=pointer[c+1]-pointer[c];
            }
            counts.write("%%MatrixMarket matrix coordinate integer general\n%\n"+genes+" "+chosen+" "+n+"\n");
            int dest=0;
            for (int c=0;c<columns;c++) if (keep[c]) {
                dest++;
                labelsOut.write(barcodes[c]); labelsOut.write('\n');
                for (int i=pointer[c];i<pointer[c+1];i++) counts.write((gene(i)+1)+" "+dest+" "+count(i)+"\n");
            }
        }
        matrix.check(); annotations.check(); labels.check();
    }
}
