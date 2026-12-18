/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.Arrays;
import java.util.zip.GZIPInputStream;

/** Parse DGE stores cells by genes. Output stores genes by selected cells. */
final class SplitPipeMatrix {
    private static final String INTEGER="%%MatrixMarket matrix coordinate integer general";
    private static final String REAL="%%MatrixMarket matrix coordinate real general";
    private static final int BUFFER=65536;

    record Metrics(long[] molecules,int[] detected,long[] geneTotals,int[] cellsPerGene,
                   long entries,long retainedEntries) {}

    private record Shape(int cells,int genes,long entries,boolean real) {}

    private SplitPipeMatrix() {}

    private static IOException invalid(long line,String message) {
        return new IOException("Parse DGE matrix line "+line+". "+message);
    }

    private static long number(String text,int start,int end,boolean real,long line) throws IOException {
        if (start==end) throw invalid(line,"Missing field");
        long n=0;
        for (int i=start;i<end;i++) {
            int d=text.charAt(i)-'0';
            if (d<0 || d>9 || n>(Long.MAX_VALUE-d)/10) {
                if (!real) throw invalid(line,"Expected unsigned decimal integer within signed 64-bit range");
                // Preserve exactness above 2^53 and reject decimal fractions that would round to integers.
                for (int j=start;j<end;j++)
                    if (text.charAt(j)>127) throw invalid(line,"Use ASCII decimal numbers");
                try {
                    return new BigDecimal(text.substring(start,end)).longValueExact();
                } catch (ArithmeticException | NumberFormatException ex) {
                    throw invalid(line,"Expected an exact integer molecule count within signed 64-bit range");
                }
            }
            n=n*10+d;
        }
        return n;
    }

    private static boolean space(char c) {
        return c==' ' || c=='\t';
    }

    /** A reused triple avoids field arrays and substring allocation on the integer path. */
    private static final class Source implements Closeable {
        private final MessageDigest digest;
        private final BufferedReader reader;
        private final long[] fields=new long[3];
        private long line,read;

        Source(Path input) throws IOException {
            try {
                digest=MessageDigest.getInstance("SHA-256");
            } catch (NoSuchAlgorithmException ex) {
                throw new IOException("SHA-256 is unavailable",ex);
            }
            InputStream raw=Files.newInputStream(input);
            try {
                InputStream data=input.toString().endsWith(".gz")
                        ?new GZIPInputStream(raw,BUFFER):raw;
                reader=new BufferedReader(new InputStreamReader(
                        new DigestInputStream(data,digest),StandardCharsets.UTF_8),BUFFER);
            } catch (IOException ex) {
                raw.close();
                throw ex;
            }
        }

        @Override public void close() throws IOException { reader.close(); }

        private void triple(String text,boolean real) throws IOException {
            int pos=0;
            for (int f=0;f<3;f++) {
                while (pos<text.length() && space(text.charAt(pos))) pos++;
                int start=pos;
                while (pos<text.length() && !space(text.charAt(pos))) pos++;
                fields[f]=number(text,start,pos,real && f==2,line);
            }
            while (pos<text.length() && space(text.charAt(pos))) pos++;
            if (pos!=text.length()) throw invalid(line,"Expected exactly three fields");
        }

        Shape header(int expectedCells,int expectedGenes) throws IOException {
            line=1;
            String text=reader.readLine();
            if (text==null) throw invalid(line,"Missing Matrix Market banner");
            String banner=text.replaceAll("[ \t]+"," ").stripTrailing();
            boolean real=banner.equalsIgnoreCase(REAL);
            if (!real && !banner.equalsIgnoreCase(INTEGER))
                throw invalid(line,"Expected a general integer or real coordinate Matrix Market file");
            do {
                line++;
                text=reader.readLine();
                if (text==null) throw invalid(line,"Missing dimensions");
                if (text.indexOf('\ufffd')>=0) throw invalid(line,"Check UTF-8 encoding");
            } while (text.startsWith("%"));
            triple(text,false);
            if (fields[0]<1 || fields[0]>Integer.MAX_VALUE-8 || expectedGenes<1
                    || expectedGenes>Integer.MAX_VALUE-8 || fields[1]!=expectedGenes
                    || (expectedCells>=0 && fields[0]!=expectedCells))
                throw invalid(line,"Check dimensions against the cell and gene tables. Input rows must be cells");
            // Repeated explicit zeros can make the stored count exceed cells * genes.
            return new Shape((int)fields[0],expectedGenes,fields[2],real);
        }

        boolean next(Shape shape) throws IOException {
            String text=reader.readLine();
            if (text==null) {
                if (read!=shape.entries) throw invalid(line,"Fewer entries than declared");
                return false;
            }
            line++;
            if (++read>shape.entries) throw invalid(line,"More entries than declared");
            triple(text,shape.real);
            if (fields[0]<1 || fields[0]>shape.cells || fields[1]<1 || fields[1]>shape.genes)
                throw invalid(line,"Check one-based cell and gene indices against matrix dimensions");
            if (fields[2]<0) throw invalid(line,"Molecule counts must be nonnegative");
            return true;
        }

        int cell() { return (int)fields[0]-1; }
        int gene() { return (int)fields[1]-1; }
        long count() { return fields[2]; }
    }

    /**
     * Keep all cells for a null mask. An all-false mask gives a zero-column matrix.
     * Summaries cover the full input, including discarded cells. Stored entries include
     * explicit zeros, but only positive values contribute to detected and cellsPerGene.
     * Records stay in input order, with one-based output columns assigned in ascending
     * original cell order.
     * Two passes allow an exact header and a SHA-256 consistency check. For each cell
     * whose gene indices are not strictly increasing we sort its indices with one
     * positivity bit per record. Legacy files may repeat explicit zero coordinates.
     * Any positive value at a repeated coordinate is invalid. Each row is limited to
     * Integer.MAX_VALUE - 8 stored entries, including repeated zeros.
     * Besides the O(cells + genes) summaries and indices this costs four bytes per
     * stored entry in those rows, about 607 MiB if all 159 million entries are unordered.
     */
    static Metrics convert(Path input,Path dest,boolean[] keep,int genes) throws IOException {
        if (Files.exists(dest,LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(dest.toString());
        Shape shape;
        long[] molecules,geneTotals;
        int[] detected,cellsPerGene,position,column,stored;
        long retained=0;
        int selected=0;
        byte[] firstHash;
        long bytes;
        try (Source src=new Source(input)) {
            shape=src.header(keep==null?-1:keep.length,genes);
            bytes=32L*shape.cells+12L*genes;
            checkSize(bytes);
            molecules=new long[shape.cells];
            detected=new int[shape.cells];
            stored=new int[shape.cells];
            geneTotals=new long[genes];
            cellsPerGene=new int[genes];
            position=new int[shape.cells];
            column=new int[shape.cells];
            for (int i=0;i<column.length;i++)
                if (keep==null || keep[i]) column[i]=++selected;
            while (src.next(shape)) {
                int c=src.cell(),g=src.gene();
                long k=src.count();
                if (stored[c]>=Integer.MAX_VALUE-8)
                    throw invalid(src.line,"Too many stored entries in cell "+(c+1));
                // Mark ties and inversions, even when records from many cells interleave.
                if (position[c]>=0) position[c]=position[c]>=g+1?-1:g+1;
                if (molecules[c]>Long.MAX_VALUE-k || geneTotals[g]>Long.MAX_VALUE-k)
                    throw invalid(src.line,"Molecule total exceeds signed 64-bit range");
                molecules[c]+=k;
                geneTotals[g]+=k;
                stored[c]++;
                if (k>0) {
                    if (detected[c]>=genes || cellsPerGene[g]>=shape.cells)
                        throw invalid(src.line,"Repeated positive cell/gene coordinate");
                    detected[c]++;
                    cellsPerGene[g]++;
                }
                if (column[c]!=0) retained++;
            }
            firstHash=src.digest.digest();
        }

        for (int c=0;c<shape.cells;c++)
            if (position[c]<0) bytes+=24L+4L*stored[c];
        checkSize(bytes);
        int[][] unordered=new int[shape.cells][];
        for (int c=0;c<shape.cells;c++) {
            if (position[c]<0) {
                unordered[c]=new int[stored[c]];
                position[c]=0;
            }
        }

        boolean created=false;
        try (Source src=new Source(input)) {
            if (!shape.equals(src.header(shape.cells,genes)))
                throw new IOException("Parse DGE dimensions or type changed during conversion");
            try (BufferedWriter out=Files.newBufferedWriter(dest,StandardCharsets.US_ASCII,StandardOpenOption.CREATE_NEW)) {
                created=true;
                out.write(INTEGER+"\n%\n"+genes+" "+selected+" "+retained+"\n");
                StringBuilder buffer=new StringBuilder(BUFFER);
                while (src.next(shape)) {
                    int c=src.cell(),g=src.gene();
                    if (unordered[c]!=null) {
                        if (position[c]>=unordered[c].length)
                            throw new IOException("Parse DGE cell counts changed during conversion");
                        // Both flags for a gene stay adjacent under signed integer sorting.
                        unordered[c][position[c]++]=(g<<1) | (src.count()>0?1:0);
                    }
                    if (column[c]!=0) {
                        buffer.append(g+1).append(' ').append(column[c]).append(' ').append(src.count()).append('\n');
                        if (buffer.length()>=BUFFER-64) {
                            out.write(buffer.toString());
                            buffer.setLength(0);
                        }
                    }
                }
                out.write(buffer.toString());
                if (!MessageDigest.isEqual(firstHash,src.digest.digest()))
                    throw new IOException("Parse DGE contents changed during conversion");
                for (int c=0;c<unordered.length;c++) {
                    int[] row=unordered[c];
                    if (row==null) continue;
                    Arrays.sort(row);
                    for (int j=1;j<row.length;j++) {
                        int gene=row[j]>>>1;
                        if (gene==(row[j-1]>>>1) && ((row[j]|row[j-1])&1)!=0)
                            throw new IOException("Repeated Parse DGE coordinate with a positive count for cell "
                                    +(c+1)+" and gene "+(gene+1));
                    }
                }
            }
        } catch (IOException | RuntimeException ex) {
            if (created) {
                try {
                    Files.deleteIfExists(dest);
                } catch (IOException cleanup) {
                    ex.addSuppressed(cleanup);
                }
            }
            throw ex;
        }
        return new Metrics(molecules,detected,geneTotals,cellsPerGene,shape.entries,retained);
    }

    private static void checkSize(long bytes) throws IOException {
        if (bytes>Runtime.getRuntime().maxMemory()/4*3)
            throw new IOException("Parse DGE dimensions or unordered rows exceed the matrix memory budget. "
                    +"Check the dimensions, order genes within cells or increase the Java heap.");
    }
}
