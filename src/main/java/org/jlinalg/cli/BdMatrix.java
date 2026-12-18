/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static java.nio.file.StandardOpenOption.CREATE_NEW;

/** BD Rhapsody molecule counts. Columns follow the original barcode order, including empty cells. */
final class BdMatrix {
    private static final String BANNER="%%MatrixMarket matrix coordinate integer general";
    private static final String TYPE="Gene Expression";
    private static final long[] EMPTY=new long[0];
    private final List<String> cells,genes,featureIds;
    // Each entry stores the zero-based gene in the high word and a positive count in the low word.
    private final long[][] columns;

    private BdMatrix(List<String> cells,List<String> genes,List<String> featureIds,long[][] columns) {
        this.cells=List.copyOf(cells);
        this.genes=List.copyOf(genes);
        this.featureIds=List.copyOf(featureIds);
        this.columns=columns;
    }

    List<String> cells() { return cells; }
    List<String> genes() { return genes; }

    @FunctionalInterface
    interface CountConsumer {
        void accept(int gene,int count);
    }

    void forEachCount(int cell,CountConsumer consumer) {
        Objects.requireNonNull(consumer);
        for (long pair:columns[Objects.checkIndex(cell,columns.length)])
            consumer.accept(gene(pair),(int)pair);
    }

    static List<Path> inputs(Path source) throws IOException {
        if (!Files.isDirectory(source)) return List.of(readable(source));
        var paths=new ArrayList<Path>(3);
        for (String name:List.of("matrix.mtx","barcodes.tsv","features.tsv")) {
            Path plain=source.resolve(name),zip=source.resolve(name+".gz");
            boolean p=Files.exists(plain),z=Files.exists(zip);
            if (p && z) throw new IOException("Supply just one of "+name+" or "+name+".gz");
            if (!p && !z) throw new NoSuchFileException("Restore "+name+" or "+name+".gz");
            paths.add(readable(p?plain:zip));
        }
        return List.copyOf(paths);
    }

    private static Path readable(Path file) throws IOException {
        if (!Files.exists(file)) throw new NoSuchFileException("Restore "+file.getFileName());
        if (!Files.isRegularFile(file)) throw new IOException("Expected a file for "+file.getFileName());
        if (!Files.isReadable(file)) throw new AccessDeniedException(file.getFileName().toString());
        return file;
    }

    static BdMatrix read(Path source) throws IOException {
        var files=inputs(source);
        return files.size()==1?dense(files.get(0)):mex(files.get(0),files.get(1),files.get(2));
    }

    private static int gene(long pair) { return (int)(pair>>>32); }

    // Grow only for observed entries. Never allocate from an unverified Matrix Market integer.
    private static final class Column {
        private long[] data=EMPTY;
        private int used;
        private boolean unsorted;

        void add(int gene,int count,int limit) throws IOException {
            if (used==limit) throw new IOException("Repeated matrix coordinate in a cell");
            if (used==data.length)
                data=Arrays.copyOf(data,(int)Math.min(limit,Math.max(16L,2L*used)));
            if (used!=0 && gene(data[used-1])>=gene) unsorted=true;
            data[used++]=((long)gene<<32)|count;
        }

        long[] finish() throws IOException {
            if (unsorted) {
                Arrays.sort(data,0,used);
                for (int i=1;i<used;i++)
                    if (gene(data[i-1])==gene(data[i])) throw new IOException("Repeated matrix coordinate in a cell");
            }
            return used==data.length?data:Arrays.copyOf(data,used);
        }
    }

    private static IOException invalid(long row,String message) {
        return new IOException("BD matrix line "+row+". "+message);
    }

    private static void unique(String value,Set<String> seen,long row,String role) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.indexOf('\ufffd')>=0
                || value.chars().anyMatch(Character::isISOControl))
            throw invalid(row,"Check "+role+" for blank, padded or invalid text");
        if (!seen.add(value)) throw invalid(row,"Repeated "+role);
    }

    // Read only decimal integers. Neither floating-point conversion nor signed wraparound is allowed.
    private static long number(String line,int start,int end,long limit,long row) throws IOException {
        if (start==end) throw invalid(row,"Missing integer");
        long n=0;
        for (int i=start;i<end;i++) {
            int d=line.charAt(i)-'0';
            if (d<0 || d>9) throw invalid(row,"Expected unsigned decimal integers");
            if (n>limit/10 || n==limit/10 && d>limit%10) throw invalid(row,"Integer exceeds supported range");
            n=n*10+d;
        }
        return n;
    }

    /** One physical CSV row. Retain quoted labels, avoiding a string allocation for every dense zero. */
    private static final class Csv {
        private final String line;
        private final long row;
        private int pos;
        Csv(String line,long row) { this.line=line; this.row=row; }
        boolean more() { return pos<=line.length(); }

        private int end() {
            int comma=line.indexOf(',',pos);
            int end=comma<0?line.length():comma;
            pos=end+1;
            return end;
        }

        String text() throws IOException {
            if (pos<line.length() && line.charAt(pos)=='"') {
                pos++;
                var value=new StringBuilder();
                while (pos<line.length()) {
                    char c=line.charAt(pos++);
                    if (c!='"') value.append(c);
                    else if (pos<line.length() && line.charAt(pos)=='"') {
                        pos++;
                        value.append('"');
                    } else {
                        if (pos<line.length() && line.charAt(pos)!=',')
                            throw invalid(row,"Expected comma after quoted CSV field");
                        pos++;
                        return value.toString();
                    }
                }
                throw invalid(row,"Unterminated quoted CSV field");
            }
            int start=pos;
            String value=line.substring(start,end());
            if (value.indexOf('"')>=0) throw invalid(row,"Quote inside unquoted CSV field");
            return value;
        }

        int count() throws IOException {
            if (!more()) throw invalid(row,"Too few molecule counts");
            if (pos<line.length() && line.charAt(pos)=='"') {
                String value=text();
                return (int)number(value,0,value.length(),Integer.MAX_VALUE,row);
            }
            int start=pos;
            return (int)number(line,start,end(),Integer.MAX_VALUE,row);
        }
    }

    private static BdMatrix dense(Path file) throws IOException {
        var names=new ArrayList<String>();
        var cells=new ArrayList<String>();
        var data=new ArrayList<long[]>();
        var seen=new HashSet<String>();
        try (var reader=FollowupSupport.textReader(file)) {
            long row=0;
            String line;
            do {
                line=reader.readLine();
                row++;
                if (line==null) throw invalid(row,"Missing Cell_Index header");
                if (row==1 && line.startsWith("\ufeff")) line=line.substring(1);
                if (line.indexOf('\ufffd')>=0) throw invalid(row,"Check CSV encoding");
            } while (line.startsWith("#"));
            var header=new Csv(line,row);
            if (!header.text().equals("Cell_Index") || !header.more())
                throw invalid(row,"Expected Cell_Index followed by gene names");
            while (header.more()) {
                String name=header.text();
                unique(name,seen,row,"gene name");
                names.add(name);
            }
            seen.clear();
            while ((line=reader.readLine())!=null) {
                var values=new Csv(line,++row);
                String cell=values.text();
                unique(cell,seen,row,"cell index");
                cells.add(cell);
                var column=new Column();
                for (int g=0;g<names.size();g++) {
                    int count=values.count();
                    if (count!=0) column.add(g,count,names.size());
                }
                if (values.more()) throw invalid(row,"Too many molecule counts");
                data.add(column.finish());
            }
        }
        if (cells.isEmpty()) throw new IOException("Supply at least one BD matrix cell");
        return new BdMatrix(cells,names,names,data.toArray(long[][]::new));
    }

    private static BdMatrix mex(Path matrix,Path barcodes,Path features) throws IOException {
        var cells=new ArrayList<String>();
        var ids=new ArrayList<String>();
        var names=new ArrayList<String>();
        var seen=new HashSet<String>();
        try (var reader=FollowupSupport.textReader(barcodes)) {
            String cell;
            while ((cell=reader.readLine())!=null) {
                unique(cell,seen,cells.size()+1L,"barcode");
                cells.add(cell);
            }
        }
        seen.clear();
        try (var reader=FollowupSupport.textReader(features)) {
            var seenNames=new HashSet<String>();
            String line;
            while ((line=reader.readLine())!=null) {
                long row=ids.size()+1L;
                var fields=line.split("\t",-1);
                if (fields.length!=3 || !fields[2].equals(TYPE))
                    throw invalid(row,"Expected feature ID, name and Gene Expression in features.tsv");
                unique(fields[0],seen,row,"feature ID");
                unique(fields[1],seenNames,row,"gene name");
                ids.add(fields[0]);
                names.add(fields[1]);
            }
        }
        if (names.isEmpty() || cells.isEmpty())
            throw new IOException("Expected nonempty features.tsv and barcodes.tsv");
        var builders=new Column[cells.size()];
        Arrays.setAll(builders,i->new Column());
        try (var reader=FollowupSupport.textReader(matrix)) {
            String line=reader.readLine();
            if (line==null || !line.replaceAll("[ \t]+"," ").stripTrailing().equalsIgnoreCase(BANNER))
                throw invalid(1,"Expected "+BANNER);
            long row=1;
            do {
                line=reader.readLine();
                row++;
                if (line==null) throw invalid(row,"Missing matrix dimensions");
                if (line.indexOf('\ufffd')>=0) throw invalid(row,"Check matrix encoding");
            } while (line.startsWith("%"));
            long[] fields=new long[3];
            triple(line,row,fields,Long.MAX_VALUE);
            if (fields[0]!=names.size() || fields[1]!=cells.size())
                throw invalid(row,"Matrix dimensions disagree with features.tsv or barcodes.tsv");
            long expected=fields[2];
            if (expected>(long)names.size()*cells.size())
                throw invalid(row,"Too many coordinates for matrix dimensions");
            long entries=0;
            while ((line=reader.readLine())!=null) {
                row++;
                if (++entries>expected) throw invalid(row,"Excess matrix entries");
                triple(line,row,fields,Integer.MAX_VALUE);
                if (fields[0]<1 || fields[0]>names.size() || fields[1]<1 || fields[1]>cells.size())
                    throw invalid(row,"Expected one-based feature and cell indices within the declared dimensions");
                if (fields[2]==0) throw invalid(row,"Store only positive counts in the sparse matrix");
                builders[(int)fields[1]-1].add((int)fields[0]-1,(int)fields[2],names.size());
            }
            if (entries!=expected) throw invalid(row,"Fewer matrix entries than declared");
        }
        long[][] data=new long[cells.size()][];
        for (int c=0;c<data.length;c++) {
            data[c]=builders[c].finish();
            builders[c]=null;
        }
        return new BdMatrix(cells,names,ids,data);
    }

    private static boolean space(char c) { return c==' ' || c=='\t'; }

    private static void triple(String line,long row,long[] fields,long lastLimit) throws IOException {
        int pos=0;
        for (int i=0;i<3;i++) {
            while (pos<line.length() && space(line.charAt(pos))) pos++;
            int start=pos;
            while (pos<line.length() && !space(line.charAt(pos))) pos++;
            fields[i]=number(line,start,pos,i<2?Integer.MAX_VALUE:lastLimit,row);
        }
        while (pos<line.length() && space(line.charAt(pos))) pos++;
        if (pos!=line.length()) throw invalid(row,"Expected three matrix fields");
    }

    /** Keep the original cell order and all features, including those with no retained counts. */
    void write(Path newFolder,List<Integer> zeroBasedCells) throws IOException {
        var selected=new BitSet(cells.size());
        for (Integer cell:zeroBasedCells) {
            if (cell==null || cell<0 || cell>=cells.size() || selected.get(cell))
                throw new IOException("Expected distinct cell indices within the BD matrix");
            selected.set(cell);
        }
        int[] source=selected.stream().toArray();
        Files.createDirectory(newFolder);
        try (var barcodes=Files.newBufferedWriter(newFolder.resolve("barcodes.tsv"),CREATE_NEW);
             var features=Files.newBufferedWriter(newFolder.resolve("features.tsv"),CREATE_NEW);
             var matrix=Files.newBufferedWriter(newFolder.resolve("matrix.mtx"),CREATE_NEW)) {
            long nnz=0;
            for (int cell:source) {
                barcodes.write(cells.get(cell)+"\n");
                nnz+=columns[cell].length;
            }
            for (int g=0;g<genes.size();g++)
                features.write(featureIds.get(g)+"\t"+genes.get(g)+"\t"+TYPE+"\n");
            matrix.write(BANNER+"\n%\n"+genes.size()+" "+source.length+" "+nnz+"\n");
            writeEntries(matrix,source);
        }
    }

    // Each nonempty column waits in the bucket for its next gene. Sorting just the active cell
    // indices for one gene keeps the extra space linear in genes + selected cells, even for large MEX.
    private void writeEntries(BufferedWriter out,int[] source) throws IOException {
        int[] first=new int[genes.size()],next=new int[source.length];
        int[] pos=new int[source.length],active=new int[source.length];
        Arrays.fill(first,-1);
        for (int c=0;c<source.length;c++) {
            long[] column=columns[source[c]];
            if (column.length==0) continue;
            int g=gene(column[0]);
            next[c]=first[g];
            first[g]=c;
        }
        var buffer=new StringBuilder(65536);
        for (int g=0;g<first.length;g++) {
            int n=0;
            for (int c=first[g];c!=-1;c=next[c]) active[n++]=c;
            Arrays.sort(active,0,n);
            for (int i=0;i<n;i++) {
                int c=active[i];
                long[] column=columns[source[c]];
                int count=(int)column[pos[c]++];
                buffer.append(g+1).append(' ').append(c+1).append(' ').append(count).append('\n');
                if (buffer.length()>=65500) {
                    out.write(buffer.toString());
                    buffer.setLength(0);
                }
                if (pos[c]<column.length) {
                    int later=gene(column[pos[c]]);
                    next[c]=first[later];
                    first[later]=c;
                }
            }
        }
        out.write(buffer.toString());
    }
}
