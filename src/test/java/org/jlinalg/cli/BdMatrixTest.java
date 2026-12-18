/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class BdMatrixTest {
    @TempDir Path dir;

    private static final String CSV="""
            ####################
            ## BD Rhapsody
            # Molecule counts
            Cell_Index,"G,1",G-2,"G""3",UNUSED
            025,1,0,2,0
            7,0,3,4,0
            3,0,0,0,0
            "000","5",6,7,0
            """;
    private static final String FEATURES="id1\tG,1\tGene Expression\nid2\tG-2\tGene Expression\n"
            +"id3\tG\"3\tGene Expression\nid4\tUNUSED\tGene Expression\n";
    private static final String BARCODES="025\n7\n3\n000\n";
    private static final String HEADER="%%MatrixMarket matrix coordinate integer general\n%\n";
    private static final String ENTRIES="4 4 7\n3 4 7\n3 1 2\n3 2 4\n1 1 1\n2 4 6\n2 2 3\n1 4 5\n";

    private static Path file(Path path,String contents) throws IOException {
        if (!path.toString().endsWith(".gz")) return Files.writeString(path,contents);
        try (var out=new GZIPOutputStream(Files.newOutputStream(path))) {
            out.write(contents.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    private Path mex(String matrix,String extension) throws IOException {
        Path folder=Files.createDirectory(dir.resolve("input"));
        file(folder.resolve("matrix.mtx"+extension),matrix);
        file(folder.resolve("features.tsv"+extension),FEATURES);
        file(folder.resolve("barcodes.tsv"+extension),BARCODES);
        return folder;
    }

    private static List<String> counts(BdMatrix m,int cell) {
        List<String> result=new ArrayList<>();
        m.forEachCount(cell,(gene,count)->result.add(gene+"="+count));
        return result;
    }

    @ParameterizedTest
    @ValueSource(strings={"",".gz"})
    void csvAndUnorderedMexGiveIdenticalSparseColumns(String ext) throws IOException {
        Path path=file(dir.resolve("RSEC_MolsPerCell.csv"+ext),"\ufeff"+CSV);
        Path folder=mex(HEADER+ENTRIES,ext);
        assertEquals(List.of(path),BdMatrix.inputs(path));
        assertEquals(List.of(folder.resolve("matrix.mtx"+ext),folder.resolve("barcodes.tsv"+ext),
                folder.resolve("features.tsv"+ext)),BdMatrix.inputs(folder));
        for (var m:List.of(BdMatrix.read(path),BdMatrix.read(folder))) {
            assertEquals(List.of("025","7","3","000"),m.cells());
            assertEquals(List.of("G,1","G-2","G\"3","UNUSED"),m.genes());
            assertEquals(List.of("0=1","2=2"),counts(m,0));
            assertEquals(List.of("1=3","2=4"),counts(m,1));
            assertTrue(counts(m,2).isEmpty());
            assertEquals(List.of("0=5","1=6","2=7"),counts(m,3));
            assertThrows(UnsupportedOperationException.class,()->m.cells().clear());
            assertThrows(UnsupportedOperationException.class,()->m.genes().clear());
        }
    }

    @Test void filteredRoundTripRetainsSourceOrderFeatureIdsAndEmptyRowsAndColumns() throws IOException {
        Path folder=mex(HEADER+ENTRIES,"");
        Files.delete(folder.resolve("features.tsv"));
        file(folder.resolve("features.tsv.gz"),FEATURES);
        var m=BdMatrix.read(folder);
        List<Integer> selection=List.of(3,0,2);
        Path out=dir.resolve("filtered");
        m.write(out,selection);
        assertEquals(FEATURES,Files.readString(out.resolve("features.tsv")));
        assertEquals("025\n3\n000\n",Files.readString(out.resolve("barcodes.tsv")));
        assertEquals(HEADER+"4 3 5\n1 1 1\n1 3 5\n2 3 6\n3 1 2\n3 3 7\n",
                Files.readString(out.resolve("matrix.mtx")));
        var subset=BdMatrix.read(out);
        assertEquals(m.genes(),subset.genes());
        assertEquals(List.of("025","3","000"),subset.cells());
        assertEquals(counts(m,0),counts(subset,0));
        assertTrue(counts(subset,1).isEmpty());
        assertEquals(counts(m,3),counts(subset,2));

        Path second=dir.resolve("other");
        m.write(second,List.of(1,3));
        assertEquals("7\n000\n",Files.readString(second.resolve("barcodes.tsv")));
        assertEquals(HEADER+ENTRIES,Files.readString(folder.resolve("matrix.mtx")));
        assertEquals(List.of("1=3","2=4"),counts(m,1));
        assertEquals(List.of(3,0,2),selection);
    }

    @Test void emptyMeasurementsKeepTheirIdentities() throws IOException {
        var m=BdMatrix.read(file(dir.resolve("counts.csv"),"Cell_Index,G\nc,0\n"));
        Path out=dir.resolve("all-zero");
        m.write(out,List.of(0));
        assertEquals("G\tG\tGene Expression\n",Files.readString(out.resolve("features.tsv")));
        assertEquals(HEADER+"1 1 0\n",Files.readString(out.resolve("matrix.mtx")));
        var zero=BdMatrix.read(out);
        assertEquals(List.of("c"),zero.cells());
        assertEquals(List.of("G"),zero.genes());
        assertTrue(counts(zero,0).isEmpty());
    }

    @Test void maximumIntegerAndMixedWhitespaceRoundTrip() throws IOException {
        var m=BdMatrix.read(mex(HEADER+"% test\n 4\t4 1\n\t 4  3\t2147483647  \n",""));
        assertEquals(List.of("3=2147483647"),counts(m,2));
        Path out=dir.resolve("max");
        m.write(out,List.of(2));
        assertEquals(HEADER+"4 1 1\n4 1 2147483647\n",Files.readString(out.resolve("matrix.mtx")));
    }

    @Test void largeDenseRoundTripPreservesEveryPositiveCountAcrossBufferFlushes() throws IOException {
        int genes=128,cells=192,nnz=0;
        var csv=new StringBuilder("Cell_Index");
        for (int g=0;g<genes;g++) csv.append(",G").append(g);
        csv.append('\n');
        var entries=new StringBuilder();
        var indices=new ArrayList<Integer>();
        for (int c=0;c<cells;c++) {
            indices.add(c);
            csv.append(c);
            for (int g=0;g<genes;g++) {
                int count=(c+g)%3==0?0:(g+1)*(c+1);
                csv.append(',').append(count);
            }
            csv.append('\n');
        }
        for (int g=0;g<genes;g++) {
            for (int c=0;c<cells;c++) {
                if ((c+g)%3==0) continue;
                entries.append(g+1).append(' ').append(c+1).append(' ').append((g+1)*(c+1)).append('\n');
                nnz++;
            }
        }
        var m=BdMatrix.read(file(dir.resolve("counts.csv"),csv.toString()));
        Path out=dir.resolve("roundtrip");
        m.write(out,indices);
        assertEquals(HEADER+genes+" "+cells+" "+nnz+"\n"+entries,Files.readString(out.resolve("matrix.mtx")));
        var readback=BdMatrix.read(out);
        for (int c=0;c<cells;c++) assertEquals(counts(m,c),counts(readback,c));
    }

    @ParameterizedTest
    @ValueSource(strings={
            "4 4 1\n1 1 0\n","4 4 1\n1 1 -1\n","4 4 1\n1 1 1.0\n",
            "4 4 1\n1 1 2147483648\n","4 4 1\n0 1 2\n","4 4 1\n1 0 2\n",
            "4 4 1\n5 1 1\n","4 4 1\n1 5 1\n","4 4 1\n1 2 3 4\n","4 4 1\n1 1\n",
            "4 4 3\n1 1 2\n3 1 5\n1 1 8\n","4 4 0\n1 1 1\n","4 4 2\n1 1 1\n",
            "4 4 17\n","4 4 9223372036854775808\n","3 4 0\n","4 2 0\n","4 -4 0\n",
            "4 4 0 0\n","4 4 0\n\n",""
    })
    void invalidShapeOrCoordinateIsRejected(String body) throws IOException {
        Path source=mex(HEADER+body,"");
        assertThrows(IOException.class,()->BdMatrix.read(source));
    }

    @ParameterizedTest
    @ValueSource(strings={
            "header","type","barcode","blank","extra","id","name","malformed","both","missing"
    })
    void invalidHeaderOrMetadataIsRejected(String issue) throws IOException {
        Path source=mex(HEADER+ENTRIES,"");
        Path features=source.resolve("features.tsv"),barcodes=source.resolve("barcodes.tsv");
        switch (issue) {
            case "header" -> file(source.resolve("matrix.mtx"),HEADER.replace("integer","real")+ENTRIES);
            case "type" -> file(features,FEATURES.replace("Gene Expression","Antibody Capture"));
            case "barcode" -> file(barcodes,BARCODES.replace("000","025"));
            case "blank" -> file(barcodes,BARCODES.replace("000",""));
            case "extra" -> file(barcodes,BARCODES.replace("000","000\tmore"));
            case "id" -> file(features,FEATURES.replace("id2","id1"));
            case "name" -> file(features,FEATURES.replace("G-2","G,1"));
            case "malformed" -> file(features,FEATURES.replace("id2\t",""));
            case "both" -> file(source.resolve("barcodes.tsv.gz"),BARCODES);
            case "missing" -> Files.delete(features);
            default -> throw new AssertionError(issue);
        }
        if (issue.equals("missing")) assertThrows(NoSuchFileException.class,()->BdMatrix.read(source));
        else assertThrows(IOException.class,()->BdMatrix.read(source));
    }

    @ParameterizedTest
    @ValueSource(strings={
            "", "# BD\n", "Cell_Index\nc\n", "cell,G\nc,1\n", "Cell_Index,G\n",
            "Cell_Index,G,G\nc,1,2\n","Cell_Index,\nc,1\n","Cell_Index,G\n,1\n",
            "Cell_Index,G\nc,1\nc,2\n","Cell_Index,G\nc,-1\n","Cell_Index,G\nc,0.1\n",
            "Cell_Index,G\nc,2147483648\n","Cell_Index,G\nc,\n","Cell_Index,G\nc\n",
            "Cell_Index,G\nc,1,2\n","Cell_Index,\"G\nc,0\n","Cell_Index,G\nc,\"1\"x\n"
    })
    void invalidDenseRowsAreRejected(String body) throws IOException {
        Path input=file(dir.resolve("bad.csv"),body);
        assertThrows(IOException.class,()->BdMatrix.read(input));
    }

    @Test void invalidSelectionsAndCollisionsDoNotWriteFiles() throws IOException {
        var m=BdMatrix.read(mex(HEADER+ENTRIES,""));
        Path out=dir.resolve("invalid");
        for (var list:List.of(List.of(-1),List.of(4),List.of(2,2),Arrays.asList(1,null))) {
            assertThrows(IOException.class,()->m.write(out,list));
            assertFalse(Files.exists(out));
        }
        Files.createDirectory(out);
        Path existing=file(out.resolve("matrix.mtx"),"preserve\n");
        assertThrows(FileAlreadyExistsException.class,()->m.write(out,List.of(0)));
        assertEquals("preserve\n",Files.readString(existing));
        assertFalse(Files.exists(out.resolve("features.tsv")));
        assertFalse(Files.exists(out.resolve("barcodes.tsv")));
    }
}
