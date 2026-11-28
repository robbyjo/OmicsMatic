/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;

class StarSoloCountsTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path temp;
    private StarSoloCounts.Limits limits(){return new StarSoloCounts.Limits(1000000,10000,100,1000,64,64,2,1000000,100);}
    private Path directory(String name,String barcodes)throws IOException {
        Path dir=Files.createDirectory(temp.resolve(name));
        Files.writeString(dir.resolve("features.tsv"),"GENE_A.1\tSAME_SYMBOL\tGene Expression\nGENE_B.2\tSAME_SYMBOL\tGene Expression\n");
        Files.writeString(dir.resolve("barcodes.tsv"),barcodes);return dir;
    }
    private void matrix(Path dir,String name,String kind,String body)throws IOException {
        Files.writeString(dir.resolve(name),"%%MatrixMarket matrix coordinate "+kind+" general\n% original fixture\n"+body);
    }
    private StarSoloCounts.Audit inspect(Path raw,Path filtered,String scratch)throws IOException {
        return StarSoloCounts.inspect(raw,filtered,temp.resolve(scratch),limits(),()->{});
    }
    @Test void retainsAllVelocityZerosDuplicateSymbolsAndEmptyBarcodeColumn()throws Exception {
        Path raw=directory("raw","ACAC\nCACA\nGCGC\n");
        matrix(raw,"spliced.mtx","integer","2 3 3\n1 1 2\n2 1 1\n2 2 1\n");
        matrix(raw,"unspliced.mtx","integer","2 3 3\n1 1 1\n2 1 0\n2 2 1\n");
        matrix(raw,"ambiguous.mtx","integer","2 3 3\n1 1 0\n2 1 0\n2 2 0\n");
        byte[] original=Files.readAllBytes(raw.resolve("ambiguous.mtx"));var result=inspect(raw,null,"scratch");
        assertEquals(3,result.matrices().size());var ambiguous=result.matrices().get("ambiguous.mtx").raw();
        assertEquals(3,ambiguous.storedEntries());assertEquals(3,ambiguous.explicitZeroEntries());assertEquals(0,ambiguous.nonzeroEntries());
        assertEquals(List.of("0","0","0"),ambiguous.columnTotals());assertEquals("0",ambiguous.total());
        assertEquals(List.of("1","1","0"),result.matrices().get("unspliced.mtx").raw().columnTotals());
        assertEquals(List.of("SAME_SYMBOL","SAME_SYMBOL"),result.features().fields().stream().map(r->r.get(1)).toList());
        assertArrayEquals(original,Files.readAllBytes(raw.resolve("ambiguous.mtx")));assertFalse(Files.exists(temp.resolve("scratch")));
    }
    @Test void comparesEveryFilteredValueByLiteralBarcodeWithReorderedColumnsAndImplicitZeros()throws Exception {
        Path raw=directory("raw","BC1\nBC2\nBC3\n"),filtered=directory("filtered","BC3\nBC1\n");
        matrix(raw,"matrix.mtx","integer","2 3 4\n2 3 4\n1 2 2\n2 1 0\n1 1 5\n");
        matrix(filtered,"matrix.mtx","integer","2 2 2\n1 2 5\n2 1 4\n");
        var result=inspect(raw,filtered,"scratch");var pair=result.matrices().get("matrix.mtx");
        assertTrue(pair.allFilteredValuesEqualRaw());assertEquals("11",pair.raw().total());assertEquals("9",pair.filtered().total());
        assertEquals(1,pair.raw().explicitZeroEntries());assertEquals(List.of("4","5"),pair.filtered().columnTotals());
    }
    @Test void rejectsChangedFilteredRowsEvenWhenGrandTotalsAgree()throws Exception {
        Path raw=directory("raw","BC1\n"),filtered=directory("filtered","BC1\n");
        matrix(raw,"matrix.mtx","integer","2 1 2\n1 1 5\n2 1 1\n");
        matrix(filtered,"matrix.mtx","integer","2 1 2\n1 1 4\n2 1 2\n");
        assertTrue(assertThrows(IOException.class,()->inspect(raw,filtered,"scratch")).getMessage().contains("filtered count differs"));
        assertTrue(Files.exists(temp.resolve("scratch")));
    }
    @Test void duplicateCoordinatesAreRetainedAndRefusedInsteadOfSilentlySummed()throws Exception {
        Path raw=directory("raw","BC1\n");matrix(raw,"matrix.mtx","integer","2 1 2\n1 1 0\n1 1 1\n");
        byte[] original=Files.readAllBytes(raw.resolve("matrix.mtx"));
        assertTrue(assertThrows(IOException.class,()->inspect(raw,null,"scratch")).getMessage().contains("Duplicate original matrix coordinate"));
        assertArrayEquals(original,Files.readAllBytes(raw.resolve("matrix.mtx")));
    }
    @Test void fractionalMultimappingCountsUseExactDecimalArithmetic()throws Exception {
        Path raw=directory("raw","BC1\nBC2\n"),filtered=directory("filtered","BC1\n");
        matrix(raw,"matrix.mtx","real","2 2 3\n1 1 .1\n2 1 2e-1\n2 2 -0.000\n");
        matrix(filtered,"matrix.mtx","real","2 1 2\n2 1 .2000\n1 1 1e-1\n");
        var result=inspect(raw,filtered,"scratch");assertEquals(0,new BigDecimal(".3").compareTo(new BigDecimal(result.matrices().get("matrix.mtx").raw().total())));
        assertTrue(result.matrices().get("matrix.mtx").allFilteredValuesEqualRaw());assertEquals(1,result.matrices().get("matrix.mtx").raw().explicitZeroEntries());
    }
    @Test void zeroSelectedCellsRetainEveryOriginalFeature()throws Exception {
        Path raw=directory("raw","BC1\n"),filtered=directory("filtered","");
        matrix(raw,"matrix.mtx","integer","2 1 1\n1 1 1\n");matrix(filtered,"matrix.mtx","integer","2 0 0\n");
        var pair=inspect(raw,filtered,"scratch").matrices().get("matrix.mtx");
        assertEquals(0,pair.filtered().columns());assertEquals(List.of("0","0"),pair.filtered().rowTotals());assertTrue(pair.allFilteredValuesEqualRaw());
    }
    @Test void unknownBarcodeAndReorderedFeaturesAreNotRepaired()throws Exception {
        Path raw=directory("raw","BC1\n"),filtered=directory("filtered","BC1-1\n");
        matrix(raw,"matrix.mtx","integer","2 1 0\n");matrix(filtered,"matrix.mtx","integer","2 1 0\n");
        assertTrue(assertThrows(IOException.class,()->inspect(raw,filtered,"scratch1")).getMessage().contains("absent from raw"));
        Files.writeString(filtered.resolve("barcodes.tsv"),"BC1\n");
        Files.writeString(filtered.resolve("features.tsv"),"GENE_B.2\tSAME_SYMBOL\tGene Expression\nGENE_A.1\tSAME_SYMBOL\tGene Expression\n");
        assertTrue(assertThrows(IOException.class,()->inspect(raw,filtered,"scratch2")).getMessage().contains("feature rows/order differ"));
    }
    @Test void missingExtraAndWrongDimensionEntriesNeverAdmitAPrefix()throws Exception {
        Path raw=directory("raw","BC1\n");
        for(String body:List.of("2 1 2\n1 1 1\n","2 1 0\n1 1 1\n","3 1 0\n","2 1 1\n0 1 2\n","2 1 1\n3 1 2\n")){
            matrix(raw,"matrix.mtx","integer",body);assertThrows(IOException.class,()->inspect(raw,null,"scratch"+UUID.randomUUID()));
        }
    }
    @Test void nonfiniteNegativeAndOverscaleSourceCountsAreNeverReplaced()throws Exception {
        Path raw=directory("raw","BC1\n");
        for(String token:List.of("NaN","Inf","-Infinity","-1","1e1000000000")){
            matrix(raw,"matrix.mtx","real","2 1 1\n1 1 "+token+"\n");byte[] original=Files.readAllBytes(raw.resolve("matrix.mtx"));
            assertThrows(IOException.class,()->inspect(raw,null,"scratch"+UUID.randomUUID()));assertArrayEquals(original,Files.readAllBytes(raw.resolve("matrix.mtx")));
        }
    }
    @Test void callerAxisEntryAndSortBudgetsFailTheWholeAudit()throws Exception {
        Path raw=directory("raw","BC1\nBC2\n");matrix(raw,"matrix.mtx","integer","2 2 2\n1 1 1\n2 2 2\n");
        var axis=new StarSoloCounts.Limits(1000000,10000,3,1000,64,64,2,1000000,100);
        assertThrows(IOException.class,()->StarSoloCounts.inspect(raw,null,temp.resolve("axis"),axis,()->{}));
        var entries=new StarSoloCounts.Limits(1000000,10000,100,1,64,64,2,1000000,100);
        assertThrows(IOException.class,()->StarSoloCounts.inspect(raw,null,temp.resolve("entries"),entries,()->{}));
        var sort=new StarSoloCounts.Limits(1000000,10000,100,1000,64,64,1,1,100);
        assertThrows(IOException.class,()->StarSoloCounts.inspect(raw,null,temp.resolve("sort"),sort,()->{}));
    }
    @Test void utf8LabelsWhitespaceAndCRLFArePreservedWithoutIdentifierNormalization()throws Exception {
        Path raw=directory("raw"," cell α \r\nempty\r\n");
        Files.writeString(raw.resolve("features.tsv")," GENE_A.1 \tα β\r\nGENE_B.2\tα β\r\n",StandardCharsets.UTF_8);
        matrix(raw,"matrix.mtx","integer","2 2 1\r\n1 1 +2\r\n");
        var result=inspect(raw,null,"scratch");assertEquals(" cell α ",result.barcodes().originalRows().get(0));
        assertEquals(" GENE_A.1 ",result.features().fields().get(0).get(0));assertEquals("2",result.matrices().get("matrix.mtx").raw().total());
    }
    @Test void physicalOrderAndStoredZeroRepresentationRemainDistinctFromNumericalEquality()throws Exception {
        Path a=directory("a","BC1\nBC2\n"),b=directory("b","BC1\nBC2\n");
        matrix(a,"matrix.mtx","integer","2 2 3\n2 2 3\n2 1 0\n1 1 2\n");matrix(b,"matrix.mtx","integer","2 2 2\n1 1 2\n2 2 3\n");
        var x=inspect(a,null,"scratchA").matrices().get("matrix.mtx").raw();var y=inspect(b,null,"scratchB").matrices().get("matrix.mtx").raw();
        assertNotEquals(x.file().sha256(),y.file().sha256());assertEquals(x.completeNumericalSha256(),y.completeNumericalSha256());
        assertEquals(3,x.storedEntries());assertEquals(2,y.storedEntries());
    }
    @Test void originalMultimappingSupplementIsRawOnlyAndEveryFilteredUniqueMatrixRequired()throws Exception {
        Path raw=directory("raw","BC1\nBC2\n"),filtered=directory("filtered","BC1\n");
        matrix(raw,"matrix.mtx","integer","2 2 1\n1 1 1\n");matrix(filtered,"matrix.mtx","integer","2 1 1\n1 1 1\n");
        matrix(raw,"UniqueAndMult-Uniform.mtx","real","2 2 3\n1 1 1.5\n2 1 .5\n1 2 0\n");
        var result=inspect(raw,filtered,"scratch");assertEquals(2,result.matrices().size());assertNull(result.matrices().get("UniqueAndMult-Uniform.mtx").filtered());
        assertEquals(0,new BigDecimal("2").compareTo(new BigDecimal(result.matrices().get("UniqueAndMult-Uniform.mtx").raw().total())));assertTrue(result.matrices().get("matrix.mtx").allFilteredValuesEqualRaw());
        Files.delete(filtered.resolve("matrix.mtx"));assertThrows(IOException.class,()->inspect(raw,filtered,"missing-unique-scratch"));
    }
}
