/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CellSnpCliTest {
    @TempDir Path dir;
    private Path bam, barcodes, sites, out;
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private static final String SNP = "chr1\t101\t.\tA\tG\t.\tPASS\t.\n";

    @BeforeEach void prepare() throws IOException {
        bam = dir.resolve("input.bam");
        barcodes = Files.writeString(dir.resolve("barcodes.tsv"),"Y\nX\nZ\n");
        sites = Files.writeString(dir.resolve("sites.vcf"),HEADER+SNP);
        out = dir.resolve("out");
        var header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1",248956422));
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header,true,bam.toFile())) {
            int i=0;
            for (String tuple : List.of("X1G","X1A","X2A","Y1C","Z3T")) {
                var r = new SAMRecord(header);
                r.setReadName("r"+(++i));
                r.setReferenceName("chr1");
                r.setAlignmentStart(100);
                r.setMappingQuality(i==5 ? 19 : 20);
                r.setCigarString("30M");
                r.setReadString(tuple.substring(2).repeat(30));
                r.setBaseQualityString("!".repeat(30));
                r.setAttribute("CB",tuple.substring(0,1));
                r.setAttribute("UR",tuple.substring(1,2));
                writer.addAlignment(r);
            }
        }
    }

    private String check(int expected,String threshold,String tag) throws IOException {
        String[] args = {"count","--bam",bam.toString(),"--sites",sites.toString(),"--barcodes",barcodes.toString(),
                "--out",out.toString(),"--min-count",threshold,"--umi-tag",tag};
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected,CellSnpCli.run(args,log,log),bytes::toString);
        }
        String text = bytes.toString();
        if (expected!=0) {
            assertTrue(text.contains(expected==3 ? "SKIP3" : "FAIL2"),text);
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(f -> f.getFileName().toString().startsWith("cellSNP")));
            }
        }
        return text;
    }

    @Test void readsBamAndGzipVcfAndKeepsFirstMolecule() throws IOException {
        sites = dir.resolve("sites.vcf.gz");
        try (var data = new GZIPOutputStream(Files.newOutputStream(sites))) {
            data.write((HEADER+SNP).getBytes(java.nio.charset.StandardCharsets.US_ASCII));
        }
        check(0,"3","UR");
        assertEquals(List.of("X","Y","Z"),Files.readAllLines(out.resolve("cellSNP.samples.tsv")));
        for (String[] test : List.of(new String[]{"AD","1 1 1"},new String[]{"DP","1 1 2"},new String[]{"OTH","1 2 1"})) {
            var matrix = Files.readAllLines(out.resolve("cellSNP.tag."+test[0]+".mtx"));
            assertEquals(List.of("1 3 1",test[1]),matrix.subList(2,matrix.size()));
        }
        try (var vcf = FollowupSupport.textReader(out.resolve("cellSNP.base.vcf.gz"))) {
            assertEquals(List.of("chr1\t101\t.\tA\tG\t.\tPASS\tAD=1;DP=2;OTH=1"),
                    vcf.lines().filter(line -> !line.startsWith("#")).toList());
        }
    }

    @Test void emptyAfterFilteringIsExplicit() throws IOException {
        assertTrue(check(0,"4","UR").contains("No sites passed"));
        assertTrue(Files.readString(out.resolve("cellSNP.tag.DP.mtx")).endsWith("0 3 0\n"));
    }

    @Test void noFallbackForWrongTag() throws IOException {
        assertTrue(check(2,"1","UB").contains("No eligible alignments"));
    }

    @Test void missingAlignmentSkips() throws IOException {
        bam = dir.resolve("missing.bam");
        assertTrue(check(3,"1","UR").contains("Restore"));
    }

    @Test void repeatedBarcodes() throws IOException {
        Files.writeString(barcodes,"X\nX\n");
        assertTrue(check(2,"1","UR").contains("unique"));
    }

    @Test void repeatedPositionsFailEvenAfterLastRead() throws IOException {
        String late = SNP.replace("101","9999");
        Files.writeString(sites,HEADER+SNP+late+late);
        assertTrue(check(2,"1","UR").contains("unique positions"));
    }

    @Test void multiallelicCandidatesFail() throws IOException {
        Files.writeString(sites,HEADER+SNP.replace("\tG\t","\tG,T\t"));
        assertTrue(check(2,"1","UR").contains("biallelic"));
    }
}
