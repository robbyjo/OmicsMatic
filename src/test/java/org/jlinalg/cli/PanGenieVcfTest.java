/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PanGenieVcfTest {
    @TempDir Path dir;
    private static final String HEADER = """
            ##fileformat=VCFv4.2
            ##fileDate=20260101
            ##INFO=<ID=AF,Number=A,Type=Float,Description="Panel AF">
            ##INFO=<ID=UK,Number=1,Type=Integer,Description="Unique kmers">
            ##INFO=<ID=AK,Number=R,Type=Integer,Description="Allele kmers">
            ##INFO=<ID=MA,Number=1,Type=Integer,Description="Missing">
            ##INFO=<ID=ID,Number=A,Type=String,Description="Variant IDs">
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
            ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
            ##FORMAT=<ID=GL,Number=G,Type=Float,Description="Likelihoods">
            ##FORMAT=<ID=KC,Number=1,Type=Float,Description="Coverage">
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTest1
            """;
    private static final String TWO = "chr2\t120\t.\tT\tA\t.\tPASS\tAF=0.75;UK=4;AK=2,2;MA=1;ID=alt-1\t"
            + "GT:GQ:GL:KC\t0/1:10000:-inf,0,-inf:12\n";
    private static final String THREE = "chr2\t190\t.\tA\tC,T\t.\tPASS\tAF=0.166667,0.833333;UK=33;MA=0;ID=v1,v2\t"
            + "GT:GQ:GL:KC\t1/2:53:-inf,-12.003,-13.4,-8.42,-1.93e-06,-5.352:21\n";
    private static final String MISSING = "chr2\t250\t.\tC\tCA\t.\tPASS\tAF=0;UK=0;AK=0,-1;MA=0\t"
            + "GT:GQ:GL:KC\t.:.:-inf,-inf,-inf:0\n";
    private static final String TABLE = "chrom\tpos\tid\tref\talt\tqual\tfilter\taf\tuk\tak\tma\tallele_ids\tgt\tgq\tgl\tkc\n";

    private String read(String data, String release, int count) throws IOException {
        Path vcf = Files.writeString(dir.resolve("result.vcf"), data);
        Path tsv = dir.resolve("records.tsv");
        long actual = release == null ? PanGenieVcf.summarize(vcf, tsv, "Test1")
                : PanGenieVcf.summarize(vcf, tsv, "Test1", release);
        assertEquals(count, actual);
        assertEquals(data, Files.readString(vcf));
        return Files.readString(tsv);
    }

    private void reject(String data, String release) throws IOException {
        Path vcf = Files.writeString(dir.resolve("result.vcf"), data);
        Path tsv = dir.resolve("records.tsv");
        assertThrows(IOException.class, () -> PanGenieVcf.summarize(vcf, tsv, "Test1", release));
        assertFalse(Files.exists(tsv));
        assertEquals(data, Files.readString(vcf));
    }

    @Test void legacyAlleleCountsAndMissingCall() throws IOException {
        assertEquals(TABLE + "chr2\t120\t.\tT\tA\t.\tPASS\t0.75\t4\t2,2\t1\talt-1\t0/1\t10000\t-inf,0,-inf\t12\n"
                + "chr2\t250\t.\tC\tCA\t.\tPASS\t0\t0\t0,-1\t0\t.\t.\t.\t-inf,-inf,-inf\t0\n",
                read(HEADER + TWO + MISSING, "2.1.0", 1));
    }

    @Test void indexedMultiallelicOutputDeclaresAkButOmitsItsValue() throws IOException {
        assertEquals(TABLE + "chr2\t190\t.\tA\tC,T\t.\tPASS\t0.166667,0.833333\t33\t.\t0\tv1,v2\t1/2\t53\t"
                + "-inf,-12.003,-13.4,-8.42,-1.93e-06,-5.352\t21\n", read(HEADER + THREE, "3.0.2", 1));
    }

    @Test void emptyAndMissingCallsStillHaveATable() throws IOException {
        assertEquals(TABLE, read(HEADER, null, 0));
        Files.delete(dir.resolve("records.tsv"));
        assertTrue(read(HEADER + MISSING, null, 0).endsWith("\t.\t.\t-inf,-inf,-inf\t0\n"));
    }

    @Test void zeroUniqueKmersMayStillHaveAGenotype() throws IOException {
        String imputed = MISSING.replace(".:.:-inf,-inf,-inf", "0/0:10000:0,-inf,-inf");
        assertTrue(read(HEADER + imputed, null, 1).endsWith("\t0/0\t10000\t0,-inf,-inf\t0\n"));
    }

    @Test void forcedNoCallMayStillHaveFiniteLikelihoods() throws IOException {
        String uncalled = MISSING.replace("-inf,-inf,-inf", "-0.30103,-0.301,-inf");
        assertTrue(read(HEADER + uncalled, null, 0).endsWith("\t.\t.\t-0.30103,-0.301,-inf\t0\n"));
    }

    @Test void contigsAreContiguousButNeedNotHaveNaturalOrder() throws IOException {
        String first = THREE.replace("chr2", "chr10");
        assertEquals(3, read(HEADER + first + THREE, null, 2).lines().count());
        Files.delete(dir.resolve("records.tsv"));
        reject(HEADER + first + THREE + first.replace("190", "300"), null);
    }

    @Test void releaseMustMatchAndRemainConsistent() throws IOException {
        reject(HEADER + TWO, "3.0.2");
        reject(HEADER + THREE, "2.1.0");
        reject(HEADER + TWO + THREE, null);
        reject(HEADER + THREE, "unknown");
    }

    @Test void validatesHeaderAndFileBoundaries() throws IOException {
        reject("", null);
        reject(HEADER + TWO.stripTrailing(), null);
        reject(HEADER.replace("Test1", "Other"), null);
        reject(HEADER.replace("Test1", "Test1\tTest2"), null);
        reject(HEADER.replace("Number=G", "Number=A"), null);
        reject(HEADER + TWO + HEADER, null);
        reject(HEADER + TWO + TWO, null);
        reject(HEADER + TWO.replace("\tT\tA\t", "\tTAG\tA\t") + MISSING.replace("250", "122"), null);
    }

    @Test void refusesOverwrite() throws IOException {
        Path out = Files.writeString(dir.resolve("records.tsv"), "preserve");
        assertThrows(FileAlreadyExistsException.class, () -> read(HEADER + TWO, null, 1));
        assertEquals("preserve", Files.readString(out));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "AF=-0.1;UK=1;MA=0", "AF=0.9,0.5;UK=1;MA=0", "AF=0.7,NaN;UK=1;MA=0",
            "AF=0.4,0.1;UK=-1;MA=0", "AF=0.4,0.1;UK=1;UK=2;MA=0", "AF=0.2,0.2;UK=1",
            "AF=0.5,0.5;UK=1;MA=0;ID=v1", "AF=0.5,0.5;UK=1;MA=0;AK=1,-2,2",
            "AF=0.5,0.5;UK=1;MA=0;AK=1,2", "AF=0.5,0.5;UK=1;MA=-1"
    })
    void rejectsInvalidInfo(String info) throws IOException {
        reject(HEADER + THREE.replace(THREE.split("\t")[7], info), null);
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "0/3:20:-3,0,-2:10", "1|0:21:-3,0,-2:10", ".:12:-3,0,-2:10",
            "0/1:.:-3,0,-2:10", "0/1:4:-3,-inf,0:10", "0/1:3:-1,-1:10",
            "0/1:3:-1,-1,NaN:10", "0/1:3:-1,-1,inf:10", "0/1:3:-1,-1,1.2:10",
            "0/1:3:-1,-1,-1:-1", "0/1:3:-1,-1,-1", "0/1:999999999999999999999:-1,-1,-1:12"
    })
    void rejectsInvalidCallWithoutLeavingPartialOutput(String call) throws IOException {
        reject(HEADER + TWO + MISSING.replace(".:.:-inf,-inf,-inf:0", call), "2.1.0");
    }

    @Test void rejectsMalformedLociAndFormat() throws IOException {
        reject(HEADER + TWO.replace("\t120\t", "\t0\t"), null);
        reject(HEADER + TWO.replace("\tT\tA\t", "\tT\t<INS>\t"), null);
        reject(HEADER + THREE.replace("C,T", "C,C"), null);
        reject(HEADER + THREE.replace("GT:GQ:GL:KC", "GT:GL:GQ:KC"), null);
        reject(HEADER + TWO.replace("PASS", "."), null);
    }
}
