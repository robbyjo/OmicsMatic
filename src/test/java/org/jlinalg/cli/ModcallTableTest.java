/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class ModcallTableTest {
    @TempDir Path dir;
    private static final String HEADER =
            "chrom\tstart\tend\tmark\tstrand\tvalid\tmodified\tcanonical\tother\tfiltered\tfraction\n";
    private static final String MB = "toy\t0\t1\t6mA\t904\t+\t0\t1\t0,0,0\t21\t73.68\t5\t14\t2\t0\t0\n";
    private static final String EMPTY = "toy\t1\t2\t6mA\t0\t-\t1\t2\t0,0,0\t0\tnan\t0\t0\t0\t0\t0\n";
    private static final String MK = "toy\t0\t1\ta\t3\t+\t0\t1\t255,0,0\t3\t66.67\t2\t1\t0\t0\t18\t0\t0\n";

    private Path sites() { return dir.resolve("sites.tsv"); }
    private ModcallTable.Summary read(String input, String tool, String mark) throws IOException {
        Path source = Files.writeString(dir.resolve("raw.tsv"), input);
        return ModcallTable.read(source, tool, mark, sites());
    }
    private void reject(String input, String tool, String mark) {
        assertThrows(IOException.class, () -> read(input, tool, mark), input);
        assertFalse(Files.exists(sites()), "Rejected rows must not publish partial output");
    }

    @Test void extendedCountsAndUncoveredSites() throws IOException {
        var actual = read(MB + EMPTY, "modbam2bed", "6mA");
        assertEquals(new ModcallTable.Summary(2, 1, 19, 14, 5, 0, 2), actual);
        assertEquals(HEADER
                + "toy\t0\t1\t6mA\t+\t19\t14\t5\t0\t2\t" + (14.0/19) + "\n"
                + "toy\t1\t2\t6mA\t-\t0\t0\t0\t0\t0\tNA\n", Files.readString(sites()));
    }

    @Test void otherModificationsCountInBothScoreAndDenominator() throws IOException {
        String line = "chr1\t2\t3\t5mC\t600\t-\t2\t3\t0,0,0\t10\t16.67\t3\t1\t1\t1\t2\n";
        var actual = read(line, "modbam2bed", "5mC");
        assertEquals(new ModcallTable.Summary(1, 1, 6, 1, 3, 2, 1), actual);
        assertEquals(HEADER+"chr1\t2\t3\t5mC\t-\t6\t1\t3\t2\t1\t"+(1.0/6)+"\n", Files.readString(sites()));
    }

    @Test void allFilteredAndNoCallsAreNotZeroMethylation() throws IOException {
        String line = "chr1\t2\t3\t5mC\t0\t-\t2\t3\t0,0,0\t4\tNaN\t0\t0\t3\t1\t0\n";
        assertEquals(new ModcallTable.Summary(1, 0, 0, 0, 0, 0, 3), read(line, "modbam2bed", "5mC"));
        assertTrue(Files.readString(sites()).endsWith("\t3\tNA\n"));
    }

    @Test void modkitValidCoverageExcludesFailedAndNoCalls() throws IOException {
        String second = "toy\t4\t5\ta\t5\t-\t4\t5\t255,0,0\t5\t20.00\t1\t2\t2\t3\t4\t5\t6\n";
        assertEquals(new ModcallTable.Summary(2, 2, 8, 3, 3, 2, 22), read(MK + second, "modkit", "6mA"));
        assertEquals(HEADER+"toy\t0\t1\t6mA\t+\t3\t2\t1\t0\t18\t"+(2.0/3)+"\n"
                +"toy\t4\t5\t6mA\t-\t5\t1\t2\t2\t4\t0.2\n", Files.readString(sites()));
    }

    @Test void emptyInputProducesOnlyTheHeader() throws IOException {
        assertEquals(new ModcallTable.Summary(0, 0, 0, 0, 0, 0, 0), read("", "modkit", "6mA"));
        assertEquals(HEADER, Files.readString(sites()));
    }

    @Test void allowReferenceOrderAndSameCoordinateOnDifferentStrands() throws IOException {
        var summary = read(MK + MK.replace("+","-") + MK.replace("toy","chr1"), "modkit", "6mA");
        assertEquals(3, summary.rows());
        assertEquals(9, summary.valid());
    }

    @Test void rejectDuplicateAndOutOfOrderCoordinates() {
        reject(MB+EMPTY+MB, "modbam2bed", "6mA");
        reject(MK+MK.replace("+","-")+MK, "modkit", "6mA");
        reject(MB+MB.replace("toy","other")+EMPTY, "modbam2bed", "6mA");
    }

    @Test void rejectInvalidPercentAndScore() {
        for (String p : new String[]{"nan","Infinity","67.00","66.66","-1","101.00","0.6667","6.667e1"})
            reject(MK.replace("66.67",p), "modkit", "6mA");
        reject(MB.replace("904","905"), "modbam2bed", "6mA");
        reject(MK.replace("\t3\t+","\t4\t+"), "modkit", "6mA");
        reject(EMPTY.replace("nan","30.00"), "modbam2bed", "6mA");
    }

    @Test void rejectMalformedFieldsAndInconsistentCounts() {
        for (String line : new String[]{MB.strip()+"\t0\n", MB.replace("\t21\t","\t19\t"),
                MB.replace("\t+\t","\t.\t"), MB.replace("6mA","5mC"), MB.replace("toy",""),
                MB.replace("1\t6mA","2\t6mA"), MB.replace("+\t0\t1","+\t1\t2"),
                MB.replace("0,0,0","255,0,0"), MB.replace("\t14\t","\t-1\t"), MB.replace("\t14\t","\t+14\t")})
            reject(line, "modbam2bed", "6mA");
        reject(MK.replace("\t3\t66.67","\t4\t66.67"), "modkit", "6mA");
        reject(MK.replace("\t18\t","\t-18\t"), "modkit", "6mA");
        reject(MK.strip().substring(0,MK.strip().length()-2), "modkit", "6mA");
        reject(MK, "modkit", "5mC");
        reject("", "third", "6mA");
    }

    @Test void failOnRowAndCumulativeOverflow() {
        String max = "toy\t0\t1\ta\t"+Long.MAX_VALUE+"\t+\t0\t1\t255,0,0\t"+Long.MAX_VALUE
                +"\t100.00\t"+Long.MAX_VALUE+"\t0\t0\t0\t0\t0\t0\n";
        reject(max + MK.replace("toy","other"), "modkit", "6mA");
        reject(max.replace("\t0\t0\t0\t0\t0\t0\n", "\t1\t0\t0\t0\t0\t0\n"), "modkit", "6mA");
        reject(max.replace("\t0\t0\t0\t0\t0\t0\n", "\t0\t0\t0\t0\t1\t0\n"), "modkit", "6mA");
        reject(MB.replace("\t21\t", "\t9223372036854775808\t"), "modbam2bed", "6mA");
    }

    @Test void cannotReplaceExistingSites() throws IOException {
        Files.writeString(sites(),"preserved");
        assertThrows(FileAlreadyExistsException.class, () -> read(MK, "modkit", "6mA"));
        assertEquals("preserved", Files.readString(sites()));
    }
}
