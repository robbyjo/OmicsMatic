/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class PeptideFdrTest {
    @TempDir Path dir;
    private static final String HEADER = "id\tSequence\tPEP\tReverse\tPotential contaminant\n";
    private static final String FIRST = "0\tAAA\t0\t\t\n";
    private static final String DECOY = "1\tBBB\t0.1\t+\t\n";
    private static final String TIED = "2\tCCC\t1E-1\t\t\n";
    private static final String LAST = "3\tDDD\t0.2\t\t+\n";
    private static final String INPUT = HEADER + LAST + DECOY + FIRST + TIED;
    private static final String LINKED = HEADER.stripTrailing() + "\tMS/MS IDs\tMS/MS Count\tBest MS/MS\n"
            + "1\tAAA\t0.01\t\t\t10;11\t2\t10\n"
            + "2\tBBB\t0.3\t+\t\t12\t1\t12\n"
            + "3\tCCC\t0.2\t\t+\t13\t1\t13\n"
            + "4\tDDD\t1\t\t\t\t0\t\n";
    private static final String MATCHES = "id\tPeptide ID\tSequence\tPEP\tReverse\tRaw file\tScan number\n"
            + "13\t3\tCCC\t0.2\t\trunB\t21\n"
            + "11\t1\tAAA\t0.04\t\trunA\t22\n"
            + "10\t1\tAAA\t0.01\t\trunA\t21\n"
            + "12\t2\tBBB\t0.3\t+\trunA\t21\n";
    private static final String CURVE = "level\tpep\ttie_targets\ttie_decoys\ttargets\tdecoys\tmean_pep"
            + "\tdecoy_rate\tplus_one_rate\tdecoy_q\tplus_one_q\tmean_pass\tdecoy_pass\tplus_one_pass";

    private Path invoke(int expected, String input, String msms, String... options) throws Exception {
        Path data = Files.createTempDirectory(dir,"data-");
        Path peptides = data.resolve("peptides.txt.gz");
        if (input!=null) try (var gzip = new GZIPOutputStream(Files.newOutputStream(peptides))) {
            gzip.write(input.getBytes(UTF_8));
        }
        Path dest = data.resolve("result");
        var args = new ArrayList<>(List.of("peptide-fdr","--input",peptides.toString(),"--out",dest.toString()));
        if (msms!=null) args.addAll(List.of("--msms",Files.writeString(data.resolve("msms.txt"),msms).toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes,true,UTF_8)) {
            assertEquals(expected,ProteinGroupsCli.run(args.toArray(String[]::new),stream,stream),
                    () -> bytes.toString(UTF_8));
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        String warnings = Files.readString(dest.resolve("WARNINGS.md"));
        if (expected!=0) {
            String marker = expected==3 ? "SKIP3" : "FAIL2";
            assertTrue(warnings.contains(marker));
            assertTrue(bytes.toString(UTF_8).contains(marker));
            try (var files = Files.list(dest)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        } else {
            assertFalse(warnings.isBlank());
            for (String f : List.of("peptides.tsv","curves.tsv","summary.tsv"))
                assertTrue(Files.isRegularFile(dest.resolve(f)), f);
            for (String f : List.of("links.tsv","psms.tsv"))
                assertEquals(msms!=null,Files.isRegularFile(dest.resolve(f)),f);
        }
        return dest;
    }

    private static List<String[]> curves(Path dest, String level) throws IOException {
        var rows = Files.readAllLines(dest.resolve("curves.tsv"));
        assertEquals(CURVE,rows.get(0));
        return rows.stream().skip(1).map(s -> s.split("\t",-1))
                .peek(fields -> assertEquals(14,fields.length))
                .filter(fields -> level.equals(fields[0])).toList();
    }

    private static void approx(double expected,String actual) {
        assertEquals(expected,Double.parseDouble(actual),1e-13);
    }

    @Test void tieBlockUsesAllTiedRowsBeforeTakingSuffixMinima() throws Exception {
        Path d = invoke(0,INPUT,null,"--fdr","0.34");
        var rows = curves(d,"PEPTIDE");
        assertEquals(3,rows.size());
        assertTrue(curves(d,"PSM").isEmpty());
        String[] first = rows.get(0), tied = rows.get(1), last = rows.get(2);
        approx(0,first[1]);
        approx(0,first[6]);
        approx(0,first[9]);
        approx(2.0/3,first[10]);
        approx(0.1,tied[1]);
        assertArrayEquals(new String[]{"1","1","2","1"},Arrays.copyOfRange(tied,2,6));
        approx(0.05,tied[6]);
        approx(0.5,tied[7]);
        approx(1,tied[8]);
        approx(1.0/3,tied[9]);
        approx(2.0/3,tied[10]);
        assertArrayEquals(new String[]{"1","1","0"},Arrays.copyOfRange(tied,11,14));
        approx(0.2,last[1]);
        approx(0.1,last[6]);
        Path reversed = invoke(0,HEADER + FIRST + TIED + DECOY + LAST,null,"--fdr","0.34");
        assertEquals(-1L,Files.mismatch(d.resolve("curves.tsv"),reversed.resolve("curves.tsv")));
    }

    @Test void reportedPrecisionDoesNotDecideBoundaryPass() throws Exception {
        String input = HEADER + FIRST + DECOY + TIED + LAST;
        var below = curves(invoke(0,input,null,"--fdr","0.33333333333333333"),"PEPTIDE");
        var above = curves(invoke(0,input,null,"--fdr","0.33333333333333334"),"PEPTIDE");
        assertEquals("0",below.get(1)[12]);
        assertEquals("1",above.get(1)[12]);
        var exact = curves(invoke(0,input,null,"--fdr","0.1"),"PEPTIDE");
        assertEquals("1",exact.get(2)[11]); // (0 + 0.1 + 0.2) / 3
        var lower = curves(invoke(0,input,null,"--fdr","0.099999999999999999"),"PEPTIDE");
        assertEquals("0",lower.get(2)[11]);
    }

    @Test void numericTiesAreExactAndDoNotRoundToBinaryDouble() throws Exception {
        String input = HEADER + DECOY + TIED + "5\tEEE\t0.100000000000000001\t\t\n";
        var rows = curves(invoke(0,input,null,"--fdr","0.1"),"PEPTIDE");
        assertEquals(2,rows.size());
        assertEquals("1",rows.get(0)[11]);
        assertEquals("0",rows.get(1)[11]);
    }

    @Test void noTargetPrefixRemainsUndefinedAndRawRatesCanExceedOne() throws Exception {
        String input = HEADER + DECOY + "4\tEEE\t0.1\t+\t\n" + LAST;
        var rows = curves(invoke(0,input,null,"--fdr","1"),"PEPTIDE");
        for (int i=6;i<14;i++) assertEquals("",rows.get(0)[i]);
        var last = rows.get(1);
        approx(2,last[7]);
        approx(3,last[8]);
        approx(1,last[9]);
        approx(1,last[10]);
        assertEquals("1",last[12]);
        assertEquals("1",last[13]);
    }

    @Test void noDecoysWithholdsOnlyDecoyEstimates() throws Exception {
        var rows = curves(invoke(0,HEADER + FIRST + TIED,null,"--fdr","0"),"PEPTIDE");
        assertEquals("1",rows.get(0)[11]);
        assertEquals("0",rows.get(1)[11]);
        approx(0.05,rows.get(1)[6]);
        for (String[] row : rows)
            for (int i : new int[]{7,8,9,10,12,13}) assertEquals("",row[i]);
    }

    @Test void noTargetOrEmptyInputDoesNotProduceASelection() throws Exception {
        invoke(2,HEADER,null);
        invoke(2,HEADER + DECOY,null);
        invoke(2,HEADER + LAST + DECOY,null,"--contaminants","exclude");
    }

    @Test void missingTableSkipsAndDoesNotPublishPartialResults() throws Exception {
        invoke(3,null,null);
        invoke(3,LINKED,null,"--msms",dir.resolve("absent.txt").toString());
    }

    @Test void linkedLevelsRespectCountsZeroLinksAndRepeatedScans() throws Exception {
        Path d = invoke(0,LINKED,MATCHES);
        var peptide = curves(d,"PEPTIDE");
        assertEquals(4,peptide.size());
        assertEquals("3",peptide.get(3)[4]);
        assertEquals("1",peptide.get(3)[5]);
        approx((0.01 + 0.2 + 1)/3,peptide.get(3)[6]);
        var psm = curves(d,"PSM");
        assertEquals(4,psm.size());
        approx((0.01 + 0.04 + 0.2)/3,psm.get(3)[6]);
        assertEquals("3",psm.get(3)[4]);
        assertEquals("1",psm.get(3)[5]);
        assertEquals(5,Files.readAllLines(d.resolve("psms.tsv")).size());
        String message = Files.readString(d.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(message.contains("scan"),message);
    }

    @Test void linkedContaminantExclusionRetainsLedgerRows() throws Exception {
        var d = invoke(0,LINKED,MATCHES,"--contaminants","exclude");
        var psm = curves(d,"PSM");
        var peptide = curves(d,"PEPTIDE");
        assertEquals(3,psm.size());
        assertEquals(3,peptide.size());
        approx(0.025,psm.get(2)[6]);
        approx(0.505,peptide.get(2)[6]);
        assertEquals(5,Files.readAllLines(d.resolve("peptides.tsv")).size());
        assertEquals(5,Files.readAllLines(d.resolve("psms.tsv")).size());
        invoke(2,LINKED,MATCHES.replace("13\t3\tCCC","13\t3\tZZZ"),"--contaminants","exclude");
    }

    @Test void requireCompleteReciprocalMembershipsAndBestLink() throws Exception {
        invoke(2,INPUT,MATCHES);
        invoke(2,LINKED.replace("10;11","10;10"),MATCHES);
        invoke(2,LINKED.replace("10;11","10;12"),MATCHES);
        invoke(2,LINKED.replace("10;11\t2","10;11\t1"),MATCHES);
        invoke(2,LINKED.replace("10;11\t2\t10","10;11\t2\t12"),MATCHES);
        invoke(2,LINKED.replace("10;11\t2\t10","10;11\t2\t"),MATCHES);
        invoke(2,LINKED.replace("\t0\t\n","\t0\t10\n"),MATCHES);
        invoke(2,LINKED,MATCHES.replace("11\t1\tAAA","11\t2\tAAA"));
        invoke(2,LINKED,MATCHES.replace("11\t1\tAAA","11\t1\tXYZ"));
        invoke(2,LINKED,MATCHES.replace("11\t1\tAAA","11\t8\tAAA"));
        invoke(2,LINKED,MATCHES.replace("11\t1\tAAA","10\t1\tAAA"));
        invoke(2,LINKED,MATCHES.replace("0.3\t+\t","0.3\t\t"));
        invoke(2,LINKED,MATCHES.replace("runB\t21","runB\t-1"));
        invoke(2,LINKED,MATCHES.replace("0.04","NaN"));
        invoke(2,LINKED,MATCHES.replace("11\t1\tAAA\t0.04\t\trunA\t22\n",""));
        invoke(2,LINKED,MATCHES + "15\t1\tAAA\t0.3\t\trunA\t93\n");
    }

    @Test void rejectMalformedPeptideValuesAndDuplicateAssignments() throws Exception {
        for (String pep : List.of("","NA","NaN","Infinity","1.1","-0.01","1.00000000000000001"))
            invoke(2,INPUT.replace("1E-1",pep),null);
        invoke(2,INPUT.replace("2\tCCC","02\tCCC"),null);
        invoke(2,INPUT.replace("2\tCCC","1\tCCC"),null);
        invoke(2,INPUT.replace("CCC","AAA"),null);
        invoke(2,INPUT.replace("CCC","AaC"),null);
        invoke(2,INPUT.replace("PEP","Reverse"),null);
        invoke(2,INPUT.replace("Reverse","reverse"),null);
        invoke(2,INPUT.replace("\t+\t","\tTrue\t"),null);
        invoke(2,INPUT.replace("\t+\n","\t1\n"),null);
        invoke(2,INPUT + "4\tEEE\t0.1\n",null);
    }

    @Test void invalidSettingsAreReported() throws Exception {
        for (String f : List.of("NaN","-0.001","1.001","Infinity"))
            invoke(2,INPUT,null,"--fdr",f);
        invoke(2,INPUT,null,"--contaminants","maybe");
    }
}
