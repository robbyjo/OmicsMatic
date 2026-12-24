/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PlinkNativeLdTest {
    @TempDir Path tmp;
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"ALT dosage\">\n"
            + "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype probabilities\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\n";
    private static final String X = "1\t100\tx\tA\tG\t.\tPASS\t.\tDS\t0\t0.5\t1.5\t2\t2\t.\n";
    private static final String Y = "1\t200\ty\tA\tG\t.\tPASS\t.\tDS\t0\t1\t0.5\t.\t.\t1\n";
    private static final String FIXED = "1\t300\tz\tA\tG\t.\tPASS\t.\tDS\t0\t0\t0\t0\t0\t0\n";
    private static final String P107 = "ID\tA1\tP\tINFO\nx\tA\t2.5e-8\t1\ny\tG\t1e-10\t0.8\n";

    private String input(String name, String text) throws Exception {
        return Files.writeString(tmp.resolve(name),text).toString();
    }

    private Path run(int code, String name, String operation, String... options) throws Exception {
        var dir = tmp.resolve(name);
        var args = new ArrayList<>(List.of("--task","dosage","--operation",operation,"--engine","native",
                "--out",dir.toString(),"--no-log","--no-config"));
        args.addAll(List.of(options));
        var message = new ByteArrayOutputStream();
        try (var stream = new PrintStream(message)) {
            assertEquals(code,PlinkToolsCli.run(args.toArray(String[]::new),stream,stream),message::toString);
        }
        assertFalse(Files.exists(dir.resolve("work")));
        if (code != 0) {
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(message.toString().contains(tag),message::toString);
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(tag));
            for (String file : List.of("panel.unphased.vcor1.bin","panel.unphased.vcor2.bin","markers.tsv",
                    "result.clumps","candidate-audit.tsv","candidates.tsv"))
                assertFalse(Files.exists(dir.resolve(file)),file);
        }
        return dir;
    }

    private static double[] matrix(Path dir, String stat, String... ids) throws Exception {
        String file = "panel.unphased.vcor"+(stat.equals("r") ? "1" : "2")+".bin";
        assertEquals(List.of(ids),Files.readAllLines(dir.resolve(file+".vars")));
        byte[] data = Files.readAllBytes(dir.resolve(file));
        double[] values = new double[ids.length*ids.length];
        assertEquals(8*values.length,data.length);
        ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN).asDoubleBuffer().get(values);
        return values;
    }

    @ParameterizedTest @CsvSource({"r,ref","r,major","r2,ref","r2,major"})
    void pairwiseDeletionAndSiteWideMajorOrientation(String stat, String order) throws Exception {
        Path dir = run(0,"ld","ld","--vcf",input("panel.vcf",HEADER+X+Y+FIXED),"--dosage","DS",
                "--stat",stat,"--allele-order",order);
        // The three shared calls yield r² = 3/28. Only x has ALT frequency > 0.5,
        // and only when both observations outside the pair are retained for orientation.
        double value = stat.equals("r2") ? 3./28 : Math.sqrt(3./28)*(order.equals("major") ? -1 : 1);
        double nan = Double.NaN;
        assertArrayEquals(new double[]{1,value,nan,value,1,nan,nan,nan,nan},matrix(dir,stat,"x","y","z"),2e-12);
        assertEquals(List.of("ID\tCHROM\tPOS\tREF\tALT","x\t1\t100\tA\tG","y\t1\t200\tA\tG","z\t1\t300\tA\tG"),
                Files.readAllLines(dir.resolve("markers.tsv")));
        for (String name : List.of("panel.acount","panel.vmiss"))
            assertEquals(4,Files.readAllLines(dir.resolve(name)).size());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("undefined"));
    }

    @Test void probabilitiesUseExpectedDosageAndCalledGenotypeFallback() throws Exception {
        String panel = HEADER
                + "1\t10\tv\tA\tG\t.\tPASS\t.\tGT:GP\t0/0:.\t./.:0.5,0.5,0\t./.:0,0.5,0.5\t1/1:.\t./.:.\t./.:.\n"
                + "1\t20\tw\tA\tG\t.\tPASS\t.\tGP\t0,0,1\t0,0.5,0.5\t0.5,0.5,0\t1,0,0\t0,1,0\t1,0,0\n";
        Path dir = run(0,"gp","ld","--vcf",input("probabilities.vcf",panel),"--dosage","GP");
        assertArrayEquals(new double[]{1,-1,-1,1},matrix(dir,"r","v","w"),2e-12);
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("Used GT for 2"));
    }

    private Path clump(int code, String panel, String rows, String... extra) throws Exception {
        var args = new ArrayList<>(List.of("--vcf",input("locus.vcf",HEADER+panel),"--dosage","DS",
                "--ld-mode","unphased","--association",input("assoc.tsv",rows)));
        args.addAll(List.of(extra));
        return run(code,"clumped","clump",args.toArray(String[]::new));
    }

    @Test void p107UsesStrictInfoAndSignificanceThresholds() throws Exception {
        String p = "2.49999999999999999999e-8";
        var dir = clump(0,X+Y+X.replace("100\tx","300\tv"),P107+"v\tG\t"+p+"\t0.80000000000000000001\n",
                "--profile","p107");
        assertEquals(List.of("ID\tSTATUS","x\tP_NOT_SIGNIFICANT","y\tLD_INFO_NOT_ABOVE_0.8","v\tPASS"),
                Files.readAllLines(dir.resolve("candidate-audit.tsv")));
        assertEquals(List.of("ID\tA1\tP","v\tG\t"+p),Files.readAllLines(dir.resolve("candidates.tsv")));
        var lines = Files.readAllLines(dir.resolve("result.clumps"));
        assertEquals(2,lines.size());
        assertEquals("v",lines.get(1).split("\t")[List.of(lines.get(0).split("\t")).indexOf("ID")]);
    }

    @Test void emptyProfileRetainsAuditAndWarning() throws Exception {
        var dir = clump(0,X+Y,P107,"--profile","p107");
        assertEquals(List.of("ID\tA1\tP"),Files.readAllLines(dir.resolve("candidates.tsv")));
        assertEquals(3,Files.readAllLines(dir.resolve("candidate-audit.tsv")).size());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("No candidates"));
        assertFalse(Files.exists(dir.resolve("result.clumps")));
    }

    @Test void clumpCountsAllCorrelatedPartnersButListsOnlySecondaryHits() throws Exception {
        String panel = X+X.replace("100\tx","200\ty")+X.replace("100\tx","300\tz");
        var dir = clump(0,panel,"ID\tA1\tP\nz\tG\t0.2\ny\tA\t0.01\nx\tG\t1e-5\n","--clump-p2","0.01");
        var lines = Files.readAllLines(dir.resolve("result.clumps"));
        assertEquals(2,lines.size());
        var columns = List.of(lines.get(0).split("\t"));
        String[] row = lines.get(1).split("\t");
        assertEquals("x",row[columns.indexOf("ID")]);
        assertEquals("2",row[columns.indexOf("TOTAL")]);
        assertEquals("y",row[columns.indexOf("SP2")]);
    }

    @ParameterizedTest @CsvSource({"0.25,3","0.249,2"})
    void clumpUsesStrictSquaredCorrelationAndExclusiveRadius(String threshold, int lines) throws Exception {
        String panel = "1\t100\tx\tA\tG\t.\tPASS\t.\tDS\t1\t1\t0\t2\t1\t1\n"
                + "1\t1099\ty\tA\tG\t.\tPASS\t.\tDS\t0\t1\t1\t2\t1\t1\n";
        var dir = clump(0,panel,"ID\tA1\tP\ny\tA\t1e-6\nx\tG\t1e-9\n",
                "--clump-kb","1","--clump-r2",threshold);
        assertEquals(lines,Files.readAllLines(dir.resolve("result.clumps")).size());
    }

    @Test void tiedLeadsUsePanelOrderAndExcludeExactWindowBoundary() throws Exception {
        var dir = clump(0,X+X.replace("100\tx","1099\ty")+X.replace("100\tx","1100\tz"),
                "ID\tA1\tP\nz\tG\t1e-6\ny\tA\t1e-6\nx\tG\t1e-6\n","--clump-kb","1");
        var rows = Files.readAllLines(dir.resolve("result.clumps"));
        assertEquals(3,rows.size());
        assertEquals("x",rows.get(1).split("\t")[2]);
        assertTrue(rows.get(1).endsWith("\ty"));
        assertEquals("z",rows.get(2).split("\t")[2]);
    }

    @ParameterizedTest @ValueSource(strings={"x\tC\t1e-6","x\tA\t1e-6\nx\tG\t1e-5","absent\tG\t0.1"})
    void rejectsMismatchedOrDuplicateAssociations(String rows) throws Exception {
        clump(2,X+Y,"ID\tA1\tP\n"+rows+"\n");
    }

    @Test void cacheSpillReadsArbitraryRowsAndDisappearsOnClose() throws Exception {
        try (var panel = new PlinkLdPanel(tmp, 3, 38)) {
            for (int i = 0; i < 3; ++i)
                panel.add("1","1","v"+i,"A","G",".",new double[]{0,Double.NaN,i});
            for (int i : new int[]{2,0,1,2}) assertArrayEquals(new char[]{0,65535,(char)(i*16384)},panel.row(i));
        }
        assertFalse(Files.exists(tmp.resolve("dosages.tmp")));
    }

    @Test void nearlyConstantLargePanelUsesExactCenteredProducts() {
        char[] a = new char[300000], b = new char[a.length];
        java.util.Arrays.fill(b, (char)32768);
        a[1] = 1;
        b[1]--;
        var p = PlinkNativeLd.pair(a, b);
        assertEquals(-1, p.r());
        assertEquals(1, p.r2());
        assertEquals(300000, p.overlap());
    }

    @Test void failuresAndSkipsDoNotPublishResults() throws Exception {
        String vcf = input("panel.vcf",HEADER+X+Y);
        run(3,"absent","ld","--vcf",vcf+".missing","--dosage","DS");
        run(2,"ids","ld","--vcf",input("repeat.vcf",HEADER+X+X),"--dosage","DS");
        run(2,"order","ld","--vcf",vcf,"--dosage","DS","--allele-order","alt");
        run(2,"stat","ld","--vcf",vcf,"--dosage","DS","--stat","D");
        run(2,"home","ld","--vcf",vcf,"--dosage","DS","--home",tmp.toString());
        run(2,"pfile","ld","--pfile",tmp.resolve("prefix").toString());
        run(2,"phase","clump","--vcf",vcf,"--dosage","DS","--ld-mode","haplotype",
                "--association",input("phase.tsv",P107));
    }
}
