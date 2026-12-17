/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.junit.jupiter.api.Assertions.*;

final class RicopiliCliTest {
    @TempDir Path dir;
    private static final String FAM = """
            F a 0 0 1 1
            F b 0 0 2 2
            F c 0 0 1 2
            F d 0 0 2 1
            """;
    private static final String SEX = """
            FID IID PEDSEX SNPSEX STATUS F
            F b 2 2 OK 0
            F c 1 1 OK 1
            F a 1 2 PROBLEM 0.1
            F d 2 0 PROBLEM 0.5
            """;

    private Path data(String ext) { return dir.resolve("wave."+ext); }

    private void fixture() throws Exception {
        Files.writeString(data("fam"), FAM);
        Files.writeString(data("sexcheck"), SEX);
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.write(new byte[]{0x6c,0x1b,1});
        // 4/10 and 6/10 heterozygotes at p=.5, giving exactly +.2 and -.2.
        for (int j=0;j<10;j++) {
            bim.append("1 R").append(j).append(" 0 ").append(j+1).append(" A C\n");
            bed.write(j<4 ? 2 + (2<<2) + (3<<6) : (3<<2) + (2<<4) + (2<<6));
        }
        Files.writeString(data("bim"),bim);
        Files.write(data("bed"),bed.toByteArray());
    }

    private Path run(String label, int expected, String... options) throws Exception {
        Path target=dir.resolve(label);
        var args=new ArrayList<>(List.of("ipsych","--bfile",dir.resolve("wave").toString(),"--out",target.toString()));
        args.addAll(List.of(options));
        var b=new ByteArrayOutputStream();
        try (var console=new PrintStream(b)) {
            int rc=RicopiliCli.run(args.toArray(String[]::new),console,console);
            assertEquals(expected,rc,b.toString());
        }
        assertTrue(Files.readString(target.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected!=0) {
            assertFalse(Files.exists(target.resolve("qc.bed")));
            assertFalse(Files.exists(target.resolve("samples.tsv")));
            assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains(expected==3 ? "SKIP3" : "FAIL2"));
        }
        return target;
    }

    @Test void inclusiveStudyFhetAndAbsentSexWarning() throws Exception {
        fixture();
        var out=run("all",0);
        assertArrayEquals(Files.readAllBytes(data("bed")),Files.readAllBytes(out.resolve("qc.bed")));
        assertEquals(FAM.lines().toList(),Files.readAllLines(out.resolve("qc.fam")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("skipped"));
        assertEquals(11,Files.readAllLines(out.resolve("variants.tsv")).size());
    }

    @Test void flagUsesCompositeIdAndRetainsDiscordance() throws Exception {
        fixture();
        var out=run("flag",0,"--sexcheck",data("sexcheck").toString());
        var samples=Files.readAllLines(out.resolve("samples.tsv"));
        assertTrue(samples.get(1).endsWith("\tdiscordant\tkeep"));
        assertTrue(samples.get(4).endsWith("\tambiguous\tkeep"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("flagged only"));
    }

    @Test void explicitExclusionRepacksBedWithZeroPadding() throws Exception {
        fixture();
        var out=run("drop",0,"--sexcheck",data("sexcheck").toString(),"--sex-action","exclude");
        assertEquals(FAM.lines().skip(1).toList(),Files.readAllLines(out.resolve("qc.fam")));
        byte[] raw=Files.readAllBytes(data("bed"));
        for (int i=3;i<raw.length;i++) raw[i]=(byte)((raw[i]&255)>>>2);
        assertArrayEquals(raw,Files.readAllBytes(out.resolve("qc.bed")));
    }

    @Test void initialMissingMarkersDoNotAffectIndividuals() throws Exception {
        fixture();
        Files.writeString(data("bim"),Files.readString(data("bim"))+"1 miss 0 100 A C\n");
        Files.write(data("bed"),new byte[]{1},java.nio.file.StandardOpenOption.APPEND);
        var out=run("screen",0);
        assertEquals(13,Files.size(out.resolve("qc.bed")));
        assertTrue(Files.readAllLines(out.resolve("variants.tsv")).get(11).endsWith("\tpre_missing"));
    }

    @Test void absentDataOrRequestedSexCheckSkips() throws Exception {
        run("empty",3);
        fixture();
        run("absent",3,"--sex-action","exclude");
    }

    @Test void malformedSexAndFamilyInputsFail() throws Exception {
        fixture();
        Files.writeString(data("sexcheck"),SEX.replace("F d","F b"));
        run("duplicate",2,"--sexcheck",data("sexcheck").toString());
        Files.writeString(data("fam"),FAM.replace("F d","F b"));
        run("repeated",2);
        Files.writeString(data("fam"),FAM.replace("a 0 0","a p 0"));
        run("pedigree",2);
    }

    @Test void invalidBimOrBedFails() throws Exception {
        fixture();
        String bim=Files.readString(data("bim"));
        Files.writeString(data("bim"),bim.replace("R1 ","R0 "));
        run("duplicate",2);
        Files.writeString(data("bim"),bim.replace("1 R0","23 R0"));
        run("nonAuto",2);
        Files.writeString(data("bim"),bim);
        Files.write(data("bed"),new byte[]{0x6c,0x1b,0});
        run("badHeader",2);
        Files.write(data("bed"),new byte[]{0x6c,0x1b,1});
        run("truncated",2);
    }

    @Test void allInvariantFailsWithoutProducts() throws Exception {
        fixture();
        byte[] bytes=Files.readAllBytes(data("bed"));
        Arrays.fill(bytes,3,bytes.length,(byte)0);
        Files.write(data("bed"),bytes);
        run("noInformation",2);
    }
}
