/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RareEffectInputsTest {
    @TempDir Path dir;
    private String lastError;
    private int run(String op,String... options) {
        var args = new ArrayList<String>();
        args.add(op);
        args.addAll(Arrays.asList(options));
        var errors = new ByteArrayOutputStream();
        int result = RareEffectCli.run(args.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),new PrintStream(errors));
        lastError = errors.toString(StandardCharsets.UTF_8);
        return result;
    }
    private Path file(String name,String contents) throws IOException { return Files.writeString(dir.resolve(name),contents); }

    private void bed() throws IOException {
        int n = 101;
        var fam = new StringBuilder();
        for (int i = 0; i < n; i++) fam.append("f s").append(i).append(" 0 0 0 -9\n");
        file("sample.fam",fam.toString());
        file("sample.bim","1 a 0 10 A C\n1 b 0 20 T G\n1 c 0 30 G T\n1 d 0 40 T A\n");
        var packed = new ByteArrayOutputStream();
        packed.write(new byte[]{108,27,1});
        for (int k = 0; k < 4; k++) {
            byte[] row = new byte[(n+3)/4];
            for (int i = 0; i < n; i++) {
                int dose = switch (k) {
                    case 0 -> i == 0 ? 1 : i == 1 ? -1 : 2;
                    case 1 -> i == 0 ? 2 : 0;
                    case 2 -> i == 0 ? 1 : 0;
                    default -> i < 4 ? 1 : 0;
                };
                int bits = switch (dose) { case -1 -> 1; case 0 -> 3; case 1 -> 2; default -> 0; };
                row[i / 4] |= (byte)(bits << (2*(i%4)));
            }
            packed.write(row);
        }
        Files.write(dir.resolve("sample.bed"),packed.toByteArray());
        file("groups","GENEX var other\nGENEX anno lof\nGENE var a b c d absent\nGENE anno missense lof lof synonymous lof\n");
    }

    private int geno(String op,String dest,String... extra) {
        var opts = new ArrayList<>(List.of("--gene","GENE","--bfile",dir.resolve("sample").toString(),
                    "--groups",dir.resolve("groups").toString(),"--out",dir.resolve(dest).toString()));
        opts.addAll(Arrays.asList(extra));
        return run(op,opts.toArray(String[]::new));
    }

    @Test void scoringFlipsIndividualBetaAndUsesUnflippedClassEffect() throws Exception {
        bed();
        Path weights = file("effects","MarkerID\tBETA\tAllele1\tAllele2\na\t2\tC\tA\nlof_UR\t0.5\tNA\tNA\nmis_UR\t4\tNA\tNA\n");
        assertEquals(0,geno("score","scores","--effects",weights.toString()),lastError);
        var lines = Files.readAllLines(dir.resolve("scores/scores.tsv"));
        assertEquals(102,lines.size());
        assertEquals("s0\t1.5\t-2.0\t0.0\t-0.5",lines.get(1));
        assertEquals("s1\t0.0\t0.0\t0.0\t0.0",lines.get(2));
        var exclude = file("exclude","b\n");
        assertEquals(0,geno("score","subset","--effects",weights.toString(),"--exclude-variants",exclude.toString()),lastError);
        assertTrue(Files.readAllLines(dir.resolve("subset/scores.tsv")).get(1).endsWith("\t-1.5"));
        assertTrue(lastError.contains("absent from the BIM"));
        var fallback = file("fallback","MarkerID\tBETA\nmis_UR\t4\n");
        assertEquals(0,geno("score","fallback-score","--effects",fallback.toString()),lastError);
        assertTrue(Files.readAllLines(dir.resolve("fallback-score/scores.tsv")).get(1).endsWith("\t4.0"));
        assertTrue(lastError.contains("assigns zero"));
    }

    @Test void preparingDistinguishesCarrierIndicatorFromFullBurden() throws Exception {
        bed();
        assertEquals(0,geno("prepare","carrier","--mac-threshold","3"),lastError);
        var mat = Files.readAllLines(dir.resolve("carrier/genotypes.tsv"));
        assertEquals("sample_id\tlof_UR\tmis_UR",mat.get(0));
        assertEquals("s0\t1\t1",mat.get(1));
        assertEquals(0,geno("prepare","whole","--mac-threshold","1","--collapse-lof","true"),lastError);
        var summed = Files.readAllLines(dir.resolve("whole/genotypes.tsv"));
        assertEquals("sample_id\tlof_UR\ta",summed.get(0));
        assertEquals("s0\t3\t1",summed.get(1));
        assertTrue(Files.readString(dir.resolve("whole/variants.tsv")).contains("a\tmissense\ttrue\t10\tC\tA"));
        var ids = file("selected","sample_id\tresidual\ns99\t0\ns0\t0\n");
        assertEquals(0,geno("prepare","small","--samples",ids.toString()),lastError);
        assertEquals(List.of("sample_id\tlof_UR\tmis_UR\tsyn_UR","s0\t1\t1\t1","s99\t0\t0\t0"),
                Files.readAllLines(dir.resolve("small/genotypes.tsv")));
    }

    @Test void alleleMismatchFailsWithoutPublishingPartialScores() throws Exception {
        bed();
        var weights = file("wrong","MarkerID\tBETA\tAllele1\tAllele2\na\t2\tA\tC\n");
        assertEquals(2,geno("score","bad","--effects",weights.toString()));
        assertTrue(lastError.contains("disagree"));
        assertFalse(Files.exists(dir.resolve("bad/scores.tsv")));
        assertEquals(3,geno("score","missing","--effects",dir.resolve("absent.tsv").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Restore"));
    }

    private Path archive(String series,String header,String binary,String quantitative) throws IOException {
        Path path = dir.resolve(series + ".zip");
        try (var zip = new ZipOutputStream(Files.newOutputStream(path))) {
            for (String type : List.of("binary","continuous")) {
                zip.putNextEntry(new ZipEntry("RareEffect_" + series + "_" + type + ".txt"));
                zip.write((header + "\n" + (type.equals("binary") ? binary : quantitative)).getBytes(StandardCharsets.UTF_8));
                zip.closeEntry();
            }
        }
        return path;
    }

    @Test void completePublicStudyJoinPreservesTraitCodesDirectionAndMissingEvidence() throws Exception {
        var h2 = archive("h2","pheno\tgene\tLoF\tmis\tsyn\tsigned_h2","01.1\tG\t0.1\t0.2\t0.3\t-0.6\n","A\tH\t0.2\t0\t0\t0.2\n");
        var effects = archive("variant_effect","pheno\tgene\tvariant\tbeta\tPEV","01.1\tG\tlof_UR\t-5\t0.4\n01.1\tG\tmis_UR\t0\t0\n","A\tH\tsyn_UR\tNaN\t-1\n");
        assertEquals(0,run("summary","--h2",h2.toString(),"--effects",effects.toString(),"--out",dir.resolve("report").toString()),lastError);
        assertTrue(Files.readString(dir.resolve("report/traits.tsv")).contains("binary\t01.1\t1\t2\t0\t1\t0"));
        assertTrue(Files.readString(dir.resolve("report/genes.tsv")).contains("true\ttrue\tfalse\t0\t1\t1\t0\t0\t5.0"));
        assertTrue(lastError.contains("negative/nonfinite PEVs: 2"));
    }
}
