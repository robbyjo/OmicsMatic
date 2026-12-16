/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.yaml.snakeyaml.Yaml;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.jlinalg.settest.PascalSumStatistic;

class PascalNativeTest {
    @TempDir Path dir;

    private Path file(String name,String content) throws Exception {
        Path f=dir.resolve(name); Files.writeString(f,content); return f;
    }
    private int run(String operation,String dest,String... options) {
        var args=new ArrayList<>(List.of(operation,"--out",dir.resolve(dest).toString()));
        args.addAll(List.of(options));return PascalNative.run(args.toArray(new String[0]),System.out,System.err);
    }
    private List<String> rows(String file) throws Exception {return Files.readAllLines(dir.resolve(file));}

    @Test void pathwayUsesDistinctOrdinalRanksAndUpperTail() throws Exception {
        Path scores=file("g","gene_id\tpvalue\na\t0.01\nb\t0.01\nc\t0.5\nd\t0.9\ne\tNA\n");
        Path sets=file("g.gmt","best\tlabel\ta\ta\nsecond\tlabel\tb\nabsent\tlabel\te\n");
        assertEquals(0,run("pathway","out","--scores",scores.toString(),"--sets",sets.toString()));
        var result=rows("out/pathways.tsv");
        assertEquals(4,result.size());
        assertEquals(0.2,Double.parseDouble(result.get(1).split("\t")[9]),1e-8);
        assertEquals(0.4,Double.parseDouble(result.get(2).split("\t")[9]),1e-8);
        assertTrue(result.get(3).endsWith("\tNA\tNA"));
        assertTrue(String.join(" ",rows("out/WARNINGS.md")).contains("repeated p-values"));
    }

    @Test void pathwayKeepsSourceEncodingAndFingerprintsExactSuppliedGmtBytes() throws Exception {
        Path scores=file("genes.tsv","gene_id\tpvalue\na\t0.03\nb\t0.7\n");
        String text="Réponse\tétiquette\ta\n";
        Path utf=file("current.gmt",text);
        Path latin=dir.resolve("archived.gmt.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(latin))) {
            out.write(text.getBytes(StandardCharsets.ISO_8859_1));
        }
        assertEquals(0,run("pathway","current","--scores",scores.toString(),"--sets",utf.toString()));
        assertEquals(2,run("pathway","wrong-encoding","--scores",scores.toString(),"--sets",latin.toString()));
        assertTrue(Files.readString(dir.resolve("wrong-encoding/WARNINGS.md")).contains("--sets-encoding iso-8859-1"));
        assertFalse(Files.exists(dir.resolve("wrong-encoding/pathways.tsv")));

        assertEquals(0,run("pathway","archived","--scores",scores.toString(),"--sets",latin.toString(),
                           "--sets-encoding","iso-8859-1"));
        assertEquals(rows("current/pathways.tsv"),rows("archived/pathways.tsv"));
        assertTrue(rows("archived/pathways.tsv").get(1).startsWith("Réponse\t"));
        for (String name:List.of("current", "archived")) {
            Map<?,?> manifest=new Yaml().load(Files.readString(dir.resolve(name + "/manifest.yaml")));
            boolean archived=name.equals("archived");
            assertEquals(FollowupSupport.hash(archived ? latin : utf),manifest.get("gene_sets_sha256"));
            assertEquals(archived ? "ISO-8859-1" : "UTF-8",manifest.get("gene_sets_encoding"));
        }
        assertEquals(3,run("pathway","absent","--scores",scores.toString(),"--sets",dir.resolve("unavailable.gmt").toString()));
        assertFalse(Files.exists(dir.resolve("absent/pathways.tsv")));
    }

    @Test void fusionFollowsPrecedingIntervalAndChangesUniversePerSet() throws Exception {
        Path genes=file("singles","chromosome\tstart\tend\tgene_id\tpvalue\nchr1\t10\t100\tA\t0.01\nchr1\t20\t25\tB\t0.1\nchr1\t60\t65\tC\t0.2\nchr2\t10\t15\tD\t0.3\n");
        Path meta=file("meta","gene_id\tpvalue\nmeta_A_B\t0.05\n");
        Path sets=file("lib","first\tA\tB\tC\nsecond\tC\tD\n");
        assertEquals(0,run("pathway","out","--scores",genes.toString(),"--sets",sets.toString(),"--fusion-distance-bp","10","--meta-scores",meta.toString()));
        var r=rows("out/pathways.tsv");
        assertTrue(r.stream().anyMatch(s->s.startsWith("first\t3\t3\t3\t2\t1\t0\t")));
        assertTrue(r.stream().anyMatch(s->s.startsWith("second\t2\t2\t4\t2\t0\t0\t")));
    }

    @Test void explicitlyMissingMetaRestoresComponentsOnlyToBackground() throws Exception {
        Path genes=file("s","chromosome\tstart\tend\tgene_id\tpvalue\n1\t1\t3\tA\t.1\n1\t4\t8\tB\t.2\n2\t4\t8\tC\t.3\n");
        Path meta=file("meta","gene_id\tpvalue\nmeta_A_B\tNA\n");
        Path sets=file("lib","G\tA\tB\tC\n");
        assertEquals(0,run("pathway","out","--scores",genes.toString(),"--sets",sets.toString(),"--meta-scores",meta.toString()));
        assertTrue(rows("out/pathways.tsv").get(1).startsWith("G\t3\t3\t3\t1\t0\t1\t"));
    }

    @Test void signedLdAndExactSpecialCases() {
        var separate=PascalSumStatistic.score(new double[]{0.1,0.1},new double[][]{{1,0},{0,1}});
        assertEquals(Math.exp(-separate.statistic()/2),separate.pvalue(),1e-10);
        assertEquals(Math.exp(-separate.statistic()/2),separate.stablePvalue(),1e-12);
        for(double sign: new double[]{1,-1}) {
            var rankOne=PascalSumStatistic.score(new double[]{0.1,0.1},new double[][]{{1,sign},{sign,1}});
            assertEquals(1,rankOne.retainedEigenvalues());assertEquals(.1,rankOne.pvalue(),1e-9);
        }
        assertThrows(IllegalArgumentException.class,()->PascalSumStatistic.score(new double[]{.1,.1,.1},
                new double[][]{{1,.9,.9},{.9,1,-.9},{.9,-.9,1}}));
    }

    @Test void upstreamCancellationFloorIsDistinguishedFromIndependentTail() {
        var result=PascalSumStatistic.score(new double[]{1e-40,1e-42},new double[][]{{1,0},{0,1}});
        assertEquals(1e-15,result.pvalue(),1e-25);
        assertTrue(result.stablePvalue()<1e-70);
        assertTrue(result.method().contains("FAREBROTHER"));
        var singleton=PascalSumStatistic.score(new double[]{1e-100},new double[][]{{1}});
        assertTrue(singleton.stablePvalue()<singleton.pvalue());
        assertTrue(singleton.stablePvalue()>0);
    }

    @Test void groupedGeneSumRejectsIncompleteOrRepeatedVariantEvidence() throws Exception {
        Path table=file("snps","gene_id\tvariant_id\tpvalue\nGENE\trs1\t0.2\nGENE\trs2\t0.03\n");
        Path ld=file("ld","gene_id\tvariant1\tvariant2\tr\nGENE\trs1\trs2\t-0.35\n");
        assertEquals(0,run("gene-sum","ok","--variants",table.toString(),"--ld",ld.toString()));
        assertTrue(Double.parseDouble(rows("ok/genes.tsv").get(1).split("\t")[1])<0.1);
        file("ld","gene_id\tvariant1\tvariant2\tr\n");
        assertEquals(2,run("gene-sum","failed","--variants",table.toString(),"--ld",ld.toString()));
        assertFalse(Files.exists(dir.resolve("failed/genes.tsv")));
    }

    @Test void invalidInputAndMissingPrerequisitesAreLoud() throws Exception {
        Path genes=file("scores","gene_id\tpvalue\na\t1.2\n");
        Path sets=file("libs","A\ta\n");
        assertEquals(2,run("pathway","bad","--scores",genes.toString(),"--sets",sets.toString()));
        assertEquals(3,run("pathway","skip","--scores",dir.resolve("missing").toString(),"--sets",sets.toString()));
        assertEquals(0,PascalNative.run(new String[]{"gene-sum","--help","--no-log"},System.out,System.err));
    }
}
