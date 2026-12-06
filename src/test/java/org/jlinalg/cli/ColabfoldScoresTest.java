/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.FileSystems;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ColabfoldScoresTest {
    @TempDir Path tmp;
    static final String A="j_scores_rank_001_alphafold2_multimer_v3_model_3_seed_000.json";
    static final String B="j_scores_rank_002_alphafold2_multimer_v3_model_1_seed_001.json";
    static final String SCORES="{\"pae\":[[0,1,9],[3,0,7],[2,4,0]],\"max_pae\":9.001,\"plddt\":[90,80,70],\"ptm\":0.65,\"iptm\":0.85}";
    private Path folder(String name) throws IOException { return Files.createDirectory(tmp.resolve(name)); }
    private List<String[]> rows(Path out,String file) throws IOException {
        return Files.readAllLines(out.resolve(file)).stream().skip(1).map(s->s.split("\t",-1)).toList();
    }
    @Test void preservesA3mCardinalityAsymmetryMultipleSeedsAndRawMetricRounding() throws IOException {
        Path dir=folder("source"), dest=folder("report");
        Files.writeString(dir.resolve("j.a3m"),"#1,1\t2,1\n>101\t102\nAC\n");
        Files.writeString(dir.resolve(A),SCORES);
        Files.writeString(dir.resolve(B),SCORES.replace("0.85","0.84"));
        ColabfoldScores.run(Map.of("results",dir.toString()),dest);
        var models=rows(dest,"models.tsv");
        assertEquals(2,models.size());
        assertEquals("multimer",models.get(0)[12]);
        assertEquals(81.0,Double.parseDouble(models.get(0)[13]),1e-12);
        assertEquals("rounding_or_missing_ambiguous",models.get(0)[17]);
        assertEquals("1",models.get(1)[4]);
        var blocks=rows(dest,"pae-blocks.tsv");
        assertEquals(20,blocks.size());
        assertEquals("9",blocks.get(0)[8]);
        assertEquals(9,Double.parseDouble(blocks.get(3)[9]));
        assertEquals(2,Double.parseDouble(blocks.get(7)[9]));
        assertEquals("C",rows(dest,"residues.tsv").get(2)[6]);
    }
    @Test void readsOriginalZipAndALargerRecordedRankWithoutInventingAnAxis() throws IOException {
        Path archive=tmp.resolve("demo.result.zip"), dest=folder("report");
        try (var zip=FileSystems.newFileSystem(archive,Map.of("create","true"))) {
            Files.writeString(zip.getPath("/config.json"),"{\"version\":\"1.5.5\",\"rank_by\":\"ptm\"}");
            Files.writeString(zip.getPath("/j_scores_rank_004_alphafold2_ptm_model_1_seed_008.json"),SCORES);
        }
        var report=ColabfoldScores.run(Map.of("results",archive.toString()),dest);
        assertTrue(report.get("warnings").toString().contains("incomplete"));
        var model=rows(dest,"models.tsv").get(0);
        assertEquals("4",model[1]);
        assertEquals("65.0",model[13]);
        assertEquals("1",model[14]);
        assertEquals("agrees",model[17]);
        assertEquals(1,rows(dest,"pae-blocks.tsv").size());
        assertEquals("",rows(dest,"residues.tsv").get(0)[6]);
    }
    @Test void flagsChangedOrderAndMissingMetricWithoutSynthesizingInterfaceConfidence() throws IOException {
        Path dir=folder("source"),dest=folder("ptm");
        Files.writeString(dir.resolve("j.a3m"),"#3\t1\n>j\nACD\n");
        Files.writeString(dir.resolve(A),"{\"plddt\":[1,2,3],\"ptm\":0.4}");
        Files.writeString(dir.resolve(B),"{\"plddt\":[3,4,5],\"ptm\":0.7}");
        ColabfoldScores.run(Map.of("results",dir.toString(),"rank-by","ptm"),dest);
        assertEquals("different",rows(dest,"models.tsv").get(0)[17]);
        assertTrue(rows(dest,"pae-blocks.tsv").isEmpty());
        Path alt=folder("multimer");
        ColabfoldScores.run(Map.of("results",dir.toString(),"rank-by","multimer"),alt);
        assertEquals("metric_unavailable",rows(alt,"models.tsv").get(0)[17]);
    }
    @Test void usesPdbForPhysicalChainOrderAndExposesTheMissingRankedJson() throws IOException {
        Path dir=folder("source"),dest=folder("report");
        String atom="ATOM      1  CA  ALA X   1       0.000   0.000   0.000  1.00 90.00           C\n";
        Files.writeString(dir.resolve("j_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_001.pdb"),
                atom.replace("X","B")+atom.replace("X","A")+atom.replace("X","C"));
        Files.writeString(dir.resolve(A),SCORES);
        var meta=ColabfoldScores.run(Map.of("results",dir.toString(),"rank-by","plddt"),dest);
        assertEquals("B",rows(dest,"residues.tsv").get(0)[6]);
        assertEquals("metric_unavailable",rows(dest,"models.tsv").get(1)[17]);
        assertTrue(meta.get("warnings").toString().contains("score JSON is missing"));
        Files.writeString(dir.resolve("j.a3m"),"#1\t3\n>j\nA\n");
        assertThrows(IOException.class,()->ColabfoldScores.run(Map.of("results",dir.toString()),folder("conflict")));
    }
    @Test void rejectsConflictingRanksRaggedMatricesAndScoreAxes() throws IOException {
        Path dir=folder("source");
        Files.writeString(dir.resolve(A),"{\"plddt\":[3,4],\"pae\":[[0],[1,0]]}");
        assertThrows(IOException.class,()->ColabfoldScores.run(Map.of("results",dir.toString()),folder("ragged")));
        Files.writeString(dir.resolve(A),SCORES);
        Files.writeString(dir.resolve("j.a3m"),"#2\t1\n>j\nAA\n");
        assertThrows(IOException.class,()->ColabfoldScores.run(Map.of("results",dir.toString()),folder("axis")));
        Files.writeString(dir.resolve(B.replace("002","001")),SCORES);
        assertThrows(IOException.class,()->ColabfoldScores.run(Map.of("results",dir.toString()),folder("duplicate")));
    }
}
