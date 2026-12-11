/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PyCisTargetDemTest {
    @TempDir Path dir;
    static final String SCORES = "region_id\tup\tconstant\n"
            + "r1\t4\t3\nr2\t4\t3\nr3\t3\t3\nr4\t0\t3\n"
            + "r5\t3\t3\nr6\t0\t3\nr7\t0\t3\nr8\t0\t3\n";
    static final String GROUPS = "contrast\tgroup\tregion_id\n"
            + "A\tforeground\tr1\nA\tforeground\tr2\nA\tforeground\tr3\nA\tforeground\tr4\n"
            + "A\tbackground\tr5\nA\tbackground\tr6\nA\tbackground\tr7\nA\tbackground\tr8\n";
    int run(String name,String scores,String groups,String... settings) throws Exception {
        Path scoreFile=Files.writeString(dir.resolve(name+"-scores"),scores);
        Path groupFile=Files.writeString(dir.resolve(name+"-groups"),groups);
        var args=new ArrayList<>(List.of("dem","--scores",scoreFile.toString(),"--regions",groupFile.toString(),
                "--out",dir.resolve(name).toString()));
        args.addAll(List.of(settings));
        return PyCisTargetDem.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void tiesUseAverageRanksAndUncorrectedNormalVariance() throws Exception {
        assertEquals(0,run("run",SCORES,GROUPS+"A\tforeground\tr1\n",
                "--adjpval-thr","1","--log2fc-thr","0","--mean-fg-thr","0"));
        try(var reader=Files.newBufferedReader(dir.resolve("run/statistics.tsv"));
            var data=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            var rows=data.getRecords();assertEquals(2,rows.size());
            var a=rows.get(0);assertEquals("4",a.get("n_bg"));
            assertEquals(2.75,Double.parseDouble(a.get("mean_fg")));
            assertEquals(.75,Double.parseDouble(a.get("mean_bg")));
            assertEquals(1.8744691179147421,Double.parseDouble(a.get("log2fc")),1e-12);
            assertEquals(1.4433756729740645,Double.parseDouble(a.get("z")),1e-12);
            assertEquals(.1489146731787657,Double.parseDouble(a.get("p")),1e-12);
            assertEquals(.2978293463575314,Double.parseDouble(a.get("adjusted_p")),1e-12);
            assertEquals("true",a.get("selected"));assertEquals("2",a.get("foreground_hit_count"));
            assertEquals("true",rows.get(1).get("selected"));
            assertEquals("0",rows.get(1).get("foreground_hit_count"));
        }
        assertEquals(3,Files.readAllLines(dir.resolve("run/hits.tsv")).size());
        assertTrue(Files.readString(dir.resolve("run/WARNINGS.md")).contains("repeated membership rows"));
    }

    @Test void effectiveDatabaseMayMapTheSameRegionIntoBothGroups() throws Exception {
        assertEquals(0,run("shared",SCORES,GROUPS+"A\tbackground\tr1\n"));
        try (var input=Files.newBufferedReader(dir.resolve("shared/statistics.tsv"));
             var rows=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(input)) {
            var row=rows.iterator().next();
            assertEquals("4",row.get("n_fg")); assertEquals("5",row.get("n_bg"));
            assertEquals(1.4,Double.parseDouble(row.get("mean_bg")),1e-15);
        }
        assertTrue(Files.readString(dir.resolve("shared/WARNINGS.md")).contains("retained them in both groups as supplied"));
        assertEquals(10,Files.readAllLines(dir.resolve("shared/groups.tsv")).size());
    }

    @Test void strictCutoffAndMultiplicityUseAllSuppliedMotifsPerContrast() throws Exception {
        String scores=SCORES.replace("constant","copy").replace("4\t3","4\t4").replace("0\t3","0\t0");
        assertEquals(0,run("bh",scores,GROUPS,"--adjpval-thr","0.2"));
        assertEquals(0,run("bonf",scores,GROUPS,"--adjpval-thr","0.2","--p-adjust","bonferroni"));
        assertEquals(5,Files.readAllLines(dir.resolve("bh/hits.tsv")).size());
        assertEquals(1,Files.readAllLines(dir.resolve("bonf/hits.tsv")).size());
        assertTrue(Files.readString(dir.resolve("bonf/WARNINGS.md")).contains("no motif passed"));
    }

    @Test void missingRegionsDuplicateScoresAndMalformedGroupsFailAtomically() throws Exception {
        assertEquals(2,run("missing",SCORES,GROUPS+"B\tforeground\tr88\nB\tbackground\tr7\n"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Missing score row for r88"));
        assertFalse(Files.exists(dir.resolve("missing/statistics.tsv")));
        assertEquals(2,run("duplicate",SCORES+"r2\t4\t3\n",GROUPS));
        assertEquals(2,run("empty",SCORES,"contrast\tgroup\tregion_id\nB\tforeground\tr1\n"));
    }
}
