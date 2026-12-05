/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CellexCliTest {
    @TempDir Path dir;
    private final String integerCounts = "%%MatrixMarket matrix coordinate integer general\n3 4 5\n1 1 2\n1 1 1\n2 3 1\n1 2 4\n2 4 3\n";
    private int run(String counts,String destination,String... options) throws Exception {
        Path matrix = dir.resolve("counts"), genes = dir.resolve("genes"), cells = dir.resolve("cells");
        Files.writeString(matrix,counts);
        Files.writeString(genes,"gene_id\nA\nB\nzero\n");
        Files.writeString(cells,"cell_id\tcell_type\nc1\tZ\nc2\tZ\nc3\tA\nc4\tA\n");
        var args = new ArrayList<>(List.of("specificity","--counts",matrix.toString(),"--genes",genes.toString(),"--cells",cells.toString(),
                "--out",dir.resolve(destination).toString()));
        args.addAll(List.of(options));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return CellexCli.run(args.toArray(String[]::new),stream,stream);
        }
    }

    private String table(String destination,String key) throws Exception {
        try (var input = new GZIPInputStream(Files.newInputStream(dir.resolve(destination+"/"+key+".tsv.gz")))) {
            return new String(input.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8);
        }
    }

    @Test void matrixOrientationImplicitZerosAndCoordinateSums() throws Exception {
        assertEquals(0,run(integerCounts,"split","--engine","native","--anova","false"));
        String compact = integerCounts.replace("3 4 5","3 4 4").replace("1 1 2\n1 1 1","1 1 3");
        assertEquals(0,run(compact,"joined","--engine","native","--anova","false"));
        try (var files = Files.list(dir.resolve("split"))) {
            var tables = files.filter(p->p.toString().endsWith(".tsv.gz")).toList();
            assertEquals(18,tables.size());
            for (Path path : tables) {
                String file = path.getFileName().toString();
                assertEquals(-1,Files.mismatch(path,dir.resolve("joined").resolve(file)));
            }
        }
        String weights = table("split","ep.esw");
        assertTrue(weights.startsWith("gene_id\tA\tZ\nA\t0.0\t1.0\nB\t1.0\t0.0\n"),weights);
    }

    @Test void realCountsAndDtypeSurviveThePublicEntryPoint() throws Exception {
        String real = integerCounts.replace("coordinate integer","coordinate real").replace("1 1 2","1 1 2.75");
        assertEquals(0,run(real,"fraction","--engine","native","--anova","false","--dtype","float64"));
        assertTrue(Files.readString(dir.resolve("fraction/manifest.yaml")).contains("float64"));
        assertEquals(3,table("fraction","esmu").lines().count());
    }

    @Test void missingPythonSkipsAndNamesRecoveryAction() throws Exception {
        assertEquals(3,run(integerCounts,"skip","--python",dir.resolve("unavailable-python").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("CELLEX_PYTHON"));
        assertFalse(Files.exists(dir.resolve("skip/esmu.tsv.gz")));
    }

    @Test void invalidMatrixDoesNotPublishPartialTables() throws Exception {
        assertEquals(2,run(integerCounts.replace("2 4 3","2 5 3"),"bad","--engine","native"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("coordinate"));
        assertFalse(Files.exists(dir.resolve("bad/esmu.tsv.gz")));
    }
}
