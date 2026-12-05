/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CellexCliTest {
    @TempDir Path dir;

    private int run(String... args) {
        try (var text = new PrintStream(new ByteArrayOutputStream())) {
            return CellexCli.run(args,text,text);
        }
    }

    private void write(String name,String content) throws Exception {
        try (var out = new GZIPOutputStream(Files.newOutputStream(dir.resolve(name+".tsv.gz")))) {
            out.write(content.getBytes(StandardCharsets.UTF_8));
        }
    }

    private void summaries() throws Exception {
        for (String suffix : List.of("","_null")) {
            write("mean"+suffix,"gene_id\tA\tB\n\"G\"\"1\"\t2\t1\nG2\t0\t2\n");
            write("variance"+suffix,"gene_id\tA\tB\n\"G\"\"1\"\t1\t2\nG2\t0\t0\n");
            write("n_nonzero"+suffix,"gene_id\tA\tB\n\"G\"\"1\"\t2\t2\nG2\t0\t2\n");
            write("n_cells_per_anno"+suffix,"cell_type\tcount\nA\t2\nB\t2\n");
        }
        write("overall_mean","gene_id\tmean\n\"G\"\"1\"\t1.5\nG2\t1\n");
        write("overall_nonzero","gene_id\tnonzero\n\"G\"\"1\"\t4\nG2\t2\n");
    }

    @Test void pureJavaScoresAllTablesAndInheritsPrecision() throws Exception {
        summaries();
        Files.writeString(dir.resolve("run.json"),"{\"version\":\"1.2.2\",\"mode\":\"summaries\",\"dtype\":\"float64\"}");
        Path output = dir.resolve("scores");
        assertEquals(0,run("score","--summaries",dir.toString(),"--out",output.toString()));
        try (var files = Files.list(output)) {
            assertEquals(18,files.filter(p->p.toString().endsWith(".tsv.gz")).count());
        }
        try (var input = new GZIPInputStream(Files.newInputStream(output.resolve("esmu.tsv.gz")))) {
            String table = new String(input.readAllBytes(),StandardCharsets.UTF_8);
            assertTrue(table.startsWith("gene_id\tA\tB\n\"G\"\"1\"\t"));
        }
        assertTrue(Files.readString(output.resolve("manifest.yaml")).contains("float64"));
    }

    @Test void preparedDtypeConflictLeavesDiagnostics() throws Exception {
        summaries();
        Files.writeString(dir.resolve("run.json"),"{\"version\":\"1.2.2\",\"mode\":\"summaries\",\"dtype\":\"float32\"}");
        Path output = dir.resolve("failed");
        assertEquals(2,run("score","--summaries",dir.toString(),"--dtype","float64","--out",output.toString()));
        assertFalse(Files.exists(output.resolve("esmu.tsv.gz")));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("float32"));
    }

    @Test void absentSummaryColumnIsNotReplacedWithZero() throws Exception {
        summaries();
        Files.delete(dir.resolve("variance_null.tsv.gz"));
        Path output = dir.resolve("skipped");
        assertEquals(3,run("score","--summaries",dir.toString(),"--dtype","float32","--out",output.toString()));
        assertFalse(Files.exists(output.resolve("esmu.tsv.gz")));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("variance_null.tsv.gz"));
    }

    @Test void rejectsFilesThatDifferFromThePreparedManifest() throws Exception {
        summaries();
        Files.writeString(dir.resolve("run.json"),"{\"version\":\"1.2.2\",\"mode\":\"summaries\",\"dtype\":\"float32\"}");
        Files.writeString(dir.resolve("manifest.yaml"),"operation: cellex-prepare\nanalysis_status: completed\noutput_sha256: {}\n");
        Path output = dir.resolve("changed");
        assertEquals(2,run("score","--summaries",dir.toString(),"--out",output.toString()));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("SHA-256"));
        assertFalse(Files.exists(output.resolve("esmu.tsv.gz")));
    }

    @Test void missingOriginalRuntimeGivesRecoveryAction() throws Exception {
        Path matrix = dir.resolve("matrix.mtx"), genes = dir.resolve("genes.tsv"), cells = dir.resolve("cells.tsv");
        Files.writeString(matrix,"%%MatrixMarket matrix coordinate integer general\n1 2 2\n1 1 2\n1 2 1\n");
        Files.writeString(genes,"gene_id\nA\n");Files.writeString(cells,"cell_id\tcell_type\nc1\tW\nc2\tZ\n");
        for (String op : List.of("specificity","prepare")) {
            Path out = dir.resolve(op);
            assertEquals(3,run(op,"--counts",matrix.toString(),"--genes",genes.toString(),"--cells",cells.toString(),
                    "--python",dir.resolve("absent-python").toString(),"--out",out.toString()));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("CELLEX_PYTHON"));
            assertFalse(Files.exists(out.resolve("esmu.tsv.gz")));
            assertFalse(Files.exists(out.resolve("mean.tsv.gz")));
        }
    }
}
