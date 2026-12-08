package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SeabornOriginalTest {
    @TempDir Path root;
    @Test void checksKindSpecificOptionsAndHistoricalRelease() {
        var o=SeabornOriginal.options(" --kind kdeplot --x GC --input data.tsv --out result --release 0.11.1 --common-grid true".trim().split(" "));
        assertEquals("kde",o.get("kind"));
        var facet=SeabornOriginal.options("--kind displot --x age --facet celltype --input d --out z --common-norm false --share-x false --col-wrap 7".split(" "));
        assertEquals("7",facet.get("col-wrap"));
        assertThrows(IllegalArgumentException.class,()->SeabornOriginal.options("--kind displot --x age --input d --out z".split(" ")));
        assertThrows(IllegalArgumentException.class,()->SeabornOriginal.options("--kind kde --x GC --input data --out result --ci 95".split(" ")));
        assertThrows(IllegalArgumentException.class,()->SeabornOriginal.options("--kind regplot --input data --out result --x a".split(" ")));
        assertThrows(IllegalArgumentException.class,()->SeabornOriginal.options("--kind clustermap --z-score 1 --standard-scale 0 --input data --out result".split(" ")));
    }
    @Test void honestSkipForUnavailablePython() throws Exception {
        Path data=root.resolve("data.tsv"),out=root.resolve("result");
        Files.writeString(data,"x\ty\n1\t3\n2\t4\n");
        var errors=new ByteArrayOutputStream();
        int code=SeabornOriginal.run("original",new String[]{"--kind","scatter","--input",data.toString(),"--x","x","--y","y","--out",out.toString(),
                "--python",root.resolve("absent-runtime").toString()},System.out,new PrintStream(errors));
        assertEquals(3,code,errors.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Supply --python"));
        assertFalse(Files.exists(out.resolve("figure.png")));
        assertTrue(Files.isDirectory(out.resolve("diagnostics")));
    }
    @Test void rejectsMissingTableWithoutReportingAFigure() throws Exception {
        Path out=root.resolve("result");
        int code=SeabornOriginal.run("original",new String[]{"--kind","heatmap","--input",root.resolve("absent").toString(),"--out",out.toString()},System.out,System.err);
        assertEquals(2,code);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--input"));
        assertFalse(Files.exists(out.resolve("matrix.tsv")));
    }
}
